# ============================================================================
# VASCAPE-HCC | M8-1 Minimal Reproducible Example
# Single-section frozen VRI projection | default sample: Tumor1
# New reproducibility example; NOT represented as a historical M3A script.
#
# Purpose:
#   1) Read one already-processed M3A Visium Seurat object.
#   2) Re-run only the prespecified per-slide LogNormalize step
#      (Spatial assay, scale.factor = 10000).
#   3) Apply the already-validated pooled four-slide gene means / sample SDs.
#   4) Project the frozen Full50 and EC-core signatures with equal gene weights.
#   5) Compare the resulting spot scores with the locked scores stored in the RDS.
#
# No raw Visium ZIPs are reloaded. No genes, weights, thresholds, or models are
# selected, trained, or optimized. The four-slide reference is NOT regenerated.
# ============================================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)

script_file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(script_file_arg)) {
  stop("Run this MRE with Rscript --vanilla so the script path can be recorded.")
}
script_path <- normalizePath(sub("^--file=", "", script_file_arg[1]),
                              winslash = "/", mustWork = TRUE)
script_dir <- dirname(script_path)
MRE_VERSION <- "1.2.0-portable"

# Locate the repository from this script, not from a workstation-specific path
# or the current working directory. VASCAPE_PROJECT_ROOT is an optional override.
find_repository_root <- function(start_dir) {
  current <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)
  repeat {
    markers <- c(
      file.path(current, "analysis", "spatial_mre", "run_M3A_single_section_VRI_MRE.R"),
      file.path(current, "config", "signatures"),
      file.path(current, "docs", "release")
    )
    if (all(file.exists(markers))) return(current)
    parent <- dirname(current)
    if (identical(parent, current)) break
    current <- parent
  }
  stop("Could not locate the VASCAPE repository root from the MRE script path. ",
       "Set VASCAPE_PROJECT_ROOT to the repository root.")
}

is_absolute_path <- function(x) {
  grepl("^(?:[A-Za-z]:[/\\\\]|/|\\\\\\\\)", x, perl = TRUE)
}

resolve_path <- function(value, base_dir, fallback = NULL) {
  if (is.null(value) || !nzchar(value)) value <- fallback
  if (is.null(value) || !nzchar(value)) stop("An empty path was supplied to resolve_path().")
  if (!is_absolute_path(value)) value <- file.path(base_dir, value)
  normalizePath(value, winslash = "/", mustWork = FALSE)
}

project_root_env <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = "")
if (nzchar(project_root_env)) {
  PROJECT_ROOT <- resolve_path(project_root_env, getwd())
} else {
  PROJECT_ROOT <- find_repository_root(script_dir)
}
if (!all(file.exists(c(file.path(PROJECT_ROOT, "analysis", "spatial_mre"),
                       file.path(PROJECT_ROOT, "config", "signatures"))))) {
  stop("VASCAPE_PROJECT_ROOT does not point to a valid VASCAPE repository: ", PROJECT_ROOT)
}

SAMPLE_ID <- Sys.getenv("VASCAPE_MRE_SAMPLE", unset = "Tumor1")
ALLOWED_SAMPLES <- c("Control1", "Tumor1", "Control2", "Tumor2")
NORMALIZATION_METHOD <- "LogNormalize"
NORMALIZATION_SCALE_FACTOR <- 10000
MIN_SIGNATURE_COVERAGE <- 0.70
RECONCILIATION_TOLERANCE <- 1e-8
EXPECTED_REFERENCE_GENES <- 58L

if (!SAMPLE_ID %in% ALLOWED_SAMPLES) {
  stop("VASCAPE_MRE_SAMPLE must be one of: ", paste(ALLOWED_SAMPLES, collapse = ", "))
}

# All private/large inputs are external to the public code tree by default.
# Users may place them under data/private/spatial_mre/ or supply absolute paths.
INPUT_DIR <- resolve_path(
  Sys.getenv("VASCAPE_MRE_INPUT_DIR", unset = "data/private/spatial_mre"),
  PROJECT_ROOT
)
resolve_input <- function(env_name, default_name) {
  supplied <- Sys.getenv(env_name, unset = "")
  if (nzchar(supplied)) resolve_path(supplied, PROJECT_ROOT) else
    resolve_path(file.path(INPUT_DIR, default_name), PROJECT_ROOT)
}

RDS_FILE <- resolve_input("VASCAPE_MRE_RDS", paste0("M3A_", SAMPLE_ID, "_with_VRI.rds"))
REFERENCE_FILE <- resolve_input("VASCAPE_MRE_REFERENCE", "M3A_global_gene_scaling_reference.csv")
FULL50_FILE <- resolve_input("VASCAPE_MRE_FULL50_SIGNATURE", "M2C_FROZEN_VRI_signature.csv")
ECCORE_FILE <- resolve_input("VASCAPE_MRE_ECCORE_SIGNATURE", "M2C2_FROZEN_EC_CORE_VRI_signature.csv")

output_override <- Sys.getenv("VASCAPE_MRE_OUTPUT_DIR", unset = "")
if (nzchar(output_override)) {
  OUTPUT_DIR <- resolve_path(output_override, PROJECT_ROOT)
} else {
  run_stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  OUTPUT_DIR <- file.path(PROJECT_ROOT, "reproducibility", "local_runs",
                          paste0("M8-1_MRE_", SAMPLE_ID, "_", run_stamp))
}
if (dir.exists(OUTPUT_DIR) && length(list.files(OUTPUT_DIR, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory is not empty; refusing to overwrite previous run evidence: ", OUTPUT_DIR)
}
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUTPUT_DIR, "M8-1_MRE_run.log")
cat("", file = LOG_FILE)
log_msg <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", msg, "\n",
      file = LOG_FILE, append = TRUE, sep = "")
}

required_files <- c(RDS_FILE, REFERENCE_FILE, FULL50_FILE, ECCORE_FILE)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Required frozen input file(s) not found:\n", paste(missing_files, collapse = "\n"))
}

# -----------------------------
# 1. Clean-session package checks
# -----------------------------
required_packages <- c("Seurat", "SeuratObject", "Matrix", "data.table", "digest")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                               logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required R package(s): ", paste(missing_packages, collapse = ", "),
       ". Install these packages once, then rerun this script.")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(digest)
})

log_msg("M8-1 single-section MRE started; version: ", MRE_VERSION)
log_msg("R: ", R.version.string)
log_msg("Platform: ", R.version$platform)
log_msg("Repository root: ", PROJECT_ROOT)
log_msg("Output directory: ", OUTPUT_DIR)
log_msg("Sample: ", SAMPLE_ID)
log_msg("Normalization: ", NORMALIZATION_METHOD, "; scale.factor=", NORMALIZATION_SCALE_FACTOR)
log_msg("Reference file: ", REFERENCE_FILE)

sha256_file <- function(path) {
  digest::digest(path, algo = "sha256", serialize = FALSE, file = TRUE)
}

# Reference versions are an observed successful-run snapshot, not a synthetic
# project-wide lockfile. Strict enforcement is opt-in for cross-platform use.
environment_requirements_file <- file.path(script_dir, "ENVIRONMENT_REQUIREMENTS.csv")
if (!file.exists(environment_requirements_file)) {
  stop("Workflow environment reference file is missing: ", environment_requirements_file)
}
environment_requirements <- utils::read.csv(environment_requirements_file, stringsAsFactors = FALSE)
required_environment_rows <- environment_requirements[
  tolower(environment_requirements$required_for_mre) == "yes", , drop = FALSE
]
runtime_row <- required_environment_rows[required_environment_rows$component == "R", , drop = FALSE]
package_rows <- required_environment_rows[required_environment_rows$component != "R", , drop = FALSE]
if (nrow(runtime_row) != 1L || !nrow(package_rows) || anyDuplicated(package_rows$component)) {
  stop("ENVIRONMENT_REQUIREMENTS.csv must contain one R row and unique required package rows.")
}
EXPECTED_R_VERSION <- as.character(runtime_row$reference_version[1])
EXPECTED_PACKAGE_VERSIONS <- stats::setNames(as.character(package_rows$reference_version),
                                             as.character(package_rows$component))
observed_package_versions <- vapply(names(EXPECTED_PACKAGE_VERSIONS), function(pkg) {
  as.character(utils::packageVersion(pkg))
}, character(1))
package_version_match <- observed_package_versions == EXPECTED_PACKAGE_VERSIONS
r_version_match <- as.character(getRversion()) == EXPECTED_R_VERSION
strict_environment <- tolower(Sys.getenv("VASCAPE_MRE_STRICT_ENVIRONMENT", unset = "false")) %in%
  c("true", "1", "yes")

runtime_manifest <- data.frame(
  component = c("R", names(EXPECTED_PACKAGE_VERSIONS)),
  reference_version = c(EXPECTED_R_VERSION, unname(EXPECTED_PACKAGE_VERSIONS)),
  observed_version = c(as.character(getRversion()), unname(observed_package_versions)),
  status = c(if (r_version_match) "MATCH" else "DIFFERS_FROM_REFERENCE",
             ifelse(package_version_match, "MATCH", "DIFFERS_FROM_REFERENCE")),
  stringsAsFactors = FALSE
)
if (strict_environment && any(runtime_manifest$status != "MATCH")) {
  stop("Runtime differs from the archived MRE reference environment and strict mode is enabled. ",
       "See the environment manifest and sessionInfo output.")
}

verify_input_hashes <- tolower(Sys.getenv(
  "VASCAPE_MRE_VERIFY_INPUT_HASHES",
  unset = if (SAMPLE_ID == "Tumor1") "true" else "false"
)) %in% c("true", "1", "yes")
if (verify_input_hashes && SAMPLE_ID == "Tumor1") {
  expected_identity_file <- file.path(script_dir, "expected_inputs",
                                      "M8-1_MRE_Tumor1_expected_input_identity.csv")
  if (!file.exists(expected_identity_file)) {
    stop("Expected Tumor1 input identity manifest is missing: ", expected_identity_file)
  }
  expected_identity <- data.table::fread(expected_identity_file, data.table = FALSE)
  current_inputs <- c(
    selected_Visium_RDS = RDS_FILE,
    pooled_global_scaling_reference = REFERENCE_FILE,
    frozen_Full50_signature = FULL50_FILE,
    frozen_EC_core_signature = ECCORE_FILE
  )
  for (role in names(current_inputs)) {
    row <- expected_identity[expected_identity$role == role, , drop = FALSE]
    if (nrow(row) != 1L) stop("Expected input identity manifest must contain exactly one row for: ", role)
    path <- unname(current_inputs[[role]])
    observed_size <- as.numeric(file.info(path)$size)
    observed_hash <- sha256_file(path)
    if (observed_size != as.numeric(row$size_bytes[1]) ||
        !identical(tolower(observed_hash), tolower(as.character(row$sha256[1])))) {
      stop("Frozen input identity mismatch for ", role, ". Expected size/hash: ",
           row$size_bytes[1], "/", row$sha256[1], "; observed: ",
           observed_size, "/", observed_hash,
           ". Do not substitute or edit the frozen input.")
    }
  }
  log_msg("Tumor1 frozen input SHA256 verification: PASS (4/4).")
} else if (SAMPLE_ID == "Tumor1") {
  log_msg("WARNING: Tumor1 frozen input SHA256 verification was explicitly disabled.")
} else {
  log_msg("No archived expected-input hash set is available for sample ", SAMPLE_ID,
          "; input identity is recorded but not compared with a locked hash.")
}

if (!all(runtime_manifest$status == "MATCH")) {
  log_msg("WARNING: runtime differs from the archived MRE environment snapshot.")
  log_msg(paste(capture.output(print(runtime_manifest, row.names = FALSE)), collapse = " | "))
} else {
  log_msg("Runtime matches the archived MRE environment snapshot.")
}

# -----------------------------
# 2. Read and validate frozen signatures
# -----------------------------
sig50 <- data.table::fread(FULL50_FILE, data.table = FALSE, check.names = FALSE)
sigcore <- data.table::fread(ECCORE_FILE, data.table = FALSE, check.names = FALSE)

validate_signature <- function(x, label) {
  if (!all(c("gene", "VRI_arm") %in% names(x))) {
    stop(label, " must contain columns named gene and VRI_arm.")
  }
  x$gene <- trimws(as.character(x$gene))
  x$VRI_arm <- toupper(trimws(as.character(x$VRI_arm)))
  x <- x[!is.na(x$gene) & nzchar(x$gene) & x$VRI_arm %in% c("TEC", "HOME"), , drop = FALSE]
  if (anyDuplicated(paste(x$gene, x$VRI_arm, sep = "||"))) {
    stop(label, " contains duplicated gene/arm rows.")
  }
  x
}

sig50 <- validate_signature(sig50, "Full50 signature")
sigcore <- validate_signature(sigcore, "EC-core signature")
FULL_TEC <- unique(sig50$gene[sig50$VRI_arm == "TEC"])
FULL_HOME <- unique(sig50$gene[sig50$VRI_arm == "HOME"])
CORE_TEC <- unique(sigcore$gene[sigcore$VRI_arm == "TEC"])
CORE_HOME <- unique(sigcore$gene[sigcore$VRI_arm == "HOME"])

expected_counts <- c(Full50_TEC = 25L, Full50_HOME = 25L,
                     ECcore_TEC = 13L, ECcore_HOME = 13L)
observed_counts <- c(Full50_TEC = length(FULL_TEC),
                     Full50_HOME = length(FULL_HOME),
                     ECcore_TEC = length(CORE_TEC),
                     ECcore_HOME = length(CORE_HOME))
if (!identical(as.integer(observed_counts), as.integer(expected_counts))) {
  stop("Frozen signature counts do not match the locked specification. Observed: ",
       paste(names(observed_counts), observed_counts, sep = "=", collapse = "; "))
}

# -----------------------------
# 3. Read global reference; resolve column names without guessing silently
# -----------------------------
ref <- data.table::fread(REFERENCE_FILE, data.table = FALSE, check.names = FALSE)
if (!nrow(ref)) stop("Global scaling reference contains no rows.")
normalized_names <- tolower(gsub("[^a-z0-9]+", "_", names(ref)))

resolve_column <- function(candidates, fallback_pattern, label) {
  idx <- match(candidates, normalized_names)
  idx <- idx[!is.na(idx)]
  if (length(idx)) return(names(ref)[idx[1]])
  fallback <- grep(fallback_pattern, normalized_names, perl = TRUE)
  if (length(fallback) == 1L) return(names(ref)[fallback])
  stop("Cannot uniquely identify the ", label, " column in the global reference. Columns found: ",
       paste(names(ref), collapse = ", "))
}

ref_gene_col <- resolve_column(
  c("gene", "gene_symbol", "symbol", "feature", "feature_name"),
  "(^|_)(gene|feature|symbol)($|_)", "gene"
)
ref_mean_col <- resolve_column(
  c("pooled_mean_log_normalized_expression", "global_mean", "pooled_mean",
    "gene_mean", "mean_log_normalized", "mean_expression", "mean", "mu"),
  "mean", "pooled mean"
)
ref_sd_col <- resolve_column(
  c("applied_sd_for_z_scaling", "global_sd_for_z", "pooled_sd_for_z",
    "sd_for_z", "global_sd_used", "pooled_sd_used", "sd_used",
    "global_sd", "pooled_sd", "gene_sd", "sd_log_normalized",
    "standard_deviation", "stdev", "sd"),
  "(^|_)(sd|stdev|standard_deviation)($|_)", "pooled sample SD"
)

ref$.__gene__ <- trimws(as.character(ref[[ref_gene_col]]))
ref$.__mean__ <- suppressWarnings(as.numeric(ref[[ref_mean_col]]))
ref$.__sd__ <- suppressWarnings(as.numeric(ref[[ref_sd_col]]))
ref <- ref[!is.na(ref$.__gene__) & nzchar(ref$.__gene__), , drop = FALSE]
if (anyDuplicated(ref$.__gene__)) stop("Global reference contains duplicated gene symbols.")
if (nrow(ref) != EXPECTED_REFERENCE_GENES) {
  stop("Expected ", EXPECTED_REFERENCE_GENES, " unique reference genes; found ", nrow(ref), ".")
}
if (any(!is.finite(ref$.__mean__))) stop("Global reference contains non-finite gene means.")
ref$.__sd__[!is.finite(ref$.__sd__) | ref$.__sd__ <= 1e-8] <- 1

ref_gene <- ref$.__gene__
ref_mean <- stats::setNames(ref$.__mean__, ref_gene)
ref_sd <- stats::setNames(ref$.__sd__, ref_gene)

log_msg("Global scaling reference validated: ", nrow(ref), " genes.")
log_msg("Reference columns: gene=", ref_gene_col, "; mean=", ref_mean_col, "; SD=", ref_sd_col)

# -----------------------------
# 4. Load one frozen Visium section and normalize only this section
# -----------------------------
sobj <- readRDS(RDS_FILE)
if (!inherits(sobj, "Seurat")) stop("Selected RDS is not a Seurat object.")
if (!"Spatial" %in% SeuratObject::Assays(sobj)) stop("Selected Seurat object has no Spatial assay.")

seuratobject_v5 <- utils::packageVersion("SeuratObject") >= "5.0.0"
if (seuratobject_v5) {
  count_layers <- SeuratObject::Layers(sobj[["Spatial"]], search = "^counts$")
  if (!length(count_layers)) {
    count_layers <- SeuratObject::Layers(sobj[["Spatial"]], search = "^counts")
  }
  if (length(count_layers) != 1L) {
    stop("Expected exactly one counts layer in the single-section Spatial assay; found: ",
         paste(count_layers, collapse = ", "))
  }
} else {
  count_matrix <- SeuratObject::GetAssayData(sobj, assay = "Spatial", slot = "counts")
  if (nrow(count_matrix) == 0L || ncol(count_matrix) == 0L) {
    stop("Spatial counts matrix is empty.")
  }
}

# This is the only expression-processing step performed in the MRE.
sobj <- Seurat::NormalizeData(
  sobj,
  assay = "Spatial",
  normalization.method = NORMALIZATION_METHOD,
  scale.factor = NORMALIZATION_SCALE_FACTOR,
  verbose = FALSE
)

get_normalized_matrix <- function(object) {
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    data_layers <- SeuratObject::Layers(object[["Spatial"]], search = "^data$")
    if (!length(data_layers)) {
      data_layers <- SeuratObject::Layers(object[["Spatial"]], search = "^data")
    }
    if (length(data_layers) != 1L) {
      stop("Expected exactly one normalized data layer; found: ", paste(data_layers, collapse = ", "))
    }
    SeuratObject::LayerData(object, assay = "Spatial", layer = data_layers[1])
  } else {
    SeuratObject::GetAssayData(object, assay = "Spatial", slot = "data")
  }
}

expr <- get_normalized_matrix(sobj)
if (ncol(expr) == 0L || nrow(expr) == 0L) stop("Normalized Spatial expression matrix is empty.")
barcodes <- colnames(expr)
if (is.null(barcodes) || anyDuplicated(barcodes)) stop("Spatial spot barcodes are missing or duplicated.")

# -----------------------------
# 5. Apply the pooled four-slide reference and frozen equal-weight signatures
# -----------------------------
score_genes <- unique(c(FULL_TEC, FULL_HOME, CORE_TEC, CORE_HOME))
usable_genes <- intersect(intersect(score_genes, ref_gene), rownames(expr))
if (!length(usable_genes)) stop("No frozen signature genes overlap between expression and global reference.")

expr_dense <- as.matrix(expr[usable_genes, , drop = FALSE])
means <- ref_mean[usable_genes]
sds <- ref_sd[usable_genes]
expr_z <- sweep(expr_dense, 1, means, "-")
expr_z <- sweep(expr_z, 1, sds, "/")

if (any(!is.finite(expr_z))) stop("Non-finite values detected after applying the frozen global scaling reference.")

score_arm <- function(Z, genes, arm_name) {
  genes_use <- intersect(genes, rownames(Z))
  coverage <- length(genes_use) / length(genes)
  if (coverage < MIN_SIGNATURE_COVERAGE) {
    stop(arm_name, " coverage below ", MIN_SIGNATURE_COVERAGE * 100,
         "%: ", length(genes_use), "/", length(genes), " genes.")
  }
  list(score = colMeans(Z[genes_use, , drop = FALSE], na.rm = TRUE),
       n_scored = length(genes_use), coverage = coverage,
       missing = setdiff(genes, genes_use))
}

full_tec <- score_arm(expr_z, FULL_TEC, "Full50 TEC")
full_home <- score_arm(expr_z, FULL_HOME, "Full50 HOME")
core_tec <- score_arm(expr_z, CORE_TEC, "EC-core TEC")
core_home <- score_arm(expr_z, CORE_HOME, "EC-core HOME")

calculated <- data.frame(
  barcode = barcodes,
  Full50_TEC_score = unname(full_tec$score[barcodes]),
  Full50_HOME_score = unname(full_home$score[barcodes]),
  VRI_full50 = unname(full_tec$score[barcodes] - full_home$score[barcodes]),
  ECcore_TEC_score = unname(core_tec$score[barcodes]),
  ECcore_HOME_score = unname(core_home$score[barcodes]),
  VRI_EC_core = unname(core_tec$score[barcodes] - core_home$score[barcodes]),
  stringsAsFactors = FALSE
)

# -----------------------------
# 6. Reconcile against the already-locked scores in the selected RDS
# -----------------------------
meta <- sobj@meta.data
if (!all(c("VRI_full50", "VRI_EC_core") %in% names(meta))) {
  stop("Selected RDS lacks the locked VRI_full50 / VRI_EC_core metadata needed for reconciliation.")
}
meta <- meta[match(barcodes, rownames(meta)), , drop = FALSE]
if (anyNA(rownames(meta))) stop("Could not align metadata rows to normalized spot barcodes.")

original_full <- suppressWarnings(as.numeric(meta$VRI_full50))
original_core <- suppressWarnings(as.numeric(meta$VRI_EC_core))

compare_scores <- function(label, current, locked) {
  valid <- is.finite(current) & is.finite(locked)
  n_valid <- sum(valid)
  max_error <- if (n_valid) max(abs(current[valid] - locked[valid])) else NA_real_
  mean_error <- if (n_valid) mean(abs(current[valid] - locked[valid])) else NA_real_
  status <- if (n_valid == length(current) && is.finite(max_error) &&
                 max_error <= RECONCILIATION_TOLERANCE) "PASS" else "FAIL"
  data.frame(
    score = label,
    n_spots = length(current),
    n_compared = n_valid,
    max_absolute_error = max_error,
    mean_absolute_error = mean_error,
    tolerance = RECONCILIATION_TOLERANCE,
    status = status,
    stringsAsFactors = FALSE
  )
}

reconciliation <- rbind(
  compare_scores("VRI_full50", calculated$VRI_full50, original_full),
  compare_scores("VRI_EC_core", calculated$VRI_EC_core, original_core)
)

coverage_table <- data.frame(
  signature_arm = c("Full50_TEC", "Full50_HOME", "ECcore_TEC", "ECcore_HOME"),
  n_expected = c(length(FULL_TEC), length(FULL_HOME), length(CORE_TEC), length(CORE_HOME)),
  n_scored = c(full_tec$n_scored, full_home$n_scored, core_tec$n_scored, core_home$n_scored),
  coverage = c(full_tec$coverage, full_home$coverage, core_tec$coverage, core_home$coverage),
  missing_genes = c(paste(full_tec$missing, collapse = ";"),
                    paste(full_home$missing, collapse = ";"),
                    paste(core_tec$missing, collapse = ";"),
                    paste(core_home$missing, collapse = ";")),
  stringsAsFactors = FALSE
)

get_meta_value <- function(metadata, column, n) {
  if (column %in% names(metadata)) as.character(metadata[[column]]) else rep(NA_character_, n)
}

spot_output <- data.frame(
  global_spot_id = paste(SAMPLE_ID, calculated$barcode, sep = "||"),
  sample = SAMPLE_ID,
  patient_id = get_meta_value(meta, "patient_id", nrow(meta)),
  tissue = get_meta_value(meta, "tissue", nrow(meta)),
  barcode = calculated$barcode,
  calculated[, setdiff(names(calculated), "barcode"), drop = FALSE],
  locked_VRI_full50 = original_full,
  locked_VRI_EC_core = original_core,
  abs_error_Full50 = abs(calculated$VRI_full50 - original_full),
  abs_error_ECcore = abs(calculated$VRI_EC_core - original_core),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# -----------------------------
# 7. Write reproducibility outputs and hashes
# -----------------------------
spot_file <- file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_spot_scores.csv"))
coverage_file <- file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_gene_coverage.csv"))
recon_file <- file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_reconciliation.csv"))
input_manifest_file <- file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_input_SHA256_manifest.csv"))
session_file <- file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_sessionInfo.txt"))
report_file <- file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_run_report.txt"))
runtime_file <- file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_runtime_manifest.csv"))

# Preserve the historical spot order from the Seurat expression matrix.
data.table::fwrite(spot_output, spot_file)
data.table::fwrite(coverage_table, coverage_file)
data.table::fwrite(reconciliation, recon_file)

input_paths <- c(
  MRE_script = normalizePath(script_path, winslash = "/", mustWork = TRUE),
  selected_Visium_RDS = normalizePath(RDS_FILE, winslash = "/", mustWork = TRUE),
  pooled_global_scaling_reference = normalizePath(REFERENCE_FILE, winslash = "/", mustWork = TRUE),
  frozen_Full50_signature = normalizePath(FULL50_FILE, winslash = "/", mustWork = TRUE),
  frozen_EC_core_signature = normalizePath(ECCORE_FILE, winslash = "/", mustWork = TRUE)
)
input_manifest <- data.frame(
  role = names(input_paths),
  file = unname(input_paths),
  size_bytes = as.numeric(file.info(input_paths)$size),
  sha256 = vapply(unname(input_paths), sha256_file, character(1)),
  stringsAsFactors = FALSE
)
data.table::fwrite(input_manifest, input_manifest_file)

writeLines(capture.output(sessionInfo()), session_file)
data.table::fwrite(runtime_manifest, runtime_file)

mre_pass <- all(reconciliation$status == "PASS") && all(coverage_table$coverage >= MIN_SIGNATURE_COVERAGE)
report_lines <- c(
  "VASCAPE-HCC M8-1 | SINGLE-SECTION FROZEN VRI PROJECTION MRE",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("MRE status: ", if (mre_pass) "PASS" else "FAIL"),
  paste0("Sample: ", SAMPLE_ID),
  paste0("MRE version: ", MRE_VERSION),
  paste0("R version: ", R.version.string),
  paste0("Repository root: ", PROJECT_ROOT),
  paste0("Frozen input hash verification: ", if (verify_input_hashes && SAMPLE_ID == "Tumor1") "ENABLED" else "NOT PERFORMED"),
  paste0("Platform: ", R.version$platform),
  paste0("RNGkind: ", paste(RNGkind(), collapse = ", ")),
  paste0("Spots projected: ", nrow(spot_output)),
  paste0("Global reference genes: ", nrow(ref)),
  paste0("Reference audit provenance: 5,993 pooled spots across four slides; 4/4 reconstruction PASS; maximum absolute error 5.107e-15 (previously audited)."),
  paste0("Normalization: ", NORMALIZATION_METHOD, "; scale.factor=", NORMALIZATION_SCALE_FACTOR),
  paste0("Full50 genes: ", length(FULL_TEC) + length(FULL_HOME), " (TEC ", length(FULL_TEC), "; HOME ", length(FULL_HOME), ")"),
  paste0("EC-core genes: ", length(CORE_TEC) + length(CORE_HOME), " (TEC ", length(CORE_TEC), "; HOME ", length(CORE_HOME), ")"),
  paste0("Minimum arm coverage: ", MIN_SIGNATURE_COVERAGE),
  paste0("Reconciliation tolerance: ", RECONCILIATION_TOLERANCE),
  "",
  "RECONCILIATION:",
  paste(capture.output(print(reconciliation, row.names = FALSE)), collapse = "\n"),
  "",
  "GENE COVERAGE:",
  paste(capture.output(print(coverage_table, row.names = FALSE)), collapse = "\n"),
  "",
  "No genes were re-selected; no gene weights were fitted; no threshold was optimized; no model was trained.",
  "Only the selected section was normalized. The pooled four-slide reference was read-only and was not regenerated.",
  "This is a new MRE utility, not a recovered historical M3A analysis script."
)
writeLines(report_lines, report_file)

output_paths <- c(spot_scores = spot_file, gene_coverage = coverage_file,
                  reconciliation = recon_file, input_manifest = input_manifest_file,
                  sessionInfo = session_file, runtime_manifest = runtime_file,
                  run_report = report_file)
output_manifest <- data.frame(
  role = names(output_paths),
  file = normalizePath(unname(output_paths), winslash = "/", mustWork = TRUE),
  size_bytes = as.numeric(file.info(unname(output_paths))$size),
  sha256 = vapply(unname(output_paths), sha256_file, character(1)),
  stringsAsFactors = FALSE
)
data.table::fwrite(output_manifest,
                   file.path(OUTPUT_DIR, paste0("M8-1_MRE_", SAMPLE_ID, "_output_SHA256_manifest.csv")))

log_msg("Spots projected: ", nrow(spot_output))
log_msg("Reconciliation status: ", paste(reconciliation$score, reconciliation$status, collapse = "; "))
log_msg("Output directory: ", OUTPUT_DIR)
log_msg("MRE status: ", if (mre_pass) "PASS" else "FAIL")

if (!mre_pass) {
  stop("MRE reconciliation did not pass. Inspect the reconciliation and gene-coverage CSVs; do not interpret the output as a successful reproduction.")
}

log_msg("M8-1 single-section MRE completed successfully.")
