# ============================================================================
# VASCAPE-HCC | M8-1 | M3A pooled four-slide global scaling reference export
# Version 1.0 | 2026-12-13
#
# PURPOSE
# Reconstruct and export the gene-level pooled mean/SD reference used by the
# already-completed M3A spatial scoring, using the four saved per-slide RDS
# objects and the locked M3A spot-score table.
#
# THIS IS AN EXPORT-ONLY AUDIT UTILITY:
# - Does not reprocess raw Visium ZIPs or count matrices.
# - Does not re-run M3A biological analyses.
# - Does not select/reselect genes or alter signatures.
# - Does not change score weights, thresholds, sample labels, or outcomes.
# - Reconstructs the original global z-scaling step and verifies the resulting
#   Full50, EC-core, and PanEC spot scores against the locked spot-score CSV.
#
# Historical method being reproduced:
# 1) Each slide is independently LogNormalized.
# 2) Genes shared across all four Spatial assays are intersected with the
#    frozen Full50, EC-core, and PanEC gene sets.
# 3) Those genes are pooled across every spot from Control1, Tumor1, Control2,
#    and Tumor2.
# 4) Per-gene mean and sample SD are calculated across pooled spots.
# 5) Non-finite or SD <= 1e-8 is replaced by 1 for score calculation.
# 6) Per-spot scores are equal-weight means of gene-level z values.
#
# Output is written to a new, non-destructive M8-1 export folder.
# ============================================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)

required_pkgs <- c("SeuratObject", "data.table")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs)) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", "),
    ". Install them in the R 4.5.2 environment before running."
  )
}
suppressPackageStartupMessages({
  library(SeuratObject)
  library(data.table)
})

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M3A_DIR <- file.path(PROJECT_DIR, "03_M3A_Paired_Spatial_VRI")
RDS_DIR <- file.path(M3A_DIR, "03_RDS")
TABLE_DIR <- file.path(M3A_DIR, "01_tables")
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")

VRI50_FILE <- file.path(
  M1_DIR, "14_M2C_Vascular_Remodeling_Axis", "01_tables",
  "M2C_FROZEN_VRI_signature.csv"
)
CORE_FILE <- file.path(
  M1_DIR, "15_M2C2_Cross_Lineage_Audit", "01_tables",
  "M2C2_FROZEN_EC_CORE_VRI_signature.csv"
)
LOCKED_SPOT_SCORE_FILE <- file.path(
  TABLE_DIR, "M3A_spot_level_frozen_VRI_scores.csv"
)

RDS_FILES <- c(
  Control1 = file.path(RDS_DIR, "M3A_Control1_with_VRI.rds"),
  Tumor1   = file.path(RDS_DIR, "M3A_Tumor1_with_VRI.rds"),
  Control2 = file.path(RDS_DIR, "M3A_Control2_with_VRI.rds"),
  Tumor2   = file.path(RDS_DIR, "M3A_Tumor2_with_VRI.rds")
)

OUTPUT_DIR <- file.path(M3A_DIR, "05_M8-1_Scaling_Reference_Export")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

OUTPUT_FILES <- c(
  "M3A_global_gene_scaling_reference.csv",
  "M3A_global_gene_scaling_signature_manifest.csv",
  "M3A_global_gene_scaling_reconciliation.csv",
  "M3A_global_gene_scaling_input_manifest.csv",
  "M3A_global_gene_scaling_sessionInfo.txt",
  "M3A_global_gene_scaling_export.log"
)
existing_outputs <- file.path(OUTPUT_DIR, OUTPUT_FILES)
if (any(file.exists(existing_outputs))) {
  stop(
    "One or more v1.0 export outputs already exist. ",
    "To preserve non-destructive provenance, rename the existing output folder ",
    "before rerunning. Existing files: ",
    paste(basename(existing_outputs[file.exists(existing_outputs)]), collapse = ", ")
  )
}

log_file <- file.path(OUTPUT_DIR, "M3A_global_gene_scaling_export.log")
log_lines <- character()
log_msg <- function(...) {
  msg <- paste0(...)
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line <- paste(stamp, "|", msg)
  cat(line, "\n")
  log_lines <<- c(log_lines, line)
}

required_inputs <- c(VRI50_FILE, CORE_FILE, LOCKED_SPOT_SCORE_FILE, RDS_FILES)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs)) {
  stop(
    "Required frozen M3A input(s) missing. No export was created:\n",
    paste(missing_inputs, collapse = "\n")
  )
}

log_msg("M3A global scaling reference export started.")
log_msg("Project root: ", PROJECT_DIR)
log_msg("Export mode: saved-RDS reconstruction only; no raw Visium reprocessing.")

sig50 <- data.table::fread(VRI50_FILE, data.table = FALSE)
sigcore <- data.table::fread(CORE_FILE, data.table = FALSE)
locked_scores <- data.table::fread(LOCKED_SPOT_SCORE_FILE, data.table = FALSE)

if (!all(c("gene", "VRI_arm") %in% names(sig50))) {
  stop("M2C frozen Full50 signature must contain gene and VRI_arm columns.")
}
if (!all(c("gene", "VRI_arm") %in% names(sigcore))) {
  stop("M2C-2 frozen EC-core signature must contain gene and VRI_arm columns.")
}
if (!all(c("global_spot_id", "sample", "barcode", "patient_id", "tissue",
           "VRI_full50", "VRI_EC_core", "PanEC_score") %in% names(locked_scores))) {
  stop("Locked M3A spot-score CSV lacks required reconciliation columns.")
}
if (anyDuplicated(locked_scores$global_spot_id)) {
  stop("Locked M3A spot-score CSV contains duplicated global_spot_id values.")
}

FULL_TEC <- unique(as.character(sig50$gene[sig50$VRI_arm == "TEC"]))
FULL_HOME <- unique(as.character(sig50$gene[sig50$VRI_arm == "HOME"]))
CORE_TEC <- unique(as.character(sigcore$gene[sigcore$VRI_arm == "TEC"]))
CORE_HOME <- unique(as.character(sigcore$gene[sigcore$VRI_arm == "HOME"]))
PAN_EC <- c("PECAM1", "VWF", "CDH5", "KDR", "ENG", "EMCN", "RAMP2", "ESAM")

if (length(FULL_TEC) != 25L || length(FULL_HOME) != 25L ||
    length(CORE_TEC) != 13L || length(CORE_HOME) != 13L ||
    length(PAN_EC) != 8L) {
  stop(
    "Frozen signature size check failed. Expected Full50 25+25, ",
    "EC-core 13+13, PanEC 8. Do not proceed until the source signatures are reconciled."
  )
}

ALL_SCORE_GENES <- unique(c(FULL_TEC, FULL_HOME, CORE_TEC, CORE_HOME, PAN_EC))
sample_order <- c("Control1", "Tumor1", "Control2", "Tumor2")
expected_patient <- c(Control1 = "SP1", Tumor1 = "SP1", Control2 = "SP2", Tumor2 = "SP2")
expected_tissue <- c(Control1 = "Adjacent", Tumor1 = "Tumor",
                     Control2 = "Adjacent", Tumor2 = "Tumor")

get_data_matrix <- function(sobj) {
  SeuratObject::DefaultAssay(sobj) <- "Spatial"
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    layers <- SeuratObject::Layers(sobj[["Spatial"]], search = "^data$")
    if (length(layers) == 0L) {
      layers <- SeuratObject::Layers(sobj[["Spatial"]], search = "^data")
    }
    if (length(layers) == 0L) {
      stop("Spatial normalized data layer not found in a saved M3A RDS object.")
    }
    return(SeuratObject::LayerData(sobj, assay = "Spatial", layer = layers[1]))
  }
  SeuratObject::GetAssayData(sobj, assay = "Spatial", slot = "data")
}

slide_objects <- vector("list", length(sample_order))
names(slide_objects) <- sample_order
input_rows <- list()

for (s in sample_order) {
  f <- RDS_FILES[[s]]
  sobj <- readRDS(f)
  if (!inherits(sobj, "Seurat")) {
    stop("Expected a Seurat object in ", f)
  }
  if (!"Spatial" %in% names(sobj@assays)) {
    stop("Saved RDS lacks the Spatial assay: ", f)
  }
  if (!all(c("patient_id", "tissue") %in% colnames(sobj@meta.data))) {
    stop("Saved RDS lacks patient_id/tissue metadata: ", f)
  }
  pid <- unique(as.character(sobj$patient_id))
  tis <- unique(as.character(sobj$tissue))
  if (length(pid) != 1L || is.na(pid) || pid != expected_patient[[s]]) {
    stop("Unexpected patient_id in ", basename(f), ": ", paste(pid, collapse = ";"))
  }
  if (length(tis) != 1L || is.na(tis) || tis != expected_tissue[[s]]) {
    stop("Unexpected tissue label in ", basename(f), ": ", paste(tis, collapse = ";"))
  }
  slide_objects[[s]] <- sobj
  input_rows[[s]] <- data.frame(
    input_role = paste0("M3A_saved_slide_RDS_", s),
    path = normalizePath(f, winslash = "/", mustWork = TRUE),
    size_bytes = unname(file.info(f)$size),
    md5 = unname(tools::md5sum(f)),
    patient_id = pid,
    tissue = tis,
    n_spots = ncol(sobj),
    n_spatial_features = nrow(sobj[["Spatial"]]),
    stringsAsFactors = FALSE
  )
  log_msg("Loaded ", s, ": patient=", pid, "; tissue=", tis,
          "; spots=", ncol(sobj), ".")
}

# Reproduce the original shared-gene intersection across all four Spatial assays.
all_present_genes <- Reduce(
  intersect,
  lapply(slide_objects, function(x) rownames(x[["Spatial"]]))
)
score_genes_present <- intersect(ALL_SCORE_GENES, all_present_genes)
if (!length(score_genes_present)) stop("No frozen scoring genes are shared across all four slides.")

# Reconstruct the exact pooled normalized-expression matrix in the original sample order.
expr_blocks <- list()
spot_key_rows <- list()
for (s in sample_order) {
  X <- get_data_matrix(slide_objects[[s]])
  missing_shared <- setdiff(score_genes_present, rownames(X))
  if (length(missing_shared)) {
    stop("Normalized data layer is missing shared genes in ", s, ": ",
         paste(missing_shared, collapse = ", "))
  }
  X <- X[score_genes_present, , drop = FALSE]
  expr_blocks[[s]] <- X
  spot_key_rows[[s]] <- data.frame(
    global_spot_id = paste(s, colnames(X), sep = "||"),
    sample = s,
    barcode = colnames(X),
    patient_id = expected_patient[[s]],
    tissue = expected_tissue[[s]],
    stringsAsFactors = FALSE
  )
  colnames(expr_blocks[[s]]) <- spot_key_rows[[s]]$global_spot_id
}

expr_score <- do.call(cbind, expr_blocks)
spot_key <- do.call(rbind, spot_key_rows)
if (anyDuplicated(spot_key$global_spot_id)) stop("Duplicate pooled spot IDs detected.")
if (ncol(expr_score) != nrow(locked_scores)) {
  stop("Pooled RDS spot count does not match the locked M3A spot-score CSV: ",
       ncol(expr_score), " vs ", nrow(locked_scores))
}

expr_dense <- as.matrix(expr_score)
gene_mean <- rowMeans(expr_dense, na.rm = TRUE)
gene_sd_raw <- apply(expr_dense, 1, stats::sd, na.rm = TRUE)
gene_sd_applied <- gene_sd_raw
gene_sd_applied[!is.finite(gene_sd_applied) | gene_sd_applied <= 1e-8] <- 1

expr_z <- sweep(expr_dense, 1, gene_mean, "-")
expr_z <- sweep(expr_z, 1, gene_sd_applied, "/")

score_arm <- function(Z, genes) {
  genes_use <- intersect(genes, rownames(Z))
  if (length(genes_use) / length(genes) < 0.70) {
    stop("A frozen signature arm has <70% pooled shared-gene coverage.")
  }
  colMeans(Z[genes_use, , drop = FALSE], na.rm = TRUE)
}

score_full_tec <- score_arm(expr_z, FULL_TEC)
score_full_home <- score_arm(expr_z, FULL_HOME)
score_core_tec <- score_arm(expr_z, CORE_TEC)
score_core_home <- score_arm(expr_z, CORE_HOME)
score_panec <- score_arm(expr_z, PAN_EC)

reconstructed_scores <- data.frame(
  global_spot_id = spot_key$global_spot_id,
  sample = spot_key$sample,
  barcode = spot_key$barcode,
  patient_id = spot_key$patient_id,
  tissue = spot_key$tissue,
  VRI_full50 = unname(score_full_tec[spot_key$global_spot_id] -
                      score_full_home[spot_key$global_spot_id]),
  VRI_EC_core = unname(score_core_tec[spot_key$global_spot_id] -
                       score_core_home[spot_key$global_spot_id]),
  PanEC_score = unname(score_panec[spot_key$global_spot_id]),
  stringsAsFactors = FALSE
)

locked_idx <- match(reconstructed_scores$global_spot_id, locked_scores$global_spot_id)
if (anyNA(locked_idx)) stop("Some reconstructed global_spot_id values are absent from locked M3A scores.")
locked_aligned <- locked_scores[locked_idx, , drop = FALSE]
if (!identical(as.character(reconstructed_scores$sample), as.character(locked_aligned$sample)) ||
    !identical(as.character(reconstructed_scores$barcode), as.character(locked_aligned$barcode)) ||
    !identical(as.character(reconstructed_scores$patient_id), as.character(locked_aligned$patient_id)) ||
    !identical(as.character(reconstructed_scores$tissue), as.character(locked_aligned$tissue))) {
  stop("Sample/barcode/patient/tissue metadata do not match the locked M3A spot-score CSV.")
}

tolerance <- 1e-8
recon_rows <- lapply(sample_order, function(s) {
  ii <- reconstructed_scores$sample == s
  data.frame(
    sample = s,
    patient_id = expected_patient[[s]],
    tissue = expected_tissue[[s]],
    n_spots = sum(ii),
    max_abs_diff_VRI_full50 = max(abs(
      reconstructed_scores$VRI_full50[ii] - locked_aligned$VRI_full50[ii]
    ), na.rm = TRUE),
    max_abs_diff_VRI_EC_core = max(abs(
      reconstructed_scores$VRI_EC_core[ii] - locked_aligned$VRI_EC_core[ii]
    ), na.rm = TRUE),
    max_abs_diff_PanEC = max(abs(
      reconstructed_scores$PanEC_score[ii] - locked_aligned$PanEC_score[ii]
    ), na.rm = TRUE),
    stringsAsFactors = FALSE
  )
})
reconciliation <- do.call(rbind, recon_rows)
reconciliation$pass <- with(
  reconciliation,
  max_abs_diff_VRI_full50 <= tolerance &
  max_abs_diff_VRI_EC_core <= tolerance &
  max_abs_diff_PanEC <= tolerance
)
if (!all(reconciliation$pass)) {
  write.csv(reconciliation,
            file.path(OUTPUT_DIR, "M3A_global_gene_scaling_reconciliation_FAILED.csv"),
            row.names = FALSE)
  stop(
    "Reconstructed scores do not match the locked M3A spot scores within ",
    tolerance, ". Export is blocked. See reconciliation_FAILED.csv."
  )
}

# Build gene-level scaling reference with explicit frozen signature membership.
membership <- data.frame(
  gene = score_genes_present,
  Full_TEC = score_genes_present %in% FULL_TEC,
  Full_HOME = score_genes_present %in% FULL_HOME,
  Core_TEC = score_genes_present %in% CORE_TEC,
  Core_HOME = score_genes_present %in% CORE_HOME,
  PanEC = score_genes_present %in% PAN_EC,
  stringsAsFactors = FALSE
)
reference <- data.frame(
  gene = score_genes_present,
  pooled_mean_log_normalized_expression = as.numeric(gene_mean[score_genes_present]),
  pooled_sd_log_normalized_expression = as.numeric(gene_sd_raw[score_genes_present]),
  applied_sd_for_z_scaling = as.numeric(gene_sd_applied[score_genes_present]),
  n_spots_pooled = ncol(expr_dense),
  n_slides_pooled = length(sample_order),
  present_Control1 = score_genes_present %in% rownames(slide_objects$Control1[["Spatial"]]),
  present_Tumor1 = score_genes_present %in% rownames(slide_objects$Tumor1[["Spatial"]]),
  present_Control2 = score_genes_present %in% rownames(slide_objects$Control2[["Spatial"]]),
  present_Tumor2 = score_genes_present %in% rownames(slide_objects$Tumor2[["Spatial"]]),
  stringsAsFactors = FALSE
)
reference <- merge(reference, membership, by = "gene", all.x = TRUE, sort = FALSE)
reference <- reference[match(score_genes_present, reference$gene), , drop = FALSE]
reference$scaling_method <- "Per-slide LogNormalize; gene-wise z-standardization across all spots pooled across four slides; sample SD; non-finite or SD<=1e-8 replaced by 1"
reference$source_order <- seq_len(nrow(reference))

signature_manifest <- do.call(rbind, lapply(
  c("Full_TEC", "Full_HOME", "Core_TEC", "Core_HOME", "PanEC"),
  function(arm) {
    genes <- switch(arm,
      Full_TEC = FULL_TEC, Full_HOME = FULL_HOME,
      Core_TEC = CORE_TEC, Core_HOME = CORE_HOME, PanEC = PAN_EC
    )
    data.frame(
      signature_arm = arm,
      gene = genes,
      present_in_all_four_slides = genes %in% score_genes_present,
      stringsAsFactors = FALSE
    )
  }
))

input_manifest <- do.call(rbind, input_rows)
input_manifest <- rbind(
  input_manifest,
  data.frame(
    input_role = c("Frozen_M2C_Full50_signature", "Frozen_M2C2_ECcore_signature",
                   "Locked_M3A_spot_score_reference"),
    path = normalizePath(c(VRI50_FILE, CORE_FILE, LOCKED_SPOT_SCORE_FILE),
                         winslash = "/", mustWork = TRUE),
    size_bytes = unname(file.info(c(VRI50_FILE, CORE_FILE, LOCKED_SPOT_SCORE_FILE))$size),
    md5 = unname(tools::md5sum(c(VRI50_FILE, CORE_FILE, LOCKED_SPOT_SCORE_FILE))),
    patient_id = NA_character_, tissue = NA_character_,
    n_spots = NA_integer_, n_spatial_features = NA_integer_,
    stringsAsFactors = FALSE
  )
)

fwrite(reference, file.path(OUTPUT_DIR, "M3A_global_gene_scaling_reference.csv"))
fwrite(signature_manifest, file.path(OUTPUT_DIR, "M3A_global_gene_scaling_signature_manifest.csv"))
fwrite(reconciliation, file.path(OUTPUT_DIR, "M3A_global_gene_scaling_reconciliation.csv"))
fwrite(input_manifest, file.path(OUTPUT_DIR, "M3A_global_gene_scaling_input_manifest.csv"))
writeLines(capture.output(sessionInfo()),
           file.path(OUTPUT_DIR, "M3A_global_gene_scaling_sessionInfo.txt"))

log_msg("M3A global scaling reference export completed.")
log_msg("Frozen genes in all-four-slide intersection: ", length(score_genes_present))
log_msg("Pooled spots: ", ncol(expr_dense))
log_msg("All four per-slide score reconciliations passed at tolerance ", tolerance, ".")
log_msg("No raw data reprocessing, model refitting, gene reselection, or threshold changes.")
writeLines(log_lines, log_file)

cat("\nM3A SCALING REFERENCE EXPORT: PASS\n")
cat("Genes exported: ", nrow(reference), "\n", sep = "")
cat("Pooled spots: ", ncol(expr_dense), "\n", sep = "")
cat("All four slide reconciliations: PASS\n")
cat("Output: ", OUTPUT_DIR, "\n", sep = "")
