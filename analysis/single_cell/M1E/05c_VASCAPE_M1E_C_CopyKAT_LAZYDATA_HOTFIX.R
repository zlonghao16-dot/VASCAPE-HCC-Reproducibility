# ============================================================
# VASCAPE-HCC
# M1E-C — CopyKAT LazyData/sysdata hotfix
#
# ROOT CAUSE
# CopyKAT 1.2.5 stores its bundled reference data as package data
# (LazyData). An installed package may not retain a literal
# data/sysdata.rda file at the same path as the source repository.
#
# THIS SCRIPT
# 1) Loads the packaged "sysdata" dataset via utils::data().
# 2) If that fails, downloads the official sysdata.rda from the
#    navinlabcode/copykat GitHub repository into a local cache.
# 3) Builds a private CopyKAT environment containing BOTH:
#       - all CopyKAT functions
#       - full.anno / DNA.hg20 / cyclegenes
# 4) Reuses the already saved patient-wise sparse matrices from M1E-A.
# 5) Does NOT rerun QC, Harmony, UMAP, annotation, or doublet removal.
#
# Recommended:
# Restart R/RStudio first, then source this script.
# ============================================================

rm(list = ls())
invisible(gc())

options(stringsAsFactors = FALSE)
options(timeout = max(3600, getOption("timeout")))

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")
BASE_DIR <- file.path(M1_DIR, "08_M1E_CopyKAT_Audit")

INPUT_DIR <- file.path(BASE_DIR, "00_patient_inputs")
TABLE_DIR <- file.path(BASE_DIR, "01_tables")
PLOT_DIR  <- file.path(BASE_DIR, "02_plots")
CK_DIR    <- file.path(BASE_DIR, "03_copykat_by_patient")
LOG_DIR   <- file.path(BASE_DIR, "04_logs")
CACHE_DIR <- file.path(PROJECT_DIR, "00_admin", "copykat_reference_cache")

for (d in c(BASE_DIR, INPUT_DIR, TABLE_DIR, PLOT_DIR, CK_DIR, LOG_DIR, CACHE_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M1E_C_lazydata_hotfix_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ", msg, "\n",
    file = LOG_FILE, append = TRUE, sep = ""
  )
}

log_msg("============================================================")
log_msg("VASCAPE-HCC M1E-C — COPYKAT LAZYDATA HOTFIX")
log_msg("============================================================")
log_msg("Start: ", as.character(Sys.time()))

# ------------------------------------------------------------
# 0. Required packages
# ------------------------------------------------------------
cran_pkgs <- c(
  "Matrix", "data.table", "dplyr", "ggplot2",
  "tidyr", "remotes"
)

missing_cran <- cran_pkgs[
  !vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_cran) > 0) {
  install.packages(
    missing_cran,
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}

if (!requireNamespace("copykat", quietly = TRUE)) {
  remotes::install_github(
    "navinlabcode/copykat",
    upgrade = "never",
    dependencies = TRUE
  )
}

if (!requireNamespace("copykat", quietly = TRUE)) {
  stop("Package 'copykat' is unavailable.")
}

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

log_msg("CopyKAT version: ", as.character(utils::packageVersion("copykat")))
log_msg("Installed package path: ", system.file(package = "copykat"))

# ------------------------------------------------------------
# 1. Load CopyKAT reference objects robustly
# ------------------------------------------------------------
ref_env <- new.env(parent = emptyenv())

# Preferred route: load installed LazyData dataset "sysdata"
loaded_via_data <- FALSE

try({
  suppressWarnings(
    utils::data(
      list = "sysdata",
      package = "copykat",
      envir = ref_env
    )
  )
  loaded_via_data <- TRUE
}, silent = TRUE)

needed_refs <- c("full.anno", "DNA.hg20", "cyclegenes")

have_refs <- function(env) {
  all(vapply(
    needed_refs,
    exists,
    logical(1),
    envir = env,
    inherits = FALSE
  ))
}

if (loaded_via_data && have_refs(ref_env)) {
  log_msg("PASS: loaded CopyKAT references via installed LazyData dataset 'sysdata'.")
}

# Fallback route 1: try installed data directory if a literal file exists
if (!have_refs(ref_env)) {

  literal_candidates <- c(
    file.path(system.file(package = "copykat"), "data", "sysdata.rda"),
    file.path(system.file(package = "copykat"), "data", "sysdata.RData")
  )

  literal_candidates <- literal_candidates[file.exists(literal_candidates)]

  if (length(literal_candidates) > 0) {
    log_msg("Loading literal installed sysdata file: ", literal_candidates[1])
    load(literal_candidates[1], envir = ref_env)
  }
}

# Fallback route 2: download the official source-data file
if (!have_refs(ref_env)) {

  cache_file <- file.path(CACHE_DIR, "copykat_sysdata_official.rda")

  if (!file.exists(cache_file) || file.info(cache_file)$size < 1000000) {

    urls <- c(
      "https://raw.githubusercontent.com/navinlabcode/copykat/master/data/sysdata.rda",
      "https://github.com/navinlabcode/copykat/raw/refs/heads/master/data/sysdata.rda"
    )

    dl_ok <- FALSE

    for (u in urls) {

      log_msg("Attempting official reference download: ", u)

      ok <- tryCatch(
        {
          utils::download.file(
            u,
            destfile = cache_file,
            mode = "wb",
            quiet = FALSE
          )
          file.exists(cache_file) &&
            !is.na(file.info(cache_file)$size) &&
            file.info(cache_file)$size > 1000000
        },
        error = function(e) {
          log_msg("Download attempt failed: ", conditionMessage(e))
          FALSE
        }
      )

      if (isTRUE(ok)) {
        dl_ok <- TRUE
        break
      }
    }

    if (!dl_ok) {
      stop(
        "Could not load packaged CopyKAT sysdata and could not download ",
        "the official sysdata.rda.\nPlease send ",
        basename(LOG_FILE), " back to ChatGPT."
      )
    }
  }

  log_msg(
    "Loading cached official sysdata.rda (",
    round(file.info(cache_file)$size / 1024^2, 2),
    " MB): ",
    cache_file
  )

  load(cache_file, envir = ref_env)
}

if (!have_refs(ref_env)) {

  stop(
    "Reference loading still failed. Objects currently loaded: ",
    paste(ls(ref_env), collapse = ", ")
  )
}

log_msg(
  "Reference objects READY: ",
  paste(needed_refs, collapse = ", ")
)
log_msg(
  "full.anno rows: ",
  nrow(get("full.anno", envir = ref_env))
)

# ------------------------------------------------------------
# 2. Build a private CopyKAT runtime environment
# ------------------------------------------------------------
# Copy all package functions and give them one shared environment
# that also contains the reference objects. This avoids modifying
# the installed package namespace.
ns <- asNamespace("copykat")
ck_env <- new.env(parent = ns)

# copy reference objects
for (nm in ls(ref_env, all.names = TRUE)) {
  assign(
    nm,
    get(nm, envir = ref_env, inherits = FALSE),
    envir = ck_env
  )
}

# copy all functions from namespace; point their lexical environment
# to ck_env so unqualified references such as full.anno, cyclegenes,
# DNA.hg20 and helper functions resolve consistently.
ns_names <- ls(ns, all.names = TRUE)

n_functions_copied <- 0L

for (nm in ns_names) {

  val <- tryCatch(
    get(nm, envir = ns, inherits = FALSE),
    error = function(e) NULL
  )

  if (is.function(val)) {
    f <- val
    environment(f) <- ck_env
    assign(nm, f, envir = ck_env)
    n_functions_copied <- n_functions_copied + 1L
  }
}

if (!exists("copykat", envir = ck_env, inherits = FALSE) ||
    !exists("annotateGenes.hg20", envir = ck_env, inherits = FALSE)) {
  stop("Failed to construct private CopyKAT runtime.")
}

log_msg("Private CopyKAT runtime built; functions copied: ", n_functions_copied)

copykat_fun <- get("copykat", envir = ck_env, inherits = FALSE)
anno_fun <- get("annotateGenes.hg20", envir = ck_env, inherits = FALSE)

# ------------------------------------------------------------
# 3. Annotation smoke test
# ------------------------------------------------------------
p1_input_file <- file.path(
  CK_DIR, "P1",
  "M1E_A_P1_copykat_input_sparse.rds"
)

if (!file.exists(p1_input_file)) {
  stop(
    "Saved P1 sparse input was not found:\n",
    p1_input_file
  )
}

smoke_mat <- readRDS(p1_input_file)

# Use enough genes so the test is meaningful but quick.
smoke_gene_n <- min(4000L, nrow(smoke_mat))
smoke_cell_n <- min(20L, ncol(smoke_mat))

smoke_mat <- smoke_mat[
  seq_len(smoke_gene_n),
  seq_len(smoke_cell_n),
  drop = FALSE
]

smoke <- tryCatch(
  anno_fun(
    mat = smoke_mat,
    ID.type = "S"
  ),
  error = function(e) {
    stop(
      "CopyKAT annotation smoke test failed after LazyData repair:\n",
      conditionMessage(e)
    )
  }
)

if (is.null(smoke) || nrow(smoke) < 100) {
  stop(
    "Annotation smoke test produced too few annotated genes: ",
    ifelse(is.null(smoke), 0, nrow(smoke))
  )
}

log_msg(
  "ANNOTATION SMOKE TEST PASS: ",
  nrow(smoke),
  " genes annotated."
)

rm(smoke_mat, smoke)
invisible(gc())

# ------------------------------------------------------------
# 4. Helpers
# ------------------------------------------------------------
normalize_copykat_pred <- function(x) {

  y <- tolower(as.character(x))

  out <- rep("not_defined", length(y))
  out[grepl("aneuploid", y)] <- "aneuploid"
  out[grepl("diploid", y)] <- "diploid"

  out
}

patients <- paste0("P", 1:5)
COPYKAT_CORES <- if (.Platform$OS.type == "windows") 1L else 4L

log_msg("CopyKAT cores: ", COPYKAT_CORES)

patient_predictions <- list()
status_rows <- list()

# ------------------------------------------------------------
# 5. Patient-wise CopyKAT using SAVED M1E-A inputs
# ------------------------------------------------------------
for (p in patients) {

  log_msg("------------------------------------------------------------")
  log_msg("Starting CopyKAT patient: ", p)

  p_dir <- file.path(CK_DIR, p)

  input_rds <- file.path(
    p_dir,
    paste0("M1E_A_", p, "_copykat_input_sparse.rds")
  )

  normal_txt <- file.path(
    p_dir,
    paste0("M1E_A_", p, "_known_normal_cells.txt")
  )

  meta_file <- file.path(
    INPUT_DIR,
    paste0("M1E_A_", p, "_sampled_cells_metadata.csv")
  )

  output_pred <- file.path(
    p_dir,
    paste0("M1E_C_", p, "_copykat_prediction.tsv")
  )

  if (!file.exists(input_rds) ||
      !file.exists(normal_txt) ||
      !file.exists(meta_file)) {

    missing_files <- c(
      input_rds[!file.exists(input_rds)],
      normal_txt[!file.exists(normal_txt)],
      meta_file[!file.exists(meta_file)]
    )

    status_rows[[p]] <- data.frame(
      patient_id = p,
      status = "FAILED_missing_saved_input",
      error_message = paste(basename(missing_files), collapse = "; "),
      stringsAsFactors = FALSE
    )

    log_msg(
      p, " FAILED: missing ",
      paste(basename(missing_files), collapse = ", ")
    )
    next
  }

  # Resume completed patients
  if (file.exists(output_pred)) {

    pred <- data.table::fread(
      output_pred,
      data.table = FALSE
    )

    patient_predictions[[p]] <- pred

    status_rows[[p]] <- data.frame(
      patient_id = p,
      status = "REUSED_EXISTING_M1E_C_RESULT",
      error_message = "",
      stringsAsFactors = FALSE
    )

    log_msg(p, " reused existing M1E-C prediction.")
    next
  }

  mat_p <- readRDS(input_rds)
  normal_cells <- readLines(normal_txt, warn = FALSE)
  normal_cells <- intersect(normal_cells, colnames(mat_p))

  meta_p <- data.table::fread(
    meta_file,
    data.table = FALSE
  )

  log_msg(
    p,
    " input: ", nrow(mat_p), " genes x ", ncol(mat_p),
    " cells; normal refs = ", length(normal_cells)
  )

  if (length(normal_cells) < 20) {

    status_rows[[p]] <- data.frame(
      patient_id = p,
      status = "FAILED_too_few_normal_refs",
      error_message = paste0(
        "Only ", length(normal_cells), " normal references."
      ),
      stringsAsFactors = FALSE
    )

    rm(mat_p)
    invisible(gc())
    next
  }

  old_wd <- getwd()
  setwd(p_dir)

  run_error <- ""

  ck_res <- tryCatch(
    {
      copykat_fun(
        rawmat = mat_p,
        id.type = "S",
        cell.line = "no",
        ngene.chr = 5,
        min.gene.per.cell = 200,
        LOW.DR = 0.05,
        UP.DR = 0.10,
        win.size = 25,
        norm.cell.names = normal_cells,
        KS.cut = 0.10,
        sam.name = paste0("M1E_C_", p),
        distance = "euclidean",
        test.emd = "FALSE",
        output.seg = "FALSE",
        plot.genes = "FALSE",
        genome = "hg20",
        n.cores = COPYKAT_CORES
      )
    },
    error = function(e) {
      run_error <<- conditionMessage(e)
      NULL
    }
  )

  setwd(old_wd)

  pred <- NULL

  if (!is.null(ck_res) && "prediction" %in% names(ck_res)) {
    pred <- as.data.frame(ck_res$prediction)
  }

  # Late-stage crash recovery: CopyKAT 1.2.5 can write prediction
  # before optional plotting/clustering finishes.
  if (is.null(pred)) {

    pred_files <- list.files(
      p_dir,
      pattern = "M1E_C_.*prediction\\.txt$",
      full.names = TRUE
    )

    if (length(pred_files) > 0) {

      pred_file <- pred_files[
        which.max(file.info(pred_files)$mtime)
      ]

      pred <- data.table::fread(
        pred_file,
        data.table = FALSE
      )

      log_msg(
        p,
        " recovered prediction from: ",
        basename(pred_file)
      )
    }
  }

  if (is.null(pred)) {

    status_rows[[p]] <- data.frame(
      patient_id = p,
      status = "FAILED_no_prediction_after_lazydata_hotfix",
      error_message = run_error,
      stringsAsFactors = FALSE
    )

    log_msg(
      p,
      " FAILED after LazyData repair: ",
      run_error
    )

    rm(mat_p, ck_res)
    invisible(gc())
    next
  }

  # Normalize prediction column names
  if (!"cell.names" %in% colnames(pred)) {

    if ("cell_names" %in% colnames(pred)) {
      names(pred)[names(pred) == "cell_names"] <- "cell.names"
    } else {
      names(pred)[1] <- "cell.names"
    }
  }

  if (!"copykat.pred" %in% colnames(pred)) {

    candidates <- setdiff(colnames(pred), "cell.names")

    if (length(candidates) < 1) {
      stop("Could not identify prediction column for ", p)
    }

    names(pred)[names(pred) == candidates[1]] <- "copykat.pred"
  }

  pred$cell_id <- as.character(pred$cell.names)
  pred$copykat_call <- normalize_copykat_pred(pred$copykat.pred)

  pred <- merge(
    pred,
    meta_p,
    by = "cell_id",
    all.x = TRUE,
    sort = FALSE
  )

  data.table::fwrite(
    pred,
    output_pred,
    sep = "\t"
  )

  patient_predictions[[p]] <- pred

  status_rows[[p]] <- data.frame(
    patient_id = p,
    status = ifelse(
      nzchar(run_error),
      "PASS_prediction_recovered_after_late_error",
      "PASS"
    ),
    error_message = run_error,
    stringsAsFactors = FALSE
  )

  log_msg(
    p,
    " PASS: aneuploid=",
    sum(pred$copykat_call == "aneuploid", na.rm = TRUE),
    "; diploid=",
    sum(pred$copykat_call == "diploid", na.rm = TRUE),
    "; not_defined=",
    sum(pred$copykat_call == "not_defined", na.rm = TRUE)
  )

  rm(mat_p, ck_res, pred)
  invisible(gc())
}

# ------------------------------------------------------------
# 6. Status and combined predictions
# ------------------------------------------------------------
status_df <- do.call(rbind, status_rows)
rownames(status_df) <- NULL

data.table::fwrite(
  status_df,
  file.path(
    TABLE_DIR,
    "M1E_C_CopyKAT_lazydata_hotfix_run_status.csv"
  )
)

usable <- patient_predictions[
  vapply(patient_predictions, function(x) !is.null(x), logical(1))
]

if (length(usable) == 0) {
  stop(
    "Reference loading/annotation was repaired, but no patient ",
    "produced a usable CopyKAT prediction.\nPlease send:\n",
    "M1E_C_CopyKAT_lazydata_hotfix_run_status.csv\n",
    "M1E_C_lazydata_hotfix_log.txt"
  )
}

pred_all <- data.table::rbindlist(
  usable,
  fill = TRUE
)

data.table::fwrite(
  pred_all,
  file.path(
    TABLE_DIR,
    "M1E_C_all_sampled_CopyKAT_predictions.csv"
  )
)

# ------------------------------------------------------------
# 7. Normal-reference QC
# ------------------------------------------------------------
ref_qc <- pred_all %>%
  filter(audit_role == "known_normal_reference") %>%
  group_by(patient_id) %>%
  summarise(
    n_reference_tested = n(),
    n_diploid = sum(copykat_call == "diploid", na.rm = TRUE),
    n_aneuploid = sum(copykat_call == "aneuploid", na.rm = TRUE),
    n_not_defined = sum(copykat_call == "not_defined", na.rm = TRUE),
    reference_diploid_fraction =
      n_diploid / pmax(n_diploid + n_aneuploid, 1),
    reference_QC = ifelse(
      reference_diploid_fraction >= 0.80,
      "PASS",
      "REVIEW"
    ),
    .groups = "drop"
  )

data.table::fwrite(
  ref_qc,
  file.path(
    TABLE_DIR,
    "M1E_C_known_normal_reference_QC.csv"
  )
)

# ------------------------------------------------------------
# 8. Epithelial CNV summaries
# ------------------------------------------------------------
target_pred <- pred_all %>%
  filter(audit_role == "target_epithelial") %>%
  mutate(
    patient_id = as.character(patient_id),
    tissue = as.character(tissue),
    broad_cluster = as.character(broad_cluster),
    provisional_celltype = as.character(provisional_celltype)
  )

cnv_summary <- target_pred %>%
  group_by(
    patient_id,
    tissue,
    broad_cluster,
    provisional_celltype
  ) %>%
  summarise(
    n_tested = n(),
    n_aneuploid = sum(copykat_call == "aneuploid", na.rm = TRUE),
    n_diploid = sum(copykat_call == "diploid", na.rm = TRUE),
    n_not_defined = sum(copykat_call == "not_defined", na.rm = TRUE),
    aneuploid_fraction =
      n_aneuploid / pmax(n_aneuploid + n_diploid, 1),
    .groups = "drop"
  )

data.table::fwrite(
  cnv_summary,
  file.path(
    TABLE_DIR,
    "M1E_C_CNV_summary_patient_tissue_cluster.csv"
  )
)

# Add tumor-origin information generated in M1E-A
origin_file <- file.path(
  TABLE_DIR,
  "M1E_A_full_epithelial_tumor_origin_by_patient_cluster.csv"
)

combined_audit <- NULL

if (file.exists(origin_file)) {

  origin_df <- data.table::fread(
    origin_file,
    data.table = FALSE
  )

  combined_audit <- cnv_summary %>%
    filter(tissue == "Tumor") %>%
    left_join(
      origin_df,
      by = c(
        "patient_id",
        "broad_cluster",
        "provisional_celltype"
      )
    ) %>%
    mutate(
      CNV_evidence = case_when(
        n_tested < 30 ~ "insufficient_cells",
        aneuploid_fraction >= 0.60 ~ "strong_CNV_support",
        aneuploid_fraction >= 0.30 ~ "intermediate_CNV_support",
        TRUE ~ "weak_CNV_support"
      ),
      tumor_origin_evidence = case_when(
        tumor_fraction_full >= 0.80 ~ "strong_tumor_enrichment",
        tumor_fraction_full >= 0.60 ~ "moderate_tumor_enrichment",
        TRUE ~ "mixed_origin"
      ),
      combined_audit_tier = case_when(
        CNV_evidence == "strong_CNV_support" &
          tumor_origin_evidence == "strong_tumor_enrichment" ~
          "Tier_A_CNV_plus_origin",
        CNV_evidence %in% c(
          "strong_CNV_support",
          "intermediate_CNV_support"
        ) &
          tumor_origin_evidence %in% c(
            "strong_tumor_enrichment",
            "moderate_tumor_enrichment"
          ) ~
          "Tier_B_probable",
        TRUE ~
          "Tier_C_uncertain"
      )
    )

  data.table::fwrite(
    combined_audit,
    file.path(
      TABLE_DIR,
      "M1E_C_tumor_epithelial_combined_CNV_origin_audit.csv"
    )
  )
}

# ------------------------------------------------------------
# 9. Audit plots
# ------------------------------------------------------------
p_ref <- ggplot(
  ref_qc,
  aes(x = patient_id, y = reference_diploid_fraction)
) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0.80, linetype = 2) +
  geom_text(
    aes(label = sprintf("%.1f%%", 100 * reference_diploid_fraction)),
    vjust = -0.3,
    size = 3.5
  ) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "Known-normal CopyKAT reference QC",
    subtitle = "Dashed line = prespecified 80% diploid threshold",
    x = NULL,
    y = "Diploid fraction"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(PLOT_DIR, "M1E_C_known_normal_reference_QC.png"),
  p_ref,
  width = 7.5,
  height = 5,
  dpi = 300,
  bg = "white"
)

heat_df <- cnv_summary %>%
  filter(n_tested >= 10) %>%
  mutate(
    row_label = paste(patient_id, tissue, sep = " | "),
    broad_cluster = factor(
      broad_cluster,
      levels = sort(unique(as.integer(broad_cluster)))
    )
  )

p_heat <- ggplot(
  heat_df,
  aes(
    x = broad_cluster,
    y = row_label,
    fill = aneuploid_fraction
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = ifelse(
        n_tested >= 30,
        sprintf("%.2f", aneuploid_fraction),
        ""
      )
    ),
    size = 2.7
  ) +
  labs(
    title = "CopyKAT CNV audit across hepatocyte/epithelial states",
    subtitle = "Patient-wise sampled analysis",
    x = "Broad cluster",
    y = NULL,
    fill = "Aneuploid\nfraction"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank())

ggsave(
  file.path(PLOT_DIR, "M1E_C_CopyKAT_CNV_fraction_heatmap.png"),
  p_heat,
  width = 11,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

if (!is.null(combined_audit)) {

  p_audit <- ggplot(
    combined_audit,
    aes(
      x = tumor_fraction_full,
      y = aneuploid_fraction,
      shape = patient_id,
      size = n_tested
    )
  ) +
    geom_point(alpha = 0.8) +
    geom_vline(xintercept = c(0.60, 0.80), linetype = 2) +
    geom_hline(yintercept = c(0.30, 0.60), linetype = 2) +
    geom_text(
      aes(label = broad_cluster),
      nudge_y = 0.035,
      size = 3,
      check_overlap = TRUE
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      title = "CNV evidence versus tumor-origin enrichment",
      subtitle = "Patient-specific hepatocyte/epithelial states",
      x = "Tumor fraction in full cluster population",
      y = "CopyKAT aneuploid fraction",
      shape = "Patient",
      size = "Cells tested"
    ) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())

  ggsave(
    file.path(PLOT_DIR, "M1E_C_CNV_vs_tumor_origin_audit.png"),
    p_audit,
    width = 9,
    height = 7,
    dpi = 300,
    bg = "white"
  )
}

# ------------------------------------------------------------
# 10. Final report
# ------------------------------------------------------------
n_pass <- sum(
  status_df$status %in% c(
    "PASS",
    "PASS_prediction_recovered_after_late_error",
    "REUSED_EXISTING_M1E_C_RESULT"
  )
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M1E-C REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Usable CopyKAT patients: ", n_pass, "/5"),
  paste0("CopyKAT version: ", as.character(utils::packageVersion("copykat"))),
  "",
  "Root cause addressed:",
  "CopyKAT 1.2.5 uses LazyData; the installed package did not expose",
  "a literal data/sysdata.rda path. This script loads the installed",
  "dataset via utils::data(), with an official GitHub source fallback.",
  "",
  "No upstream single-cell analysis was rerun.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M1E_C_CopyKAT_lazydata_hotfix_run_status.csv",
  "2) 01_tables/M1E_C_known_normal_reference_QC.csv",
  "3) 01_tables/M1E_C_CNV_summary_patient_tissue_cluster.csv",
  "4) 01_tables/M1E_C_tumor_epithelial_combined_CNV_origin_audit.csv (if created)",
  "5) 02_plots/M1E_C_CopyKAT_CNV_fraction_heatmap.png",
  "6) 02_plots/M1E_C_CNV_vs_tumor_origin_audit.png (if created)",
  "7) 02_plots/M1E_C_known_normal_reference_QC.png",
  "",
  "If any patient fails, also send:",
  "04_logs/M1E_C_lazydata_hotfix_log.txt"
)

writeLines(
  report,
  file.path(BASE_DIR, "M1E_C_REPORT.txt")
)

log_msg("============================================================")
log_msg("M1E-C COMPLETE")
log_msg("Usable CopyKAT patients: ", n_pass, "/5")
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M1E-C COMPLETE\n")
cat("============================================================\n")
cat("Usable CopyKAT patients:", n_pass, "/5\n")
cat("Output:", BASE_DIR, "\n")
