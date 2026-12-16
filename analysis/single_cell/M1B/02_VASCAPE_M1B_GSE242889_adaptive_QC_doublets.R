# ============================================================
# VASCAPE-HCC
# M1B — GSE242889 adaptive QC + sample-wise doublet removal
#
# INPUT:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#       GSE242889_preQC_patient_aware.rds
#
# OUTPUT:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#
# DESIGN PRINCIPLES:
#   1) Keep patient as the biological replicate.
#   2) Do NOT use a single mitochondrial cutoff across all samples.
#   3) Use conservative basic filtering before doublet detection.
#   4) Detect doublets independently within each sample.
#   5) Do NOT perform MVI differential analysis in this step.
# ============================================================

options(stringsAsFactors = FALSE)
options(timeout = max(1200, getOption("timeout")))

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR      <- file.path(PROJECT_DIR, "01_M1_GSE242889")
INPUT_RDS   <- file.path(M1_DIR, "03_RDS", "GSE242889_preQC_patient_aware.rds")

OUT_DIR     <- file.path(M1_DIR, "05_M1B_QC_Doublet")
TABLE_DIR   <- file.path(OUT_DIR, "01_tables")
PLOT_DIR    <- file.path(OUT_DIR, "02_plots")
RDS_DIR     <- file.path(OUT_DIR, "03_RDS")
LOG_DIR     <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

log_file <- file.path(LOG_DIR, "M1B_console_log.txt")
zz <- file(log_file, open = "wt", encoding = "UTF-8")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(zz), silent = TRUE)
}, add = TRUE)

cat("============================================================\n")
cat("VASCAPE-HCC M1B — ADAPTIVE QC + DOUBLET REMOVAL\n")
cat("============================================================\n")
cat("Start time:", as.character(Sys.time()), "\n")
cat("Input:", INPUT_RDS, "\n\n")

# ------------------------------------------------------------
# 0. Package installation
# ------------------------------------------------------------
cran_pkgs <- c("Seurat", "SeuratObject", "Matrix", "data.table",
               "dplyr", "ggplot2", "patchwork", "BiocManager")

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

if (!requireNamespace("SingleCellExperiment", quietly = TRUE) ||
    !requireNamespace("scDblFinder", quietly = TRUE)) {
  BiocManager::install(
    c("SingleCellExperiment", "scDblFinder"),
    ask = FALSE,
    update = FALSE
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(SingleCellExperiment)
  library(scDblFinder)
})

# ------------------------------------------------------------
# 1. Load object
# ------------------------------------------------------------
if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS)
}

obj <- readRDS(INPUT_RDS)

required_meta <- c(
  "sample", "patient_id", "tissue", "MVI",
  "nFeature_RNA", "nCount_RNA", "percent.mt"
)
missing_meta <- setdiff(required_meta, colnames(obj@meta.data))

if (length(missing_meta) > 0) {
  stop(
    "Missing required metadata columns: ",
    paste(missing_meta, collapse = ", ")
  )
}

cat("Pre-QC object:", nrow(obj), "genes x", ncol(obj), "cells\n")

# ------------------------------------------------------------
# 2. Lock QC strategy
# ------------------------------------------------------------
# Conservative global floor:
MIN_FEATURES <- 400
MIN_COUNTS   <- 1000

# We intentionally avoid a strict upper count cutoff here.
# Sample-wise doublet detection will handle many high-RNA droplets.

# Adaptive mitochondrial cutoff:
# cutoff = median(percent.mt) + 3*MAD
# but never lower than 30% and never higher than 50%.
#
# This prevents the high-mito 3T/4T distributions from being treated
# identically to low-mito samples such as 5T.
MT_FLOOR <- 30
MT_CAP   <- 50
MAD_MULT <- 3

md <- obj@meta.data
md$cell_id <- rownames(md)

sample_levels <- unique(as.character(md$sample))

qc_thresholds <- lapply(sample_levels, function(s) {
  x <- md[as.character(md$sample) == s, , drop = FALSE]

  mt_med <- median(x$percent.mt, na.rm = TRUE)
  mt_mad <- stats::mad(
    x$percent.mt,
    center = mt_med,
    constant = 1.4826,
    na.rm = TRUE
  )

  raw_cut <- mt_med + MAD_MULT * mt_mad
  mt_cut  <- min(MT_CAP, max(MT_FLOOR, raw_cut))

  data.frame(
    sample = s,
    n_cells_pre = nrow(x),
    min_features = MIN_FEATURES,
    min_counts = MIN_COUNTS,
    mt_median = mt_med,
    mt_MAD = mt_mad,
    mt_raw_median_plus_3MAD = raw_cut,
    mt_cutoff_used = mt_cut,
    stringsAsFactors = FALSE
  )
})

qc_thresholds <- do.call(rbind, qc_thresholds)

write.csv(
  qc_thresholds,
  file.path(TABLE_DIR, "M1B_locked_QC_thresholds.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("\nAdaptive QC thresholds:\n")
print(qc_thresholds)

# ------------------------------------------------------------
# 3. Basic QC filter, sample aware
# ------------------------------------------------------------
cut_map <- setNames(
  qc_thresholds$mt_cutoff_used,
  qc_thresholds$sample
)

md$mt_cutoff_sample <- cut_map[as.character(md$sample)]

md$pass_basic_QC <-
  md$nFeature_RNA >= MIN_FEATURES &
  md$nCount_RNA >= MIN_COUNTS &
  md$percent.mt <= md$mt_cutoff_sample

obj$mt_cutoff_sample <- md[colnames(obj), "mt_cutoff_sample"]
obj$pass_basic_QC <- md[colnames(obj), "pass_basic_QC"]

basic_keep <- rownames(md)[md$pass_basic_QC]

obj_qc <- subset(obj, cells = basic_keep)

cat("\nAfter basic QC:", ncol(obj_qc), "cells\n")
cat("Basic-QC retention:",
    sprintf("%.1f%%", 100 * ncol(obj_qc) / ncol(obj)), "\n")

# ------------------------------------------------------------
# 4. Helper to retrieve a counts matrix robustly
# ------------------------------------------------------------
get_counts_matrix <- function(sobj) {

  # Seurat v5
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {

    assay_obj <- sobj[["RNA"]]
    lays <- SeuratObject::Layers(assay_obj, search = "^counts")

    if (length(lays) == 0) {
      stop("No counts layer found.")
    }

    # After splitting a merged v5 object, multiple counts layers may remain.
    # Join them safely if needed.
    if (length(lays) > 1) {
      sobj <- SeuratObject::JoinLayers(sobj, assay = "RNA")
      assay_obj <- sobj[["RNA"]]
      lays <- SeuratObject::Layers(assay_obj, search = "^counts")
    }

    mat <- SeuratObject::LayerData(
      object = sobj,
      assay = "RNA",
      layer = lays[1]
    )

  } else {

    # Seurat v4 fallback
    mat <- SeuratObject::GetAssayData(
      object = sobj,
      assay = "RNA",
      slot = "counts"
    )
  }

  mat
}

# ------------------------------------------------------------
# 5. Sample-wise scDblFinder
# ------------------------------------------------------------
set.seed(20260909)

samples_qc <- split(
  colnames(obj_qc),
  as.character(obj_qc$sample)
)

dbl_results <- list()

for (s in names(samples_qc)) {

  cat("\n------------------------------------------------------------\n")
  cat("scDblFinder sample:", s, "\n")

  cells_s <- samples_qc[[s]]
  sobj <- subset(obj_qc, cells = cells_s)

  counts_s <- get_counts_matrix(sobj)

  if (ncol(counts_s) < 100) {
    warning("Very few cells in ", s, "; skipping scDblFinder.")
    dbl_results[[s]] <- data.frame(
      cell_id = colnames(counts_s),
      sample = s,
      scDblFinder.class = "singlet",
      scDblFinder.score = NA_real_,
      stringsAsFactors = FALSE
    )
    next
  }

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts_s)
  )

  # Run independently within each biological sample.
  sce <- scDblFinder::scDblFinder(
    sce,
    verbose = TRUE
  )

  cd <- as.data.frame(SummarizedExperiment::colData(sce))

  score_col <- grep(
    "^scDblFinder\\.score$",
    colnames(cd),
    value = TRUE
  )
  class_col <- grep(
    "^scDblFinder\\.class$",
    colnames(cd),
    value = TRUE
  )

  if (length(class_col) != 1) {
    stop("Could not find scDblFinder.class for sample ", s)
  }

  if (length(score_col) != 1) {
    score_vals <- rep(NA_real_, nrow(cd))
  } else {
    score_vals <- cd[[score_col]]
  }

  dbl_results[[s]] <- data.frame(
    cell_id = rownames(cd),
    sample = s,
    scDblFinder.class = as.character(cd[[class_col]]),
    scDblFinder.score = score_vals,
    stringsAsFactors = FALSE
  )

  cat(
    "Cells =", nrow(cd),
    "| Doublets =", sum(cd[[class_col]] == "doublet"),
    "| Singlets =", sum(cd[[class_col]] == "singlet"),
    "\n"
  )

  rm(sobj, counts_s, sce, cd)
  gc(verbose = FALSE)
}

dbl_df <- do.call(rbind, dbl_results)
rownames(dbl_df) <- dbl_df$cell_id

write.csv(
  dbl_df,
  file.path(TABLE_DIR, "M1B_scDblFinder_cell_calls.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Attach doublet calls
obj_qc$scDblFinder.class <-
  dbl_df[colnames(obj_qc), "scDblFinder.class"]

obj_qc$scDblFinder.score <-
  dbl_df[colnames(obj_qc), "scDblFinder.score"]

singlet_cells <- colnames(obj_qc)[
  obj_qc$scDblFinder.class == "singlet"
]

obj_clean <- subset(obj_qc, cells = singlet_cells)

cat("\nAfter doublet removal:", ncol(obj_clean), "cells\n")
cat(
  "Final retention from pre-QC:",
  sprintf("%.1f%%", 100 * ncol(obj_clean) / ncol(obj)),
  "\n"
)

# ------------------------------------------------------------
# 6. Patient/sample-aware QC summary
# ------------------------------------------------------------
pre_md <- obj@meta.data
pre_md$cell_id <- rownames(pre_md)

basic_md <- obj_qc@meta.data
basic_md$cell_id <- rownames(basic_md)

clean_md <- obj_clean@meta.data
clean_md$cell_id <- rownames(clean_md)

summarize_stage <- function(x, stage_name) {
  x %>%
    mutate(
      sample = as.character(sample),
      patient_id = as.character(patient_id),
      tissue = as.character(tissue),
      MVI = as.character(MVI)
    ) %>%
    group_by(sample, patient_id, tissue, MVI) %>%
    summarise(
      n_cells = n(),
      nFeature_median = median(nFeature_RNA),
      nCount_median = median(nCount_RNA),
      percent_mt_median = median(percent.mt),
      .groups = "drop"
    ) %>%
    mutate(stage = stage_name)
}

stage_summary <- bind_rows(
  summarize_stage(pre_md, "PreQC"),
  summarize_stage(basic_md, "BasicQC"),
  summarize_stage(clean_md, "Singlet")
)

write.csv(
  stage_summary,
  file.path(TABLE_DIR, "M1B_QC_stage_summary_by_sample.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Exact retention table
pre_n <- pre_md %>%
  count(sample, name = "n_pre")

basic_n <- basic_md %>%
  count(sample, name = "n_after_basic_QC")

clean_n <- clean_md %>%
  count(sample, name = "n_singlet")

doublet_n <- dbl_df %>%
  group_by(sample) %>%
  summarise(
    n_doublet = sum(scDblFinder.class == "doublet"),
    n_scDblFinder = n(),
    .groups = "drop"
  )

sample_annot <- pre_md %>%
  transmute(
    sample = as.character(sample),
    patient_id = as.character(patient_id),
    tissue = as.character(tissue),
    MVI = as.character(MVI)
  ) %>%
  distinct()

pre_n$sample <- as.character(pre_n$sample)
basic_n$sample <- as.character(basic_n$sample)
clean_n$sample <- as.character(clean_n$sample)
doublet_n$sample <- as.character(doublet_n$sample)
qc_thresholds$sample <- as.character(qc_thresholds$sample)

retention <- pre_n %>%
  full_join(basic_n, by = "sample") %>%
  full_join(clean_n, by = "sample") %>%
  full_join(doublet_n, by = "sample") %>%
  left_join(sample_annot, by = "sample") %>%
  left_join(
    qc_thresholds[, c("sample", "mt_cutoff_used")],
    by = "sample"
  ) %>%
  mutate(
    across(
      c(n_pre, n_after_basic_QC, n_singlet, n_doublet, n_scDblFinder),
      ~ ifelse(is.na(.x), 0, .x)
    ),
    basic_QC_retention_pct =
      100 * n_after_basic_QC / n_pre,
    final_retention_pct =
      100 * n_singlet / n_pre,
    doublet_pct_among_basicQC =
      100 * n_doublet / pmax(n_scDblFinder, 1)
  ) %>%
  arrange(sample)

write.csv(
  retention,
  file.path(TABLE_DIR, "M1B_cell_retention_by_sample.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Tumor-only patient-level final summary
tumor_final <- clean_md %>%
  filter(as.character(tissue) == "Tumor") %>%
  mutate(
    patient_id = as.character(patient_id),
    MVI = as.character(MVI)
  ) %>%
  group_by(patient_id, MVI) %>%
  summarise(
    n_cells = n(),
    nFeature_median = median(nFeature_RNA),
    nCount_median = median(nCount_RNA),
    percent_mt_median = median(percent.mt),
    .groups = "drop"
  )

write.csv(
  tumor_final,
  file.path(TABLE_DIR, "M1B_tumor_patient_final_summary.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ------------------------------------------------------------
# 7. QC plots
# ------------------------------------------------------------
plot_df <- bind_rows(
  pre_md %>%
    transmute(
      sample = as.character(sample),
      tissue = as.character(tissue),
      MVI = as.character(MVI),
      nFeature_RNA,
      nCount_RNA,
      percent.mt,
      stage = "PreQC"
    ),
  clean_md %>%
    transmute(
      sample = as.character(sample),
      tissue = as.character(tissue),
      MVI = as.character(MVI),
      nFeature_RNA,
      nCount_RNA,
      percent.mt,
      stage = "PostQC_singlet"
    )
)

plot_df$stage <- factor(
  plot_df$stage,
  levels = c("PreQC", "PostQC_singlet")
)

theme_qc <- theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )

p_mt <- ggplot(
  plot_df,
  aes(x = sample, y = percent.mt, fill = stage)
) +
  geom_violin(
    position = position_dodge(width = 0.8),
    scale = "width",
    trim = TRUE
  ) +
  labs(
    title = "Mitochondrial fraction before and after QC",
    x = NULL,
    y = "Mitochondrial reads (%)"
  ) +
  theme_qc

p_nf <- ggplot(
  plot_df,
  aes(x = sample, y = nFeature_RNA, fill = stage)
) +
  geom_violin(
    position = position_dodge(width = 0.8),
    scale = "width",
    trim = TRUE
  ) +
  labs(
    title = "Detected genes before and after QC",
    x = NULL,
    y = "nFeature_RNA"
  ) +
  theme_qc

p_ret <- ggplot(
  retention,
  aes(x = sample, y = final_retention_pct, fill = mt_cutoff_used)
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = sprintf("%.1f%%", final_retention_pct)),
    vjust = -0.3,
    size = 3
  ) +
  coord_cartesian(ylim = c(0, 105)) +
  labs(
    title = "Final singlet retention by sample",
    x = NULL,
    y = "Retention (%)",
    fill = "MT cutoff (%)"
  ) +
  theme_qc

p_dbl <- ggplot(
  retention,
  aes(x = sample, y = doublet_pct_among_basicQC, fill = tissue)
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = sprintf("%.1f%%", doublet_pct_among_basicQC)),
    vjust = -0.3,
    size = 3
  ) +
  labs(
    title = "scDblFinder doublet fraction by sample",
    x = NULL,
    y = "Doublets among BasicQC cells (%)"
  ) +
  theme_qc

panel <- (p_mt / p_nf / p_ret / p_dbl) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M1B | Adaptive QC and sample-wise doublet removal"
  )

ggsave(
  file.path(PLOT_DIR, "M1B_QC_doublet_summary.png"),
  panel,
  width = 12,
  height = 15,
  units = "in",
  dpi = 300
)

ggsave(
  file.path(PLOT_DIR, "M1B_QC_doublet_summary.pdf"),
  panel,
  width = 12,
  height = 15,
  units = "in"
)

# ------------------------------------------------------------
# 8. Save clean object
# ------------------------------------------------------------
saveRDS(
  obj_clean,
  file.path(RDS_DIR, "GSE242889_postQC_singlets_patient_aware.rds"),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M1B_sessionInfo.txt")
)

# ------------------------------------------------------------
# 9. Human-readable report
# ------------------------------------------------------------
report <- c(
  "============================================================",
  "VASCAPE-HCC M1B REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Pre-QC cells: ", ncol(obj)),
  paste0("After basic adaptive QC: ", ncol(obj_qc)),
  paste0("Final singlets: ", ncol(obj_clean)),
  paste0(
    "Final retention: ",
    sprintf("%.1f%%", 100 * ncol(obj_clean) / ncol(obj))
  ),
  "",
  "QC strategy:",
  paste0("nFeature_RNA >= ", MIN_FEATURES),
  paste0("nCount_RNA >= ", MIN_COUNTS),
  paste0(
    "percent.mt <= sample-specific max(",
    MT_FLOOR,
    ", median + ",
    MAD_MULT,
    "*MAD), capped at ",
    MT_CAP,
    "%"
  ),
  "Doublets removed independently within each sample using scDblFinder.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M1B_locked_QC_thresholds.csv",
  "2) 01_tables/M1B_cell_retention_by_sample.csv",
  "3) 01_tables/M1B_tumor_patient_final_summary.csv",
  "4) 02_plots/M1B_QC_doublet_summary.png",
  "5) 04_logs/M1B_console_log.txt",
  "",
  "Do NOT send the large RDS unless specifically requested."
)

writeLines(
  report,
  file.path(OUT_DIR, "M1B_REPORT.txt")
)

cat("\n============================================================\n")
cat("M1B COMPLETE\n")
cat("============================================================\n")
cat("Pre-QC cells:", ncol(obj), "\n")
cat("After adaptive basic QC:", ncol(obj_qc), "\n")
cat("Final singlets:", ncol(obj_clean), "\n")
cat(
  "Final retention:",
  sprintf("%.1f%%", 100 * ncol(obj_clean) / ncol(obj)),
  "\n\n"
)
cat("Please send back:\n")
cat("  1) ", file.path(TABLE_DIR, "M1B_locked_QC_thresholds.csv"), "\n", sep = "")
cat("  2) ", file.path(TABLE_DIR, "M1B_cell_retention_by_sample.csv"), "\n", sep = "")
cat("  3) ", file.path(TABLE_DIR, "M1B_tumor_patient_final_summary.csv"), "\n", sep = "")
cat("  4) ", file.path(PLOT_DIR, "M1B_QC_doublet_summary.png"), "\n", sep = "")
cat("  5) ", log_file, "\n", sep = "")
cat("\nEnd time:", as.character(Sys.time()), "\n")
