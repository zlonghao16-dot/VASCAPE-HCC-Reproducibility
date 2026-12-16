# ============================================================
# VASCAPE-HCC
# M1E-A — GSE242889 patient-wise CopyKAT CNV malignancy audit
#
# PURPOSE
#   This is a CNV AUDIT, not the final malignant-cell call.
#   We use patient-wise CopyKAT with known non-epithelial normal
#   reference cells and stratified epithelial/hepatocyte sampling.
#
# WHY SAMPLED?
#   CopyKAT performs dense genomic smoothing and cell clustering.
#   To keep Windows/R memory use stable, this audit samples cells
#   within each patient x tissue x broad-cluster stratum.
#   The result is used to decide which states need full/orthogonal
#   CNV validation in M1E-B.
#
# IMPORTANT
#   - MVI status is NOT used by CopyKAT.
#   - No MVI differential testing is performed here.
#   - "aneuploid" is treated as CNV evidence for malignancy only
#     within hepatocyte/epithelial cells.
#   - Diploid tumor epithelial cells are NOT automatically called
#     benign because some HCCs can be near-diploid/copy-neutral.
#
# INPUT
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#   GSE242889_M1D_annotated_broad_atlas.rds
#
# OUTPUT
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
# ============================================================

rm(list = ls())
invisible(gc())

options(stringsAsFactors = FALSE)
options(timeout = max(3600, getOption("timeout")))

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")

INPUT_RDS <- file.path(
  M1_DIR,
  "07_M1D_Annotation",
  "03_RDS",
  "GSE242889_M1D_annotated_broad_atlas.rds"
)

OUT_DIR     <- file.path(M1_DIR, "08_M1E_CopyKAT_Audit")
INPUT_DIR   <- file.path(OUT_DIR, "00_patient_inputs")
TABLE_DIR   <- file.path(OUT_DIR, "01_tables")
PLOT_DIR    <- file.path(OUT_DIR, "02_plots")
CK_DIR      <- file.path(OUT_DIR, "03_copykat_by_patient")
LOG_DIR     <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, INPUT_DIR, TABLE_DIR, PLOT_DIR, CK_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

log_file <- file.path(LOG_DIR, "M1E_A_console_log.txt")
zz <- file(log_file, open = "wt", encoding = "UTF-8")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(zz), silent = TRUE)
}, add = TRUE)

cat("============================================================\n")
cat("VASCAPE-HCC M1E-A — PATIENT-WISE COPYKAT CNV AUDIT\n")
cat("============================================================\n")
cat("Start:", as.character(Sys.time()), "\n\n")

# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------
cran_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table",
  "dplyr", "ggplot2", "patchwork", "remotes"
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

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# CopyKAT is currently distributed from GitHub.
if (!requireNamespace("copykat", quietly = TRUE)) {
  cat("Package 'copykat' not found. Installing from GitHub...\n")
  remotes::install_github(
    "navinlabcode/copykat",
    upgrade = "never",
    dependencies = TRUE
  )
}

if (!requireNamespace("copykat", quietly = TRUE)) {
  stop(
    "CopyKAT installation failed.\n",
    "Please send M1E_A_console_log.txt back to ChatGPT."
  )
}

cat("CopyKAT version:", as.character(utils::packageVersion("copykat")), "\n")

# CopyKAT internally uses mclapply in several places.
# On Windows, use one core for maximum stability/reproducibility.
COPYKAT_CORES <- if (.Platform$OS.type == "windows") 1L else 4L
cat("CopyKAT cores:", COPYKAT_CORES, "\n")

# ------------------------------------------------------------
# 1. Load M1D object and keep only what is needed
# ------------------------------------------------------------
if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS)
}

obj <- readRDS(INPUT_RDS)
DefaultAssay(obj) <- "RNA"

required_meta <- c(
  "sample", "patient_id", "tissue", "MVI",
  "broad_cluster", "provisional_celltype", "lineage_group"
)

missing_meta <- setdiff(required_meta, colnames(obj@meta.data))
if (length(missing_meta) > 0) {
  stop(
    "Missing M1D metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}

cat("Loaded object:", nrow(obj), "genes x", ncol(obj), "cells\n")

# Save UMAP + metadata before dropping the heavy Seurat object.
umap_df <- as.data.frame(
  Seurat::Embeddings(obj, reduction = "umap.harmony")
)
umap_df$cell_id <- rownames(umap_df)

md <- obj@meta.data
md$cell_id <- rownames(md)

# Robust count extraction for Seurat v5/v4.
if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts")
  if (length(count_layers) > 1) {
    obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
    count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts")
  }
  counts_all <- SeuratObject::LayerData(
    obj,
    assay = "RNA",
    layer = count_layers[1]
  )
} else {
  counts_all <- SeuratObject::GetAssayData(
    obj,
    assay = "RNA",
    slot = "counts"
  )
}

# Remove the large Seurat object to free RAM.
rm(obj)
invisible(gc())

# ------------------------------------------------------------
# 2. Sampling design
# ------------------------------------------------------------
set.seed(20260910)

TARGET_LINEAGE <- "Hepatocyte_Epithelial"

# Known normal reference candidates:
# immune cells are preferred because they are non-malignant
# and genetically diploid in solid tumors.
NORMAL_LINEAGES <- c(
  "T_NK",
  "B_Plasma",
  "Myeloid_DC"
)

MAX_TARGET_PER_STRATUM <- 250L
MAX_NORMAL_PER_STRATUM <- 100L
MIN_NORMAL_REFS <- 50L

patients <- paste0("P", 1:5)

sample_n <- function(x, nmax) {
  if (length(x) <= nmax) x else sample(x, nmax, replace = FALSE)
}

all_patient_sampling <- list()

for (p in patients) {

  md_p <- md[as.character(md$patient_id) == p, , drop = FALSE]

  target_p <- md_p[
    as.character(md_p$lineage_group) == TARGET_LINEAGE,
    ,
    drop = FALSE
  ]

  normal_p <- md_p[
    as.character(md_p$lineage_group) %in% NORMAL_LINEAGES,
    ,
    drop = FALSE
  ]

  if (nrow(target_p) == 0) {
    stop("No hepatocyte/epithelial target cells found for ", p)
  }

  # Stratified target sampling:
  # patient x tissue x broad_cluster.
  target_key <- paste(
    as.character(target_p$tissue),
    as.character(target_p$broad_cluster),
    sep = "__"
  )

  target_split <- split(target_p$cell_id, target_key)

  target_cells <- unique(unlist(
    lapply(
      target_split,
      sample_n,
      nmax = MAX_TARGET_PER_STRATUM
    ),
    use.names = FALSE
  ))

  # Stratified known-normal sampling:
  # lineage x tissue.
  normal_key <- paste(
    as.character(normal_p$lineage_group),
    as.character(normal_p$tissue),
    sep = "__"
  )

  normal_split <- split(normal_p$cell_id, normal_key)

  normal_cells <- unique(unlist(
    lapply(
      normal_split,
      sample_n,
      nmax = MAX_NORMAL_PER_STRATUM
    ),
    use.names = FALSE
  ))

  if (length(normal_cells) < MIN_NORMAL_REFS) {
    stop(
      p, " has only ", length(normal_cells),
      " known-normal reference cells after sampling; minimum is ",
      MIN_NORMAL_REFS
    )
  }

  all_patient_sampling[[p]] <- list(
    target_cells = target_cells,
    normal_cells = normal_cells
  )

  sampling_table <- data.frame(
    patient_id = p,
    cell_id = c(target_cells, normal_cells),
    audit_role = c(
      rep("target_epithelial", length(target_cells)),
      rep("known_normal_reference", length(normal_cells))
    ),
    stringsAsFactors = FALSE
  )

  sampling_table <- merge(
    sampling_table,
    md[, c(
      "cell_id", "sample", "tissue", "MVI",
      "broad_cluster", "provisional_celltype", "lineage_group"
    )],
    by = "cell_id",
    all.x = TRUE,
    sort = FALSE
  )

  data.table::fwrite(
    sampling_table,
    file.path(
      INPUT_DIR,
      paste0("M1E_A_", p, "_sampled_cells_metadata.csv")
    )
  )

  cat(
    p,
    ": target epithelial =", length(target_cells),
    "| known normal =", length(normal_cells),
    "| total =", length(target_cells) + length(normal_cells),
    "\n"
  )
}

# ------------------------------------------------------------
# 3. Full unsampled origin table for epithelial states
# ------------------------------------------------------------
epi_full <- md[
  as.character(md$lineage_group) == TARGET_LINEAGE,
  ,
  drop = FALSE
]

epi_origin_counts <- epi_full %>%
  transmute(
    patient_id = as.character(patient_id),
    broad_cluster = as.character(broad_cluster),
    provisional_celltype = as.character(provisional_celltype),
    tissue = as.character(tissue)
  ) %>%
  count(
    patient_id,
    broad_cluster,
    provisional_celltype,
    tissue,
    name = "n_cells_full"
  )

epi_origin_wide <- tidyr::pivot_wider(
  epi_origin_counts,
  names_from = tissue,
  values_from = n_cells_full,
  values_fill = 0
)

if (!"Tumor" %in% colnames(epi_origin_wide)) {
  epi_origin_wide$Tumor <- 0
}
if (!"Adjacent" %in% colnames(epi_origin_wide)) {
  epi_origin_wide$Adjacent <- 0
}

epi_origin_wide$tumor_fraction_full <-
  epi_origin_wide$Tumor /
  pmax(epi_origin_wide$Tumor + epi_origin_wide$Adjacent, 1)

data.table::fwrite(
  epi_origin_wide,
  file.path(TABLE_DIR, "M1E_A_full_epithelial_tumor_origin_by_patient_cluster.csv")
)

# ------------------------------------------------------------
# 4. Run patient-wise CopyKAT
# ------------------------------------------------------------
normalize_copykat_pred <- function(x) {
  y <- tolower(as.character(x))

  out <- rep("not_defined", length(y))
  out[grepl("aneuploid", y)] <- "aneuploid"
  out[grepl("diploid", y)] <- "diploid"

  out
}

patient_predictions <- list()
patient_run_status <- list()

for (p in patients) {

  cat("\n============================================================\n")
  cat("COPYKAT:", p, "\n")
  cat("============================================================\n")

  p_dir <- file.path(CK_DIR, p)
  if (!dir.exists(p_dir)) dir.create(p_dir, recursive = TRUE)

  pred_canonical <- file.path(
    p_dir,
    paste0("M1E_A_", p, "_copykat_prediction.tsv")
  )

  input_meta_file <- file.path(
    INPUT_DIR,
    paste0("M1E_A_", p, "_sampled_cells_metadata.csv")
  )

  meta_p <- data.table::fread(
    input_meta_file,
    data.table = FALSE
  )

  target_cells <- meta_p$cell_id[
    meta_p$audit_role == "target_epithelial"
  ]
  normal_cells <- meta_p$cell_id[
    meta_p$audit_role == "known_normal_reference"
  ]

  selected_cells <- c(target_cells, normal_cells)
  selected_cells <- selected_cells[
    selected_cells %in% colnames(counts_all)
  ]

  normal_cells <- normal_cells[
    normal_cells %in% selected_cells
  ]

  # Resume completed patient if canonical prediction exists.
  if (file.exists(pred_canonical)) {

    cat("Existing prediction found; reusing:", pred_canonical, "\n")

    pred <- data.table::fread(
      pred_canonical,
      data.table = FALSE
    )

    patient_predictions[[p]] <- pred

    patient_run_status[[p]] <- data.frame(
      patient_id = p,
      status = "reused_existing_prediction",
      error_message = "",
      n_selected = length(selected_cells),
      n_target = length(target_cells),
      n_known_normal = length(normal_cells),
      stringsAsFactors = FALSE
    )

    next
  }

  # Extract sparse count matrix.
  mat_p <- counts_all[, selected_cells, drop = FALSE]

  # Memory-safe gene prefilter.
  min_detect_cells <- max(
    10L,
    as.integer(ceiling(0.01 * ncol(mat_p)))
  )

  keep_gene <- Matrix::rowSums(mat_p > 0) >= min_detect_cells

  # Mitochondrial/ribosomal genes do not help broad CNV smoothing.
  keep_gene <- keep_gene &
    !grepl("^MT-", rownames(mat_p)) &
    !grepl("^RP[SL]", rownames(mat_p))

  mat_p <- mat_p[keep_gene, , drop = FALSE]

  cat(
    "CopyKAT input:",
    nrow(mat_p), "genes x", ncol(mat_p), "cells\n"
  )

  # Save exact input for reproducibility.
  saveRDS(
    mat_p,
    file.path(p_dir, paste0("M1E_A_", p, "_copykat_input_sparse.rds")),
    compress = FALSE
  )

  writeLines(
    normal_cells,
    file.path(p_dir, paste0("M1E_A_", p, "_known_normal_cells.txt"))
  )

  old_wd <- getwd()
  setwd(p_dir)

  ck_error <- ""
  ck_res <- NULL

  ck_res <- tryCatch(
    {
      copykat::copykat(
        rawmat = mat_p,
        id.type = "S",
        cell.line = "no",
        ngene.chr = 5,
        min.gene.per.cell = 200,
        LOW.DR = 0.05,
        UP.DR = 0.1,
        win.size = 25,
        norm.cell.names = normal_cells,
        KS.cut = 0.1,
        sam.name = paste0("M1E_A_", p),
        distance = "euclidean",
        test.emd = "FALSE",
        output.seg = "FALSE",
        plot.genes = "FALSE",
        genome = "hg20",
        n.cores = COPYKAT_CORES
      )
    },
    error = function(e) {
      ck_error <<- conditionMessage(e)
      cat("CopyKAT returned an error for ", p, ":\n", ck_error, "\n", sep = "")
      NULL
    }
  )

  setwd(old_wd)

  # First choice: prediction returned by CopyKAT.
  pred <- NULL

  if (!is.null(ck_res) && "prediction" %in% names(ck_res)) {
    pred <- as.data.frame(ck_res$prediction)
  }

  # If the heatmap step crashed after CopyKAT step 9, the prediction
  # text file may still exist and is scientifically usable.
  if (is.null(pred)) {
    pred_files <- list.files(
      p_dir,
      pattern = "prediction\\.txt$",
      full.names = TRUE
    )

    if (length(pred_files) > 0) {
      pred_file_latest <- pred_files[
        which.max(file.info(pred_files)$mtime)
      ]
      cat(
        "Recovering CopyKAT prediction from step-9 file:\n",
        pred_file_latest, "\n"
      )
      pred <- data.table::fread(
        pred_file_latest,
        data.table = FALSE
      )
    }
  }

  if (is.null(pred)) {
    patient_run_status[[p]] <- data.frame(
      patient_id = p,
      status = "FAILED_no_prediction",
      error_message = ck_error,
      n_selected = length(selected_cells),
      n_target = length(target_cells),
      n_known_normal = length(normal_cells),
      stringsAsFactors = FALSE
    )

    rm(mat_p, ck_res)
    invisible(gc())
    next
  }

  # Normalize expected prediction column names.
  if (!"cell.names" %in% colnames(pred)) {
    if ("cell_names" %in% colnames(pred)) {
      names(pred)[names(pred) == "cell_names"] <- "cell.names"
    } else {
      names(pred)[1] <- "cell.names"
    }
  }

  if (!"copykat.pred" %in% colnames(pred)) {
    candidate_pred_cols <- setdiff(colnames(pred), "cell.names")
    if (length(candidate_pred_cols) < 1) {
      stop("Could not identify CopyKAT prediction column for ", p)
    }
    names(pred)[
      names(pred) == candidate_pred_cols[1]
    ] <- "copykat.pred"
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
    pred_canonical,
    sep = "\t"
  )

  patient_predictions[[p]] <- pred

  patient_run_status[[p]] <- data.frame(
    patient_id = p,
    status = ifelse(
      nzchar(ck_error),
      "PASS_prediction_recovered_after_error",
      "PASS"
    ),
    error_message = ck_error,
    n_selected = length(selected_cells),
    n_target = length(target_cells),
    n_known_normal = length(normal_cells),
    stringsAsFactors = FALSE
  )

  rm(mat_p, ck_res, pred)
  invisible(gc())
}

# We no longer need the full count matrix.
rm(counts_all)
invisible(gc())

# ------------------------------------------------------------
# 5. Merge predictions and run-status table
# ------------------------------------------------------------
run_status <- do.call(rbind, patient_run_status)
rownames(run_status) <- NULL

data.table::fwrite(
  run_status,
  file.path(TABLE_DIR, "M1E_A_CopyKAT_run_status.csv")
)

usable_preds <- patient_predictions[
  vapply(patient_predictions, function(x) !is.null(x), logical(1))
]

if (length(usable_preds) == 0) {
  stop(
    "No patient produced usable CopyKAT predictions.\n",
    "Please send M1E_A_console_log.txt and M1E_A_CopyKAT_run_status.csv."
  )
}

pred_all <- data.table::rbindlist(
  usable_preds,
  fill = TRUE
)

data.table::fwrite(
  pred_all,
  file.path(TABLE_DIR, "M1E_A_all_sampled_CopyKAT_predictions.csv")
)

# ------------------------------------------------------------
# 6. Known-normal reference QC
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
      n_diploid / pmax(n_reference_tested, 1),
    reference_QC = ifelse(
      reference_diploid_fraction >= 0.80,
      "PASS",
      "REVIEW"
    ),
    .groups = "drop"
  )

data.table::fwrite(
  ref_qc,
  file.path(TABLE_DIR, "M1E_A_known_normal_reference_QC.csv")
)

# ------------------------------------------------------------
# 7. Target epithelial CNV summaries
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
  ) %>%
  mutate(
    CNV_evidence_tier = case_when(
      n_tested < 30 ~ "insufficient_cells",
      aneuploid_fraction >= 0.60 ~ "strong_CNV_support",
      aneuploid_fraction >= 0.30 ~ "intermediate_CNV_support",
      TRUE ~ "weak_CNV_support"
    )
  )

data.table::fwrite(
  cnv_summary,
  file.path(TABLE_DIR, "M1E_A_CNV_summary_patient_tissue_cluster.csv")
)

# Tumor-specific summary
tumor_cnv <- cnv_summary %>%
  filter(tissue == "Tumor") %>%
  left_join(
    epi_origin_wide,
    by = c(
      "patient_id",
      "broad_cluster",
      "provisional_celltype"
    )
  ) %>%
  mutate(
    tumor_origin_evidence = case_when(
      tumor_fraction_full >= 0.80 ~ "strong_tumor_enrichment",
      tumor_fraction_full >= 0.60 ~ "moderate_tumor_enrichment",
      TRUE ~ "mixed_origin"
    ),
    combined_audit_tier = case_when(
      CNV_evidence_tier == "strong_CNV_support" &
        tumor_origin_evidence == "strong_tumor_enrichment" ~
        "Tier_A_CNV_plus_origin",
      CNV_evidence_tier %in% c(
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
  tumor_cnv,
  file.path(TABLE_DIR, "M1E_A_tumor_epithelial_combined_CNV_origin_audit.csv")
)

# Cluster-level overview across patients
cluster_overview <- tumor_cnv %>%
  group_by(
    broad_cluster,
    provisional_celltype
  ) %>%
  summarise(
    n_patients_tested = n_distinct(patient_id),
    n_cells_tested = sum(n_tested),
    median_aneuploid_fraction =
      median(aneuploid_fraction, na.rm = TRUE),
    max_aneuploid_fraction =
      max(aneuploid_fraction, na.rm = TRUE),
    n_Tier_A = sum(combined_audit_tier == "Tier_A_CNV_plus_origin"),
    n_Tier_B = sum(combined_audit_tier == "Tier_B_probable"),
    .groups = "drop"
  )

data.table::fwrite(
  cluster_overview,
  file.path(TABLE_DIR, "M1E_A_cluster_level_CNV_overview.csv")
)

# ------------------------------------------------------------
# 8. Figures
# ------------------------------------------------------------
# 8A. Sampled target cells on the existing Harmony UMAP
plot_pred <- target_pred %>%
  select(
    cell_id,
    patient_id,
    tissue,
    broad_cluster,
    provisional_celltype,
    copykat_call
  ) %>%
  inner_join(
    umap_df,
    by = "cell_id"
  )

umap_x <- colnames(umap_df)[1]
umap_y <- colnames(umap_df)[2]

p_umap <- ggplot(
  plot_pred,
  aes(
    x = .data[[umap_x]],
    y = .data[[umap_y]],
    shape = copykat_call
  )
) +
  geom_point(
    aes(alpha = copykat_call),
    size = 0.8
  ) +
  facet_wrap(~ patient_id, nrow = 1) +
  scale_alpha_manual(
    values = c(
      aneuploid = 0.9,
      diploid = 0.45,
      not_defined = 0.25
    ),
    drop = FALSE
  ) +
  labs(
    title = "Patient-wise CopyKAT audit of hepatocyte/epithelial states",
    subtitle = "Stratified sampled cells; CNV evidence only",
    x = "Harmony UMAP 1",
    y = "Harmony UMAP 2",
    shape = "CopyKAT",
    alpha = "CopyKAT"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

ggsave(
  file.path(PLOT_DIR, "M1E_A_CopyKAT_sampled_epithelial_UMAP.png"),
  p_umap,
  width = 16,
  height = 5.2,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1E_A_CopyKAT_sampled_epithelial_UMAP.pdf"),
  p_umap,
  width = 16,
  height = 5.2,
  bg = "white"
)

# 8B. CNV fraction heatmap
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
    size = 2.8
  ) +
  labs(
    title = "CopyKAT aneuploid fraction by patient, tissue and broad cluster",
    subtitle = "Numbers shown when at least 30 cells were tested",
    x = "Broad cluster",
    y = NULL,
    fill = "Aneuploid\nfraction"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 0)
  )

ggsave(
  file.path(PLOT_DIR, "M1E_A_CopyKAT_CNV_fraction_heatmap.png"),
  p_heat,
  width = 11,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1E_A_CopyKAT_CNV_fraction_heatmap.pdf"),
  p_heat,
  width = 11,
  height = 6.5,
  bg = "white"
)

# 8C. Known-normal reference QC
p_ref <- ggplot(
  ref_qc,
  aes(
    x = patient_id,
    y = reference_diploid_fraction
  )
) +
  geom_col(width = 0.7) +
  geom_hline(
    yintercept = 0.80,
    linetype = 2
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.1f%%",
        100 * reference_diploid_fraction
      )
    ),
    vjust = -0.3,
    size = 3.5
  ) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "Known-normal CopyKAT reference QC",
    subtitle = "Dashed line = prespecified 80% diploid QC threshold",
    x = NULL,
    y = "Diploid fraction"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(PLOT_DIR, "M1E_A_known_normal_reference_QC.png"),
  p_ref,
  width = 7.5,
  height = 5,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1E_A_known_normal_reference_QC.pdf"),
  p_ref,
  width = 7.5,
  height = 5,
  bg = "white"
)

# 8D. Tumor epithelial combined CNV/origin audit
p_audit <- ggplot(
  tumor_cnv,
  aes(
    x = tumor_fraction_full,
    y = aneuploid_fraction,
    shape = patient_id
  )
) +
  geom_point(
    aes(size = n_tested),
    alpha = 0.8
  ) +
  geom_vline(
    xintercept = c(0.60, 0.80),
    linetype = 2
  ) +
  geom_hline(
    yintercept = c(0.30, 0.60),
    linetype = 2
  ) +
  geom_text(
    aes(label = broad_cluster),
    nudge_y = 0.035,
    size = 3,
    check_overlap = TRUE
  ) +
  coord_cartesian(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +
  labs(
    title = "Tumor-origin and CNV evidence for hepatocyte/epithelial states",
    subtitle = "Cluster numbers label each patient-specific state",
    x = "Tumor fraction in full patient-cluster population",
    y = "CopyKAT aneuploid fraction in sampled tumor cells",
    size = "Cells tested",
    shape = "Patient"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(PLOT_DIR, "M1E_A_CNV_vs_tumor_origin_audit.png"),
  p_audit,
  width = 9,
  height = 7,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1E_A_CNV_vs_tumor_origin_audit.pdf"),
  p_audit,
  width = 9,
  height = 7,
  bg = "white"
)

# ------------------------------------------------------------
# 9. Report
# ------------------------------------------------------------
writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M1E_A_sessionInfo.txt")
)

n_pass <- sum(
  run_status$status %in% c(
    "PASS",
    "PASS_prediction_recovered_after_error",
    "reused_existing_prediction"
  )
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M1E-A REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Patients with usable CopyKAT predictions: ", n_pass, "/5"),
  paste0("CopyKAT version: ", as.character(utils::packageVersion("copykat"))),
  "",
  "INTERPRETATION RULE:",
  "This is a sampled, patient-wise CNV audit.",
  "Aneuploid epithelial cells provide malignancy evidence.",
  "Diploid tumor epithelial cells are not automatically benign.",
  "Final malignant-cell labeling will be decided only after review of CNV + tumor origin + marker identity.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M1E_A_CopyKAT_run_status.csv",
  "2) 01_tables/M1E_A_known_normal_reference_QC.csv",
  "3) 01_tables/M1E_A_CNV_summary_patient_tissue_cluster.csv",
  "4) 01_tables/M1E_A_tumor_epithelial_combined_CNV_origin_audit.csv",
  "5) 01_tables/M1E_A_cluster_level_CNV_overview.csv",
  "6) 02_plots/M1E_A_CopyKAT_CNV_fraction_heatmap.png",
  "7) 02_plots/M1E_A_CNV_vs_tumor_origin_audit.png",
  "8) 02_plots/M1E_A_known_normal_reference_QC.png",
  "",
  "If one patient failed but step-9 prediction.txt exists, the script attempts automatic recovery."
)

writeLines(
  report,
  file.path(OUT_DIR, "M1E_A_REPORT.txt")
)

cat("\n============================================================\n")
cat("M1E-A COMPLETE\n")
cat("============================================================\n")
cat("Usable CopyKAT patients:", n_pass, "/5\n")
cat("Output:", OUT_DIR, "\n")
cat("End:", as.character(Sys.time()), "\n")
