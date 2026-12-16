# ============================================================
# VASCAPE-HCC
# M2B — Purified endothelial atlas + robust paired remodeling
#
# MOTIVATION
# M2A identified two obvious non-endothelial contaminant states:
#   EC_state 5 = T/NK-like (CCL5/NKG7/PTPRC/TRAC)
#   EC_state 9 = neutrophil-like (S100A8/A9/FCGR3B/CSF3R)
#
# M2B therefore:
#   1) excludes only these clearly non-endothelial states;
#   2) freezes conservative biological labels for the remaining states;
#   3) recalculates paired Tumor-Adjacent state remodeling;
#   4) performs a strict sensitivity analysis excluding patient-pairs
#      with <30 purified endothelial cells in either tissue;
#   5) rebuilds sample-pseudobulk paired Tumor-vs-Adjacent DE;
#   6) rebuilds Tumor x MVI interaction DE on the purified compartment;
#   7) exports a contamination-aware tumor endothelial remodeling
#      candidate signature for later external validation.
#
# MVI is NOT used to define or annotate endothelial states.
#
# INPUT
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#   GSE242889_M2A_endothelial_state_atlas.rds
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
  "12_M2A_Endothelial_Remodeling",
  "03_RDS",
  "GSE242889_M2A_endothelial_state_atlas.rds"
)

OUT_DIR <- file.path(
  M1_DIR,
  "13_M2B_Endothelial_Purification"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M2B_console_log.txt")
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
log_msg("VASCAPE-HCC M2B — PURIFIED ENDOTHELIAL REMODELING")
log_msg("============================================================")
log_msg("Start: ", as.character(Sys.time()))

# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------
cran_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table",
  "dplyr", "tidyr", "ggplot2", "patchwork"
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

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org"
  )
}

if (!requireNamespace("edgeR", quietly = TRUE)) {
  BiocManager::install(
    "edgeR",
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
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(edgeR)
})

# ------------------------------------------------------------
# 1. Load M2A endothelial atlas
# ------------------------------------------------------------
if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS)
}

obj_all <- readRDS(INPUT_RDS)
DefaultAssay(obj_all) <- "RNA"

required_meta <- c(
  "sample", "patient_id", "tissue", "MVI", "EC_state"
)

missing_meta <- setdiff(
  required_meta,
  colnames(obj_all@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "Missing metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}

if (utils::packageVersion("SeuratObject") >= "5.0.0") {

  count_layers <- SeuratObject::Layers(
    obj_all[["RNA"]],
    search = "^counts"
  )

  if (length(count_layers) > 1) {
    obj_all <- SeuratObject::JoinLayers(
      obj_all,
      assay = "RNA"
    )
  }
}

obj_all$patient_id <- factor(
  as.character(obj_all$patient_id),
  levels = paste0("P", 1:5)
)

obj_all$tissue <- factor(
  as.character(obj_all$tissue),
  levels = c("Adjacent", "Tumor")
)

obj_all$MVI <- factor(
  as.character(obj_all$MVI),
  levels = c("MVI-", "MVI+")
)

obj_all$EC_state <- as.character(
  obj_all$EC_state
)

log_msg(
  "Loaded M2A endothelial atlas: ",
  ncol(obj_all), " cells."
)

# ------------------------------------------------------------
# 2. Lock exclusion of obvious non-endothelial states
# ------------------------------------------------------------
EXCLUDED_STATES <- c("5", "9")

exclusion_key <- data.frame(
  EC_state = c("5", "9"),
  exclusion_reason = c(
    "T_NK_like_contamination_CCL5_NKG7_PTPRC_TRAC",
    "Neutrophil_like_contamination_S100A8_S100A9_FCGR3B_CSF3R"
  ),
  stringsAsFactors = FALSE
)

fwrite(
  exclusion_key,
  file.path(TABLE_DIR, "M2B_LOCKED_excluded_states.csv")
)

excluded_cells <- colnames(obj_all)[
  obj_all$EC_state %in% EXCLUDED_STATES
]

writeLines(
  excluded_cells,
  file.path(TABLE_DIR, "M2B_excluded_cell_ids.txt")
)

obj <- subset(
  obj_all,
  cells = setdiff(
    colnames(obj_all),
    excluded_cells
  )
)

log_msg(
  "Purified endothelial atlas: ",
  ncol(obj), " cells retained; ",
  length(excluded_cells), " contaminant-state cells excluded."
)

# ------------------------------------------------------------
# 3. Freeze conservative biological labels
# ------------------------------------------------------------
annotation_key <- data.frame(
  EC_state = c(
    "0","1","2","3","4","6","7","8","10","11"
  ),
  EC_label = c(
    "PLVAP_ESM1_fenestrated_TEC",
    "CLEC4G_FCN2_homeostatic_LSEC",
    "CLEC4G_FCN3_remodeled_LSEC",
    "MGP_AQP1_periportal_LSEC",
    "GJA5_EFNB2_arterial_EC",
    "RSPO3_ACKR1_venous_EC",
    "MKI67_TOP2A_cycling_EC",
    "CTGF_FN1_remodeling_EC",
    "PROX1_CCL21_lymphatic_EC",
    "CXCL10_CXCL11_inflamed_LSEC"
  ),
  annotation_confidence = c(
    "high","high","moderate","high","high",
    "high","high","moderate","high","high"
  ),
  stringsAsFactors = FALSE
)

fwrite(
  annotation_key,
  file.path(TABLE_DIR, "M2B_LOCKED_endothelial_annotation_key.csv")
)

label_lookup <- setNames(
  annotation_key$EC_label,
  annotation_key$EC_state
)

obj$EC_label <- unname(
  label_lookup[
    as.character(obj$EC_state)
  ]
)

if (anyNA(obj$EC_label)) {
  bad <- unique(
    as.character(obj$EC_state)[
      is.na(obj$EC_label)
    ]
  )
  stop(
    "Unmapped purified EC_state(s): ",
    paste(bad, collapse = ", ")
  )
}

Idents(obj) <- "EC_label"

# ------------------------------------------------------------
# 4. Helper for RNA layers
# ------------------------------------------------------------
get_rna_layer <- function(sobj, layer_name) {

  if (utils::packageVersion("SeuratObject") >= "5.0.0") {

    lays <- SeuratObject::Layers(
      sobj[["RNA"]],
      search = paste0("^", layer_name, "$")
    )

    if (length(lays) == 0) {
      lays <- SeuratObject::Layers(
        sobj[["RNA"]],
        search = paste0("^", layer_name)
      )
    }

    if (length(lays) < 1) {
      stop("RNA layer not found: ", layer_name)
    }

    SeuratObject::LayerData(
      sobj,
      assay = "RNA",
      layer = lays[1]
    )

  } else {

    SeuratObject::GetAssayData(
      sobj,
      assay = "RNA",
      slot = layer_name
    )
  }
}

# ------------------------------------------------------------
# 5. Purified sample QC and state composition
# ------------------------------------------------------------
md <- obj@meta.data
md$cell_id <- rownames(md)

sample_qc <- md %>%
  transmute(
    sample = as.character(sample),
    patient_id = as.character(patient_id),
    tissue = as.character(tissue),
    MVI = as.character(MVI)
  ) %>%
  count(
    patient_id, sample, tissue, MVI,
    name = "n_purified_endothelial_cells"
  ) %>%
  arrange(patient_id, tissue)

sample_qc$PB_QC <- ifelse(
  sample_qc$n_purified_endothelial_cells >= 30,
  "PASS_30plus",
  "REVIEW_lt30"
)

fwrite(
  sample_qc,
  file.path(TABLE_DIR, "M2B_purified_endothelial_sample_QC.csv")
)

state_counts <- md %>%
  transmute(
    patient_id = as.character(patient_id),
    sample = as.character(sample),
    tissue = as.character(tissue),
    MVI = as.character(MVI),
    EC_state = as.character(EC_state),
    EC_label = as.character(EC_label)
  ) %>%
  count(
    patient_id, sample, tissue, MVI,
    EC_state, EC_label,
    name = "n_cells"
  )

sample_total <- md %>%
  transmute(
    patient_id = as.character(patient_id),
    sample = as.character(sample),
    tissue = as.character(tissue),
    MVI = as.character(MVI)
  ) %>%
  count(
    patient_id, sample, tissue, MVI,
    name = "n_purified_endothelial_total"
  )

sample_meta <- unique(
  md[, c(
    "patient_id","sample","tissue","MVI"
  )]
)

sample_meta$patient_id <- as.character(sample_meta$patient_id)
sample_meta$sample <- as.character(sample_meta$sample)
sample_meta$tissue <- as.character(sample_meta$tissue)
sample_meta$MVI <- as.character(sample_meta$MVI)

state_key <- annotation_key[
  ,
  c("EC_state","EC_label")
]

complete_grid <- tidyr::expand_grid(
  sample = unique(sample_meta$sample),
  EC_state = annotation_key$EC_state
) %>%
  left_join(
    sample_meta,
    by = "sample"
  ) %>%
  left_join(
    state_key,
    by = "EC_state"
  ) %>%
  left_join(
    state_counts,
    by = c(
      "patient_id","sample","tissue","MVI",
      "EC_state","EC_label"
    )
  ) %>%
  mutate(
    n_cells = ifelse(
      is.na(n_cells), 0, n_cells
    )
  ) %>%
  left_join(
    sample_total,
    by = c(
      "patient_id","sample","tissue","MVI"
    )
  ) %>%
  mutate(
    fraction_within_purified_endothelium =
      n_cells / pmax(
        n_purified_endothelial_total,
        1
      )
  )

fwrite(
  complete_grid,
  file.path(TABLE_DIR, "M2B_purified_state_counts_fractions_by_sample.csv")
)

# ------------------------------------------------------------
# 6. Paired state-remodeling analyses
# ------------------------------------------------------------
wide_frac <- complete_grid %>%
  select(
    patient_id, MVI, tissue,
    EC_state, EC_label,
    fraction_within_purified_endothelium
  ) %>%
  tidyr::pivot_wider(
    names_from = tissue,
    values_from = fraction_within_purified_endothelium,
    values_fill = 0
  ) %>%
  mutate(
    delta_fraction = Tumor - Adjacent
  )

fwrite(
  wide_frac,
  file.path(TABLE_DIR, "M2B_paired_state_delta_all5.csv")
)

pairwise_auc <- function(pos, neg) {

  comp <- outer(
    pos,
    neg,
    FUN = function(a, b) {
      ifelse(
        a > b, 1,
        ifelse(a == b, 0.5, 0)
      )
    }
  )

  mean(comp)
}

exact_permutation_p <- function(values, labels) {

  n <- length(values)
  n_pos <- sum(labels == "MVI+")

  obs <- mean(values[labels == "MVI+"]) -
    mean(values[labels == "MVI-"])

  combs <- combn(
    seq_len(n),
    n_pos
  )

  perm_delta <- apply(
    combs,
    2,
    function(idx) {
      mean(values[idx]) -
        mean(values[-idx])
    }
  )

  mean(
    abs(perm_delta) >= abs(obs) - 1e-12
  )
}

state_assoc_function <- function(d) {

  labels <- d$MVI
  values <- d$delta_fraction

  pos <- values[labels == "MVI+"]
  neg <- values[labels == "MVI-"]

  data.frame(
    mean_delta_MVI_pos = mean(pos),
    mean_delta_MVI_neg = mean(neg),
    delta_delta = mean(pos) - mean(neg),
    pairwise_AUC = pairwise_auc(pos, neg),
    exact_permutation_p = exact_permutation_p(
      values,
      labels
    ),
    stringsAsFactors = FALSE
  )
}

state_assoc_all5 <- do.call(
  rbind,
  lapply(
    annotation_key$EC_state,
    function(st) {

      d <- wide_frac[
        wide_frac$EC_state == st,
        ,
        drop = FALSE
      ]

      out <- state_assoc_function(d)

      cbind(
        data.frame(
          EC_state = st,
          EC_label = unique(d$EC_label),
          n_patients = nrow(d),
          analysis = "all5_descriptive",
          stringsAsFactors = FALSE
        ),
        out
      )
    }
  )
)

state_assoc_all5 <- state_assoc_all5[
  order(
    -abs(state_assoc_all5$delta_delta)
  ),
  ,
  drop = FALSE
]

fwrite(
  state_assoc_all5,
  file.path(TABLE_DIR, "M2B_state_MVI_remodeling_all5_descriptive.csv")
)

# Strict complete-pair state analysis.
strict_patients <- sample_qc %>%
  group_by(patient_id) %>%
  summarise(
    n_tissues_pass = sum(
      n_purified_endothelial_cells >= 30
    ),
    .groups = "drop"
  ) %>%
  filter(
    n_tissues_pass == 2
  ) %>%
  pull(patient_id)

wide_strict <- wide_frac %>%
  filter(
    patient_id %in% strict_patients
  )

fwrite(
  data.frame(
    strict_patient = strict_patients
  ),
  file.path(TABLE_DIR, "M2B_strict_complete_pairs.csv")
)

if (length(strict_patients) >= 4) {

  state_assoc_strict <- do.call(
    rbind,
    lapply(
      annotation_key$EC_state,
      function(st) {

        d <- wide_strict[
          wide_strict$EC_state == st,
          ,
          drop = FALSE
        ]

        out <- state_assoc_function(d)

        cbind(
          data.frame(
            EC_state = st,
            EC_label = unique(d$EC_label),
            n_patients = nrow(d),
            analysis = "strict_30plus_cells_each_tissue",
            stringsAsFactors = FALSE
          ),
          out
        )
      }
    )
  )

  state_assoc_strict <- state_assoc_strict[
    order(
      -abs(state_assoc_strict$delta_delta)
    ),
    ,
    drop = FALSE
  ]

  fwrite(
    state_assoc_strict,
    file.path(TABLE_DIR, "M2B_state_MVI_remodeling_strict_pairs.csv")
  )

} else {

  state_assoc_strict <- NULL

  writeLines(
    "Strict state analysis not run: fewer than 4 complete pairs.",
    file.path(TABLE_DIR, "M2B_strict_state_analysis_NOT_RUN.txt")
  )
}

# ------------------------------------------------------------
# 7. Tissue-enrichment summary independent of MVI
# ------------------------------------------------------------
state_tissue_summary <- wide_frac %>%
  group_by(
    EC_state,
    EC_label
  ) %>%
  summarise(
    mean_adjacent_fraction = mean(Adjacent),
    mean_tumor_fraction = mean(Tumor),
    mean_Tumor_minus_Adjacent = mean(delta_fraction),
    n_patients_tumor_gt_adjacent = sum(
      delta_fraction > 0
    ),
    n_patients_adjacent_gt_tumor = sum(
      delta_fraction < 0
    ),
    .groups = "drop"
  ) %>%
  mutate(
    remodeling_direction = case_when(
      n_patients_tumor_gt_adjacent >= 4 &
        mean_Tumor_minus_Adjacent > 0 ~
        "recurrently_tumor_enriched",
      n_patients_adjacent_gt_tumor >= 4 &
        mean_Tumor_minus_Adjacent < 0 ~
        "recurrently_adjacent_enriched",
      TRUE ~
        "heterogeneous"
    )
  ) %>%
  arrange(
    desc(mean_Tumor_minus_Adjacent)
  )

fwrite(
  state_tissue_summary,
  file.path(TABLE_DIR, "M2B_state_tissue_remodeling_summary.csv")
)

# ------------------------------------------------------------
# 8. Pseudobulk purified ECs per sample
# ------------------------------------------------------------
counts <- get_rna_layer(
  obj,
  "counts"
)

sample_factor <- factor(
  as.character(obj$sample),
  levels = sort(
    unique(
      as.character(obj$sample)
    )
  )
)

pb_design <- Matrix::sparse.model.matrix(
  ~ 0 + sample_factor
)

colnames(pb_design) <- levels(sample_factor)

pb_counts <- counts %*% pb_design
pb_counts <- round(pb_counts)

pb_meta <- sample_meta[
  match(
    colnames(pb_counts),
    sample_meta$sample
  ),
  ,
  drop = FALSE
]

pb_meta$n_purified_endothelial_cells <-
  sample_qc$n_purified_endothelial_cells[
    match(
      pb_meta$sample,
      sample_qc$sample
    )
  ]

pb_meta$PB_QC <- sample_qc$PB_QC[
  match(
    pb_meta$sample,
    sample_qc$sample
  )
]

fwrite(
  pb_meta,
  file.path(TABLE_DIR, "M2B_purified_endothelial_pseudobulk_metadata.csv")
)

# ------------------------------------------------------------
# 9. Gene detection audit across purified ECs
# ------------------------------------------------------------
data_mat <- get_rna_layer(
  obj,
  "data"
)

DETECTION_THRESHOLD <- 0.10

patient_detection <- matrix(
  0,
  nrow = nrow(data_mat),
  ncol = 5,
  dimnames = list(
    rownames(data_mat),
    paste0("P", 1:5)
  )
)

for (p in paste0("P", 1:5)) {

  cells_p <- colnames(obj)[
    as.character(obj$patient_id) == p
  ]

  patient_detection[, p] <-
    Matrix::rowMeans(
      data_mat[
        ,
        cells_p,
        drop = FALSE
      ] > 0
    )
}

n_patients_detected_10pct <- rowSums(
  patient_detection >= DETECTION_THRESHOLD
)

gene_detection_df <- data.frame(
  gene = rownames(data_mat),
  n_patients_detected_10pct =
    n_patients_detected_10pct,
  stringsAsFactors = FALSE
)

fwrite(
  gene_detection_df,
  file.path(TABLE_DIR, "M2B_gene_detection_across_patients.csv")
)

# ------------------------------------------------------------
# 10. Strict paired Tumor-vs-Adjacent DE
# ------------------------------------------------------------
MIN_CELLS_PB <- 30L

eligible_patients <- strict_patients

paired_de <- NULL
interaction_de <- NULL

if (length(eligible_patients) >= 4) {

  keep_samples <- pb_meta$patient_id %in%
    eligible_patients

  counts_use <- pb_counts[
    ,
    keep_samples,
    drop = FALSE
  ]

  meta_use <- pb_meta[
    keep_samples,
    ,
    drop = FALSE
  ]

  meta_use <- meta_use[
    match(
      colnames(counts_use),
      meta_use$sample
    ),
    ,
    drop = FALSE
  ]

  meta_use$patient_id <- factor(
    meta_use$patient_id
  )

  meta_use$is_tumor <- as.integer(
    meta_use$tissue == "Tumor"
  )

  meta_use$is_mvi_pos <- as.integer(
    meta_use$MVI == "MVI+"
  )

  meta_use$tumor_x_mvi <-
    meta_use$is_tumor *
    meta_use$is_mvi_pos

  # ----- paired Tumor vs Adjacent -----
  design_pair <- model.matrix(
    ~ patient_id + is_tumor,
    data = meta_use
  )

  y_pair <- edgeR::DGEList(
    counts = counts_use
  )

  keep_gene_pair <- edgeR::filterByExpr(
    y_pair,
    design = design_pair
  )

  y_pair <- y_pair[
    keep_gene_pair,
    ,
    keep.lib.sizes = FALSE
  ]

  y_pair <- edgeR::normLibSizes(
    y_pair
  )

  y_pair <- edgeR::estimateDisp(
    y_pair,
    design_pair,
    robust = TRUE
  )

  fit_pair <- edgeR::glmQLFit(
    y_pair,
    design_pair,
    robust = TRUE
  )

  qlf_pair <- edgeR::glmQLFTest(
    fit_pair,
    coef = which(
      colnames(design_pair) == "is_tumor"
    )
  )

  paired_de <- edgeR::topTags(
    qlf_pair,
    n = Inf,
    sort.by = "PValue"
  )$table

  paired_de$gene <- rownames(paired_de)
  rownames(paired_de) <- NULL

  paired_de <- left_join(
    paired_de,
    gene_detection_df,
    by = "gene"
  )

  # ----- Tumor x MVI interaction -----
  design_int <- model.matrix(
    ~ patient_id + is_tumor + tumor_x_mvi,
    data = meta_use
  )

  if (qr(design_int)$rank == ncol(design_int)) {

    y_int <- edgeR::DGEList(
      counts = counts_use
    )

    keep_gene_int <- edgeR::filterByExpr(
      y_int,
      design = design_int
    )

    y_int <- y_int[
      keep_gene_int,
      ,
      keep.lib.sizes = FALSE
    ]

    y_int <- edgeR::normLibSizes(
      y_int
    )

    y_int <- edgeR::estimateDisp(
      y_int,
      design_int,
      robust = TRUE
    )

    fit_int <- edgeR::glmQLFit(
      y_int,
      design_int,
      robust = TRUE
    )

    qlf_int <- edgeR::glmQLFTest(
      fit_int,
      coef = which(
        colnames(design_int) == "tumor_x_mvi"
      )
    )

    interaction_de <- edgeR::topTags(
      qlf_int,
      n = Inf,
      sort.by = "PValue"
    )$table

    interaction_de$gene <- rownames(
      interaction_de
    )
    rownames(interaction_de) <- NULL

    interaction_de <- left_join(
      interaction_de,
      gene_detection_df,
      by = "gene"
    )
  }

} else {

  stop(
    "Fewer than 4 complete purified EC pairs >=30 cells/tissue."
  )
}

# ------------------------------------------------------------
# 11. Contamination-aware gene flags
# ------------------------------------------------------------
IMMUNE_GENES <- unique(c(
  "PTPRC","CD3D","CD3E","TRAC","TRBC1","TRBC2",
  "NKG7","GNLY","CCL5","CCL4","LST1","TYROBP",
  "FCGR3B","S100A8","S100A9","S100A12","CSF3R",
  "C1QA","C1QB","C1QC","MS4A7","AIF1","CD79A",
  "CD79B","MS4A1","IGHM","IGKC","ITGB2"
))

HEPATOCYTE_GENES <- unique(c(
  "ALB","APOA1","APOA2","APOC3","TTR",
  "CYP2E1","CYP3A4","ASGR1","ASGR2",
  "HAMP","F2","FABP1","SERPINA1"
))

TECHNICAL_GENES_PATTERN <- "^MT-|^RP[SL]|^HBA[12]$|^HBB$|^HBD$"

add_gene_flags <- function(df) {

df$immune_contamination_flag <-
    df$gene %in% IMMUNE_GENES

  df$hepatocyte_ambient_flag <-
    df$gene %in% HEPATOCYTE_GENES

  df$technical_flag <-
    grepl(
      TECHNICAL_GENES_PATTERN,
      df$gene
    ) |
    df$gene %in% c("MALAT1")

  df
}

paired_de <- add_gene_flags(
  paired_de
)

if (!is.null(interaction_de)) {
  interaction_de <- add_gene_flags(
    interaction_de
  )
}

fwrite(
  paired_de,
  file.path(TABLE_DIR, "M2B_edgeR_paired_Tumor_vs_Adjacent_DE_PURIFIED.csv")
)

if (!is.null(interaction_de)) {
  fwrite(
    interaction_de,
    file.path(TABLE_DIR, "M2B_edgeR_TumorX_MVI_interaction_DE_PURIFIED.csv")
  )
}

# ------------------------------------------------------------
# 12. Candidate remodeling signatures for external validation
# ------------------------------------------------------------
signature_candidates <- paired_de %>%
  filter(
    FDR <= 0.05,
    abs(logFC) >= 1,
    n_patients_detected_10pct >= 2,
    !immune_contamination_flag,
    !hepatocyte_ambient_flag,
    !technical_flag
  ) %>%
  mutate(
    signature_direction = ifelse(
      logFC > 0,
      "Tumor_endothelial_up",
      "Adjacent_homeostatic_up"
    )
  ) %>%
  arrange(
    FDR,
    desc(abs(logFC))
  )

fwrite(
  signature_candidates,
  file.path(TABLE_DIR, "M2B_candidate_endothelial_remodeling_signature.csv")
)

writeLines(
  signature_candidates$gene[
    signature_candidates$signature_direction ==
      "Tumor_endothelial_up"
  ],
  file.path(TABLE_DIR, "M2B_signature_Tumor_endothelial_UP.txt")
)

writeLines(
  signature_candidates$gene[
    signature_candidates$signature_direction ==
      "Adjacent_homeostatic_up"
  ],
  file.path(TABLE_DIR, "M2B_signature_Adjacent_homeostatic_UP.txt")
)

log_msg(
  "Candidate paired remodeling signature genes: ",
  nrow(signature_candidates),
  " total; ",
  sum(
    signature_candidates$signature_direction ==
      "Tumor_endothelial_up"
  ),
  " tumor-up; ",
  sum(
    signature_candidates$signature_direction ==
      "Adjacent_homeostatic_up"
  ),
  " adjacent-up."
)

# ------------------------------------------------------------
# 13. Compact publication-style audit figure
# ------------------------------------------------------------
label_levels <- annotation_key$EC_label

obj$EC_label <- factor(
  as.character(obj$EC_label),
  levels = label_levels
)

p_umap <- DimPlot(
  obj,
  reduction = "umap.endothelial",
  group.by = "EC_label",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  NoLegend() +
  labs(
    title = "a  Purified endothelial atlas"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(face = "bold")
  )

p_tissue <- DimPlot(
  obj,
  reduction = "umap.endothelial",
  group.by = "tissue",
  raster = TRUE
) +
  labs(
    title = "b  Tissue origin"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

# State paired-shift heatmap
plot_delta <- wide_frac
plot_delta$patient_id <- factor(
  plot_delta$patient_id,
  levels = paste0("P", 1:5)
)
plot_delta$EC_label <- factor(
  plot_delta$EC_label,
  levels = label_levels
)

p_delta <- ggplot(
  plot_delta,
  aes(
    x = EC_label,
    y = patient_id,
    fill = delta_fraction
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        delta_fraction
      )
    ),
    size = 2.0
  ) +
  labs(
    title = "c  Paired Tumor - Adjacent state shift",
    x = NULL,
    y = NULL,
    fill = "Δ fraction"
  ) +
  theme_bw(base_size = 7.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 6.2
    ),
    plot.title = element_text(face = "bold")
  )

# Recurrent tissue enrichment
p_tissue_effect <- ggplot(
  state_tissue_summary,
  aes(
    x = mean_Tumor_minus_Adjacent,
    y = reorder(
      EC_label,
      mean_Tumor_minus_Adjacent
    )
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = mean_Tumor_minus_Adjacent,
      yend = reorder(
        EC_label,
        mean_Tumor_minus_Adjacent
      )
    )
  ) +
  geom_point(
    aes(
      size = pmax(
        n_patients_tumor_gt_adjacent,
        n_patients_adjacent_gt_tumor
      )
    )
  ) +
  labs(
    title = "d  Recurrent tissue remodeling",
    x = "Mean Tumor - Adjacent fraction",
    y = NULL,
    size = "Patients\nsame direction"
  ) +
  theme_bw(base_size = 7.5) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# Paired Tumor-vs-Adjacent DE volcano
pair_plot <- paired_de[
  is.finite(paired_de$logFC) &
    is.finite(paired_de$PValue),
  ,
  drop = FALSE
]

pair_plot$plot_logFC <- pmax(
  pmin(pair_plot$logFC, 5),
  -5
)

p_pair_de <- ggplot(
  pair_plot,
  aes(
    x = plot_logFC,
    y = -log10(
      pmax(PValue, 1e-300)
    )
  )
) +
  geom_point(
    alpha = 0.35,
    size = 0.7
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = 2
  ) +
  labs(
    title = "e  Purified paired EC remodeling",
    subtitle = "edgeR: patient + Tumor",
    x = "Tumor vs Adjacent log2FC",
    y = "-log10(P)"
  ) +
  theme_bw(base_size = 7.5) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 6.5)
  )

# Purified interaction volcano
int_plot <- interaction_de[
  is.finite(interaction_de$logFC) &
    is.finite(interaction_de$PValue),
  ,
  drop = FALSE
]

int_plot$plot_logFC <- pmax(
  pmin(int_plot$logFC, 5),
  -5
)

p_int <- ggplot(
  int_plot,
  aes(
    x = plot_logFC,
    y = -log10(
      pmax(PValue, 1e-300)
    )
  )
) +
  geom_point(
    alpha = 0.35,
    size = 0.7
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = 2
  ) +
  labs(
    title = "f  Purified Tumor × MVI interaction",
    subtitle = paste0(
      "Strict pairs: ",
      paste(
        eligible_patients,
        collapse = ","
      )
    ),
    x = "Interaction log2FC",
    y = "-log10(P)"
  ) +
  theme_bw(base_size = 7.5) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 6.5)
  )

compact <- (
  p_umap | p_tissue | p_delta
) / (
  p_tissue_effect | p_pair_de | p_int
) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M2B | Purified endothelial remodeling"
  )

ggsave(
  file.path(PLOT_DIR, "M2B_compact_purified_endothelial_panel.png"),
  compact,
  width = 13.2,
  height = 7.8,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M2B_compact_purified_endothelial_panel.pdf"),
  compact,
  width = 13.2,
  height = 7.8,
  bg = "white"
)

# ------------------------------------------------------------
# 14. Save RDS + report
# ------------------------------------------------------------
saveRDS(
  obj,
  file.path(
    RDS_DIR,
    "GSE242889_M2B_purified_endothelial_atlas.rds"
  ),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M2B_sessionInfo.txt")
)

n_pair_sig <- sum(
  paired_de$FDR <= 0.05,
  na.rm = TRUE
)

n_int_sig <- sum(
  interaction_de$FDR <= 0.05,
  na.rm = TRUE
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M2B REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("M2A cells: ", ncol(obj_all)),
  paste0("Purified EC cells retained: ", ncol(obj)),
  paste0("Excluded contaminant cells: ", length(excluded_cells)),
  paste0(
    "Strict complete pairs >=30 cells/tissue: ",
    paste(eligible_patients, collapse = ",")
  ),
  paste0(
    "Paired Tumor-vs-Adjacent genes FDR<=0.05: ",
    n_pair_sig
  ),
  paste0(
    "Tumor x MVI genes FDR<=0.05: ",
    n_int_sig
  ),
  paste0(
    "Candidate external-validation signature genes: ",
    nrow(signature_candidates)
  ),
  "",
  "LOCKED EXCLUSIONS:",
  "EC_state 5 = T/NK-like contamination.",
  "EC_state 9 = neutrophil-like contamination.",
  "",
  "INTERPRETATION:",
  "Paired Tumor-vs-Adjacent remodeling is the primary discovery axis.",
  "Tumor x MVI interaction remains exploratory because P2 tumor EC count is <30,",
  "leaving only four strict complete pairs.",
  "",
  "NEXT:",
  "If the purified paired signature is coherent, validate the frozen",
  "Tumor-endothelial-up / Adjacent-homeostatic-up signatures in",
  "TCGA-LIHC vascular invasion (Micro vs None) and spatial datasets.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M2B_LOCKED_endothelial_annotation_key.csv",
  "2) 01_tables/M2B_purified_endothelial_sample_QC.csv",
  "3) 01_tables/M2B_state_tissue_remodeling_summary.csv",
  "4) 01_tables/M2B_state_MVI_remodeling_all5_descriptive.csv",
  "5) 01_tables/M2B_state_MVI_remodeling_strict_pairs.csv",
  "6) 01_tables/M2B_edgeR_paired_Tumor_vs_Adjacent_DE_PURIFIED.csv",
  "7) 01_tables/M2B_edgeR_TumorX_MVI_interaction_DE_PURIFIED.csv",
  "8) 01_tables/M2B_candidate_endothelial_remodeling_signature.csv",
  "9) 02_plots/M2B_compact_purified_endothelial_panel.png"
)

writeLines(
  report,
  file.path(OUT_DIR, "M2B_REPORT.txt")
)

log_msg("============================================================")
log_msg("M2B COMPLETE")
log_msg("Purified cells: ", ncol(obj))
log_msg(
  "Strict pairs: ",
  paste(eligible_patients, collapse = ",")
)
log_msg(
  "Paired DE FDR<=0.05: ",
  n_pair_sig
)
log_msg(
  "Interaction DE FDR<=0.05: ",
  n_int_sig
)
log_msg(
  "Candidate signature genes: ",
  nrow(signature_candidates)
)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M2B COMPLETE\n")
cat("============================================================\n")
cat("Purified endothelial cells:", ncol(obj), "\n")
cat(
  "Strict complete pairs:",
  paste(eligible_patients, collapse = ","),
  "\n"
)
cat("Paired Tumor-vs-Adjacent FDR<=0.05:", n_pair_sig, "\n")
cat("Tumor x MVI FDR<=0.05:", n_int_sig, "\n")
cat("Candidate signature genes:", nrow(signature_candidates), "\n")
cat("Output:", OUT_DIR, "\n")
