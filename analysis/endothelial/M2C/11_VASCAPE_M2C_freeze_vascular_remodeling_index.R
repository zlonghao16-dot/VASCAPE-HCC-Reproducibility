# ============================================================
# VASCAPE-HCC
# M2C — Freeze endothelial vascular-remodeling axis (VRI)
#
# PURPOSE
# M2B established a strong, recurrent Tumor-vs-Adjacent replacement
# of homeostatic liver endothelium by tumor-associated EC states,
# while the Tumor x MVI interaction remained non-significant.
#
# M2C therefore freezes a contamination-aware, MVI-blind
# two-sided endothelial signature:
#
#   TEC arm:
#     PLVAP_ESM1_fenestrated_TEC
#     GJA5_EFNB2_arterial_EC
#     MKI67_TOP2A_cycling_EC
#
#   Homeostatic arm:
#     CLEC4G_FCN2_homeostatic_LSEC
#     MGP_AQP1_periportal_LSEC
#     RSPO3_ACKR1_venous_EC
#
# A gene must satisfy BOTH:
#   1) paired Tumor-vs-Adjacent pseudobulk evidence; and
#   2) state-level specificity in the expected direction.
#
# MVI is never used to select genes.
#
# OUTPUT:
#   frozen TEC-up genes
#   frozen homeostatic genes
#   Vascular Remodeling Index (VRI = TEC - HOME)
#   sample-level and patient-paired audit
#   frozen files ready for TCGA/spatial projection
# ============================================================

rm(list = ls())
invisible(gc())

options(stringsAsFactors = FALSE)
options(timeout = max(3600, getOption("timeout")))

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")
M2B_DIR <- file.path(M1_DIR, "13_M2B_Endothelial_Purification")

INPUT_RDS <- file.path(
  M2B_DIR,
  "03_RDS",
  "GSE242889_M2B_purified_endothelial_atlas.rds"
)

PAIRED_DE_FILE <- file.path(
  M2B_DIR,
  "01_tables",
  "M2B_edgeR_paired_Tumor_vs_Adjacent_DE_PURIFIED.csv"
)

STATE_SUMMARY_FILE <- file.path(
  M2B_DIR,
  "01_tables",
  "M2B_state_tissue_remodeling_summary.csv"
)

OUT_DIR <- file.path(
  M1_DIR,
  "14_M2C_Vascular_Remodeling_Axis"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M2C_console_log.txt")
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
log_msg("VASCAPE-HCC M2C — VASCULAR REMODELING INDEX")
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
# 1. Load inputs
# ------------------------------------------------------------
for (f in c(INPUT_RDS, PAIRED_DE_FILE, STATE_SUMMARY_FILE)) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}

obj <- readRDS(INPUT_RDS)
DefaultAssay(obj) <- "RNA"

paired_de <- fread(
  PAIRED_DE_FILE,
  data.table = FALSE
)

state_summary <- fread(
  STATE_SUMMARY_FILE,
  data.table = FALSE
)

required_meta <- c(
  "sample", "patient_id", "tissue", "MVI",
  "EC_state", "EC_label"
)

missing_meta <- setdiff(
  required_meta,
  colnames(obj@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "Missing metadata in M2B RDS: ",
    paste(missing_meta, collapse = ", ")
  )
}

if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(
    obj[["RNA"]],
    search = "^counts"
  )
  if (length(count_layers) > 1) {
    obj <- SeuratObject::JoinLayers(
      obj,
      assay = "RNA"
    )
  }
}

obj$patient_id <- factor(
  as.character(obj$patient_id),
  levels = paste0("P", 1:5)
)
obj$tissue <- factor(
  as.character(obj$tissue),
  levels = c("Adjacent", "Tumor")
)
obj$MVI <- factor(
  as.character(obj$MVI),
  levels = c("MVI-", "MVI+")
)
obj$EC_label <- as.character(obj$EC_label)

log_msg(
  "Loaded purified endothelial atlas: ",
  ncol(obj), " cells."
)

# ------------------------------------------------------------
# 2. Lock state arms BEFORE gene selection
# ------------------------------------------------------------
TEC_STATES <- c(
  "PLVAP_ESM1_fenestrated_TEC",
  "GJA5_EFNB2_arterial_EC",
  "MKI67_TOP2A_cycling_EC"
)

HOME_STATES <- c(
  "CLEC4G_FCN2_homeostatic_LSEC",
  "MGP_AQP1_periportal_LSEC",
  "RSPO3_ACKR1_venous_EC"
)

missing_tec <- setdiff(
  TEC_STATES,
  unique(obj$EC_label)
)
missing_home <- setdiff(
  HOME_STATES,
  unique(obj$EC_label)
)

if (length(missing_tec) > 0 || length(missing_home) > 0) {
  stop(
    "Locked state labels missing from object. TEC missing: ",
    paste(missing_tec, collapse = ";"),
    " | HOME missing: ",
    paste(missing_home, collapse = ";")
  )
}

state_arm_key <- data.frame(
  EC_label = c(TEC_STATES, HOME_STATES),
  VRI_arm = c(
    rep("TEC", length(TEC_STATES)),
    rep("HOME", length(HOME_STATES))
  ),
  stringsAsFactors = FALSE
)

fwrite(
  state_arm_key,
  file.path(TABLE_DIR, "M2C_LOCKED_VRI_state_arms.csv")
)

# ------------------------------------------------------------
# 3. RNA layer helper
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

data_mat <- get_rna_layer(
  obj,
  "data"
)

counts_mat <- get_rna_layer(
  obj,
  "counts"
)

# ------------------------------------------------------------
# 4. Expanded contamination / ambient blacklist
# ------------------------------------------------------------
IMMUNE_EXACT <- unique(c(
  "PTPRC","CD3D","CD3E","CD3G","TRAC","TRBC1","TRBC2",
  "NKG7","GNLY","CCL4","CCL5","LST1","TYROBP","FCER1G",
  "C1QA","C1QB","C1QC","MS4A7","AIF1","LYZ","CTSS",
  "FOLR2","CD163","CD79A","CD79B","MS4A1","IGHM","IGKC",
  "ITGB2","FCGR3B","S100A8","S100A9","S100A12","CSF3R",
  "FPR1","C5AR2","ALOX5AP","LILRB1","LILRB2","LILRB5"
))

LIVER_AMBIENT_EXACT <- unique(c(
  "ALB","APOA1","APOA2","APOC1","APOC3","APOH","TTR",
  "SERPINA1","SERPINA6","SERPINC1","SERPIND1",
  "F2","FGA","FGB","FGG","FGL1","KNG1",
  "ORM1","ORM2","HPX","AHSG","AMBP","GC","RBP4",
  "AGXT","CPS1","HMGCS2","BHMT","FABP1","HAMP",
  "CYP2E1","CYP3A4","CYP2C9","ADH1B","ADH1C","ADH4",
  "ALDOB","PCK1","TAT","HPD","OTC","SLC2A2",
  "ASGR1","ASGR2","CPB2","ITIH1","ITIH2","ITIH3",
  "C4BPA","C4BPB","CFHR1","VTN","HRG","APCS","AZGP1",
  "PAH","TF","CP"
))

TECH_PATTERN <- "^MT-|^RP[SL]|^HBA[12]$|^HBB$|^HBD$"
IMMUNE_PATTERN <- "^IGH|^IGK|^IGL|^TR[ABDG][CVJ]"

blacklist_df <- data.frame(
  gene = rownames(data_mat),
  immune_flag =
    rownames(data_mat) %in% IMMUNE_EXACT |
    grepl(IMMUNE_PATTERN, rownames(data_mat)),
  liver_ambient_flag =
    rownames(data_mat) %in% LIVER_AMBIENT_EXACT,
  technical_flag =
    grepl(TECH_PATTERN, rownames(data_mat)) |
    rownames(data_mat) %in% c("MALAT1"),
  stringsAsFactors = FALSE
)

blacklist_df$any_blacklist <-
  blacklist_df$immune_flag |
  blacklist_df$liver_ambient_flag |
  blacklist_df$technical_flag

fwrite(
  blacklist_df[
    blacklist_df$any_blacklist,
    ,
    drop = FALSE
  ],
  file.path(TABLE_DIR, "M2C_expanded_blacklist.csv")
)

# ------------------------------------------------------------
# 5. Equal-state-weighted expression specificity
# ------------------------------------------------------------
all_states <- unique(
  as.character(obj$EC_label)
)

state_mean_list <- list()
state_detect_list <- list()

for (st in all_states) {

  cells_st <- colnames(obj)[
    obj$EC_label == st
  ]

  X <- data_mat[
    ,
    cells_st,
    drop = FALSE
  ]

  state_mean_list[[st]] <- Matrix::rowMeans(X)
  state_detect_list[[st]] <- Matrix::rowMeans(X > 0)
}

state_mean <- do.call(
  cbind,
  state_mean_list
)
state_detect <- do.call(
  cbind,
  state_detect_list
)

rownames(state_mean) <- rownames(data_mat)
rownames(state_detect) <- rownames(data_mat)

TEC_mean <- rowMeans(
  state_mean[
    ,
    TEC_STATES,
    drop = FALSE
  ]
)

HOME_mean <- rowMeans(
  state_mean[
    ,
    HOME_STATES,
    drop = FALSE
  ]
)

TEC_detect <- rowMeans(
  state_detect[
    ,
    TEC_STATES,
    drop = FALSE
  ]
)

HOME_detect <- rowMeans(
  state_detect[
    ,
    HOME_STATES,
    drop = FALSE
  ]
)

specificity_df <- data.frame(
  gene = rownames(data_mat),
  TEC_mean_equal_state = TEC_mean,
  HOME_mean_equal_state = HOME_mean,
  TEC_minus_HOME_expr = TEC_mean - HOME_mean,
  TEC_detect_equal_state = TEC_detect,
  HOME_detect_equal_state = HOME_detect,
  TEC_minus_HOME_detect = TEC_detect - HOME_detect,
  stringsAsFactors = FALSE
)

specificity_df <- left_join(
  specificity_df,
  blacklist_df,
  by = "gene"
)

fwrite(
  specificity_df,
  file.path(TABLE_DIR, "M2C_gene_state_specificity_audit.csv")
)

# ------------------------------------------------------------
# 6. Merge state specificity with paired DE
# ------------------------------------------------------------
audit <- paired_de %>%
  left_join(
    specificity_df,
    by = "gene"
  )

# Ignore the incomplete earlier flag set for selection; use M2C blacklist.
audit$eligible_base <-
  audit$FDR <= 0.05 &
  abs(audit$logFC) >= 1 &
  audit$n_patients_detected_10pct >= 3 &
  !audit$any_blacklist

fwrite(
  audit,
  file.path(TABLE_DIR, "M2C_paired_DE_plus_state_specificity_audit.csv")
)

# ------------------------------------------------------------
# 7. Strict two-sided signature selection
# ------------------------------------------------------------
# Primary thresholds. These are locked before looking at MVI.
MIN_EXPR_SPEC <- 0.25
MIN_DETECT_ARM <- 0.10
MIN_DETECT_SPEC <- 0.02

tec_candidates <- audit %>%
  filter(
    eligible_base,
    logFC > 0,
    TEC_minus_HOME_expr >= MIN_EXPR_SPEC,
    TEC_detect_equal_state >= MIN_DETECT_ARM,
    TEC_minus_HOME_detect >= MIN_DETECT_SPEC
  ) %>%
  arrange(
    FDR,
    desc(TEC_minus_HOME_expr),
    desc(logFC)
  )

home_candidates <- audit %>%
  filter(
    eligible_base,
    logFC < 0,
    TEC_minus_HOME_expr <= -MIN_EXPR_SPEC,
    HOME_detect_equal_state >= MIN_DETECT_ARM,
    TEC_minus_HOME_detect <= -MIN_DETECT_SPEC
  ) %>%
  arrange(
    FDR,
    TEC_minus_HOME_expr,
    logFC
  )

# If a side is too small, relax ONLY state-specificity threshold.
# Paired-DE, cross-patient detection and blacklist gates remain locked.
if (nrow(tec_candidates) < 15) {

  log_msg(
    "TEC strict candidates <15; relaxing state-expression specificity ",
    "from 0.25 to 0.15 only."
  )

  tec_candidates <- audit %>%
    filter(
      eligible_base,
      logFC > 0,
      TEC_minus_HOME_expr >= 0.15,
      TEC_detect_equal_state >= MIN_DETECT_ARM
    ) %>%
    arrange(
      FDR,
      desc(TEC_minus_HOME_expr),
      desc(logFC)
    )
}

if (nrow(home_candidates) < 15) {

  log_msg(
    "HOME strict candidates <15; relaxing state-expression specificity ",
    "from -0.25 to -0.15 only."
  )

  home_candidates <- audit %>%
    filter(
      eligible_base,
      logFC < 0,
      TEC_minus_HOME_expr <= -0.15,
      HOME_detect_equal_state >= MIN_DETECT_ARM
    ) %>%
    arrange(
      FDR,
      TEC_minus_HOME_expr,
      logFC
    )
}

MAX_GENES_PER_ARM <- 25L

tec_frozen <- head(
  tec_candidates,
  MAX_GENES_PER_ARM
)

home_frozen <- head(
  home_candidates,
  MAX_GENES_PER_ARM
)

if (nrow(tec_frozen) < 10 || nrow(home_frozen) < 10) {
  stop(
    "Insufficient high-confidence genes to freeze VRI. TEC=",
    nrow(tec_frozen),
    "; HOME=",
    nrow(home_frozen)
  )
}

tec_frozen$VRI_arm <- "TEC"
home_frozen$VRI_arm <- "HOME"

frozen_signature <- bind_rows(
  tec_frozen,
  home_frozen
)

fwrite(
  frozen_signature,
  file.path(TABLE_DIR, "M2C_FROZEN_VRI_signature.csv")
)

writeLines(
  tec_frozen$gene,
  file.path(TABLE_DIR, "M2C_FROZEN_TEC_genes.txt")
)

writeLines(
  home_frozen$gene,
  file.path(TABLE_DIR, "M2C_FROZEN_HOMEOSTATIC_genes.txt")
)

log_msg(
  "Frozen VRI: ",
  nrow(tec_frozen), " TEC genes + ",
  nrow(home_frozen), " HOME genes."
)

# ------------------------------------------------------------
# 8. Build biological-sample pseudobulk logCPM
# ------------------------------------------------------------
sample_levels <- sort(
  unique(
    as.character(obj$sample)
  )
)

sample_factor <- factor(
  as.character(obj$sample),
  levels = sample_levels
)

pb_design <- Matrix::sparse.model.matrix(
  ~ 0 + sample_factor
)

colnames(pb_design) <- sample_levels

pb_counts <- counts_mat %*% pb_design
pb_counts <- round(pb_counts)

dge <- edgeR::DGEList(
  counts = pb_counts
)

dge <- edgeR::normLibSizes(
  dge
)

pb_logcpm <- edgeR::cpm(
  dge,
  log = TRUE,
  prior.count = 2
)

sample_meta <- unique(
  obj@meta.data[
    ,
    c(
      "sample","patient_id","tissue","MVI"
    ),
    drop = FALSE
  ]
)

sample_meta$sample <- as.character(
  sample_meta$sample
)
sample_meta$patient_id <- as.character(
  sample_meta$patient_id
)
sample_meta$tissue <- as.character(
  sample_meta$tissue
)
sample_meta$MVI <- as.character(
  sample_meta$MVI
)

sample_meta <- sample_meta[
  match(
    colnames(pb_logcpm),
    sample_meta$sample
  ),
  ,
  drop = FALSE
]

sample_cell_counts <- as.data.frame(
  table(
    as.character(obj$sample)
  ),
  stringsAsFactors = FALSE
)

colnames(sample_cell_counts) <- c(
  "sample",
  "n_purified_EC"
)

sample_meta$n_purified_EC <-
  sample_cell_counts$n_purified_EC[
    match(
      sample_meta$sample,
      sample_cell_counts$sample
    )
  ]

sample_meta$strict_30plus <-
  sample_meta$n_purified_EC >= 30

# ------------------------------------------------------------
# 9. VRI score from sample pseudobulk
# ------------------------------------------------------------
score_gene_set <- function(
    log_expr,
    genes
) {

  genes <- intersect(
    genes,
    rownames(log_expr)
  )

  if (length(genes) < 5) {
    stop(
      "Too few genes available for score: ",
      length(genes)
    )
  }

  X <- log_expr[
    genes,
    ,
    drop = FALSE
  ]

  Z <- t(
    scale(
      t(X),
      center = TRUE,
      scale = TRUE
    )
  )

  Z[
    !is.finite(Z)
  ] <- 0

  colMeans(
    Z,
    na.rm = TRUE
  )
}

tec_score <- score_gene_set(
  pb_logcpm,
  tec_frozen$gene
)

home_score <- score_gene_set(
  pb_logcpm,
  home_frozen$gene
)

vri_score <- tec_score - home_score

sample_scores <- sample_meta %>%
  mutate(
    TEC_score = unname(
      tec_score[sample]
    ),
    HOME_score = unname(
      home_score[sample]
    ),
    VRI = unname(
      vri_score[sample]
    )
  ) %>%
  arrange(
    patient_id,
    factor(
      tissue,
      levels = c("Adjacent","Tumor")
    )
  )

fwrite(
  sample_scores,
  file.path(TABLE_DIR, "M2C_VRI_scores_by_sample.csv")
)

# ------------------------------------------------------------
# 10. Paired VRI deltas
# ------------------------------------------------------------
paired_scores <- sample_scores %>%
  select(
    patient_id, MVI, tissue,
    VRI, TEC_score, HOME_score,
    n_purified_EC, strict_30plus
  ) %>%
  pivot_wider(
    names_from = tissue,
    values_from = c(
      VRI, TEC_score, HOME_score,
      n_purified_EC, strict_30plus
    )
  ) %>%
  mutate(
    delta_VRI = VRI_Tumor - VRI_Adjacent,
    delta_TEC = TEC_score_Tumor - TEC_score_Adjacent,
    delta_HOME = HOME_score_Tumor - HOME_score_Adjacent,
    strict_pair =
      strict_30plus_Tumor &
      strict_30plus_Adjacent
  )

fwrite(
  paired_scores,
  file.path(TABLE_DIR, "M2C_VRI_paired_patient_deltas.csv")
)

# Exact sign-flip paired permutation for mean delta.
paired_signflip_p <- function(delta) {

  delta <- as.numeric(delta)
  delta <- delta[is.finite(delta)]

  n <- length(delta)

  if (n < 2) return(NA_real_)

  signs <- expand.grid(
    replicate(
      n,
      c(-1, 1),
      simplify = FALSE
    )
  )

  perm_means <- apply(
    signs,
    1,
    function(s) {
      mean(
        delta * as.numeric(s)
      )
    }
  )

  obs <- mean(delta)

  mean(
    abs(perm_means) >=
      abs(obs) - 1e-12
  )
}

all5_p <- paired_signflip_p(
  paired_scores$delta_VRI
)

strict_p <- paired_signflip_p(
  paired_scores$delta_VRI[
    paired_scores$strict_pair
  ]
)

# Exact 3-vs-2 label permutation for MVI on delta VRI.
exact_label_p <- function(values, labels) {

  values <- as.numeric(values)
  labels <- as.character(labels)

  ok <- is.finite(values) & !is.na(labels)
  values <- values[ok]
  labels <- labels[ok]

  n <- length(values)
  n_pos <- sum(labels == "MVI+")

  if (n_pos < 1 || n_pos >= n) return(NA_real_)

  obs <- mean(
    values[labels == "MVI+"]
  ) - mean(
    values[labels == "MVI-"]
  )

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
    abs(perm_delta) >=
      abs(obs) - 1e-12
  )
}

mvi_delta_all5 <- mean(
  paired_scores$delta_VRI[
    paired_scores$MVI == "MVI+"
  ]
) -
  mean(
    paired_scores$delta_VRI[
      paired_scores$MVI == "MVI-"
    ]
  )

mvi_p_all5 <- exact_label_p(
  paired_scores$delta_VRI,
  paired_scores$MVI
)

# Strict analysis may have only 4 patients; still export descriptively.
strict_df <- paired_scores[
  paired_scores$strict_pair,
  ,
  drop = FALSE
]

mvi_delta_strict <- NA_real_
mvi_p_strict <- NA_real_

if (
  length(unique(strict_df$MVI)) == 2 &&
  nrow(strict_df) >= 4
) {
  mvi_delta_strict <-
    mean(
      strict_df$delta_VRI[
        strict_df$MVI == "MVI+"
      ]
    ) -
    mean(
      strict_df$delta_VRI[
        strict_df$MVI == "MVI-"
      ]
    )

  mvi_p_strict <- exact_label_p(
    strict_df$delta_VRI,
    strict_df$MVI
  )
}

vri_test_summary <- data.frame(
  analysis = c(
    "Tumor_vs_Adjacent_all5",
    "Tumor_vs_Adjacent_strict_pairs",
    "MVI_deltaVRI_all5",
    "MVI_deltaVRI_strict_pairs"
  ),
  effect = c(
    mean(paired_scores$delta_VRI),
    mean(
      paired_scores$delta_VRI[
        paired_scores$strict_pair
      ]
    ),
    mvi_delta_all5,
    mvi_delta_strict
  ),
  exact_permutation_p = c(
    all5_p,
    strict_p,
    mvi_p_all5,
    mvi_p_strict
  ),
  n_patients = c(
    nrow(paired_scores),
    sum(paired_scores$strict_pair),
    nrow(paired_scores),
    nrow(strict_df)
  ),
  stringsAsFactors = FALSE
)

fwrite(
  vri_test_summary,
  file.path(TABLE_DIR, "M2C_VRI_exact_test_summary.csv")
)

# ------------------------------------------------------------
# 11. Cell-level VRI for visualization only
# ------------------------------------------------------------
calc_cell_arm_score <- function(
    X,
    genes
) {

  genes <- intersect(
    genes,
    rownames(X)
  )

  Matrix::colMeans(
    X[
      genes,
      ,
      drop = FALSE
    ]
  )
}

cell_tec <- calc_cell_arm_score(
  data_mat,
  tec_frozen$gene
)

cell_home <- calc_cell_arm_score(
  data_mat,
  home_frozen$gene
)

cell_vri <- cell_tec - cell_home

# Winsorize only for visualization.
q <- quantile(
  cell_vri,
  c(0.01, 0.99),
  na.rm = TRUE
)

cell_vri_vis <- pmin(
  pmax(cell_vri, q[1]),
  q[2]
)

obj$VRI_visualization <- unname(
  cell_vri_vis[
    match(
      colnames(obj),
      names(cell_vri_vis)
    )
  ]
)

# ------------------------------------------------------------
# 12. Compact audit figure
# ------------------------------------------------------------
# A: mean state fraction by tissue
state_fraction <- obj@meta.data %>%
  transmute(
    sample = as.character(sample),
    tissue = as.character(tissue),
    EC_label = as.character(EC_label)
  ) %>%
  count(
    sample, tissue, EC_label,
    name = "n"
  ) %>%
  group_by(sample) %>%
  mutate(
    fraction = n / sum(n)
  ) %>%
  ungroup() %>%
  group_by(tissue, EC_label) %>%
  summarise(
    mean_fraction = mean(fraction),
    .groups = "drop"
  )

p_state <- ggplot(
  state_fraction,
  aes(
    x = mean_fraction,
    y = reorder(
      EC_label,
      mean_fraction
    ),
    fill = tissue
  )
) +
  geom_col(
    position = "dodge",
    width = 0.75
  ) +
  labs(
    title = "a  Endothelial identity replacement",
    x = "Mean fraction",
    y = NULL,
    fill = NULL
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

# B: sample VRI paired plot
sample_scores$patient_id <- factor(
  sample_scores$patient_id,
  levels = paste0("P", 1:5)
)

p_vri_pair <- ggplot(
  sample_scores,
  aes(
    x = tissue,
    y = VRI,
    group = patient_id
  )
) +
  geom_line(
    aes(linetype = MVI),
    linewidth = 0.6
  ) +
  geom_point(
    aes(shape = MVI),
    size = 2
  ) +
  labs(
    title = "b  Vascular Remodeling Index",
    subtitle = "Biological-sample pseudobulk",
    x = NULL,
    y = "VRI = TEC - homeostatic"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 7),
    legend.position = "bottom"
  )

# C: patient paired deltas
p_delta <- ggplot(
  paired_scores,
  aes(
    x = patient_id,
    y = delta_VRI,
    shape = MVI
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(size = 2.4) +
  labs(
    title = "c  Patient-level VRI shift",
    subtitle = paste0(
      "all5 sign-flip p=",
      format(all5_p, digits = 2),
      "; strict p=",
      format(strict_p, digits = 2)
    ),
    x = NULL,
    y = "Tumor - Adjacent VRI"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 7)
  )

# D: signature gene heatmap across samples
heat_genes <- c(
  head(tec_frozen$gene, 12),
  head(home_frozen$gene, 12)
)

heat_mat <- pb_logcpm[
  heat_genes,
  sample_scores$sample,
  drop = FALSE
]

heat_z <- t(
  scale(
    t(heat_mat),
    center = TRUE,
    scale = TRUE
  )
)

heat_z[
  !is.finite(heat_z)
] <- 0

heat_df <- as.data.frame(
  as.table(heat_z),
  stringsAsFactors = FALSE
)

colnames(heat_df) <- c(
  "gene","sample","z"
)

heat_df$gene <- factor(
  heat_df$gene,
  levels = rev(heat_genes)
)

heat_df$sample <- factor(
  heat_df$sample,
  levels = sample_scores$sample
)

p_heat <- ggplot(
  heat_df,
  aes(
    x = sample,
    y = gene,
    fill = z
  )
) +
  geom_tile() +
  labs(
    title = "d  Frozen VRI genes",
    x = NULL,
    y = NULL,
    fill = "z"
  ) +
  theme_bw(base_size = 7) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    plot.title = element_text(face = "bold")
  )

# E: state-specificity vs paired effect
audit_plot <- audit[
  audit$eligible_base &
    !audit$any_blacklist,
  ,
  drop = FALSE
]

p_evidence <- ggplot(
  audit_plot,
  aes(
    x = TEC_minus_HOME_expr,
    y = logFC
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_point(
    alpha = 0.35,
    size = 0.8
  ) +
  geom_point(
    data = frozen_signature,
    size = 1.8
  ) +
  labs(
    title = "e  Orthogonal signature evidence",
    x = "TEC - HOME state specificity",
    y = "Paired Tumor vs Adjacent log2FC"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# F: VRI UMAP visualization
p_umap <- FeaturePlot(
  obj,
  features = "VRI_visualization",
  reduction = "umap.endothelial",
  raster = TRUE,
  order = TRUE
) +
  labs(
    title = "f  VRI on purified EC atlas"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(face = "bold")
  )

compact <- (
  p_state | p_vri_pair | p_delta
) / (
  p_heat | p_evidence | p_umap
) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M2C | Frozen vascular remodeling axis"
  )

ggsave(
  file.path(PLOT_DIR, "M2C_compact_VRI_audit.png"),
  compact,
  width = 13.2,
  height = 8.0,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M2C_compact_VRI_audit.pdf"),
  compact,
  width = 13.2,
  height = 8.0,
  bg = "white"
)

# ------------------------------------------------------------
# 13. Save object + report
# ------------------------------------------------------------
saveRDS(
  obj,
  file.path(
    RDS_DIR,
    "GSE242889_M2C_purified_EC_with_VRI.rds"
  ),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M2C_sessionInfo.txt")
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M2C REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("TEC genes frozen: ", nrow(tec_frozen)),
  paste0("HOME genes frozen: ", nrow(home_frozen)),
  paste0(
    "Mean all-5 Tumor-Adjacent VRI shift: ",
    round(mean(paired_scores$delta_VRI), 4)
  ),
  paste0(
    "All-5 paired sign-flip p: ",
    all5_p
  ),
  paste0(
    "Strict-pair paired sign-flip p: ",
    strict_p
  ),
  paste0(
    "MVI delta-VRI exact p (all5): ",
    mvi_p_all5
  ),
  paste0(
    "MVI delta-VRI exact p (strict): ",
    mvi_p_strict
  ),
  "",
  "LOCKED PRINCIPLE:",
  "MVI status was not used for state-arm definition or gene selection.",
  "VRI genes require paired Tumor-vs-Adjacent evidence plus expected",
  "state specificity and pass an expanded immune/liver-ambient blacklist.",
  "",
  "INTERPRETATION:",
  "The discovery endpoint is endothelial identity replacement,",
  "not MVI specificity within this 5-patient scRNA cohort.",
  "",
  "NEXT IF VRI IS ROBUST:",
  "External validation in TCGA-LIHC vascular invasion (Micro vs None),",
  "followed by spatial projection of the frozen VRI.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M2C_FROZEN_VRI_signature.csv",
  "2) 01_tables/M2C_FROZEN_TEC_genes.txt",
  "3) 01_tables/M2C_FROZEN_HOMEOSTATIC_genes.txt",
  "4) 01_tables/M2C_VRI_scores_by_sample.csv",
  "5) 01_tables/M2C_VRI_paired_patient_deltas.csv",
  "6) 01_tables/M2C_VRI_exact_test_summary.csv",
  "7) 02_plots/M2C_compact_VRI_audit.png"
)

writeLines(
  report,
  file.path(OUT_DIR, "M2C_REPORT.txt")
)

log_msg("============================================================")
log_msg("M2C COMPLETE")
log_msg(
  "Frozen genes: TEC=",
  nrow(tec_frozen),
  "; HOME=",
  nrow(home_frozen)
)
log_msg("All5 paired VRI p=", all5_p)
log_msg("Strict paired VRI p=", strict_p)
log_msg("All5 MVI delta-VRI p=", mvi_p_all5)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M2C COMPLETE\n")
cat("============================================================\n")
cat("Frozen TEC genes:", nrow(tec_frozen), "\n")
cat("Frozen HOME genes:", nrow(home_frozen), "\n")
cat("All5 paired VRI p:", all5_p, "\n")
cat("Strict paired VRI p:", strict_p, "\n")
cat("MVI delta-VRI exact p (all5):", mvi_p_all5, "\n")
cat("Output:", OUT_DIR, "\n")
