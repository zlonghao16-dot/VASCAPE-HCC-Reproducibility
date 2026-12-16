# ============================================================
# VASCAPE-HCC
# M2C-2 — Cross-lineage specificity audit before TCGA
#
# PURPOSE
# The 50-gene M2C VRI was frozen using endothelial-only data.
# Before projecting that signature into whole-tumor bulk RNA-seq,
# we must audit whether any frozen genes are actually expressed
# more strongly in hepatocyte/epithelial, myeloid, lymphoid, or
# stromal compartments.
#
# IMPORTANT:
# - MVI is NOT used anywhere in gene selection.
# - TCGA is NOT accessed here.
# - The original 50-gene VRI remains frozen and unchanged.
# - This script creates a pre-specified "EC-core VRI" sensitivity
#   signature using only cross-lineage specificity.
#
# INPUTS
# 1) Full M1D annotated atlas:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#      GSE242889_M1D_annotated_broad_atlas.rds
#
# 2) M2C frozen VRI:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#      01_tables/M2C_FROZEN_VRI_signature.csv
#
# 3) M2B purified endothelial atlas:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#      03_RDS/GSE242889_M2B_purified_endothelial_atlas.rds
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

FULL_ATLAS_RDS <- file.path(
  M1_DIR,
  "07_M1D_Annotation",
  "03_RDS",
  "GSE242889_M1D_annotated_broad_atlas.rds"
)

VRI_FILE <- file.path(
  M1_DIR,
  "14_M2C_Vascular_Remodeling_Axis",
  "01_tables",
  "M2C_FROZEN_VRI_signature.csv"
)

PURIFIED_EC_RDS <- file.path(
  M1_DIR,
  "13_M2B_Endothelial_Purification",
  "03_RDS",
  "GSE242889_M2B_purified_endothelial_atlas.rds"
)

OUT_DIR <- file.path(
  M1_DIR,
  "15_M2C2_Cross_Lineage_Audit"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
LOG_DIR <- file.path(OUT_DIR, "03_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M2C2_console_log.txt")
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
log_msg("VASCAPE-HCC M2C-2 — CROSS-LINEAGE SPECIFICITY AUDIT")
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
for (f in c(FULL_ATLAS_RDS, VRI_FILE, PURIFIED_EC_RDS)) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}

sig <- fread(
  VRI_FILE,
  data.table = FALSE
)

if (!all(c("gene", "VRI_arm") %in% colnames(sig))) {
  stop("M2C signature must contain gene and VRI_arm columns.")
}

if (nrow(sig) != 50) {
  warning(
    "Expected 50 frozen VRI genes, observed ",
    nrow(sig),
    ". Continuing without changing the signature."
  )
}

full <- readRDS(FULL_ATLAS_RDS)
DefaultAssay(full) <- "RNA"

if (!"lineage_group" %in% colnames(full@meta.data)) {
  stop("Full M1D atlas lacks lineage_group metadata.")
}

required_meta <- c(
  "sample", "patient_id", "tissue", "MVI", "lineage_group"
)

missing_meta <- setdiff(
  required_meta,
  colnames(full@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "Missing full-atlas metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}

if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(
    full[["RNA"]],
    search = "^counts"
  )
  if (length(count_layers) > 1) {
    log_msg("Joining full-atlas RNA count layers...")
    full <- SeuratObject::JoinLayers(
      full,
      assay = "RNA"
    )
  }
}

log_msg(
  "Loaded full M1D atlas: ",
  ncol(full), " cells."
)

# ------------------------------------------------------------
# 2. RNA layer helper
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
      return(NULL)
    }

    SeuratObject::LayerData(
      sobj,
      assay = "RNA",
      layer = lays[1]
    )

  } else {

    tryCatch(
      SeuratObject::GetAssayData(
        sobj,
        assay = "RNA",
        slot = layer_name
      ),
      error = function(e) NULL
    )
  }
}

data_mat <- get_rna_layer(
  full,
  "data"
)

if (is.null(data_mat)) {
  log_msg(
    "RNA data layer not found; running LogNormalize on full atlas."
  )
  full <- NormalizeData(
    full,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  data_mat <- get_rna_layer(
    full,
    "data"
  )
}

genes <- intersect(
  sig$gene,
  rownames(data_mat)
)

if (length(genes) < 40) {
  stop(
    "Too few frozen VRI genes found in full atlas: ",
    length(genes),
    "/",
    nrow(sig)
  )
}

missing_genes <- setdiff(
  sig$gene,
  genes
)

if (length(missing_genes) > 0) {
  writeLines(
    missing_genes,
    file.path(TABLE_DIR, "M2C2_missing_VRI_genes.txt")
  )
}

X <- data_mat[
  genes,
  ,
  drop = FALSE
]

md <- full@meta.data
md$cell_id <- rownames(md)

# ------------------------------------------------------------
# 3. Sample-lineage cell-count QC
# ------------------------------------------------------------
sample_lineage_qc <- md %>%
  transmute(
    sample = as.character(sample),
    patient_id = as.character(patient_id),
    tissue = as.character(tissue),
    lineage_group = as.character(lineage_group)
  ) %>%
  count(
    sample,
    patient_id,
    tissue,
    lineage_group,
    name = "n_cells"
  )

fwrite(
  sample_lineage_qc,
  file.path(TABLE_DIR, "M2C2_sample_lineage_cell_counts.csv")
)

# ------------------------------------------------------------
# 4. Equal-sample-weighted cross-lineage expression audit
# ------------------------------------------------------------
# A sample-lineage unit contributes only if it has >=20 cells.
# This avoids a tiny lineage fragment dominating detection estimates.
MIN_CELLS_SAMPLE_LINEAGE <- 20L

valid_units <- sample_lineage_qc %>%
  filter(
    n_cells >= MIN_CELLS_SAMPLE_LINEAGE
  )

unit_keys <- paste(
  valid_units$sample,
  valid_units$lineage_group,
  sep = "||"
)

expr_rows <- list()
detect_rows <- list()

for (i in seq_len(nrow(valid_units))) {

  s <- valid_units$sample[i]
  lin <- valid_units$lineage_group[i]

  cells <- rownames(md)[
    as.character(md$sample) == s &
      as.character(md$lineage_group) == lin
  ]

  Xi <- X[
    ,
    cells,
    drop = FALSE
  ]

  expr_rows[[i]] <- data.frame(
    gene = genes,
    sample = s,
    lineage_group = lin,
    mean_expr = Matrix::rowMeans(Xi),
    detect_fraction = Matrix::rowMeans(Xi > 0),
    n_cells = length(cells),
    stringsAsFactors = FALSE
  )
}

unit_df <- bind_rows(
  expr_rows
)

fwrite(
  unit_df,
  file.path(TABLE_DIR, "M2C2_sample_lineage_gene_expression.csv")
)

lineage_df <- unit_df %>%
  group_by(
    gene,
    lineage_group
  ) %>%
  summarise(
    mean_expr_equal_sample = mean(mean_expr),
    mean_detect_equal_sample = mean(detect_fraction),
    n_samples_contributing = n(),
    .groups = "drop"
  )

fwrite(
  lineage_df,
  file.path(TABLE_DIR, "M2C2_lineage_gene_expression_summary.csv")
)

# ------------------------------------------------------------
# 5. Endothelial specificity metrics for each frozen gene
# ------------------------------------------------------------
all_lineages <- sort(
  unique(lineage_df$lineage_group)
)

if (!"Endothelial" %in% all_lineages) {
  stop("Endothelial lineage not found in lineage_group.")
}

specificity_rows <- lapply(
  genes,
  function(g) {

    d <- lineage_df[
      lineage_df$gene == g,
      ,
      drop = FALSE
    ]

    ec <- d[
      d$lineage_group == "Endothelial",
      ,
      drop = FALSE
    ]

    other <- d[
      d$lineage_group != "Endothelial",
      ,
      drop = FALSE
    ]

    if (nrow(ec) != 1 || nrow(other) < 1) {
      return(
        data.frame(
          gene = g,
          EC_mean = NA_real_,
          max_other_mean = NA_real_,
          max_other_lineage = NA_character_,
          EC_minus_max_other = NA_real_,
          EC_to_other_ratio = NA_real_,
          EC_detect = NA_real_,
          max_other_detect = NA_real_,
          EC_minus_max_other_detect = NA_real_,
          EC_rank = NA_integer_,
          stringsAsFactors = FALSE
        )
      )
    }

    j <- which.max(
      other$mean_expr_equal_sample
    )

    rank_vec <- rank(
      -d$mean_expr_equal_sample,
      ties.method = "min"
    )

    ec_rank <- rank_vec[
      d$lineage_group == "Endothelial"
    ]

    data.frame(
      gene = g,
      EC_mean = ec$mean_expr_equal_sample,
      max_other_mean = other$mean_expr_equal_sample[j],
      max_other_lineage = other$lineage_group[j],
      EC_minus_max_other =
        ec$mean_expr_equal_sample -
        other$mean_expr_equal_sample[j],
      EC_to_other_ratio =
        (ec$mean_expr_equal_sample + 0.05) /
        (other$mean_expr_equal_sample[j] + 0.05),
      EC_detect = ec$mean_detect_equal_sample,
      max_other_detect = max(
        other$mean_detect_equal_sample
      ),
      EC_minus_max_other_detect =
        ec$mean_detect_equal_sample -
        max(other$mean_detect_equal_sample),
      EC_rank = as.integer(ec_rank),
      stringsAsFactors = FALSE
    )
  }
)

specificity <- bind_rows(
  specificity_rows
)

audit <- sig %>%
  left_join(
    specificity,
    by = "gene"
  )

# ------------------------------------------------------------
# 6. Pre-specified specificity tiers
# ------------------------------------------------------------
# Tier A: very strict.
# Tier B: external-ready EC-core.
# Tier C: endothelial is simply the top broad lineage.
#
# These thresholds are defined BEFORE TCGA is accessed and do not use MVI.
audit <- audit %>%
  mutate(
    specificity_tier = case_when(
      EC_rank == 1 &
        EC_to_other_ratio >= 1.50 &
        EC_minus_max_other_detect >= 0.10 ~
        "Tier_A_strict",
      EC_rank == 1 &
        EC_to_other_ratio >= 1.20 &
        EC_minus_max_other_detect >= 0.05 ~
        "Tier_B_core",
      EC_rank == 1 ~
        "Tier_C_top_lineage_only",
      TRUE ~
        "Not_endothelial_dominant"
    ),
    EC_core_pass = specificity_tier %in%
      c("Tier_A_strict", "Tier_B_core")
  )

fwrite(
  audit,
  file.path(TABLE_DIR, "M2C2_VRI_cross_lineage_specificity_audit.csv")
)

# ------------------------------------------------------------
# 7. Freeze the EC-core sensitivity signature
# ------------------------------------------------------------
core <- audit %>%
  filter(
    EC_core_pass
  )

core_counts <- table(
  core$VRI_arm
)

n_tec_core <- ifelse(
  "TEC" %in% names(core_counts),
  as.integer(core_counts["TEC"]),
  0L
)

n_home_core <- ifelse(
  "HOME" %in% names(core_counts),
  as.integer(core_counts["HOME"]),
  0L
)

# We need enough genes in BOTH arms to support a stable bulk score.
# If Tier B is too restrictive in one arm, use all genes with EC_rank == 1
# for that arm ONLY. This remains MVI-blind and TCGA-blind.
if (n_tec_core < 8) {
  log_msg(
    "TEC EC-core <8; using all TEC genes with Endothelial rank=1."
  )
  core_tec <- audit %>%
    filter(
      VRI_arm == "TEC",
      EC_rank == 1
    )
} else {
  core_tec <- core %>%
    filter(
      VRI_arm == "TEC"
    )
}

if (n_home_core < 8) {
  log_msg(
    "HOME EC-core <8; using all HOME genes with Endothelial rank=1."
  )
  core_home <- audit %>%
    filter(
      VRI_arm == "HOME",
      EC_rank == 1
    )
} else {
  core_home <- core %>%
    filter(
      VRI_arm == "HOME"
    )
}

# Keep at most 20/arm, ranked by cross-lineage specificity first,
# then the already-frozen paired-DE evidence.
rank_core <- function(df) {
  df %>%
    arrange(
      EC_rank,
      desc(EC_to_other_ratio),
      desc(abs(TEC_minus_HOME_expr)),
      FDR
    ) %>%
    head(20)
}

core_tec <- rank_core(
  core_tec
)

core_home <- rank_core(
  core_home
)

core_frozen <- bind_rows(
  core_tec,
  core_home
)

if (nrow(core_tec) < 5 || nrow(core_home) < 5) {
  stop(
    "Cross-lineage audit leaves too few genes for a robust EC-core VRI. ",
    "TEC=", nrow(core_tec),
    "; HOME=", nrow(core_home),
    ". Do not proceed to TCGA yet."
  )
}

fwrite(
  core_frozen,
  file.path(TABLE_DIR, "M2C2_FROZEN_EC_CORE_VRI_signature.csv")
)

writeLines(
  core_tec$gene,
  file.path(TABLE_DIR, "M2C2_FROZEN_EC_CORE_TEC_genes.txt")
)

writeLines(
  core_home$gene,
  file.path(TABLE_DIR, "M2C2_FROZEN_EC_CORE_HOME_genes.txt")
)

log_msg(
  "EC-core frozen: TEC=",
  nrow(core_tec),
  "; HOME=",
  nrow(core_home)
)

# ------------------------------------------------------------
# 8. Recalculate VRI in purified endothelial sample pseudobulk
#    to ensure cross-lineage restriction does not destroy the axis
# ------------------------------------------------------------
ec <- readRDS(
  PURIFIED_EC_RDS
)
DefaultAssay(ec) <- "RNA"

if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(
    ec[["RNA"]],
    search = "^counts"
  )
  if (length(count_layers) > 1) {
    ec <- SeuratObject::JoinLayers(
      ec,
      assay = "RNA"
    )
  }
}

counts_ec <- get_rna_layer(
  ec,
  "counts"
)

if (is.null(counts_ec)) {
  stop("Purified EC count layer unavailable.")
}

sample_levels <- sort(
  unique(
    as.character(ec$sample)
  )
)

sample_factor <- factor(
  as.character(ec$sample),
  levels = sample_levels
)

pb_design <- Matrix::sparse.model.matrix(
  ~ 0 + sample_factor
)
colnames(pb_design) <- sample_levels

pb_counts <- counts_ec %*% pb_design
pb_counts <- round(pb_counts)

dge <- edgeR::DGEList(
  counts = pb_counts
)
dge <- edgeR::normLibSizes(
  dge
)

logcpm <- edgeR::cpm(
  dge,
  log = TRUE,
  prior.count = 2
)

score_gene_set <- function(
    log_expr,
    genes
) {

  genes <- intersect(
    genes,
    rownames(log_expr)
  )

  Xs <- log_expr[
    genes,
    ,
    drop = FALSE
  ]

  Z <- t(
    scale(
      t(Xs),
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

full_tec <- sig$gene[
  sig$VRI_arm == "TEC"
]
full_home <- sig$gene[
  sig$VRI_arm == "HOME"
]

FULL_VRI <-
  score_gene_set(
    logcpm,
    full_tec
  ) -
  score_gene_set(
    logcpm,
    full_home
  )

CORE_VRI <-
  score_gene_set(
    logcpm,
    core_tec$gene
  ) -
  score_gene_set(
    logcpm,
    core_home$gene
  )

score_meta <- unique(
  ec@meta.data[
    ,
    c(
      "sample","patient_id","tissue","MVI"
    ),
    drop = FALSE
  ]
)

score_meta$sample <- as.character(
  score_meta$sample
)
score_meta$patient_id <- as.character(
  score_meta$patient_id
)
score_meta$tissue <- as.character(
  score_meta$tissue
)
score_meta$MVI <- as.character(
  score_meta$MVI
)

score_meta <- score_meta[
  match(
    colnames(logcpm),
    score_meta$sample
  ),
  ,
  drop = FALSE
]

score_df <- score_meta %>%
  mutate(
    VRI_full50 = unname(
      FULL_VRI[sample]
    ),
    VRI_EC_core = unname(
      CORE_VRI[sample]
    )
  )

fwrite(
  score_df,
  file.path(TABLE_DIR, "M2C2_full_vs_ECcore_VRI_scores_by_sample.csv")
)

paired_score <- score_df %>%
  select(
    patient_id, MVI, tissue,
    VRI_full50, VRI_EC_core
  ) %>%
  pivot_wider(
    names_from = tissue,
    values_from = c(
      VRI_full50,
      VRI_EC_core
    )
  ) %>%
  mutate(
    delta_full50 =
      VRI_full50_Tumor -
      VRI_full50_Adjacent,
    delta_EC_core =
      VRI_EC_core_Tumor -
      VRI_EC_core_Adjacent
  )

fwrite(
  paired_score,
  file.path(TABLE_DIR, "M2C2_full_vs_ECcore_paired_deltas.csv")
)

cor_full_core <- cor(
  score_df$VRI_full50,
  score_df$VRI_EC_core,
  method = "pearson",
  use = "complete.obs"
)

all_core_positive <- all(
  paired_score$delta_EC_core > 0
)

# ------------------------------------------------------------
# 9. Compact audit figure
# ------------------------------------------------------------
# A: 50-gene lineage heatmap
lineage_plot_df <- lineage_df %>%
  filter(
    gene %in% sig$gene
  ) %>%
  group_by(gene) %>%
  mutate(
    z = as.numeric(
      scale(
        mean_expr_equal_sample
      )
    )
  ) %>%
  ungroup()

lineage_plot_df$gene <- factor(
  lineage_plot_df$gene,
  levels = rev(sig$gene)
)

p_heat <- ggplot(
  lineage_plot_df,
  aes(
    x = lineage_group,
    y = gene,
    fill = z
  )
) +
  geom_tile() +
  labs(
    title = "a  Frozen VRI cross-lineage audit",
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

# B: specificity plot
audit$gene_label <- audit$gene

p_spec <- ggplot(
  audit,
  aes(
    x = EC_to_other_ratio,
    y = EC_minus_max_other_detect,
    shape = VRI_arm
  )
) +
  geom_hline(
    yintercept = 0.05,
    linetype = 2
  ) +
  geom_vline(
    xintercept = 1.20,
    linetype = 2
  ) +
  geom_point(
    aes(
      size = EC_core_pass
    ),
    alpha = 0.7
  ) +
  labs(
    title = "b  Endothelial specificity",
    x = "EC / max-other expression ratio",
    y = "EC - max-other detection",
    shape = "VRI arm",
    size = "EC-core"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# C: full vs core sample scores
p_corr <- ggplot(
  score_df,
  aes(
    x = VRI_full50,
    y = VRI_EC_core,
    shape = tissue
  )
) +
  geom_point(size = 2.2) +
  labs(
    title = "c  Full VRI vs EC-core VRI",
    subtitle = paste0(
      "Pearson r=",
      round(cor_full_core, 3)
    ),
    x = "Frozen 50-gene VRI",
    y = "EC-core VRI"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 7)
  )

# D: patient paired deltas
delta_long <- paired_score %>%
  select(
    patient_id,
    delta_full50,
    delta_EC_core
  ) %>%
  pivot_longer(
    cols = starts_with("delta_"),
    names_to = "score",
    values_to = "delta"
  )

p_delta <- ggplot(
  delta_long,
  aes(
    x = patient_id,
    y = delta,
    shape = score
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(size = 2.2) +
  labs(
    title = "d  Paired Tumor - Adjacent shift",
    subtitle = paste0(
      "EC-core 5/5 positive: ",
ifelse(
        all_core_positive,
        "YES",
        "NO"
      )
    ),
    x = NULL,
    y = "Delta VRI",
    shape = NULL
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 7),
    legend.position = "bottom"
  )

compact <- (
  p_heat | p_spec
) / (
  p_corr | p_delta
) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M2C-2 | Cross-lineage specificity before bulk validation"
  )

ggsave(
  file.path(PLOT_DIR, "M2C2_cross_lineage_specificity_audit.png"),
  compact,
  width = 12.4,
  height = 8.2,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M2C2_cross_lineage_specificity_audit.pdf"),
  compact,
  width = 12.4,
  height = 8.2,
  bg = "white"
)

# ------------------------------------------------------------
# 10. Report
# ------------------------------------------------------------
report <- c(
  "============================================================",
  "VASCAPE-HCC M2C-2 REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Original frozen VRI genes: ", nrow(sig)),
  paste0("Genes found in full atlas: ", length(genes)),
  paste0("EC-core TEC genes: ", nrow(core_tec)),
  paste0("EC-core HOME genes: ", nrow(core_home)),
  paste0(
    "Full50 vs EC-core sample-score Pearson r: ",
    round(cor_full_core, 4)
  ),
  paste0(
    "EC-core Tumor-Adjacent positive in all 5 patients: ",
    all_core_positive
  ),
  "",
  "LOCKED RULE:",
  "No MVI label and no TCGA outcome was used in EC-core selection.",
  "",
  "NEXT DECISION:",
  "If the EC-core keeps the same Tumor-Adjacent direction in all patients,",
  "proceed to M2D TCGA-LIHC vascular-invasion validation.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M2C2_VRI_cross_lineage_specificity_audit.csv",
  "2) 01_tables/M2C2_FROZEN_EC_CORE_VRI_signature.csv",
  "3) 01_tables/M2C2_full_vs_ECcore_paired_deltas.csv",
  "4) 02_plots/M2C2_cross_lineage_specificity_audit.png"
)

writeLines(
  report,
  file.path(OUT_DIR, "M2C2_REPORT.txt")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M2C2_sessionInfo.txt")
)

log_msg("============================================================")
log_msg("M2C-2 COMPLETE")
log_msg(
  "EC-core: TEC=",
  nrow(core_tec),
  "; HOME=",
  nrow(core_home)
)
log_msg(
  "Full-core Pearson r=",
  round(cor_full_core, 4)
)
log_msg(
  "All 5 EC-core deltas positive=",
  all_core_positive
)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M2C-2 COMPLETE\n")
cat("============================================================\n")
cat("Original frozen VRI genes:", nrow(sig), "\n")
cat("EC-core TEC genes:", nrow(core_tec), "\n")
cat("EC-core HOME genes:", nrow(core_home), "\n")
cat("Full vs core Pearson r:", round(cor_full_core, 4), "\n")
cat("EC-core Tumor-Adjacent positive in all 5:", all_core_positive, "\n")
cat("Output:", OUT_DIR, "\n")
