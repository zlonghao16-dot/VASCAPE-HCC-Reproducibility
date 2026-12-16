# ============================================================
# VASCAPE-HCC
# M1D — Provisional broad annotation + lineage isolation
#
# INPUT:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#   GSE242889_M1C_broad_atlas.rds
#
# PURPOSE:
#   1) Add conservative broad-cell annotations.
#   2) Do NOT call hepatocyte-like cells malignant yet.
#   3) Flag patient-dominant/high-MT/mixed clusters for review.
#   4) Create lineage-specific cell lists/RDS objects for the next
#      CNV and state-discovery stages.
#   5) Create publication-clean white-background audit figures.
#
# No MVI inferential testing is performed here.
# ============================================================

rm(list = ls())
invisible(gc())

options(stringsAsFactors = FALSE)
options(timeout = max(1200, getOption("timeout")))

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")

INPUT_RDS <- file.path(
  M1_DIR,
  "06_M1C_Broad_Atlas",
  "03_RDS",
  "GSE242889_M1C_broad_atlas.rds"
)

OUT_DIR   <- file.path(M1_DIR, "07_M1D_Annotation")
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR  <- file.path(OUT_DIR, "02_plots")
RDS_DIR   <- file.path(OUT_DIR, "03_RDS")
LOG_DIR   <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

log_file <- file.path(LOG_DIR, "M1D_console_log.txt")
zz <- file(log_file, open = "wt", encoding = "UTF-8")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(zz), silent = TRUE)
}, add = TRUE)

cat("============================================================\n")
cat("VASCAPE-HCC M1D — PROVISIONAL BROAD ANNOTATION\n")
cat("============================================================\n")
cat("Start:", as.character(Sys.time()), "\n\n")

cran_pkgs <- c(
  "Seurat", "SeuratObject", "data.table",
  "dplyr", "ggplot2", "patchwork"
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
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS)
}

obj <- readRDS(INPUT_RDS)
DefaultAssay(obj) <- "RNA"

if (!"broad_cluster" %in% colnames(obj@meta.data)) {
  stop("broad_cluster metadata is missing.")
}

observed <- sort(unique(as.integer(as.character(obj$broad_cluster))))
expected <- 0:26

if (!identical(observed, expected)) {
  stop(
    "Expected broad clusters 0:26, but observed: ",
    paste(observed, collapse = ", "),
    "\nDo not continue until the cluster numbering is checked."
  )
}

# ------------------------------------------------------------
# 1. Locked provisional annotation dictionary
# ------------------------------------------------------------
annotation_key <- data.frame(
  broad_cluster = as.character(0:26),
  provisional_celltype = c(
    "Hepatocyte_like",                 # 0
    "cDC2_CD1C",                       # 1
    "T_cell_IL7R",                     # 2
    "Kupffer_FOLR2_MARCO",             # 3
    "Macrophage_C1Q_GPNMB",            # 4
    "Monocyte_FCN1_S100A8A9",          # 5
    "Plasma_cell",                     # 6
    "NK_NKT_cytotoxic",                # 7
    "Cycling_hepatocyte_like",         # 8
    "Hepatocyte_like_P3T_dominant",    # 9
    "Endothelial_PLVAP",               # 10
    "Epithelial_EPCAM_KRT19",          # 11
    "LSEC_CLEC4G_LYVE1",               # 12
    "Hepatocyte_like_P2T_dominant",    # 13
    "Mixed_plasma_hepatocyte_review",  # 14
    "cDC1_CLEC9A_IDO1",                # 15
    "Pericyte_SMC_RGS5_ACTA2",         # 16
    "B_cell_MS4A1",                    # 17
    "Hepatocyte_like_P4T_highMT",      # 18
    "Neutrophil_FCGR3B_CXCR2",         # 19
    "Cycling_APC_myeloid",             # 20
    "Hepatocyte_like_P3T_state2",      # 21
    "Cycling_plasma_cell",             # 22
    "pDC_LILRA4_GZMB",                 # 23
    "Mast_cell",                       # 24
    "Hepatocyte_like_P2T_highMT",      # 25
    "Endothelial_RAMP3_PRSS23"         # 26
  ),
  lineage_group = c(
    "Hepatocyte_Epithelial",
    "Myeloid_DC",
    "T_NK",
    "Myeloid_DC",
    "Myeloid_DC",
    "Myeloid_DC",
    "B_Plasma",
    "T_NK",
    "Hepatocyte_Epithelial",
    "Hepatocyte_Epithelial",
    "Endothelial",
    "Hepatocyte_Epithelial",
    "Endothelial",
    "Hepatocyte_Epithelial",
    "Review_only",
    "Myeloid_DC",
    "Perivascular_Stromal",
    "B_Plasma",
    "Hepatocyte_Epithelial",
    "Myeloid_DC",
    "Myeloid_DC",
    "Hepatocyte_Epithelial",
    "B_Plasma",
    "Myeloid_DC",
    "Mast",
    "Hepatocyte_Epithelial",
    "Endothelial"
  ),
  review_status = c(
    "standard",
    "standard",
    "standard",
    "standard",
    "standard",
    "standard",
    "standard",
    "standard",
    "CNV_review",
    "CNV_review_patient_dominant",
    "standard",
    "CNV_review",
    "standard",
    "CNV_review_patient_dominant",
    "exclude_pending_review",
    "standard",
    "standard",
    "standard",
    "CNV_review_highMT_patient_dominant",
    "standard",
    "standard",
    "CNV_review_patient_dominant",
    "standard",
    "standard",
    "standard",
    "CNV_review_highMT_patient_dominant",
    "standard"
  ),
  rationale = c(
    "ALB/APOA/TTR hepatocyte program; malignancy not yet assigned.",
    "CD1C/HLA-DRA/GPR183 antigen-presenting dendritic program.",
    "CD3D/CD3E/TRAC/IL7R/KLRB1 T-cell program.",
    "C1QA/B/C, MARCO, FOLR2, CD5L resident Kupffer-like program.",
    "C1Q, GPNMB, LGMN macrophage/TAM-like program.",
    "FCN1/VCAN/S100A8/S100A9 inflammatory monocyte program.",
    "MZB1/JCHAIN/immunoglobulin plasma-cell program.",
    "NKG7/KLRD1/GNLY/IFNG cytotoxic NK/NKT program.",
    "MKI67/TOP2A/STMN1 plus hepatocyte genes; requires CNV review.",
    "CYP3A4/CYP2E1/ALB; almost entirely P3 tumor sample.",
    "PLVAP/PECAM1/RNASE1/TM4SF1 endothelial program.",
    "EPCAM/KRT7/KRT19/MMP7/SPP1 epithelial program; malignancy not yet assigned.",
    "CLEC4G/CLEC1B/LYVE1/OIT3 liver sinusoidal endothelial program.",
    "Hepatocyte program; strongly P2 tumor-sample dominant.",
    "Immunoglobulin plus hepatocyte genes and elevated mitochondrial fraction; ambiguous/mixed.",
    "CLEC9A/IDO1/WDFY4 cDC1 program.",
    "RGS5/ACTA2/TAGLN/MYH11 mural-cell/pericyte-SMC program.",
    "MS4A1/CD79A/CD79B B-cell program.",
    "Hepatocyte program; almost exclusively P4 tumor; high mitochondrial fraction.",
    "FCGR3B/CXCR2/S100A8/S100A9 neutrophil program.",
    "HLA-II/LYZ plus MKI67/STMN1 cycling APC/myeloid program.",
    "Hepatocyte program; P3 tumor-specific state.",
    "JCHAIN/MZB1/immunoglobulin plus MKI67 cycling plasma-cell program.",
    "LILRA4/GZMB/PLD4 pDC program.",
    "TPSAB1/TPSB2/KIT/MS4A2 mast-cell program.",
    "Hepatocyte program; P2 tumor-specific and high mitochondrial fraction.",
    "PRSS23/RNASE1/RAMP3/VWF/PTPRB vascular endothelial program."
  ),
  stringsAsFactors = FALSE
)

write.csv(
  annotation_key,
  file.path(TABLE_DIR, "M1D_locked_provisional_annotation_key.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ------------------------------------------------------------
# 2. Attach annotations
# IMPORTANT: unname() is required because Seurat interprets named vectors
# as cell-indexed metadata and cluster-number names do not match cell barcodes.
# ------------------------------------------------------------
cluster_chr <- as.character(obj$broad_cluster)

lookup_ct <- setNames(
  annotation_key$provisional_celltype,
  annotation_key$broad_cluster
)
lookup_lin <- setNames(
  annotation_key$lineage_group,
  annotation_key$broad_cluster
)
lookup_rev <- setNames(
  annotation_key$review_status,
  annotation_key$broad_cluster
)

obj$provisional_celltype <- unname(lookup_ct[cluster_chr])
obj$lineage_group <- unname(lookup_lin[cluster_chr])
obj$annotation_review_status <- unname(lookup_rev[cluster_chr])

if (anyNA(obj$provisional_celltype)) {
  stop("Annotation lookup generated NA values.")
}

# ------------------------------------------------------------
# 3. Descriptive counts/fractions by patient and tissue
# ------------------------------------------------------------
md <- obj@meta.data
md$cell_id <- rownames(md)

lineage_counts <- md %>%
  transmute(
    patient_id = as.character(patient_id),
    sample = as.character(sample),
    tissue = as.character(tissue),
    MVI = as.character(MVI),
    lineage_group = as.character(lineage_group)
  ) %>%
  count(
    patient_id, sample, tissue, MVI, lineage_group,
    name = "n_cells"
  )

lineage_fractions <- lineage_counts %>%
  group_by(patient_id, sample, tissue, MVI) %>%
  mutate(
    fraction_within_sample = n_cells / sum(n_cells)
  ) %>%
  ungroup()

data.table::fwrite(
  lineage_counts,
  file.path(TABLE_DIR, "M1D_lineage_counts_by_patient_sample.csv")
)

data.table::fwrite(
  lineage_fractions,
  file.path(TABLE_DIR, "M1D_lineage_fractions_by_patient_sample.csv")
)

celltype_counts <- md %>%
  transmute(
    patient_id = as.character(patient_id),
    sample = as.character(sample),
    tissue = as.character(tissue),
    MVI = as.character(MVI),
    provisional_celltype = as.character(provisional_celltype)
  ) %>%
  count(
    patient_id, sample, tissue, MVI, provisional_celltype,
    name = "n_cells"
  )

data.table::fwrite(
  celltype_counts,
  file.path(TABLE_DIR, "M1D_celltype_counts_by_patient_sample.csv")
)

# ------------------------------------------------------------
# 4. Explicit review-cluster table
# ------------------------------------------------------------
review_clusters <- annotation_key[
  annotation_key$review_status != "standard",
  ,
  drop = FALSE
]

data.table::fwrite(
  review_clusters,
  file.path(TABLE_DIR, "M1D_clusters_requiring_review.csv")
)

# ------------------------------------------------------------
# 5. Clean publication-style UMAPs
# ------------------------------------------------------------
lineage_order <- c(
  "Hepatocyte_Epithelial",
  "Endothelial",
  "Perivascular_Stromal",
  "Myeloid_DC",
  "T_NK",
  "B_Plasma",
  "Mast",
  "Review_only"
)

obj$lineage_group <- factor(
  obj$lineage_group,
  levels = lineage_order
)

p_lineage <- DimPlot(
  obj,
  reduction = "umap.harmony",
  group.by = "lineage_group",
  raster = TRUE,
  label = TRUE,
  repel = TRUE
) +
  labs(
    title = "Provisional major lineages",
    subtitle = "Broad annotation only; malignancy not yet assigned"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

p_celltype <- DimPlot(
  obj,
  reduction = "umap.harmony",
  group.by = "provisional_celltype",
  raster = TRUE,
  label = TRUE,
  repel = TRUE,
  label.size = 3
) +
  labs(
    title = "Provisional broad cell types"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

p_tissue <- DimPlot(
  obj,
  reduction = "umap.harmony",
  group.by = "tissue",
  raster = TRUE
) +
  labs(title = "Tissue") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

annotation_panel <- p_lineage | p_tissue

ggsave(
  file.path(PLOT_DIR, "M1D_major_lineage_UMAP.png"),
  annotation_panel,
  width = 13,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1D_major_lineage_UMAP.pdf"),
  annotation_panel,
  width = 13,
  height = 6,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1D_provisional_celltype_UMAP.png"),
  p_celltype,
  width = 14,
  height = 9,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1D_provisional_celltype_UMAP.pdf"),
  p_celltype,
  width = 14,
  height = 9,
  bg = "white"
)

# ------------------------------------------------------------
# 6. White-background marker dotplot for the annotations
# ------------------------------------------------------------
marker_panel <- c(
  # Hepatocyte/epithelial
  "ALB","APOA1","CYP3A4","KRT8","KRT18","EPCAM","KRT19",
  # Endothelial
  "PECAM1","VWF","PLVAP","CLEC4G","LYVE1","RAMP3",
  # Pericyte/SMC
  "RGS5","ACTA2","TAGLN",
  # Myeloid/DC
  "LST1","C1QA","FOLR2","GPNMB","FCN1","S100A9",
  "CD1C","CLEC9A","LILRA4","FCGR3B",
  # T/NK
  "CD3D","IL7R","NKG7","KLRD1","GNLY",
  # B/plasma/mast
  "MS4A1","CD79A","MZB1","JCHAIN","TPSAB1","KIT",
  # Cycling
  "MKI67","TOP2A"
)

marker_panel <- marker_panel[
  marker_panel %in% rownames(obj)
]

p_dot <- DotPlot(
  obj,
  features = marker_panel,
  group.by = "provisional_celltype",
  assay = "RNA",
  dot.scale = 5
) +
  RotatedAxis() +
  labs(
    title = "Broad cell-type marker audit",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid.major = element_line(
      linewidth = 0.2,
      colour = "grey90"
    ),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8),
    legend.position = "right"
  )

ggsave(
  file.path(PLOT_DIR, "M1D_broad_annotation_marker_dotplot.png"),
  p_dot,
  width = 16,
  height = 10,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1D_broad_annotation_marker_dotplot.pdf"),
  p_dot,
  width = 16,
  height = 10,
  bg = "white"
)

# ------------------------------------------------------------
# 7. Descriptive composition plot
# ------------------------------------------------------------
comp_plot_df <- lineage_fractions %>%
  filter(lineage_group != "Review_only") %>%
  mutate(
    sample = factor(
      sample,
      levels = c(
        "1NT","2NT","3NT","4NT","5NT",
        "1T","2T","3T","4T","5T"
      )
    ),
    lineage_group = factor(
      lineage_group,
      levels = lineage_order
    )
  )

p_comp <- ggplot(
  comp_plot_df,
  aes(
    x = sample,
    y = fraction_within_sample,
    fill = lineage_group
  )
) +
  geom_col(width = 0.8) +
  facet_grid(~ tissue, scales = "free_x", space = "free_x") +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1)
  ) +
  labs(
    title = "Major-lineage composition by sample",
    subtitle = "Descriptive only — no cell-level MVI significance testing",
    x = NULL,
    y = "Fraction of cells",
    fill = "Lineage"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(PLOT_DIR, "M1D_lineage_composition_by_sample.png"),
  p_comp,
  width = 12,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1D_lineage_composition_by_sample.pdf"),
  p_comp,
  width = 12,
  height = 6.5,
  bg = "white"
)

# ------------------------------------------------------------
# 8. Save annotated full object + lineage subset RDS files
# ------------------------------------------------------------
saveRDS(
  obj,
  file.path(RDS_DIR, "GSE242889_M1D_annotated_broad_atlas.rds"),
  compress = FALSE
)

subset_groups <- c(
  "Hepatocyte_Epithelial",
  "Endothelial",
  "Perivascular_Stromal",
  "Myeloid_DC",
  "T_NK",
  "B_Plasma"
)

for (grp in subset_groups) {
  cells_grp <- rownames(obj@meta.data)[
    as.character(obj$lineage_group) == grp
  ]

  if (length(cells_grp) == 0) next

  sobj <- subset(obj, cells = cells_grp)

  safe_name <- gsub("[^A-Za-z0-9]+", "_", grp)

  saveRDS(
    sobj,
    file.path(
      RDS_DIR,
      paste0("GSE242889_M1D_", safe_name, ".rds")
    ),
    compress = FALSE
  )

  writeLines(
    cells_grp,
    file.path(
      TABLE_DIR,
      paste0("M1D_cells_", safe_name, ".txt")
    )
  )

  rm(sobj)
  invisible(gc())
}

# ------------------------------------------------------------
# 9. Reproducibility + report
# ------------------------------------------------------------
writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M1D_sessionInfo.txt")
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M1D REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Cells annotated: ", ncol(obj)),
  paste0("Clusters annotated: ", length(unique(cluster_chr))),
  "",
  "KEY RULE:",
  "Hepatocyte-like and EPCAM/KRT19 epithelial clusters remain PROVISIONAL.",
  "They are not called malignant until CNV/tumor-origin validation.",
  "",
  "Review-only mixed cluster:",
  "Cluster 14 = mixed plasma/hepatocyte + elevated mitochondrial fraction.",
  "",
  "Patient-dominant hepatocyte-like clusters are retained for CNV review rather than discarded.",
  "",
  "NEXT STAGE:",
  "M1E = hepatocyte/epithelial malignancy audit using tumor-vs-adjacent origin and CNV evidence.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 02_plots/M1D_major_lineage_UMAP.png",
  "2) 02_plots/M1D_provisional_celltype_UMAP.png",
  "3) 02_plots/M1D_broad_annotation_marker_dotplot.png",
  "4) 02_plots/M1D_lineage_composition_by_sample.png",
  "5) 01_tables/M1D_locked_provisional_annotation_key.csv",
  "6) 01_tables/M1D_lineage_fractions_by_patient_sample.csv"
)

writeLines(
  report,
  file.path(OUT_DIR, "M1D_REPORT.txt")
)

cat("\n============================================================\n")
cat("M1D COMPLETE\n")
cat("============================================================\n")
cat("Cells:", ncol(obj), "\n")
cat("Clusters:", length(unique(cluster_chr)), "\n")
cat("Next: M1E malignant/CNV audit.\n")
cat("End:", as.character(Sys.time()), "\n")
