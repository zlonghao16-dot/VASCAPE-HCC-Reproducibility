# ============================================================
# VASCAPE-HCC
# M1E-E — Freeze patient x cluster CNV-supported malignant candidates
#
# INPUT
# 1) M1D annotated broad atlas RDS
# 2) M1E-D tumor epithelial combined CNV/origin audit CSV
#
# PURPOSE
# - Convert CopyKAT + tumor-origin evidence into a LOCKED,
#   patient-specific malignant-candidate definition.
# - NEVER label malignancy by cluster number alone.
# - Save a primary malignant-candidate RDS for M1F.
# - No MVI statistical testing is performed here.
#
# PRIMARY malignant definition:
#   Tumor hepatocyte/epithelial cells belonging to a patient x cluster
#   state classified as "Tier_A_CNV_plus_origin".
#
# IMPORTANT:
# These are called "CNV-supported malignant candidates", not an
# absolute histopathologic truth. Orthogonal CNV sensitivity analysis
# can be added later without blocking the project.
# ============================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")

INPUT_RDS <- file.path(
  M1_DIR,
  "07_M1D_Annotation",
  "03_RDS",
  "GSE242889_M1D_annotated_broad_atlas.rds"
)

AUDIT_CSV <- file.path(
  M1_DIR,
  "08_M1E_CopyKAT_Audit",
  "01_tables",
  "M1E_D_tumor_epithelial_combined_CNV_origin_audit.csv"
)

OUT_DIR <- file.path(
  M1_DIR,
  "09_M1E_E_Malignancy_Freeze"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

pkgs <- c("Seurat", "data.table", "dplyr", "ggplot2", "patchwork")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss) > 0) {
  install.packages(
    miss,
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

cat("============================================================\n")
cat("VASCAPE-HCC M1E-E — MALIGNANCY FREEZE\n")
cat("============================================================\n")

if (!file.exists(INPUT_RDS)) stop("Missing input RDS: ", INPUT_RDS)
if (!file.exists(AUDIT_CSV)) stop("Missing audit CSV: ", AUDIT_CSV)

obj <- readRDS(INPUT_RDS)
audit <- fread(AUDIT_CSV, data.table = FALSE)

required_meta <- c(
  "patient_id", "sample", "tissue", "MVI",
  "broad_cluster", "provisional_celltype", "lineage_group"
)

missing_meta <- setdiff(required_meta, colnames(obj@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing Seurat metadata: ", paste(missing_meta, collapse = ", "))
}

# ------------------------------------------------------------
# 1. Standardize audit keys
# ------------------------------------------------------------
audit$patient_id <- as.character(audit$patient_id)
audit$tissue <- as.character(audit$tissue)
audit$broad_cluster <- as.character(audit$broad_cluster)
audit$provisional_celltype <- as.character(audit$provisional_celltype)

audit$state_key <- paste(
  audit$patient_id,
  audit$tissue,
  audit$broad_cluster,
  sep = "||"
)

if (anyDuplicated(audit$state_key)) {
  stop("Duplicate patient x tissue x cluster keys exist in audit table.")
}

# State-level frozen call
audit$locked_state_call <- "Tier_C_uncertain"

audit$locked_state_call[
  audit$combined_audit_tier == "Tier_A_CNV_plus_origin"
] <- "CNV_supported_malignant_primary"

audit$locked_state_call[
  audit$combined_audit_tier == "Tier_B_probable"
] <- "probable_malignant_sensitivity"

audit$locked_state_call[
  audit$combined_audit_tier == "Tier_C_uncertain" &
  audit$CNV_evidence == "insufficient_cells" &
  audit$tumor_origin_evidence == "strong_tumor_enrichment"
] <- "tumor_enriched_CNV_insufficient"

audit$locked_state_call[
  audit$combined_audit_tier == "Tier_C_uncertain" &
  audit$CNV_evidence == "weak_CNV_support" &
  audit$tumor_origin_evidence %in%
    c("strong_tumor_enrichment", "moderate_tumor_enrichment")
] <- "tumor_enriched_CNV_weak"

audit$locked_state_call[
  audit$tumor_origin_evidence == "mixed_origin"
] <- "uncertain_mixed_origin"

# Save the exact frozen state dictionary
locked_key <- audit[, c(
  "patient_id", "tissue", "broad_cluster",
  "provisional_celltype",
  "n_tested", "n_aneuploid", "n_diploid", "n_not_defined",
  "aneuploid_fraction",
  "Adjacent", "Tumor", "tumor_fraction_full",
  "CNV_evidence", "tumor_origin_evidence",
  "combined_audit_tier", "locked_state_call"
)]

fwrite(
  locked_key,
  file.path(TABLE_DIR, "M1E_E_LOCKED_patient_cluster_malignancy_key.csv")
)

# ------------------------------------------------------------
# 2. Attach patient-specific calls to every Seurat cell
# ------------------------------------------------------------
md <- obj@meta.data

cell_patient <- as.character(md$patient_id)
cell_tissue <- as.character(md$tissue)
cell_cluster <- as.character(md$broad_cluster)
cell_lineage <- as.character(md$lineage_group)

cell_key <- paste(
  cell_patient,
  cell_tissue,
  cell_cluster,
  sep = "||"
)

lookup <- setNames(
  audit$locked_state_call,
  audit$state_key
)

call <- rep("non_epithelial", nrow(md))

# Keep review-only cells explicit
call[cell_lineage == "Review_only"] <- "review_only_excluded"

# Adjacent hepatocyte/epithelial cells are reference/normal-context,
# not primary malignant candidates.
idx_adj_epi <- (
  cell_lineage == "Hepatocyte_Epithelial" &
  cell_tissue == "Adjacent"
)
call[idx_adj_epi] <- "adjacent_hepatocyte_epithelial_reference"

# Tumor hepatocyte/epithelial cells get patient x cluster audit calls.
idx_tumor_epi <- (
  cell_lineage == "Hepatocyte_Epithelial" &
  cell_tissue == "Tumor"
)

mapped <- unname(lookup[cell_key[idx_tumor_epi]])
mapped[is.na(mapped)] <- "tumor_epithelial_no_audit"
call[idx_tumor_epi] <- mapped

obj$malignancy_call_locked <- unname(call)

# ------------------------------------------------------------
# 3. Freeze primary malignant cells
# ------------------------------------------------------------
primary_cells <- rownames(md)[
  obj$malignancy_call_locked ==
    "CNV_supported_malignant_primary"
]

if (length(primary_cells) == 0) {
  stop("No primary malignant candidate cells were selected.")
}

obj_primary <- subset(obj, cells = primary_cells)

# ------------------------------------------------------------
# 4. Patient and cluster summaries
# ------------------------------------------------------------
primary_md <- obj_primary@meta.data
primary_md$cell_id <- rownames(primary_md)

primary_counts_patient <- primary_md %>%
  transmute(
    patient_id = as.character(patient_id),
    MVI = as.character(MVI)
  ) %>%
  count(patient_id, MVI, name = "n_primary_malignant_cells") %>%
  arrange(patient_id)

fwrite(
  primary_counts_patient,
  file.path(TABLE_DIR, "M1E_E_primary_malignant_counts_by_patient.csv")
)

primary_counts_cluster <- primary_md %>%
  transmute(
    patient_id = as.character(patient_id),
    MVI = as.character(MVI),
    broad_cluster = as.character(broad_cluster),
    provisional_celltype = as.character(provisional_celltype)
  ) %>%
  count(
    patient_id, MVI, broad_cluster, provisional_celltype,
    name = "n_primary_malignant_cells"
  ) %>%
  arrange(patient_id, as.integer(broad_cluster))

fwrite(
  primary_counts_cluster,
  file.path(TABLE_DIR, "M1E_E_primary_malignant_counts_by_patient_cluster.csv")
)

# Full malignancy-call counts
call_counts <- obj@meta.data %>%
  transmute(
    patient_id = as.character(patient_id),
    sample = as.character(sample),
    tissue = as.character(tissue),
    MVI = as.character(MVI),
    malignancy_call_locked = as.character(malignancy_call_locked)
  ) %>%
  count(
    patient_id, sample, tissue, MVI, malignancy_call_locked,
    name = "n_cells"
  )

fwrite(
  call_counts,
  file.path(TABLE_DIR, "M1E_E_all_cell_malignancy_call_counts.csv")
)

# Fraction of tumor hepatocyte/epithelial compartment retained as primary
tumor_epi_md <- obj@meta.data[
  as.character(obj$lineage_group) == "Hepatocyte_Epithelial" &
  as.character(obj$tissue) == "Tumor",
  ,
  drop = FALSE
]

tumor_epi_summary <- tumor_epi_md %>%
  mutate(
    patient_id = as.character(patient_id),
    MVI = as.character(MVI),
    primary = malignancy_call_locked ==
      "CNV_supported_malignant_primary"
  ) %>%
  group_by(patient_id, MVI) %>%
  summarise(
    n_tumor_hepatocyte_epithelial = n(),
    n_primary_malignant = sum(primary),
    primary_fraction =
      n_primary_malignant / n_tumor_hepatocyte_epithelial,
    .groups = "drop"
  )

fwrite(
  tumor_epi_summary,
  file.path(TABLE_DIR, "M1E_E_primary_fraction_within_tumor_epithelial.csv")
)

# ------------------------------------------------------------
# 5. Prespecified sufficiency gate
# ------------------------------------------------------------
MIN_PRIMARY_PER_PATIENT <- 500L

sufficiency <- primary_counts_patient %>%
  mutate(
    minimum_required = MIN_PRIMARY_PER_PATIENT,
    patient_sufficiency = ifelse(
      n_primary_malignant_cells >= MIN_PRIMARY_PER_PATIENT,
      "PASS",
      "REVIEW"
    )
  )

fwrite(
  sufficiency,
  file.path(TABLE_DIR, "M1E_E_patient_cell_sufficiency_gate.csv")
)

if (!all(sufficiency$patient_sufficiency == "PASS")) {
  warning(
    "At least one patient has fewer than ",
    MIN_PRIMARY_PER_PATIENT,
    " primary malignant cells."
  )
}

# ------------------------------------------------------------
# 6. Save cell lists and RDS objects
# ------------------------------------------------------------
writeLines(
  primary_cells,
  file.path(TABLE_DIR, "M1E_E_PRIMARY_malignant_cell_ids.txt")
)

saveRDS(
  obj_primary,
  file.path(
    RDS_DIR,
    "GSE242889_M1E_E_PRIMARY_CNV_supported_malignant_candidates.rds"
  ),
  compress = FALSE
)

saveRDS(
  obj,
  file.path(
    RDS_DIR,
    "GSE242889_M1E_E_full_atlas_with_locked_malignancy_calls.rds"
  ),
  compress = FALSE
)

# ------------------------------------------------------------
# 7. Figures
# ------------------------------------------------------------
# A. Primary malignant cells only, by patient / MVI
p_patient <- DimPlot(
  obj_primary,
  reduction = "umap.harmony",
  group.by = "patient_id",
  raster = TRUE
) +
  labs(
    title = "CNV-supported malignant candidates",
    subtitle = "Patient-specific Tier-A CNV + tumor-origin definition"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

p_mvi <- DimPlot(
  obj_primary,
  reduction = "umap.harmony",
  group.by = "MVI",
  raster = TRUE
) +
  labs(
    title = "MVI status",
    subtitle = "Visualization only; no cell-level significance test"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

p_primary <- p_patient | p_mvi

ggsave(
  file.path(PLOT_DIR, "M1E_E_primary_malignant_UMAP.png"),
  p_primary,
  width = 13,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1E_E_primary_malignant_UMAP.pdf"),
  p_primary,
  width = 13,
  height = 6,
  bg = "white"
)

# B. Patient cell counts
p_counts <- ggplot(
  primary_counts_patient,
  aes(
    x = patient_id,
    y = n_primary_malignant_cells,
    fill = MVI
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = n_primary_malignant_cells),
    vjust = -0.3,
    size = 3.5
  ) +
  labs(
    title = "Primary CNV-supported malignant cells retained per patient",
    x = NULL,
    y = "Cells",
    fill = "MVI"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(PLOT_DIR, "M1E_E_primary_malignant_cell_counts.png"),
  p_counts,
  width = 7.5,
  height = 5,
  dpi = 300,
  bg = "white"
)

# C. Fraction retained within tumor epithelial compartment
p_fraction <- ggplot(
  tumor_epi_summary,
  aes(
    x = patient_id,
    y = primary_fraction,
    fill = MVI
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(
      label = sprintf("%.1f%%", 100 * primary_fraction)
    ),
    vjust = -0.3,
    size = 3.5
  ) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "Fraction of tumor hepatocyte/epithelial cells retained",
    subtitle = "Primary = patient x cluster Tier-A CNV + tumor-origin support",
    x = NULL,
    y = "Primary malignant fraction",
    fill = "MVI"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(PLOT_DIR, "M1E_E_primary_fraction_within_tumor_epithelial.png"),
  p_fraction,
  width = 7.5,
  height = 5,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------
# 8. Report
# ------------------------------------------------------------
writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M1E_E_sessionInfo.txt")
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M1E-E MALIGNANCY FREEZE REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Primary malignant candidate cells: ", ncol(obj_primary)),
  paste0(
    "Patients passing >= ",
    MIN_PRIMARY_PER_PATIENT,
    " cell sufficiency gate: ",
    sum(sufficiency$patient_sufficiency == "PASS"),
    "/5"
  ),
  "",
  "LOCKED PRIMARY RULE:",
  "Tumor Hepatocyte_Epithelial cells are primary malignant candidates",
  "only when their patient x cluster state is Tier_A_CNV_plus_origin.",
  "",
  "Cluster number alone is never used as the malignant label.",
  "MVI status was not used to define malignancy.",
  "",
  "NEXT:",
  "M1F = patient-aware malignant transcriptional-program discovery.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M1E_E_LOCKED_patient_cluster_malignancy_key.csv",
  "2) 01_tables/M1E_E_primary_malignant_counts_by_patient.csv",
  "3) 01_tables/M1E_E_primary_malignant_counts_by_patient_cluster.csv",
  "4) 01_tables/M1E_E_primary_fraction_within_tumor_epithelial.csv",
  "5) 01_tables/M1E_E_patient_cell_sufficiency_gate.csv",
  "6) 02_plots/M1E_E_primary_malignant_UMAP.png"
)

writeLines(
  report,
  file.path(OUT_DIR, "M1E_E_REPORT.txt")
)

cat("\n============================================================\n")
cat("M1E-E COMPLETE\n")
cat("============================================================\n")
cat("Primary malignant candidates:", ncol(obj_primary), "\n")
cat(
  "Patients passing cell sufficiency gate:",
  sum(sufficiency$patient_sufficiency == "PASS"),
  "/5\n"
)
cat("Output:", OUT_DIR, "\n")
