# ============================================================
# VASCAPE-HCC
# M3B-A2 - Pre-spatial cross-lineage transferability audit
#
# PURPOSE
# M3B-A successfully froze multicellular programs using the discovery
# scRNA atlas without spatial information. Before projecting those
# programs into mixed-cell Visium spots, this script performs a second,
# spatial-blind transferability audit:
#
#   1) preserve every M3B-A parent signature unchanged for provenance;
#   2) quantify cross-lineage expression leakage in the original scRNA data;
#   3) remove direct overlap with frozen VRI genes from projection forms;
#   4) create projection-safe spatial cores for non-malignant programs;
#   5) classify frozen malignant RMPs as spatially eligible or context-only;
#   6) make NO use of M3A/M3B spatial association results.
#
# IMPORTANT
# This is not post-hoc rescue. It runs before M3B-B and uses only the
# original GSE242889 discovery atlas plus already-frozen signatures.
# Parent signatures are never overwritten.
# ============================================================

rm(list = ls())
invisible(gc())

options(stringsAsFactors = FALSE)
options(timeout = max(3600, getOption("timeout")))
options(future.globals.maxSize = 12 * 1024^3)

# ------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------
PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")

M1D_RDS <- file.path(
  M1_DIR,
  "07_M1D_Annotation",
  "03_RDS",
  "GSE242889_M1D_annotated_broad_atlas.rds"
)

MALIGNANT_RDS <- file.path(
  M1_DIR,
  "09_M1E_E_Malignancy_Freeze",
  "03_RDS",
  "GSE242889_M1E_E_PRIMARY_CNV_supported_malignant_candidates.rds"
)

M3BA_DIR <- file.path(
  PROJECT_DIR,
  "04_M3B_Spatial_Ecotype",
  "00_M3B_A_Signature_Freeze"
)

PARENT_FILE <- file.path(
  M3BA_DIR,
  "01_tables",
  "M3B_A_FROZEN_multicellular_programs.csv"
)

VRI50_FILE <- file.path(
  M1_DIR,
  "14_M2C_Vascular_Remodeling_Axis",
  "01_tables",
  "M2C_FROZEN_VRI_signature.csv"
)

VRI_CORE_FILE <- file.path(
  M1_DIR,
  "15_M2C2_Cross_Lineage_Audit",
  "01_tables",
  "M2C2_FROZEN_EC_CORE_VRI_signature.csv"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "04_M3B_Spatial_Ecotype",
  "01_M3B_A2_Transferability_Audit"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M3B_A2_console_log.txt")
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
log_msg("VASCAPE-HCC M3B-A2 - CROSS-LINEAGE TRANSFERABILITY AUDIT")
log_msg("============================================================")
log_msg("Start: ", as.character(Sys.time()))

# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------
required_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table",
  "dplyr", "tidyr", "ggplot2", "patchwork"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing R package(s): ",
    paste(missing_pkgs, collapse = ", "),
    ". Install once, then rerun."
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
})

# ------------------------------------------------------------
# 2. Pre-specified audit constants
# ------------------------------------------------------------
MIN_TARGET_CELLS <- 20L
MIN_OFFTARGET_CELLS <- 20L
MIN_TARGET_PATIENTS <- 2L
MIN_CORE_GENES <- 8L
MIN_CORE_ANCHORS <- 1L
MIN_GENE_COVERAGE <- 0.70

# Gene-level cross-lineage core rule for newly frozen non-malignant programs.
# These margins are applied to equal-patient means, not pooled cells.
CROSS_EXPR_MARGIN <- 0.10
CROSS_DETECT_MARGIN <- 0.05

# Malignant-RMP projection eligibility. RMP parent genes are never re-selected.
MIN_RMP_EVALUABLE_PATIENTS <- 4L
MIN_RMP_TARGET_TOP_PATIENTS <- 4L
MIN_RMP_MEDIAN_SCORE_MARGIN <- 0.10

# Content hazards that make an RMP unsafe to interpret as a malignant program
# in mixed Visium spots, regardless of spatial behavior.
MAX_RMP_IMMUNE_FRACTION <- 0.20
MAX_RMP_LIVER_AMBIENT_FRACTION <- 0.30
MAX_RMP_ENDOTHELIAL_FRACTION <- 0.20
MAX_RMP_GENERIC_CYCLE_FRACTION <- 0.40

PRIMARY_NONMALIGNANT <- c(
  "MYE_Kupffer_FOLR2_MARCO",
  "MYE_TAM_C1Q_GPNMB",
  "MYE_Monocyte_FCN1_S100A8A9",
  "MYE_Neutrophil_FCGR3B_CXCR2",
  "STR_Pericyte_SMC_RGS5_ACTA2",
  "LYM_T_IL7R",
  "LYM_NK_NKT_cytotoxic"
)

AUDIT_CLASSES <- c(
  "Malignant",
  "Hepatocyte_Epithelial",
  "Endothelial",
  "Myeloid_DC",
  "Perivascular_Stromal",
  "T_NK",
  "B_Plasma",
  "Mast"
)

# Curated hazard dictionaries are used for audit/classification only.
# For immune programs, immune genes are biologically expected and are NOT
# removed by the hazard dictionary; empirical cross-lineage specificity is
# the gene-level gate for non-malignant spatial cores.
IMMUNE_GENERAL <- unique(c(
  "PTPRC", "TRAC", "TRBC1", "TRBC2", "CD3D", "CD3E", "CD3G",
  "CD2", "CD7", "CD52", "SRGN", "CCL5", "CCL4", "CCL4L2",
  "NKG7", "GNLY", "GZMA", "GZMB", "KLRD1", "IL7R", "LTB",
  "CTSW", "GIMAP7", "HOPX", "FYB1", "HCST", "ARHGDIB",
  "TYROBP", "FCER1G", "ITGB2", "LST1", "AIF1", "CTSS", "LYZ",
  "MS4A7", "C1QA", "C1QB", "C1QC", "S100A4"
))

LIVER_AMBIENT <- unique(c(
  "ALB", "APOA1", "APOA2", "APOC1", "APOC3", "APOH", "TTR",
  "SERPINA1", "SERPINA6", "SERPINC1", "SERPIND1",
  "F2", "FGA", "FGB", "FGG", "FGL1", "KNG1",
  "ORM1", "ORM2", "HPX", "AHSG", "AMBP", "GC", "RBP4",
  "AGXT", "CPS1", "HMGCS2", "BHMT", "FABP1", "HAMP",
  "CYP2E1", "CYP3A4", "CYP2C9", "ADH1B", "ADH1C", "ADH4",
  "ALDOB", "PCK1", "TAT", "HPD", "OTC", "SLC2A2",
  "ASGR1", "ASGR2", "CPB2", "ITIH1", "ITIH2", "ITIH3",
  "C4BPA", "C4BPB", "CFHR1", "VTN", "HRG", "APCS", "AZGP1",
  "PAH", "TF", "CP"
))

ENDOTHELIAL_GENERAL <- unique(c(
  "PECAM1", "VWF", "CDH5", "KDR", "ENG", "EMCN", "RAMP2", "ESAM",
  "RNASE1", "PLVAP", "RAMP3", "PTPRB", "EGFL7", "CA4", "ACKR1",
  "CLEC4G", "LYVE1", "OIT3", "FCN2", "STAB2", "ERG", "KLF2"
))

GENERIC_CELL_CYCLE <- unique(c(
  "MKI67", "TOP2A", "TYMS", "PCLAF", "TK1", "CENPF", "UBE2C",
  "BIRC5", "CDK1", "NUSAP1", "TPX2", "CCNB1", "CCNB2", "CDC20",
  "RRM2", "STMN1", "PTTG1", "AURKA", "CENPE", "NUF2", "ASPM",
  "HMMR", "UBE2T", "PCNA", "MCM4", "DTL", "ZWINT", "FANCI",
  "ESCO2", "DEPDC1", "KIF23", "KIF11", "KIF2C", "CDKN3"
))

# ------------------------------------------------------------
# 3. Input checks and load
# ------------------------------------------------------------
required_files <- c(
  M1D_RDS, MALIGNANT_RDS, PARENT_FILE, VRI50_FILE, VRI_CORE_FILE
)

for (f in required_files) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}

parent <- fread(PARENT_FILE, data.table = FALSE)
vri50 <- fread(VRI50_FILE, data.table = FALSE)
vricore <- fread(VRI_CORE_FILE, data.table = FALSE)

required_parent_cols <- c(
  "program_id", "compartment", "analysis_tier", "gene_rank", "gene"
)

if (!all(required_parent_cols %in% colnames(parent))) {
  stop(
    "M3B-A parent signature file lacks required columns: ",
    paste(setdiff(required_parent_cols, colnames(parent)), collapse = ", ")
  )
}

if (!"anchor_gene" %in% colnames(parent)) parent$anchor_gene <- FALSE
if (!"target_state" %in% colnames(parent)) parent$target_state <- NA_character_
if (!"lineage_group" %in% colnames(parent)) parent$lineage_group <- NA_character_

parent$program_id <- as.character(parent$program_id)
parent$gene <- as.character(parent$gene)
parent$target_state <- as.character(parent$target_state)
parent$lineage_group <- as.character(parent$lineage_group)
parent$anchor_gene <- as.logical(parent$anchor_gene)
parent$anchor_gene[is.na(parent$anchor_gene)] <- FALSE

VRI50_GENES <- unique(as.character(vri50$gene))
VRI_CORE_GENES <- unique(as.character(vricore$gene))
VRI_ANY_GENES <- unique(c(VRI50_GENES, VRI_CORE_GENES))

obj <- readRDS(M1D_RDS)
mal_obj <- readRDS(MALIGNANT_RDS)
DefaultAssay(obj) <- "RNA"

required_meta <- c(
  "patient_id", "provisional_celltype", "lineage_group",
  "annotation_review_status"
)
missing_meta <- setdiff(required_meta, colnames(obj@meta.data))
if (length(missing_meta) > 0) {
  stop("M1D object missing metadata: ", paste(missing_meta, collapse = ", "))
}

# Join RNA layers before normalization so every cell is represented in one
# normalized data matrix under Seurat v5.
if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts")
  if (length(count_layers) > 1) {
    log_msg("Joining ", length(count_layers), " RNA count layers in M1D object...")
    obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  }
}

obj <- NormalizeData(
  obj,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

get_rna_data <- function(sobj) {
  DefaultAssay(sobj) <- "RNA"

  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    lays <- SeuratObject::Layers(sobj[["RNA"]], search = "^data$")
    if (length(lays) == 0) {
      lays <- SeuratObject::Layers(sobj[["RNA"]], search = "^data")
    }
    if (length(lays) != 1) {
      stop("Expected exactly one normalized RNA data layer after JoinLayers/NormalizeData.")
    }
    return(
      SeuratObject::LayerData(
        sobj,
        assay = "RNA",
        layer = lays[1]
      )
    )
  }

  SeuratObject::GetAssayData(sobj, assay = "RNA", slot = "data")
}

malignant_barcodes <- intersect(colnames(obj), colnames(mal_obj))
malignant_recovery <- length(malignant_barcodes) / max(1, ncol(mal_obj))

log_msg(
  "Recovered malignant barcodes in M1D atlas: ",
  length(malignant_barcodes), "/", ncol(mal_obj),
  " (", round(malignant_recovery * 100, 2), "%)"
)

if (malignant_recovery < 0.90) {
  stop(
    "<90% of M1E-E malignant barcodes were recovered in the M1D atlas. ",
    "Do not continue until barcode provenance is checked."
  )
}

md <- obj@meta.data
md$barcode <- rownames(md)
md$patient_id <- as.character(md$patient_id)
md$provisional_celltype <- as.character(md$provisional_celltype)
md$lineage_group <- as.character(md$lineage_group)
md$annotation_review_status <- as.character(md$annotation_review_status)
md$is_malignant <- md$barcode %in% malignant_barcodes

md$audit_class <- NA_character_
md$audit_class[md$is_malignant] <- "Malignant"

standard_nonmal <-
  !md$is_malignant &
  md$annotation_review_status == "standard" &
  md$lineage_group %in% setdiff(AUDIT_CLASSES, "Malignant")

md$audit_class[standard_nonmal] <- md$lineage_group[standard_nonmal]

audit_cells <- md$barcode[!is.na(md$audit_class)]

X_all <- get_rna_data(obj)
program_genes <- unique(parent$gene)
genes_present <- intersect(program_genes, rownames(X_all))
X <- X_all[genes_present, audit_cells, drop = FALSE]

# Defensive invariant for all downstream character indexing.
if (!all(colnames(X) %in% md$barcode)) {
  stop("Internal barcode alignment error: X contains columns absent from metadata.")
}

log_msg(
  "Audit cells: ", length(audit_cells),
  "; parent-program genes present: ", length(genes_present),
  "/", length(program_genes)
)

# ------------------------------------------------------------
# 4. Audit-cell composition
# ------------------------------------------------------------
audit_composition <- md %>%
  filter(!is.na(audit_class)) %>%
  count(patient_id, audit_class, name = "n_cells") %>%
  arrange(patient_id, audit_class)

fwrite(
  audit_composition,
  file.path(TABLE_DIR, "M3B_A2_audit_cell_composition.csv")
)

# ------------------------------------------------------------
# 5. Helpers
# ------------------------------------------------------------
safe_row_mean <- function(mat, cells) {
  # HOTFIX v1.1: `mat` is restricted to audit_cells, whereas cells selected
  # from metadata can occasionally include barcodes outside that matrix.
  # Always intersect with matrix columns before character subsetting.
  cells <- intersect(as.character(cells), colnames(mat))
  if (length(cells) == 0) return(rep(NA_real_, nrow(mat)))
  Matrix::rowMeans(mat[, cells, drop = FALSE])
}

safe_row_detect <- function(mat, cells) {
  # Same defensive barcode alignment as safe_row_mean().
  cells <- intersect(as.character(cells), colnames(mat))
  if (length(cells) == 0) return(rep(NA_real_, nrow(mat)))
  Matrix::rowMeans(mat[, cells, drop = FALSE] > 0)
}

safe_max <- function(x) {
  if (all(!is.finite(x))) return(NA_real_)
  max(x[is.finite(x)])
}

safe_which_max_name <- function(x) {
  if (all(!is.finite(x))) return(NA_character_)
  names(x)[which.max(replace(x, !is.finite(x), -Inf))]
}

# Equal-patient gene-level target vs off-lineage audit.
# target_mode is either "STATE" or "MALIGNANT".
gene_cross_lineage_audit <- function(
    genes,
    target_mode,
    target_state = NA_character_,
    target_lineage = NA_character_
) {

  genes <- unique(genes)
  genes_use <- intersect(genes, rownames(X))

  if (length(genes_use) == 0) {
    return(data.frame())
  }

  patients <- sort(unique(md$patient_id))

  target_mean_by_patient <- matrix(
    NA_real_, nrow = length(genes_use), ncol = length(patients),
    dimnames = list(genes_use, patients)
  )
  target_det_by_patient <- target_mean_by_patient
  target_n_by_patient <- setNames(rep(0L, length(patients)), patients)

  for (p in patients) {
    if (identical(target_mode, "MALIGNANT")) {
      cells_t <- md$barcode[
        md$patient_id == p & md$audit_class == "Malignant"
      ]
    } else {
      cells_t <- md$barcode[
        md$patient_id == p &
          !md$is_malignant &
          md$annotation_review_status == "standard" &
          md$provisional_celltype == target_state
      ]
    }

    # HOTFIX v1.1: X contains only audit_cells; align metadata-selected
    # barcodes to the actual expression matrix before counting/subsetting.
    cells_t <- intersect(as.character(cells_t), colnames(X))
    target_n_by_patient[p] <- length(cells_t)

    if (length(cells_t) >= MIN_TARGET_CELLS) {
      target_mean_by_patient[, p] <- safe_row_mean(X[genes_use, , drop = FALSE], cells_t)
      target_det_by_patient[, p] <- safe_row_detect(X[genes_use, , drop = FALSE], cells_t)
    }
  }

  target_mean_equal <- rowMeans(target_mean_by_patient, na.rm = TRUE)
  target_det_equal <- rowMeans(target_det_by_patient, na.rm = TRUE)
  target_mean_equal[rowSums(is.finite(target_mean_by_patient)) == 0] <- NA_real_
  target_det_equal[rowSums(is.finite(target_det_by_patient)) == 0] <- NA_real_

  if (identical(target_mode, "MALIGNANT")) {
    off_classes <- setdiff(AUDIT_CLASSES, "Malignant")
  } else {
    off_classes <- setdiff(AUDIT_CLASSES, c("Malignant", target_lineage))
    # Malignant is also a relevant off-target source for non-malignant
    # projection signatures in mixed tumor spots.
    off_classes <- c("Malignant", off_classes)
  }

  off_mean <- matrix(
    NA_real_, nrow = length(genes_use), ncol = length(off_classes),
    dimnames = list(genes_use, off_classes)
  )
  off_det <- off_mean

  for (cl in off_classes) {
    class_mean_by_patient <- matrix(
      NA_real_, nrow = length(genes_use), ncol = length(patients),
      dimnames = list(genes_use, patients)
    )
    class_det_by_patient <- class_mean_by_patient

    for (p in patients) {
      cells_o <- md$barcode[
        md$patient_id == p & md$audit_class == cl
      ]
      cells_o <- intersect(as.character(cells_o), colnames(X))

      if (length(cells_o) >= MIN_OFFTARGET_CELLS) {
        class_mean_by_patient[, p] <- safe_row_mean(
          X[genes_use, , drop = FALSE], cells_o
        )
        class_det_by_patient[, p] <- safe_row_detect(
          X[genes_use, , drop = FALSE], cells_o
        )
      }
    }

    off_mean[, cl] <- rowMeans(class_mean_by_patient, na.rm = TRUE)
    off_det[, cl] <- rowMeans(class_det_by_patient, na.rm = TRUE)

    off_mean[rowSums(is.finite(class_mean_by_patient)) == 0, cl] <- NA_real_
    off_det[rowSums(is.finite(class_det_by_patient)) == 0, cl] <- NA_real_
  }

  max_other_mean <- apply(off_mean, 1, safe_max)
  max_other_detect <- apply(off_det, 1, safe_max)
  max_other_lineage <- apply(off_mean, 1, safe_which_max_name)
  max_other_detect_lineage <- apply(off_det, 1, safe_which_max_name)

  data.frame(
    gene = genes_use,
    n_target_patients = rowSums(is.finite(target_mean_by_patient)),
    target_mean_equal_patient = target_mean_equal,
    max_other_mean_equal_patient = max_other_mean,
    target_minus_max_other_expr = target_mean_equal - max_other_mean,
    max_other_lineage = max_other_lineage,
    target_detect_equal_patient = target_det_equal,
    max_other_detect_equal_patient = max_other_detect,
    target_minus_max_other_detect = target_det_equal - max_other_detect,
    max_other_detect_lineage = max_other_detect_lineage,
    stringsAsFactors = FALSE
  )
}

program_score_patient_audit <- function(
    genes,
    target_mode,
    target_state = NA_character_,
    target_lineage = NA_character_
) {

  genes_use <- intersect(unique(genes), rownames(X))
  if (length(genes_use) < 2) return(data.frame())

  M <- as.matrix(X[genes_use, , drop = FALSE])
  gmean <- rowMeans(M, na.rm = TRUE)
  gsd <- apply(M, 1, stats::sd, na.rm = TRUE)
  gsd[!is.finite(gsd) | gsd <= 1e-8] <- 1
  Z <- sweep(M, 1, gmean, "-")
  Z <- sweep(Z, 1, gsd, "/")
  score <- colMeans(Z, na.rm = TRUE)

  patients <- sort(unique(md$patient_id))
  out <- list()
  k <- 0L

  if (identical(target_mode, "MALIGNANT")) {
    off_classes <- setdiff(AUDIT_CLASSES, "Malignant")
  } else {
    off_classes <- c(
      "Malignant",
      setdiff(AUDIT_CLASSES, c("Malignant", target_lineage))
    )
  }

  for (p in patients) {
    if (identical(target_mode, "MALIGNANT")) {
      cells_t <- md$barcode[
        md$patient_id == p & md$audit_class == "Malignant"
      ]
    } else {
      cells_t <- md$barcode[
        md$patient_id == p &
          !md$is_malignant &
          md$annotation_review_status == "standard" &
          md$provisional_celltype == target_state
      ]
    }

    # HOTFIX v1.1: score is defined only for colnames(X).
    cells_t <- intersect(as.character(cells_t), names(score))
    if (length(cells_t) < MIN_TARGET_CELLS) next

    target_mean <- mean(score[cells_t], na.rm = TRUE)

    off_means <- setNames(rep(NA_real_, length(off_classes)), off_classes)
    off_ns <- setNames(rep(0L, length(off_classes)), off_classes)

    for (cl in off_classes) {
      cells_o <- md$barcode[
        md$patient_id == p & md$audit_class == cl
      ]
      cells_o <- intersect(as.character(cells_o), names(score))
      off_ns[cl] <- length(cells_o)
      if (length(cells_o) >= MIN_OFFTARGET_CELLS) {
        off_means[cl] <- mean(score[cells_o], na.rm = TRUE)
      }
    }

    if (all(!is.finite(off_means))) next

    max_off <- max(off_means, na.rm = TRUE)
    max_class <- names(off_means)[which.max(replace(off_means, !is.finite(off_means), -Inf))]

    k <- k + 1L
    out[[k]] <- data.frame(
      patient_id = p,
      n_target_cells = length(cells_t),
      target_mean_score = target_mean,
      max_offtarget_mean_score = max_off,
      max_offtarget_class = max_class,
      score_margin = target_mean - max_off,
      target_is_top = target_mean > max_off,
      stringsAsFactors = FALSE
    )
  }

  if (length(out) == 0) return(data.frame())
  bind_rows(out)
}

# ------------------------------------------------------------
# 6. Parent-program gene-content hazard and overlap audit
# ------------------------------------------------------------
program_ids <- unique(parent$program_id)

hazard_rows <- lapply(program_ids, function(pid) {
  d <- parent[parent$program_id == pid, , drop = FALSE]
  genes <- unique(d$gene)

  data.frame(
    program_id = pid,
    compartment = unique(d$compartment)[1],
    analysis_tier = unique(d$analysis_tier)[1],
    n_parent_genes = length(genes),
    n_present_M1D = sum(genes %in% rownames(X_all)),
    coverage_M1D = mean(genes %in% rownames(X_all)),
    n_VRI50_overlap = sum(genes %in% VRI50_GENES),
    n_VRIcore_overlap = sum(genes %in% VRI_CORE_GENES),
    n_VRI_any_overlap = sum(genes %in% VRI_ANY_GENES),
    immune_fraction = mean(genes %in% IMMUNE_GENERAL),
    liver_ambient_fraction = mean(genes %in% LIVER_AMBIENT),
    endothelial_fraction = mean(genes %in% ENDOTHELIAL_GENERAL),
    generic_cell_cycle_fraction = mean(genes %in% GENERIC_CELL_CYCLE),
    stringsAsFactors = FALSE
  )
})

hazard_table <- bind_rows(hazard_rows)
fwrite(
  hazard_table,
  file.path(TABLE_DIR, "M3B_A2_parent_program_hazard_audit.csv")
)

# Pairwise exact-gene overlap across all frozen parent programs.
pair_overlap <- list()
kk <- 0L
for (i in seq_along(program_ids)) {
  for (j in seq_along(program_ids)) {
    if (j <= i) next
    p1 <- program_ids[i]
    p2 <- program_ids[j]
    g1 <- unique(parent$gene[parent$program_id == p1])
    g2 <- unique(parent$gene[parent$program_id == p2])
    ov <- intersect(g1, g2)
    kk <- kk + 1L
    pair_overlap[[kk]] <- data.frame(
      program1 = p1,
      program2 = p2,
      n_overlap = length(ov),
      overlap_genes = paste(ov, collapse = ";"),
      stringsAsFactors = FALSE
    )
  }
}

pair_overlap_table <- bind_rows(pair_overlap)
fwrite(
  pair_overlap_table,
  file.path(TABLE_DIR, "M3B_A2_parent_program_pairwise_gene_overlap.csv")
)

# ------------------------------------------------------------
# 7. Non-malignant cross-lineage core construction
# ------------------------------------------------------------
nonmal_programs <- unique(
  parent$program_id[parent$compartment != "Malignant"]
)

gene_audit_rows <- list()
core_rows <- list()
nonmal_manifest_rows <- list()
core_score_patient_rows <- list()

for (pid in nonmal_programs) {
  log_msg("Cross-lineage non-malignant audit: ", pid)

  d <- parent[parent$program_id == pid, , drop = FALSE]
  d <- d[order(d$gene_rank), , drop = FALSE]

  target_state <- unique(na.omit(d$target_state))[1]
  target_lineage <- unique(na.omit(d$lineage_group))[1]

  if (length(target_state) == 0 || length(target_lineage) == 0) {
    stop(pid, ": target_state/lineage_group missing in M3B-A parent file.")
  }

  ga <- gene_cross_lineage_audit(
    genes = d$gene,
    target_mode = "STATE",
    target_state = target_state,
    target_lineage = target_lineage
  )

  ga <- merge(
    d[, c(
      "program_id", "compartment", "analysis_tier", "target_state",
      "lineage_group", "gene_rank", "gene", "anchor_gene"
    )],
    ga,
    by = "gene",
    all.x = TRUE,
    sort = FALSE
  )

  ga <- ga[order(ga$gene_rank), , drop = FALSE]
  ga$present_M1D <- ga$gene %in% rownames(X_all)
  ga$VRI50_overlap <- ga$gene %in% VRI50_GENES
  ga$VRIcore_overlap <- ga$gene %in% VRI_CORE_GENES
  ga$VRI_any_overlap <- ga$gene %in% VRI_ANY_GENES
  ga$immune_general_flag <- ga$gene %in% IMMUNE_GENERAL
  ga$liver_ambient_flag <- ga$gene %in% LIVER_AMBIENT
  ga$endothelial_general_flag <- ga$gene %in% ENDOTHELIAL_GENERAL
  ga$generic_cell_cycle_flag <- ga$gene %in% GENERIC_CELL_CYCLE

  ga$cross_lineage_gene_pass <-
    ga$present_M1D &
    !ga$VRI_any_overlap &
    is.finite(ga$target_minus_max_other_expr) &
    is.finite(ga$target_minus_max_other_detect) &
    ga$target_minus_max_other_expr >= CROSS_EXPR_MARGIN &
    ga$target_minus_max_other_detect >= CROSS_DETECT_MARGIN

  gene_audit_rows[[pid]] <- ga

  core <- ga[ga$cross_lineage_gene_pass, , drop = FALSE]
  core <- core[order(core$gene_rank), , drop = FALSE]

  n_core <- nrow(core)
  n_anchor <- sum(core$anchor_gene, na.rm = TRUE)
  n_target_patients <- if (nrow(ga) > 0) {
    max(ga$n_target_patients, na.rm = TRUE)
  } else {
    0L
  }
  if (!is.finite(n_target_patients)) n_target_patients <- 0L

  core_pass <-
    n_core >= MIN_CORE_GENES &&
    n_anchor >= MIN_CORE_ANCHORS &&
    n_target_patients >= MIN_TARGET_PATIENTS

  status <- if (core_pass) {
    "PASS_SPATIAL_CORE"
  } else if (n_core < MIN_CORE_GENES) {
    "FAIL_CORE_LT8_GENES"
  } else if (n_anchor < MIN_CORE_ANCHORS) {
    "FAIL_CORE_NO_ANCHOR"
  } else {
    "FAIL_INSUFFICIENT_TARGET_PATIENTS"
  }

  if (core_pass) {
    core_out <- core
    core_out$projection_form <- "CROSS_LINEAGE_SPATIAL_CORE"
    core_rows[[pid]] <- core_out

    ps <- program_score_patient_audit(
      genes = core$gene,
      target_mode = "STATE",
      target_state = target_state,
      target_lineage = target_lineage
    )

    if (nrow(ps) > 0) {
      ps$program_id <- pid
      ps$projection_form <- "CROSS_LINEAGE_SPATIAL_CORE"
      core_score_patient_rows[[pid]] <- ps
    }
  }

  nonmal_manifest_rows[[pid]] <- data.frame(
    program_id = pid,
    compartment = unique(d$compartment)[1],
    analysis_tier = unique(d$analysis_tier)[1],
    target_state = target_state,
    target_lineage = target_lineage,
    n_parent_genes = nrow(d),
    n_parent_present_M1D = sum(d$gene %in% rownames(X_all)),
    parent_coverage_M1D = mean(d$gene %in% rownames(X_all)),
    n_VRI_overlap_removed = sum(ga$VRI_any_overlap, na.rm = TRUE),
    n_cross_lineage_core_genes = n_core,
    n_core_anchor_genes = n_anchor,
    n_target_patients = n_target_patients,
    transferability_status = status,
    stringsAsFactors = FALSE
  )
}

nonmal_gene_audit <- bind_rows(gene_audit_rows)
nonmal_core <- bind_rows(core_rows)
nonmal_manifest <- bind_rows(nonmal_manifest_rows)
core_score_patient <- bind_rows(core_score_patient_rows)

fwrite(
  nonmal_gene_audit,
  file.path(TABLE_DIR, "M3B_A2_nonmalignant_gene_cross_lineage_audit.csv")
)

fwrite(
  nonmal_core,
  file.path(TABLE_DIR, "M3B_A2_SPATIAL_CORE_nonmalignant_programs.csv")
)

fwrite(
  nonmal_manifest,
  file.path(TABLE_DIR, "M3B_A2_nonmalignant_transferability_manifest.csv")
)

fwrite(
  core_score_patient,
  file.path(TABLE_DIR, "M3B_A2_nonmalignant_core_patient_score_audit.csv")
)

# ------------------------------------------------------------
# 8. Malignant RMP spatial-transferability audit
# ------------------------------------------------------------
rmp_programs <- unique(
  parent$program_id[parent$compartment == "Malignant"]
)

rmp_manifest_rows <- list()
rmp_patient_rows <- list()
rmp_projection_rows <- list()

for (pid in rmp_programs) {
  log_msg("Malignant RMP transferability audit: ", pid)

  d <- parent[parent$program_id == pid, , drop = FALSE]
  d <- d[order(d$gene_rank), , drop = FALSE]
  parent_genes <- unique(d$gene)

  # VRI-orthogonal projection form: this only removes exact mathematical
  # overlap with VRI genes. It does not select genes by spatial behavior.
  projection_genes <- setdiff(parent_genes, VRI_ANY_GENES)
  projection_present <- intersect(projection_genes, rownames(X_all))

  ps <- program_score_patient_audit(
    genes = projection_present,
    target_mode = "MALIGNANT"
  )

  if (nrow(ps) > 0) {
    ps$program_id <- pid
    ps$projection_form <- "PARENT_RMP_MINUS_DIRECT_VRI_OVERLAP"
    rmp_patient_rows[[pid]] <- ps
  }

  hz <- hazard_table[hazard_table$program_id == pid, , drop = FALSE]

  n_eval <- nrow(ps)
  n_top <- if (n_eval > 0) sum(ps$target_is_top, na.rm = TRUE) else 0L
  median_margin <- if (n_eval > 0) median(ps$score_margin, na.rm = TRUE) else NA_real_

  coverage <- length(projection_present) / max(1, length(projection_genes))

  immune_confounded <- hz$immune_fraction >= MAX_RMP_IMMUNE_FRACTION
  liver_confounded <- hz$liver_ambient_fraction >= MAX_RMP_LIVER_AMBIENT_FRACTION
  endothelial_confounded <- hz$endothelial_fraction >= MAX_RMP_ENDOTHELIAL_FRACTION
  generic_cycle <- hz$generic_cell_cycle_fraction >= MAX_RMP_GENERIC_CYCLE_FRACTION

  empirical_pass <-
    coverage >= MIN_GENE_COVERAGE &&
    length(projection_present) >= MIN_CORE_GENES &&
    n_eval >= MIN_RMP_EVALUABLE_PATIENTS &&
    n_top >= MIN_RMP_TARGET_TOP_PATIENTS &&
    is.finite(median_margin) &&
    median_margin >= MIN_RMP_MEDIAN_SCORE_MARGIN

  projection_pass <-
    empirical_pass &&
    !immune_confounded &&
    !liver_confounded &&
    !endothelial_confounded &&
    !generic_cycle

  status <- if (projection_pass) {
    "PASS_MALIGNANT_SPATIAL_ELIGIBLE"
  } else if (immune_confounded) {
    "CONTEXT_ONLY_IMMUNE_CONFOUNDED"
  } else if (liver_confounded) {
    "CONTEXT_ONLY_LIVER_AMBIENT_CONFOUNDED"
  } else if (endothelial_confounded) {
    "CONTEXT_ONLY_ENDOTHELIAL_CONFOUNDED"
  } else if (generic_cycle) {
    "CONTEXT_ONLY_GENERIC_CELL_CYCLE"
  } else if (!empirical_pass) {
    "CONTEXT_ONLY_CROSS_LINEAGE_NONSPECIFIC"
  } else {
    "CONTEXT_ONLY_OTHER"
  }

  proj_out <- d[d$gene %in% projection_present, , drop = FALSE]
  proj_out$projection_form <- "PARENT_RMP_MINUS_DIRECT_VRI_OVERLAP"
  proj_out$spatial_projection_status <- status
  rmp_projection_rows[[pid]] <- proj_out

  rmp_manifest_rows[[pid]] <- data.frame(
    program_id = pid,
    analysis_tier = unique(d$analysis_tier)[1],
    n_parent_genes = length(parent_genes),
    n_parent_present_M1D = sum(parent_genes %in% rownames(X_all)),
    parent_coverage_M1D = mean(parent_genes %in% rownames(X_all)),
    n_direct_VRI_overlap_removed = length(intersect(parent_genes, VRI_ANY_GENES)),
    n_projection_genes = length(projection_genes),
    n_projection_genes_present = length(projection_present),
    projection_coverage_M1D = coverage,
    immune_fraction = hz$immune_fraction,
    liver_ambient_fraction = hz$liver_ambient_fraction,
    endothelial_fraction = hz$endothelial_fraction,
    generic_cell_cycle_fraction = hz$generic_cell_cycle_fraction,
    n_evaluable_patients = n_eval,
    n_patients_malignant_score_top = n_top,
    median_malignant_minus_max_offtarget_score = median_margin,
    empirical_cross_lineage_pass = empirical_pass,
    spatial_projection_status = status,
    spatial_projection_eligible = projection_pass,
    stringsAsFactors = FALSE
  )
}

rmp_manifest <- bind_rows(rmp_manifest_rows)
rmp_patient_audit <- bind_rows(rmp_patient_rows)
rmp_projection <- bind_rows(rmp_projection_rows)

fwrite(
  rmp_manifest,
  file.path(TABLE_DIR, "M3B_A2_RMP_spatial_transferability_manifest.csv")
)

fwrite(
  rmp_patient_audit,
  file.path(TABLE_DIR, "M3B_A2_RMP_patient_cross_lineage_score_audit.csv")
)

fwrite(
  rmp_projection,
  file.path(TABLE_DIR, "M3B_A2_RMP_projection_forms.csv")
)

# ------------------------------------------------------------
# 9. Unified projection manifest and frozen spatial program file
# ------------------------------------------------------------
nonmal_projection_manifest <- nonmal_manifest %>%
  transmute(
    program_id,
    compartment,
    analysis_tier,
    parent_genes = n_parent_genes,
    projection_genes = n_cross_lineage_core_genes,
    projection_status = transferability_status,
    projection_eligible = transferability_status == "PASS_SPATIAL_CORE"
  )

rmp_projection_manifest <- rmp_manifest %>%
  transmute(
    program_id,
    compartment = "Malignant",
    analysis_tier,
    parent_genes = n_parent_genes,
    projection_genes = n_projection_genes_present,
    projection_status = spatial_projection_status,
    projection_eligible = spatial_projection_eligible
  )

projection_manifest <- bind_rows(
  rmp_projection_manifest,
  nonmal_projection_manifest
)

fwrite(
  projection_manifest,
  file.path(TABLE_DIR, "M3B_A2_projection_eligibility_manifest.csv")
)

# Unified gene file for M3B-B. Context-only RMPs remain in the file with
# projection_eligible = FALSE so provenance is never lost.
rmp_for_unified <- rmp_projection %>%
  left_join(
    rmp_projection_manifest %>%
      select(program_id, projection_eligible, projection_status),
    by = "program_id"
  ) %>%
  transmute(
    program_id,
    compartment = "Malignant",
    analysis_tier,
    gene_rank,
    gene,
    anchor_gene = FALSE,
    projection_form,
    projection_status,
    projection_eligible
  )

nonmal_for_unified <- nonmal_core %>%
  left_join(
    nonmal_projection_manifest %>%
      select(program_id, projection_eligible, projection_status),
    by = "program_id"
  ) %>%
  transmute(
    program_id,
    compartment,
    analysis_tier,
    gene_rank,
    gene,
    anchor_gene,
    projection_form,
    projection_status,
    projection_eligible
  )

unified_projection_genes <- bind_rows(
  rmp_for_unified,
  nonmal_for_unified
) %>%
  arrange(compartment, program_id, gene_rank)

fwrite(
  unified_projection_genes,
  file.path(TABLE_DIR, "M3B_A2_FROZEN_spatial_projection_programs.csv")
)

# ------------------------------------------------------------
# 10. GO / NO-GO decision for M3B-B
# ------------------------------------------------------------
primary_nonmal_manifest <- nonmal_projection_manifest %>%
  filter(analysis_tier == "PRIMARY")

has_malignant <- any(
  rmp_projection_manifest$analysis_tier == "PRIMARY" &
    rmp_projection_manifest$projection_eligible
)

has_primary_myeloid <- any(
  primary_nonmal_manifest$compartment == "Myeloid" &
    primary_nonmal_manifest$projection_eligible
)

has_primary_stromal <- any(
  primary_nonmal_manifest$compartment == "Stromal" &
    primary_nonmal_manifest$projection_eligible
)

has_primary_lymphoid <- any(
  primary_nonmal_manifest$compartment == "Lymphoid" &
    primary_nonmal_manifest$projection_eligible
)

no_vri_overlap_in_eligible_nonmal <- all(
  nonmal_core$VRI_any_overlap[
    nonmal_core$program_id %in%
      primary_nonmal_manifest$program_id[
        primary_nonmal_manifest$projection_eligible
      ]
  ] == FALSE,
  na.rm = TRUE
)

no_spatial_data_used <- TRUE

decision <- data.frame(
  criterion = c(
    "At least one malignant RMP is cross-lineage spatially eligible",
    "At least one PRIMARY myeloid spatial core passes",
    "PRIMARY perivascular-stromal spatial core passes",
    "At least one PRIMARY lymphoid spatial core passes",
    "Eligible non-malignant cores have no direct frozen-VRI gene overlap",
    "No M3A/M3B spatial association result used in transferability filtering"
  ),
  pass = c(
    has_malignant,
    has_primary_myeloid,
    has_primary_stromal,
    has_primary_lymphoid,
    no_vri_overlap_in_eligible_nonmal,
    no_spatial_data_used
  ),
  stringsAsFactors = FALSE
)

fwrite(
  decision,
  file.path(TABLE_DIR, "M3B_A2_GO_NOGO_decision.csv")
)

go_to_m3bb <- all(decision$pass)

# ------------------------------------------------------------
# 11. Compact audit figure
# ------------------------------------------------------------
plot_nonmal <- nonmal_manifest %>%
  mutate(
    program_id = factor(program_id, levels = rev(program_id)),
    Passed = transferability_status == "PASS_SPATIAL_CORE"
  )

p_a <- ggplot(
  plot_nonmal,
  aes(y = program_id)
) +
  geom_segment(
    aes(x = n_parent_genes, xend = n_cross_lineage_core_genes,
        yend = program_id),
    linewidth = 0.5
  ) +
  geom_point(aes(x = n_parent_genes), shape = 1, size = 2.6) +
  geom_point(
    aes(x = n_cross_lineage_core_genes, shape = Passed),
    size = 2.8
  ) +
  geom_vline(xintercept = MIN_CORE_GENES, linetype = 2) +
  labs(
    title = "a  Cross-lineage spatial-core retention",
    x = "Genes retained",
    y = NULL,
    subtitle = "Open = parent; filled/shaped = projection core; dashed = 8-gene minimum"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

plot_rmp <- rmp_manifest %>%
  mutate(
    program_id = factor(program_id, levels = rev(program_id)),
    Eligible = spatial_projection_eligible
  )

p_b <- ggplot(
  plot_rmp,
  aes(
    x = median_malignant_minus_max_offtarget_score,
    y = program_id,
    shape = Eligible
  )
) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = MIN_RMP_MEDIAN_SCORE_MARGIN, linetype = 3) +
  geom_point(size = 3) +
  labs(
    title = "b  Malignant RMP transferability",
    x = "Median malignant - max off-target score",
    y = NULL,
    subtitle = "Eligibility also requires content-hazard and patient-support gates"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

p_c <- ggplot(
  rmp_manifest %>%
    select(
      program_id,
      immune_fraction,
      liver_ambient_fraction,
      endothelial_fraction,
      generic_cell_cycle_fraction
    ) %>%
    pivot_longer(
      cols = -program_id,
      names_to = "hazard",
      values_to = "fraction"
    ),
  aes(x = hazard, y = program_id, size = fraction)
) +
  geom_point() +
  scale_size_continuous(range = c(1, 7), limits = c(0, 1)) +
  labs(
    title = "c  RMP content-hazard audit",
    x = NULL,
    y = NULL,
    size = "Gene fraction"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

compact <- (p_a | p_b) / p_c +
  patchwork::plot_layout(heights = c(1, 0.8)) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M3B-A2 | Pre-spatial cross-lineage transferability audit"
  )

ggsave(
  file.path(PLOT_DIR, "M3B_A2_cross_lineage_transferability_audit.png"),
  compact,
  width = 14,
  height = 10,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M3B_A2_cross_lineage_transferability_audit.pdf"),
  compact,
  width = 14,
  height = 10,
  bg = "white"
)

# ------------------------------------------------------------
# 12. Save checkpoint/report
# ------------------------------------------------------------
saveRDS(
  list(
    projection_manifest = projection_manifest,
    frozen_spatial_projection_programs = unified_projection_genes,
    nonmalignant_gene_audit = nonmal_gene_audit,
    nonmalignant_manifest = nonmal_manifest,
    rmp_manifest = rmp_manifest,
    rmp_patient_audit = rmp_patient_audit,
    decision = decision
  ),
  file.path(RDS_DIR, "M3B_A2_transferability_results.rds"),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M3B_A2_sessionInfo.txt")
)

eligible_rmp <- rmp_projection_manifest$program_id[
  rmp_projection_manifest$projection_eligible
]
eligible_nonmal <- nonmal_projection_manifest$program_id[
  nonmal_projection_manifest$projection_eligible
]

report <- c(
  "============================================================",
  "VASCAPE-HCC M3B-A2 REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  "PURPOSE:",
  "Pre-spatial cross-lineage transferability audit for mixed-cell Visium projection.",
  "No M3A/M3B spatial association result was used.",
  "Parent M3B-A signatures were preserved unchanged for provenance.",
  "",
  paste0("Malignant barcode recovery in M1D: ", round(malignant_recovery * 100, 2), "%"),
  paste0("Eligible malignant RMPs: ", paste(eligible_rmp, collapse = ";")),
  paste0("Eligible non-malignant spatial cores: ", paste(eligible_nonmal, collapse = ";")),
  "",
  "PRIMARY SAFEGUARDS:",
  paste0("Non-malignant gene expression margin >= ", CROSS_EXPR_MARGIN),
  paste0("Non-malignant detection margin >= ", CROSS_DETECT_MARGIN),
  paste0("Non-malignant spatial core >= ", MIN_CORE_GENES, " genes and >=1 anchor"),
  "All direct Full50/EC-core VRI gene overlap removed from projection forms.",
  "Malignant RMP parent signatures are not re-selected; lineage-confounded RMPs are context-only.",
  "",
  paste0("GO TO M3B-B: ", go_to_m3bb),
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M3B_A2_projection_eligibility_manifest.csv",
  "2) 01_tables/M3B_A2_RMP_spatial_transferability_manifest.csv",
  "3) 01_tables/M3B_A2_nonmalignant_transferability_manifest.csv",
  "4) 01_tables/M3B_A2_SPATIAL_CORE_nonmalignant_programs.csv",
  "5) 01_tables/M3B_A2_GO_NOGO_decision.csv",
  "6) 02_plots/M3B_A2_cross_lineage_transferability_audit.png"
)

writeLines(report, file.path(OUT_DIR, "M3B_A2_REPORT.txt"))

log_msg("============================================================")
log_msg("M3B-A2 COMPLETE")
log_msg("GO TO M3B-B: ", go_to_m3bb)
log_msg("Eligible malignant RMPs: ", paste(eligible_rmp, collapse = ", "))
log_msg("Eligible non-malignant cores: ", paste(eligible_nonmal, collapse = ", "))
log_msg("Output: ", OUT_DIR)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M3B-A2 COMPLETE\n")
cat("============================================================\n")
cat("GO TO M3B-B:", go_to_m3bb, "\n")
cat("Eligible malignant RMPs:", paste(eligible_rmp, collapse = ", "), "\n")
cat("Eligible non-malignant cores:", paste(eligible_nonmal, collapse = ", "), "\n")
cat("Output:", OUT_DIR, "\n")
