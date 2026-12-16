# ============================================================
# VASCAPE-HCC
# M3B-A - Freeze multicellular programs before spatial mapping
#
# CENTRAL PURPOSE
# Freeze non-endothelial state programs from the original GSE242889
# discovery atlas WITHOUT using any M3A spatial result.
#
# Malignant recurrent metaprograms from M1F-2 are carried forward
# exactly as already frozen. Myeloid, perivascular-stromal, and
# lymphoid state programs are frozen with patient-aware pseudobulk
# contrasts and prespecified anchor-marker audits.
#
# IMPORTANT
# - MVI is not used for program discovery or gene selection.
# - M3A spatial data are not loaded anywhere in this script.
# - No failed program is rescued using spatial behavior.
# - Run this script before M3B-B spatial mapping.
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

RMP_GENE_FILE <- file.path(
  M1_DIR,
  "11_M1F2_Recurrent_Metaprograms",
  "01_tables",
  "M1F2_recurrent_metaprogram_top30_genes.csv"
)

RMP_META_FILE <- file.path(
  M1_DIR,
  "11_M1F2_Recurrent_Metaprograms",
  "01_tables",
  "M1F2_recurrent_metaprogram_metadata.csv"
)

OUT_ROOT <- file.path(PROJECT_DIR, "04_M3B_Spatial_Ecotype")
OUT_DIR <- file.path(OUT_ROOT, "00_M3B_A_Signature_Freeze")
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_ROOT, OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M3B_A_console_log.txt")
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
log_msg("VASCAPE-HCC M3B-A - PRE-SPATIAL MULTICELLULAR PROGRAM FREEZE")
log_msg("============================================================")
log_msg("Start: ", as.character(Sys.time()))

# ------------------------------------------------------------
# 1. Packages - offline mode
# ------------------------------------------------------------
required_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table",
  "dplyr", "edgeR", "ggplot2", "patchwork"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing R package(s): ",
    paste(missing_pkgs, collapse = ", "),
    ". Install once, then rerun. This script does not download packages."
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(edgeR)
  library(ggplot2)
  library(patchwork)
})

# ------------------------------------------------------------
# 2. Locked analysis constants
# ------------------------------------------------------------
MIN_TARGET_CELLS <- 20L
MIN_OTHER_CELLS <- 50L
MIN_PAIRED_PATIENTS <- 2L
MIN_FROZEN_GENES <- 8L
MAX_FROZEN_GENES <- 15L

LOGFC_CUTOFF <- 0.75
FDR_CUTOFF <- 0.05
PCT_TARGET_CUTOFF <- 0.10
DELTA_PCT_CUTOFF <- 0.05

TECH_PATTERN <- "^MT-|^RP[SL]|^HBA[12]$|^HBB$|^HBD$"
IG_PATTERN <- "^IGH|^IGK|^IGL"
TCR_VARIABLE_PATTERN <- "^TR[ABDG]V"

LIVER_AMBIENT_EXACT <- unique(c(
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

is_disallowed_gene <- function(gene) {
  grepl(TECH_PATTERN, gene) |
    gene %in% c("MALAT1") |
    gene %in% LIVER_AMBIENT_EXACT |
    grepl(IG_PATTERN, gene) |
    grepl(TCR_VARIABLE_PATTERN, gene)
}

# ------------------------------------------------------------
# 3. Prespecified non-malignant program targets and anchors
# ------------------------------------------------------------
program_manifest_locked <- data.frame(
  program_id = c(
    "MYE_Kupffer_FOLR2_MARCO",
    "MYE_TAM_C1Q_GPNMB",
    "MYE_Monocyte_FCN1_S100A8A9",
    "MYE_Neutrophil_FCGR3B_CXCR2",
    "STR_Pericyte_SMC_RGS5_ACTA2",
    "LYM_T_IL7R",
    "LYM_NK_NKT_cytotoxic",
    "MYE_cDC2_CD1C",
    "MYE_cDC1_CLEC9A_IDO1",
    "MYE_pDC_LILRA4_GZMB",
    "MYE_Cycling_APC"
  ),
  compartment = c(
    rep("Myeloid", 4),
    "Stromal",
    rep("Lymphoid", 2),
    rep("Myeloid", 4)
  ),
  analysis_tier = c(
    rep("PRIMARY", 7),
    rep("SECONDARY", 4)
  ),
  target_state = c(
    "Kupffer_FOLR2_MARCO",
    "Macrophage_C1Q_GPNMB",
    "Monocyte_FCN1_S100A8A9",
    "Neutrophil_FCGR3B_CXCR2",
    "Pericyte_SMC_RGS5_ACTA2",
    "T_cell_IL7R",
    "NK_NKT_cytotoxic",
    "cDC2_CD1C",
    "cDC1_CLEC9A_IDO1",
    "pDC_LILRA4_GZMB",
    "Cycling_APC_myeloid"
  ),
  lineage_group = c(
    rep("Myeloid_DC", 4),
    "Perivascular_Stromal",
    rep("T_NK", 2),
    rep("Myeloid_DC", 4)
  ),
  comparator_rule = c(
    rep("WITHIN_LINEAGE", 4),
    "ALL_STANDARD_CELLS",
    rep("WITHIN_LINEAGE", 2),
    rep("WITHIN_LINEAGE", 4)
  ),
  anchor_genes = c(
    "C1QA;C1QB;C1QC;MARCO;FOLR2;CD5L",
    "C1QA;C1QB;C1QC;GPNMB;LGMN",
    "FCN1;VCAN;S100A8;S100A9",
    "FCGR3B;CXCR2;S100A8;S100A9",
    "RGS5;ACTA2;TAGLN;MYH11",
    "CD3D;CD3E;TRAC;IL7R;KLRB1",
    "NKG7;KLRD1;GNLY;IFNG",
    "CD1C;HLA-DRA;GPR183",
    "CLEC9A;IDO1;WDFY4",
    "LILRA4;GZMB;PLD4",
    "HLA-DRA;LYZ;MKI67;STMN1"
  ),
  stringsAsFactors = FALSE
)

fwrite(
  program_manifest_locked,
  file.path(TABLE_DIR, "M3B_A_locked_target_programs.csv")
)

# ------------------------------------------------------------
# 4. Input checks and load discovery atlas
# ------------------------------------------------------------
for (f in c(M1D_RDS, RMP_GENE_FILE)) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}

obj <- readRDS(M1D_RDS)
DefaultAssay(obj) <- "RNA"

required_meta <- c(
  "patient_id", "provisional_celltype", "lineage_group",
  "annotation_review_status"
)

missing_meta <- setdiff(required_meta, colnames(obj@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing M1D metadata: ", paste(missing_meta, collapse = ", "))
}

# Join Seurat v5 count layers once so pseudobulk extraction is unambiguous.
if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts")
  if (length(count_layers) > 1) {
    log_msg("Joining ", length(count_layers), " RNA count layers...")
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
    if (length(lays) < 1) stop("RNA layer not found: ", layer_name)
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

counts <- get_rna_layer(obj, "counts")

md <- obj@meta.data
md$cell_barcode <- rownames(md)
md$patient_id <- as.character(md$patient_id)
md$provisional_celltype <- as.character(md$provisional_celltype)
md$lineage_group <- as.character(md$lineage_group)
md$annotation_review_status <- as.character(md$annotation_review_status)

standard_cells <- md$cell_barcode[
  md$annotation_review_status == "standard"
]

log_msg("Loaded M1D atlas: cells=", ncol(obj), "; genes=", nrow(obj))
log_msg("Standard-review cells eligible for freeze: ", length(standard_cells))

# ------------------------------------------------------------
# 5. Carry forward malignant RMP signatures exactly as frozen
# ------------------------------------------------------------
rmp <- fread(RMP_GENE_FILE, data.table = FALSE)

if (!all(c("metaprogram", "rank", "gene") %in% colnames(rmp))) {
  stop("M1F2 RMP file must contain metaprogram, rank, and gene columns.")
}

rmp$metaprogram <- as.character(rmp$metaprogram)
rmp$gene <- as.character(rmp$gene)

rmp_meta <- NULL
if (file.exists(RMP_META_FILE)) {
  rmp_meta <- fread(RMP_META_FILE, data.table = FALSE)
}

rmp_counts <- rmp %>%
  group_by(metaprogram) %>%
  summarise(n_genes = n_distinct(gene), .groups = "drop")

if (any(rmp_counts$n_genes < 8)) {
  stop("At least one frozen RMP has fewer than 8 genes in the M1F2 source file.")
}

rmp_frozen <- rmp %>%
  transmute(
    program_id = metaprogram,
    compartment = "Malignant",
    analysis_tier = "PRIMARY",
    source_method = "M1F2_FROZEN_TOP30",
    target_state = NA_character_,
    lineage_group = "Malignant",
    comparator_rule = "ALREADY_FROZEN",
    n_paired_patients = NA_integer_,
    gene_rank = as.integer(rank),
    gene = gene,
    logFC = NA_real_,
    FDR = NA_real_,
    pct_target = NA_real_,
    pct_other = NA_real_,
    delta_pct = NA_real_,
    anchor_gene = FALSE
  )

log_msg(
  "Carried forward frozen malignant programs: ",
  paste(sort(unique(rmp_frozen$program_id)), collapse = ", ")
)

# ------------------------------------------------------------
# 6. Helper: paired patient pseudobulk target-vs-comparator
# ------------------------------------------------------------
freeze_one_program <- function(row) {
  program_id <- row$program_id
  target_state <- row$target_state
  lineage <- row$lineage_group
  comparator_rule <- row$comparator_rule
  anchors <- unique(strsplit(row$anchor_genes, ";", fixed = TRUE)[[1]])

  log_msg("------------------------------------------------------------")
  log_msg("Freezing ", program_id, " from state ", target_state)

  target_all <- md$cell_barcode[
    md$annotation_review_status == "standard" &
      md$provisional_celltype == target_state
  ]

  if (length(target_all) == 0) {
    return(list(
      status = "FAIL_TARGET_STATE_ABSENT",
      genes = NULL,
      stats = NULL,
      n_pairs = 0L,
      anchor_overlap = 0L
    ))
  }

  patients <- sort(unique(md$patient_id[md$cell_barcode %in% target_all]))
  pair_blocks <- list()
  target_cells_used <- character(0)
  other_cells_used <- character(0)

  for (p in patients) {
    target_cells <- md$cell_barcode[
      md$annotation_review_status == "standard" &
        md$patient_id == p &
        md$provisional_celltype == target_state
    ]

    if (comparator_rule == "WITHIN_LINEAGE") {
      other_cells <- md$cell_barcode[
        md$annotation_review_status == "standard" &
          md$patient_id == p &
          md$lineage_group == lineage &
          md$provisional_celltype != target_state
      ]
    } else if (comparator_rule == "ALL_STANDARD_CELLS") {
      other_cells <- md$cell_barcode[
        md$annotation_review_status == "standard" &
          md$patient_id == p &
          md$provisional_celltype != target_state
      ]
    } else {
      stop("Unknown comparator rule: ", comparator_rule)
    }

    if (
      length(target_cells) >= MIN_TARGET_CELLS &&
      length(other_cells) >= MIN_OTHER_CELLS
    ) {
      pair_blocks[[p]] <- list(
        target = target_cells,
        other = other_cells
      )
      target_cells_used <- c(target_cells_used, target_cells)
      other_cells_used <- c(other_cells_used, other_cells)
    }
  }

  n_pairs <- length(pair_blocks)
  log_msg(program_id, ": eligible paired patients=", n_pairs)

  if (n_pairs < MIN_PAIRED_PATIENTS) {
    return(list(
      status = "FAIL_TOO_FEW_PAIRED_PATIENTS",
      genes = NULL,
      stats = NULL,
      n_pairs = n_pairs,
      anchor_overlap = 0L
    ))
  }

  pb_cols <- list()
  pb_meta_rows <- list()
  counter <- 0L

  for (p in names(pair_blocks)) {
    for (condition in c("other", "target")) {
      counter <- counter + 1L
      cells_use <- pair_blocks[[p]][[condition]]
      pb_cols[[counter]] <- Matrix::rowSums(
        counts[, cells_use, drop = FALSE]
      )
      pb_meta_rows[[counter]] <- data.frame(
        patient_id = p,
        condition = condition,
        stringsAsFactors = FALSE
      )
    }
  }

  pb_counts <- do.call(cbind, pb_cols)
  colnames(pb_counts) <- paste0(
    vapply(pb_meta_rows, function(x) x$patient_id, character(1)),
    "__",
    vapply(pb_meta_rows, function(x) x$condition, character(1))
  )

  pb_meta <- bind_rows(pb_meta_rows)
  pb_meta$patient_id <- factor(pb_meta$patient_id)
  pb_meta$condition <- factor(pb_meta$condition, levels = c("other", "target"))

  y <- edgeR::DGEList(counts = round(pb_counts))
  keep <- edgeR::filterByExpr(y, group = pb_meta$condition, min.count = 5)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)

  design <- model.matrix(~ patient_id + condition, data = pb_meta)

  if (qr(design)$rank < ncol(design)) {
    return(list(
      status = "FAIL_DESIGN_NOT_FULL_RANK",
      genes = NULL,
      stats = NULL,
      n_pairs = n_pairs,
      anchor_overlap = 0L
    ))
  }

  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)

  coef_idx <- grep("^conditiontarget$", colnames(design))
  if (length(coef_idx) != 1) {
    stop(program_id, ": could not identify conditiontarget coefficient.")
  }

  qlf <- edgeR::glmQLFTest(fit, coef = coef_idx)
  tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  tt$gene <- rownames(tt)
  rownames(tt) <- NULL

  genes_tested <- tt$gene

  target_cells_used <- unique(target_cells_used)
  other_cells_used <- unique(other_cells_used)

  pct_target <- Matrix::rowMeans(
    counts[genes_tested, target_cells_used, drop = FALSE] > 0
  )
  pct_other <- Matrix::rowMeans(
    counts[genes_tested, other_cells_used, drop = FALSE] > 0
  )

  tt$pct_target <- as.numeric(pct_target[genes_tested])
  tt$pct_other <- as.numeric(pct_other[genes_tested])
  tt$delta_pct <- tt$pct_target - tt$pct_other
  tt$disallowed <- is_disallowed_gene(tt$gene)
  tt$anchor_gene <- tt$gene %in% anchors
  tt$program_id <- program_id
  tt$n_paired_patients <- n_pairs

  candidates <- tt %>%
    filter(
      logFC >= LOGFC_CUTOFF,
      FDR <= FDR_CUTOFF,
      pct_target >= PCT_TARGET_CUTOFF,
      delta_pct >= DELTA_PCT_CUTOFF,
      !disallowed
    ) %>%
    mutate(
      specificity_score = logFC * delta_pct
    ) %>%
    arrange(desc(specificity_score), FDR, desc(logFC), desc(delta_pct), gene)

  if (nrow(candidates) < MIN_FROZEN_GENES) {
    return(list(
      status = "FAIL_INSUFFICIENT_GENES",
      genes = NULL,
      stats = tt,
      n_pairs = n_pairs,
      anchor_overlap = sum(candidates$anchor_gene)
    ))
  }

  anchor_candidates <- candidates %>% filter(anchor_gene)

  if (nrow(anchor_candidates) == 0) {
    return(list(
      status = "FAIL_NO_ANCHOR_OVERLAP",
      genes = NULL,
      stats = tt,
      n_pairs = n_pairs,
      anchor_overlap = 0L
    ))
  }

  selected <- candidates %>% slice_head(n = MAX_FROZEN_GENES)

  # Prespecified biological-anchor protection:
  # if no anchor is in the initial top set, replace the last ranked gene
  # with the best anchor that passed every candidate filter.
  if (!any(selected$anchor_gene)) {
    best_anchor <- anchor_candidates %>% slice_head(n = 1)
    if (nrow(selected) >= MAX_FROZEN_GENES) {
      selected <- selected[-nrow(selected), , drop = FALSE]
    }
    selected <- bind_rows(selected, best_anchor)
  }

  selected <- selected %>%
    distinct(gene, .keep_all = TRUE) %>%
    arrange(desc(specificity_score), FDR, desc(logFC), gene)

  selected$gene_rank <- seq_len(nrow(selected))

  if (nrow(selected) < MIN_FROZEN_GENES || !any(selected$anchor_gene)) {
    stop(program_id, ": internal freeze-rule inconsistency.")
  }

  list(
    status = "PASS_FROZEN",
    genes = selected,
    stats = tt,
    n_pairs = n_pairs,
    anchor_overlap = sum(selected$anchor_gene)
  )
}

# ------------------------------------------------------------
# 7. Freeze all prespecified non-malignant programs
# ------------------------------------------------------------
freeze_results <- vector("list", nrow(program_manifest_locked))
all_marker_stats <- list()
nonmalignant_frozen_rows <- list()
manifest_rows <- list()

for (i in seq_len(nrow(program_manifest_locked))) {
  row <- program_manifest_locked[i, , drop = FALSE]
  res <- freeze_one_program(row)
  freeze_results[[i]] <- res

  if (!is.null(res$stats)) {
    all_marker_stats[[row$program_id]] <- res$stats
  }

  if (identical(res$status, "PASS_FROZEN")) {
    s <- res$genes
    nonmalignant_frozen_rows[[row$program_id]] <- data.frame(
      program_id = row$program_id,
      compartment = row$compartment,
      analysis_tier = row$analysis_tier,
      source_method = "M1D_PATIENT_PAIRED_PSEUDOBULK",
      target_state = row$target_state,
      lineage_group = row$lineage_group,
      comparator_rule = row$comparator_rule,
      n_paired_patients = res$n_pairs,
      gene_rank = s$gene_rank,
      gene = s$gene,
      logFC = s$logFC,
      FDR = s$FDR,
      pct_target = s$pct_target,
      pct_other = s$pct_other,
      delta_pct = s$delta_pct,
      anchor_gene = s$anchor_gene,
      stringsAsFactors = FALSE
    )
  }

  manifest_rows[[i]] <- data.frame(
    program_id = row$program_id,
    compartment = row$compartment,
    analysis_tier = row$analysis_tier,
    target_state = row$target_state,
    lineage_group = row$lineage_group,
    comparator_rule = row$comparator_rule,
    n_paired_patients = res$n_pairs,
    freeze_status = res$status,
    n_genes_frozen = ifelse(
      is.null(res$genes), 0L, nrow(res$genes)
    ),
    n_anchor_genes_frozen = res$anchor_overlap,
    stringsAsFactors = FALSE
  )

  log_msg(
    row$program_id,
    ": status=", res$status,
    "; pairs=", res$n_pairs,
    "; genes=", ifelse(is.null(res$genes), 0L, nrow(res$genes)),
    "; anchors=", res$anchor_overlap
  )
}

program_freeze_manifest <- bind_rows(manifest_rows)
nonmalignant_frozen <- bind_rows(nonmalignant_frozen_rows)
marker_stats <- bind_rows(all_marker_stats)

# Add malignant RMP manifest rows without changing the RMP content.
rmp_manifest <- rmp_counts %>%
  transmute(
    program_id = metaprogram,
    compartment = "Malignant",
    analysis_tier = "PRIMARY",
    target_state = NA_character_,
    lineage_group = "Malignant",
    comparator_rule = "ALREADY_FROZEN",
    n_paired_patients = NA_integer_,
    freeze_status = "PASS_PREVIOUSLY_FROZEN",
    n_genes_frozen = n_genes,
    n_anchor_genes_frozen = NA_integer_
  )

program_freeze_manifest_all <- bind_rows(
  rmp_manifest,
  program_freeze_manifest
)

combined_frozen <- bind_rows(
  rmp_frozen,
  nonmalignant_frozen
)

fwrite(
  program_freeze_manifest_all,
  file.path(TABLE_DIR, "M3B_A_program_freeze_manifest.csv")
)

fwrite(
  combined_frozen,
  file.path(TABLE_DIR, "M3B_A_FROZEN_multicellular_programs.csv")
)

if (nrow(marker_stats) > 0) {
  fwrite(
    marker_stats,
    file.path(TABLE_DIR, "M3B_A_nonmalignant_marker_statistics.csv")
  )
}

# Preserve exact M1F2 input for provenance audit.
fwrite(
  rmp,
  file.path(TABLE_DIR, "M3B_A_RMP_source_copy_UNCHANGED.csv")
)

# ------------------------------------------------------------
# 8. M3B-A GO / NO-GO
# ------------------------------------------------------------
primary_nonmalignant <- program_freeze_manifest %>%
  filter(analysis_tier == "PRIMARY")

myeloid_primary_pass <- any(
  primary_nonmalignant$compartment == "Myeloid" &
    primary_nonmalignant$freeze_status == "PASS_FROZEN"
)

stromal_primary_pass <- any(
  primary_nonmalignant$compartment == "Stromal" &
    primary_nonmalignant$freeze_status == "PASS_FROZEN"
)

lymphoid_primary_pass <- any(
  primary_nonmalignant$compartment == "Lymphoid" &
    primary_nonmalignant$freeze_status == "PASS_FROZEN"
)

all_retained_valid <- all(
  program_freeze_manifest$n_genes_frozen[
    program_freeze_manifest$freeze_status == "PASS_FROZEN"
  ] >= MIN_FROZEN_GENES
) && all(
  program_freeze_manifest$n_anchor_genes_frozen[
    program_freeze_manifest$freeze_status == "PASS_FROZEN"
  ] >= 1
)

rmp_integrity_pass <- all(rmp_counts$n_genes >= 8)

m3b_a_go <-
  rmp_integrity_pass &&
  myeloid_primary_pass &&
  stromal_primary_pass &&
  lymphoid_primary_pass &&
  all_retained_valid

m3b_a_decision <- data.frame(
  criterion = c(
    "Frozen malignant RMP source loads intact",
    "At least one PRIMARY myeloid program freezes",
    "PRIMARY perivascular-stromal program freezes",
    "At least one PRIMARY lymphoid program freezes",
    "Every retained non-malignant program has >=8 genes and >=1 anchor",
    "No spatial data used in gene selection"
  ),
  pass = c(
    rmp_integrity_pass,
    myeloid_primary_pass,
    stromal_primary_pass,
    lymphoid_primary_pass,
    all_retained_valid,
    TRUE
  ),
  stringsAsFactors = FALSE
)

fwrite(
  m3b_a_decision,
  file.path(TABLE_DIR, "M3B_A_GO_NOGO_decision.csv")
)

# ------------------------------------------------------------
# 9. Compact freeze audit figure
# ------------------------------------------------------------
plot_df <- program_freeze_manifest_all %>%
  mutate(
    program_id = factor(program_id, levels = rev(unique(program_id))),
    passed = grepl("^PASS", freeze_status)
  )

p_genes <- ggplot(
  plot_df,
  aes(x = program_id, y = n_genes_frozen, shape = passed)
) +
  geom_point(size = 3) +
  coord_flip() +
  labs(
    title = "a  Frozen program size",
    x = NULL,
    y = "Genes frozen",
    shape = "Passed"
  ) +
  theme_bw(base_size = 10)

pair_plot_df <- plot_df %>%
  filter(compartment != "Malignant")

p_pairs <- ggplot(
  pair_plot_df,
  aes(x = program_id, y = n_paired_patients, shape = passed)
) +
  geom_point(size = 3) +
  geom_hline(yintercept = MIN_PAIRED_PATIENTS, linetype = 2) +
  coord_flip() +
  labs(
    title = "b  Patient support",
    x = NULL,
    y = "Eligible paired patients",
    shape = "Passed"
  ) +
  theme_bw(base_size = 10)

compact <- p_genes | p_pairs
compact <- compact + patchwork::plot_annotation(
  title = "VASCAPE-HCC M3B-A | Pre-spatial multicellular program freeze"
)

ggsave(
  file.path(PLOT_DIR, "M3B_A_signature_freeze_audit.png"),
  compact,
  width = 13,
  height = 7.5,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M3B_A_signature_freeze_audit.pdf"),
  compact,
  width = 13,
  height = 7.5,
  bg = "white"
)

# ------------------------------------------------------------
# 10. Save provenance object and report
# ------------------------------------------------------------
saveRDS(
  list(
    locked_targets = program_manifest_locked,
    program_freeze_manifest = program_freeze_manifest_all,
    frozen_signatures = combined_frozen,
    decision = m3b_a_decision
  ),
  file.path(RDS_DIR, "M3B_A_signature_freeze_results.rds"),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M3B_A_sessionInfo.txt")
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M3B-A REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  "PURPOSE:",
  "Freeze multicellular programs before spatial mapping.",
  "M3A spatial data were not loaded and cannot influence gene selection.",
  "",
  paste0("Frozen malignant RMPs carried forward: ", length(unique(rmp_frozen$program_id))),
  paste0("Non-malignant programs passing freeze: ", sum(program_freeze_manifest$freeze_status == "PASS_FROZEN")),
  paste0("Primary myeloid available: ", myeloid_primary_pass),
  paste0("Primary stromal available: ", stromal_primary_pass),
  paste0("Primary lymphoid available: ", lymphoid_primary_pass),
  "",
  paste0("M3B-A GO TO SPATIAL MAPPING: ", m3b_a_go),
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M3B_A_program_freeze_manifest.csv",
  "2) 01_tables/M3B_A_FROZEN_multicellular_programs.csv",
  "3) 01_tables/M3B_A_nonmalignant_marker_statistics.csv",
  "4) 01_tables/M3B_A_GO_NOGO_decision.csv",
  "5) 02_plots/M3B_A_signature_freeze_audit.png",
  "",
  "DO NOT RUN M3B-B UNTIL THIS FREEZE AUDIT IS REVIEWED."
)

writeLines(
  report,
  file.path(OUT_DIR, "M3B_A_REPORT.txt")
)

log_msg("============================================================")
log_msg("M3B-A COMPLETE")
log_msg("GO TO M3B-B: ", m3b_a_go)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M3B-A COMPLETE\n")
cat("============================================================\n")
print(m3b_a_decision)
cat("\nGO TO M3B-B:", m3b_a_go, "\n")
cat("Output:", OUT_DIR, "\n")
