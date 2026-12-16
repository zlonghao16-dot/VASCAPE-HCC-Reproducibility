# ============================================================
# VASCAPE-HCC
# M3B-B - Spatial mapping of pre-frozen multicellular programs
#
# PURPOSE
# Project only pre-spatial, projection-eligible programs into the
# independent paired HCC Visium cohort and quantify their relationship
# to frozen EC-core VRI-high vascular-remodeling territory.
#
# DESIGN PRINCIPLES
# 1) No genes are selected, removed, or reweighted using spatial results.
# 2) Only M3B-A2 projection-eligible forms are scored.
# 3) Primary biological replication units are Tumor1/SP1 and Tumor2/SP2.
# 4) Spot-level statistics are descriptive effect sizes, not independent
#    biological replicates.
# 5) PanEC-adjusted partial Spearman association is a co-primary spatial
#    effect-size audit to distinguish endothelial identity remodeling
#    from simple endothelial abundance.
# 6) M3B-C neighborhood analysis is performed only after M3B-B is frozen.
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
M3A_DIR <- file.path(PROJECT_DIR, "03_M3A_Paired_Spatial_VRI")
M3A_TABLE_DIR <- file.path(M3A_DIR, "01_tables")
M3A_RDS_DIR <- file.path(M3A_DIR, "03_RDS")

M3BA2_DIR <- file.path(
  PROJECT_DIR,
  "04_M3B_Spatial_Ecotype",
  "01_M3B_A2_Transferability_Audit"
)

PROJECTION_FILE <- file.path(
  M3BA2_DIR,
  "01_tables",
  "M3B_A2_FROZEN_spatial_projection_programs.csv"
)

ELIGIBILITY_FILE <- file.path(
  M3BA2_DIR,
  "01_tables",
  "M3B_A2_projection_eligibility_manifest.csv"
)

HOTSPOT_FILE <- file.path(
  M3A_TABLE_DIR,
  "M3A_control_referenced_hotspot_thresholds.csv"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "04_M3B_Spatial_Ecotype",
  "02_M3B_B_Spatial_Mapping"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M3B_B_console_log.txt")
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
log_msg("VASCAPE-HCC M3B-B - SPATIAL PROGRAM MAPPING")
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
# 2. Pre-specified M3B-B constants
# ------------------------------------------------------------
MIN_CROSS_SLIDE_COVERAGE <- 0.70

# Strong directional member thresholds. These are locked before any
# M3B-B spatial association result is inspected.
STRONG_PARTIAL_RHO <- 0.10
STRONG_HOTSPOT_AUC_SHIFT <- 0.05

PRIMARY_TUMORS <- c("Tumor1", "Tumor2")
SAMPLE_ORDER <- c("Control1", "Tumor1", "Control2", "Tumor2")

# Ecotype-level decision rule:
# GO: >=2 distinct PRIMARY non-endothelial compartments contain at least
#     one STRONG replicated directional member across both tumors.
# CONDITIONAL GO: exactly one compartment has a STRONG member, or >=2
#     compartments have only SUPPORTIVE replicated members.
# NO-GO: neither condition is met.

# ------------------------------------------------------------
# 3. Input checks and frozen program load
# ------------------------------------------------------------
required_files <- c(PROJECTION_FILE, ELIGIBILITY_FILE, HOTSPOT_FILE)
for (s in SAMPLE_ORDER) {
  required_files <- c(
    required_files,
    file.path(M3A_RDS_DIR, paste0("M3A_", s, "_with_VRI.rds"))
  )
}

for (f in required_files) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}

projection <- fread(PROJECTION_FILE, data.table = FALSE)
eligibility <- fread(ELIGIBILITY_FILE, data.table = FALSE)
hotspot_thresholds <- fread(HOTSPOT_FILE, data.table = FALSE)

required_projection_cols <- c(
  "program_id", "compartment", "analysis_tier", "gene",
  "projection_status", "projection_eligible"
)
if (!all(required_projection_cols %in% colnames(projection))) {
  stop(
    "Projection file lacks required columns: ",
    paste(setdiff(required_projection_cols, colnames(projection)), collapse = ", ")
  )
}

projection$projection_eligible <- as.logical(projection$projection_eligible)
eligibility$projection_eligible <- as.logical(eligibility$projection_eligible)

eligible_programs <- eligibility %>%
  filter(projection_eligible) %>%
  arrange(analysis_tier, compartment, program_id)

if (nrow(eligible_programs) == 0) {
  stop("M3B-A2 produced no projection-eligible programs.")
}

projection_use <- projection %>%
  filter(
    projection_eligible,
    program_id %in% eligible_programs$program_id
  ) %>%
  arrange(program_id, gene_rank)

program_gene_sets <- split(
  projection_use$gene,
  projection_use$program_id
)
program_gene_sets <- lapply(program_gene_sets, unique)

program_meta <- eligible_programs %>%
  select(
    program_id, compartment, analysis_tier,
    parent_genes, projection_genes, projection_status
  )

primary_programs <- program_meta$program_id[
  program_meta$analysis_tier == "PRIMARY"
]
secondary_programs <- program_meta$program_id[
  program_meta$analysis_tier == "SECONDARY"
]

log_msg(
  "Projection-eligible programs: ", nrow(program_meta),
  "; PRIMARY=", length(primary_programs),
  "; SECONDARY=", length(secondary_programs)
)
log_msg("PRIMARY programs: ", paste(primary_programs, collapse = ", "))

core_hotspot_threshold <- hotspot_thresholds$threshold[
  hotspot_thresholds$score == "VRI_EC_core"
]
if (length(core_hotspot_threshold) != 1 || !is.finite(core_hotspot_threshold)) {
  stop("Could not recover exactly one finite M3A VRI_EC_core hotspot threshold.")
}
core_hotspot_threshold <- unname(core_hotspot_threshold)
log_msg("Frozen M3A EC-core hotspot threshold: ", signif(core_hotspot_threshold, 6))

# ------------------------------------------------------------
# 4. Load M3A spatial objects
# ------------------------------------------------------------
get_data_matrix <- function(sobj) {
  DefaultAssay(sobj) <- "Spatial"

  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    lays <- SeuratObject::Layers(sobj[["Spatial"]], search = "^data$")
    if (length(lays) == 0) {
      lays <- SeuratObject::Layers(sobj[["Spatial"]], search = "^data")
    }
    if (length(lays) < 1) stop("Normalized Spatial data layer not found.")
    return(
      SeuratObject::LayerData(
        sobj,
        assay = "Spatial",
        layer = lays[1]
      )
    )
  }

  SeuratObject::GetAssayData(sobj, assay = "Spatial", slot = "data")
}

slide_objects <- list()
for (s in SAMPLE_ORDER) {
  f <- file.path(M3A_RDS_DIR, paste0("M3A_", s, "_with_VRI.rds"))
  sobj <- readRDS(f)
  DefaultAssay(sobj) <- "Spatial"

  req_meta <- c("sample", "patient_id", "tissue", "VRI_EC_core", "PanEC_score")
  miss <- setdiff(req_meta, colnames(sobj@meta.data))
  if (length(miss) > 0) {
    stop(s, " missing M3A metadata: ", paste(miss, collapse = ", "))
  }

  if (!identical(unique(as.character(sobj$sample)), s)) {
    stop(s, ": sample metadata does not match expected sample name.")
  }

  sobj$ECcore_hotspot_M3BB <- as.numeric(sobj$VRI_EC_core) >= core_hotspot_threshold
  slide_objects[[s]] <- sobj

  log_msg(
    s, ": spots=", ncol(sobj),
    "; genes=", nrow(sobj),
    "; hotspot fraction=",
    round(mean(sobj$ECcore_hotspot_M3BB, na.rm = TRUE), 4)
  )
}

# ------------------------------------------------------------
# 5. Frozen signature coverage audit
# ------------------------------------------------------------
coverage_rows <- list()
kk <- 0L

for (s in SAMPLE_ORDER) {
  genes_avail <- rownames(slide_objects[[s]][["Spatial"]])

  for (pid in names(program_gene_sets)) {
    gs <- program_gene_sets[[pid]]
    present <- intersect(gs, genes_avail)
    meta_row <- program_meta[program_meta$program_id == pid, , drop = FALSE]

    kk <- kk + 1L
    coverage_rows[[kk]] <- data.frame(
      sample = s,
      program_id = pid,
      compartment = meta_row$compartment[1],
      analysis_tier = meta_row$analysis_tier[1],
      n_expected = length(gs),
      n_present = length(present),
      coverage = length(present) / max(1, length(gs)),
      missing_genes = paste(setdiff(gs, present), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }
}

coverage_table <- bind_rows(coverage_rows)
fwrite(
  coverage_table,
  file.path(TABLE_DIR, "M3B_B_program_gene_coverage_by_slide.csv")
)

if (any(
  coverage_table$analysis_tier == "PRIMARY" &
    coverage_table$coverage < MIN_CROSS_SLIDE_COVERAGE
)) {
  stop(
    "At least one PRIMARY M3B-A2 projection program has <70% coverage in a slide. ",
    "Review M3B_B_program_gene_coverage_by_slide.csv."
  )
}

# To keep exactly the same genes/weights across the four independent slides,
# use only genes shared across all four slides. No spatial outcome is used.
all_shared_genes <- Reduce(
  intersect,
  lapply(slide_objects, function(x) rownames(x[["Spatial"]]))
)

program_gene_sets_shared <- lapply(
  program_gene_sets,
  function(gs) intersect(gs, all_shared_genes)
)

shared_coverage <- data.frame(
  program_id = names(program_gene_sets_shared),
  n_projection_genes = vapply(program_gene_sets, length, integer(1)),
  n_shared_genes = vapply(program_gene_sets_shared, length, integer(1)),
  stringsAsFactors = FALSE
) %>%
  mutate(shared_coverage = n_shared_genes / pmax(1, n_projection_genes)) %>%
  left_join(program_meta, by = "program_id")

fwrite(
  shared_coverage,
  file.path(TABLE_DIR, "M3B_B_cross_slide_shared_gene_coverage.csv")
)

if (any(
  shared_coverage$analysis_tier == "PRIMARY" &
    shared_coverage$shared_coverage < MIN_CROSS_SLIDE_COVERAGE
)) {
  stop(
    "At least one PRIMARY program has <70% shared-gene coverage across all four slides."
  )
}

# ------------------------------------------------------------
# 6. Global spatial standardization and frozen program scoring
# ------------------------------------------------------------
score_genes_shared <- sort(unique(unlist(program_gene_sets_shared)))
expr_blocks <- list()
spot_key_rows <- list()

for (s in SAMPLE_ORDER) {
  X <- get_data_matrix(slide_objects[[s]])
  X <- X[score_genes_shared, , drop = FALSE]

  global_ids <- paste(s, colnames(X), sep = "||")
  colnames(X) <- global_ids
  expr_blocks[[s]] <- X

  md <- slide_objects[[s]]@meta.data
  spot_key_rows[[s]] <- data.frame(
    global_spot_id = global_ids,
    sample = s,
    barcode = colnames(slide_objects[[s]]),
    patient_id = as.character(md$patient_id),
    tissue = as.character(md$tissue),
    VRI_EC_core = as.numeric(md$VRI_EC_core),
    PanEC_score = as.numeric(md$PanEC_score),
    ECcore_hotspot = as.logical(md$ECcore_hotspot_M3BB),
    stringsAsFactors = FALSE
  )
}

expr_score <- do.call(cbind, expr_blocks)
spot_key <- bind_rows(spot_key_rows)

# Only a few hundred genes x spatial spots; dense conversion is safe and
# mirrors M3A's frozen-score standardization strategy.
expr_dense <- as.matrix(expr_score)
gene_mean <- rowMeans(expr_dense, na.rm = TRUE)
gene_sd <- apply(expr_dense, 1, stats::sd, na.rm = TRUE)
gene_sd[!is.finite(gene_sd) | gene_sd <= 1e-8] <- 1

expr_z <- sweep(expr_dense, 1, gene_mean, "-")
expr_z <- sweep(expr_z, 1, gene_sd, "/")

score_one_program <- function(pid) {
  gs <- program_gene_sets_shared[[pid]]
  gs <- intersect(gs, rownames(expr_z))
  if (length(gs) < 2) {
    stop(pid, ": fewer than two shared genes remain for scoring.")
  }
  colMeans(expr_z[gs, , drop = FALSE], na.rm = TRUE)
}

program_scores <- lapply(names(program_gene_sets_shared), score_one_program)
program_scores <- do.call(cbind, program_scores)
colnames(program_scores) <- names(program_gene_sets_shared)
rownames(program_scores) <- colnames(expr_z)

spot_scores <- cbind(
  spot_key,
  as.data.frame(program_scores[spot_key$global_spot_id, , drop = FALSE])
)

fwrite(
  spot_scores,
  file.path(TABLE_DIR, "M3B_B_spot_level_program_scores.csv")
)

# Add scores to Seurat objects and save M3B-B checkpoints.
for (s in SAMPLE_ORDER) {
  sobj <- slide_objects[[s]]
  d <- spot_scores[spot_scores$sample == s, , drop = FALSE]
  d <- d[match(colnames(sobj), d$barcode), , drop = FALSE]

  if (anyNA(d$barcode)) {
    stop(s, ": failed to align M3B-B program scores to spatial barcodes.")
  }

  for (pid in names(program_gene_sets_shared)) {
    sobj[[pid]] <- d[[pid]]
  }
  sobj$ECcore_hotspot <- d$ECcore_hotspot
  slide_objects[[s]] <- sobj

  saveRDS(
    sobj,
    file.path(RDS_DIR, paste0("M3B_B_", s, "_with_program_scores.rds")),
    compress = FALSE
  )
}

# ------------------------------------------------------------
# 7. Effect-size helpers
# ------------------------------------------------------------
rank_auc <- function(x1, x0) {
  x1 <- x1[is.finite(x1)]
  x0 <- x0[is.finite(x0)]
  n1 <- length(x1)
  n0 <- length(x0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(c(x1, x0), ties.method = "average")
  U <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  U / (n1 * n0)
}

partial_spearman <- function(x, y, z) {
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  x <- x[ok]
  y <- y[ok]
  z <- z[ok]
  if (length(x) < 20) return(NA_real_)

  rx <- rank(x, ties.method = "average")
  ry <- rank(y, ties.method = "average")
  rz <- rank(z, ties.method = "average")

  if (stats::sd(rz) <= 1e-8) {
    return(stats::cor(rx, ry, method = "pearson", use = "complete.obs"))
  }

  ex <- residuals(stats::lm(rx ~ rz))
  ey <- residuals(stats::lm(ry ~ rz))
  stats::cor(ex, ey, method = "pearson", use = "complete.obs")
}

# ------------------------------------------------------------
# 8. Within-slide spatial associations
# ------------------------------------------------------------
assoc_rows <- list()
kk <- 0L

for (s in SAMPLE_ORDER) {
  ds <- spot_scores[spot_scores$sample == s, , drop = FALSE]

  for (pid in names(program_gene_sets_shared)) {
    pm <- program_meta[program_meta$program_id == pid, , drop = FALSE]
    y <- ds[[pid]]
    v <- ds$VRI_EC_core
    p <- ds$PanEC_score
    h <- ds$ECcore_hotspot

    ok <- is.finite(y) & is.finite(v) & is.finite(p) & !is.na(h)
    y <- y[ok]
    v <- v[ok]
    p <- p[ok]
    h <- h[ok]

    rho <- if (length(y) >= 3) {
      stats::cor(v, y, method = "spearman", use = "complete.obs")
    } else {
      NA_real_
    }

    prho <- partial_spearman(v, y, p)

    yh <- y[h]
    yn <- y[!h]

    kk <- kk + 1L
    assoc_rows[[kk]] <- data.frame(
      sample = s,
      patient_id = unique(ds$patient_id)[1],
      tissue = unique(ds$tissue)[1],
      program_id = pid,
      compartment = pm$compartment[1],
      analysis_tier = pm$analysis_tier[1],
      n_spots = length(y),
      n_hotspot = length(yh),
      n_nonhotspot = length(yn),
      spearman_VRI = rho,
      partial_spearman_VRI_given_PanEC = prho,
      mean_hotspot = if (length(yh) > 0) mean(yh) else NA_real_,
      mean_nonhotspot = if (length(yn) > 0) mean(yn) else NA_real_,
      delta_mean_hotspot_minus_non = if (length(yh) > 0 && length(yn) > 0) {
        mean(yh) - mean(yn)
      } else {
        NA_real_
      },
      median_hotspot = if (length(yh) > 0) median(yh) else NA_real_,
      median_nonhotspot = if (length(yn) > 0) median(yn) else NA_real_,
      delta_median_hotspot_minus_non = if (length(yh) > 0 && length(yn) > 0) {
        median(yh) - median(yn)
      } else {
        NA_real_
      },
      hotspot_AUC = rank_auc(yh, yn),
      stringsAsFactors = FALSE
    )
  }
}

association_table <- bind_rows(assoc_rows)
fwrite(
  association_table,
  file.path(TABLE_DIR, "M3B_B_within_slide_program_associations.csv")
)

# ------------------------------------------------------------
# 9. Replication summary across the two independent tumors
# ------------------------------------------------------------
tumor_assoc <- association_table %>%
  filter(sample %in% PRIMARY_TUMORS)

classify_member <- function(d) {
  d <- d[match(PRIMARY_TUMORS, d$sample), , drop = FALSE]

  if (
    nrow(d) != 2 ||
    any(!is.finite(d$partial_spearman_VRI_given_PanEC)) ||
    any(!is.finite(d$delta_mean_hotspot_minus_non)) ||
    any(!is.finite(d$hotspot_AUC))
  ) {
    return(data.frame(
      replicated_direction = "NOT_EVALUABLE",
      member_evidence = "NOT_EVALUABLE",
      median_partial_rho = NA_real_,
      median_hotspot_AUC = NA_real_,
      median_hotspot_delta = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  enriched_direction <-
    all(d$partial_spearman_VRI_given_PanEC > 0) &&
    all(d$delta_mean_hotspot_minus_non > 0) &&
    all(d$hotspot_AUC > 0.5)

  depleted_direction <-
    all(d$partial_spearman_VRI_given_PanEC < 0) &&
    all(d$delta_mean_hotspot_minus_non < 0) &&
    all(d$hotspot_AUC < 0.5)

  med_rho <- median(d$partial_spearman_VRI_given_PanEC)
  med_auc <- median(d$hotspot_AUC)
  med_delta <- median(d$delta_mean_hotspot_minus_non)

  strong_enriched <-
    enriched_direction &&
    med_rho >= STRONG_PARTIAL_RHO &&
    med_auc >= (0.5 + STRONG_HOTSPOT_AUC_SHIFT)

  strong_depleted <-
    depleted_direction &&
    med_rho <= -STRONG_PARTIAL_RHO &&
    med_auc <= (0.5 - STRONG_HOTSPOT_AUC_SHIFT)

  replicated_direction <- if (enriched_direction) {
    "ENRICHED_IN_VRI_HIGH"
  } else if (depleted_direction) {
    "DEPLETED_IN_VRI_HIGH"
  } else {
    "DISCORDANT_OR_MIXED"
  }

  member_evidence <- if (strong_enriched || strong_depleted) {
    "STRONG_REPLICATED_MEMBER"
  } else if (enriched_direction || depleted_direction) {
    "SUPPORTIVE_REPLICATED_MEMBER"
  } else {
    "NOT_REPLICATED"
  }

  data.frame(
    replicated_direction = replicated_direction,
    member_evidence = member_evidence,
    median_partial_rho = med_rho,
    median_hotspot_AUC = med_auc,
    median_hotspot_delta = med_delta,
    stringsAsFactors = FALSE
  )
}

rep_rows <- list()
for (pid in program_meta$program_id) {
  d <- tumor_assoc[tumor_assoc$program_id == pid, , drop = FALSE]
  pm <- program_meta[program_meta$program_id == pid, , drop = FALSE]
  cls <- classify_member(d)

  rep_rows[[pid]] <- data.frame(
    program_id = pid,
    compartment = pm$compartment[1],
    analysis_tier = pm$analysis_tier[1],
    Tumor1_partial_rho = d$partial_spearman_VRI_given_PanEC[d$sample == "Tumor1"],
    Tumor2_partial_rho = d$partial_spearman_VRI_given_PanEC[d$sample == "Tumor2"],
    Tumor1_hotspot_delta = d$delta_mean_hotspot_minus_non[d$sample == "Tumor1"],
    Tumor2_hotspot_delta = d$delta_mean_hotspot_minus_non[d$sample == "Tumor2"],
    Tumor1_hotspot_AUC = d$hotspot_AUC[d$sample == "Tumor1"],
    Tumor2_hotspot_AUC = d$hotspot_AUC[d$sample == "Tumor2"],
    cls,
    stringsAsFactors = FALSE
  )
}

replication_summary <- bind_rows(rep_rows)
fwrite(
  replication_summary,
  file.path(TABLE_DIR, "M3B_B_program_replication_summary.csv")
)

# ------------------------------------------------------------
# 10. Prespecified GO / CONDITIONAL GO / NO-GO decision
# ------------------------------------------------------------
primary_rep <- replication_summary %>%
  filter(analysis_tier == "PRIMARY")

strong_primary <- primary_rep %>%
  filter(member_evidence == "STRONG_REPLICATED_MEMBER")

supportive_primary <- primary_rep %>%
  filter(member_evidence %in% c(
    "STRONG_REPLICATED_MEMBER",
    "SUPPORTIVE_REPLICATED_MEMBER"
  ))

n_strong_compartments <- n_distinct(strong_primary$compartment)
n_supportive_compartments <- n_distinct(supportive_primary$compartment)

m3bb_status <- if (n_strong_compartments >= 2) {
  "GO_TO_M3B_C"
} else if (
  n_strong_compartments == 1 ||
  n_supportive_compartments >= 2
) {
  "CONDITIONAL_GO_TO_M3B_C"
} else {
  "NO_GO_FOR_MULTICELLULAR_ECOTYPE"
}

decision <- data.frame(
  criterion = c(
    "All PRIMARY projection forms retain >=70% shared-gene coverage",
    "At least one PRIMARY program is directionally replicated across both tumors",
    "At least two PRIMARY compartments contain replicated directional members",
    "At least two PRIMARY compartments contain STRONG replicated members"
  ),
  pass = c(
    all(
      shared_coverage$shared_coverage[
        shared_coverage$analysis_tier == "PRIMARY"
      ] >= MIN_CROSS_SLIDE_COVERAGE
    ),
    nrow(supportive_primary) >= 1,
    n_supportive_compartments >= 2,
    n_strong_compartments >= 2
  ),
  stringsAsFactors = FALSE
)

decision$M3B_B_status <- m3bb_status

fwrite(
  decision,
  file.path(TABLE_DIR, "M3B_B_GO_NOGO_decision.csv")
)

# ------------------------------------------------------------
# 11. Compact primary summary figure
# ------------------------------------------------------------
primary_plot_data <- association_table %>%
  filter(
    sample %in% PRIMARY_TUMORS,
    analysis_tier == "PRIMARY"
  ) %>%
  left_join(
    replication_summary %>%
      select(program_id, member_evidence, replicated_direction),
    by = "program_id"
  )

program_levels <- primary_rep %>%
  arrange(compartment, program_id) %>%
  pull(program_id)

primary_plot_data$program_id <- factor(
  primary_plot_data$program_id,
  levels = rev(program_levels)
)

p_a <- ggplot(
  primary_plot_data,
  aes(
    x = sample,
    y = program_id,
    fill = partial_spearman_VRI_given_PanEC
  )
) +
  geom_tile() +
  geom_text(
    aes(label = sprintf("%.2f", partial_spearman_VRI_given_PanEC)),
    size = 3
  ) +
  scale_fill_gradient2(midpoint = 0) +
  labs(
    title = "a  PanEC-adjusted VRI association",
    subtitle = "Within-tumor partial Spearman effect size",
    x = NULL,
    y = NULL,
    fill = "Partial rho"
  ) +
  theme_bw(base_size = 10)

p_b <- ggplot(
  primary_plot_data,
  aes(
    x = hotspot_AUC,
    y = program_id,
    shape = sample
  )
) +
  geom_vline(xintercept = 0.5, linetype = 2) +
  geom_point(size = 2.8) +
  labs(
    title = "b  VRI-high territory enrichment",
    subtitle = "AUC >0.5 enriched; <0.5 depleted",
    x = "Hotspot vs non-hotspot AUC",
    y = NULL,
    shape = "Tumor"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

rep_plot <- primary_rep %>%
  mutate(
    program_id = factor(program_id, levels = rev(program_levels))
  )

p_c <- ggplot(
  rep_plot,
  aes(
    x = median_partial_rho,
    y = program_id,
    shape = member_evidence
  )
) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = c(-STRONG_PARTIAL_RHO, STRONG_PARTIAL_RHO), linetype = 3) +
  geom_point(size = 3) +
  labs(
    title = "c  Two-tumor replication summary",
    subtitle = "Evidence also requires concordant hotspot direction/AUC",
    x = "Median PanEC-adjusted partial rho",
    y = NULL,
    shape = "Evidence"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

compact <- (p_a | p_b) / (p_c | patchwork::plot_spacer()) +
  patchwork::plot_layout(heights = c(1, 0.9)) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M3B-B | Frozen multicellular programs across VRI-high vascular territory",
    subtitle = paste0("Prespecified ecotype decision: ", m3bb_status)
  )

ggsave(
  file.path(PLOT_DIR, "M3B_B_primary_spatial_ecotype_summary.png"),
  compact,
  width = 14,
  height = 10,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M3B_B_primary_spatial_ecotype_summary.pdf"),
  compact,
  width = 14,
  height = 10,
  bg = "white"
)

# ------------------------------------------------------------
# 12. Tumor spatial maps for every PRIMARY eligible program
# ------------------------------------------------------------
# These maps are visualization only. They do not influence membership.
for (s in PRIMARY_TUMORS) {
  sobj <- slide_objects[[s]]

  plots <- list()
  ii <- 0L
  for (pid in primary_programs) {
    p_list <- Seurat::SpatialFeaturePlot(
      sobj,
      features = pid,
      images = s,
      combine = FALSE
    )

    if (!is.list(p_list) || length(p_list) < 1) {
      log_msg(s, " / ", pid, ": SpatialFeaturePlot returned no plot; skipping map.")
      next
    }

    ii <- ii + 1L
    plots[[ii]] <- p_list[[1]] +
      ggtitle(pid) +
      theme(plot.title = element_text(size = 9))
  }

  if (length(plots) > 0) {
    p_maps <- patchwork::wrap_plots(plots, ncol = 2) +
      patchwork::plot_annotation(
        title = paste0("VASCAPE-HCC M3B-B | ", s, " primary program spatial maps")
      )

    ggsave(
      file.path(PLOT_DIR, paste0("M3B_B_", s, "_primary_program_spatial_maps.png")),
      p_maps,
      width = 12,
      height = max(8, 3.6 * ceiling(length(plots) / 2)),
      dpi = 300,
      bg = "white",
      limitsize = FALSE
    )
  }
}

# ------------------------------------------------------------
# 13. Save checkpoint and report
# ------------------------------------------------------------
saveRDS(
  list(
    program_meta = program_meta,
    shared_coverage = shared_coverage,
    association_table = association_table,
    replication_summary = replication_summary,
    decision = decision,
    M3B_B_status = m3bb_status,
    core_hotspot_threshold = core_hotspot_threshold
  ),
  file.path(RDS_DIR, "M3B_B_spatial_mapping_results.rds"),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M3B_B_sessionInfo.txt")
)

strong_ids <- strong_primary$program_id
supportive_ids <- supportive_primary$program_id

report <- c(
  "============================================================",
  "VASCAPE-HCC M3B-B REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  "LOCKED INPUTS:",
  "M3A frozen EC-core VRI and pooled-adjacent 95th-percentile hotspot threshold.",
  "M3B-A2 projection-eligible program forms only.",
  "No M3B-B spatial result was used to select genes or change eligibility.",
  "",
  paste0("PRIMARY programs scored: ", paste(primary_programs, collapse = ";")),
  paste0("SECONDARY programs scored: ", paste(secondary_programs, collapse = ";")),
  "",
  "REPLICATION UNIT:",
  "Tumor1/SP1 and Tumor2/SP2 are independent paired-tissue biological replicates.",
  "Spot-level associations are descriptive spatial effect sizes.",
  "",
  "STRONG MEMBER RULE:",
  paste0("Replicated sign in both tumors for PanEC-adjusted partial rho, hotspot delta, and hotspot AUC; median |partial rho| >= ", STRONG_PARTIAL_RHO, "; median hotspot AUC displaced >= ", STRONG_HOTSPOT_AUC_SHIFT, " from 0.5."),
  "",
  paste0("Strong PRIMARY members: ", ifelse(length(strong_ids) > 0, paste(strong_ids, collapse = ";"), "none")),
  paste0("Replicated PRIMARY members (strong or supportive): ", ifelse(length(supportive_ids) > 0, paste(supportive_ids, collapse = ";"), "none")),
  paste0("Strong PRIMARY compartments: ", n_strong_compartments),
  paste0("Replicated PRIMARY compartments: ", n_supportive_compartments),
  paste0("M3B-B STATUS: ", m3bb_status),
  "",
  "INTERPRETATION BOUNDARY:",
  "M3B-B establishes within-tumor co-localization/depletion around VRI-high territory.",
  "It does not yet establish physical nearest-neighbor organization; that is reserved for M3B-C.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M3B_B_program_gene_coverage_by_slide.csv",
  "2) 01_tables/M3B_B_within_slide_program_associations.csv",
  "3) 01_tables/M3B_B_program_replication_summary.csv",
  "4) 01_tables/M3B_B_GO_NOGO_decision.csv",
  "5) 02_plots/M3B_B_primary_spatial_ecotype_summary.png",
  "6) 02_plots/M3B_B_Tumor1_primary_program_spatial_maps.png",
  "7) 02_plots/M3B_B_Tumor2_primary_program_spatial_maps.png"
)

writeLines(report, file.path(OUT_DIR, "M3B_B_REPORT.txt"))

log_msg("============================================================")
log_msg("M3B-B COMPLETE")
log_msg("M3B-B STATUS: ", m3bb_status)
log_msg("Strong PRIMARY members: ", ifelse(length(strong_ids) > 0, paste(strong_ids, collapse = ", "), "none"))
log_msg("Output: ", OUT_DIR)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M3B-B COMPLETE\n")
cat("============================================================\n")
cat("M3B-B STATUS:", m3bb_status, "\n")
cat("Strong PRIMARY members:", ifelse(length(strong_ids) > 0, paste(strong_ids, collapse = ", "), "none"), "\n")
cat("Output:", OUT_DIR, "\n")
