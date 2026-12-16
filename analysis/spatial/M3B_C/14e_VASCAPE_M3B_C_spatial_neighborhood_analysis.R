# ============================================================
# VASCAPE-HCC
# M3B-C - Spatial neighborhood analysis around VRI-high anchors
#
# PURPOSE
# Test whether M3B-B candidate multicellular programs are physically
# organized around VRI-high vascular-remodeling anchors rather than only
# co-varying within the same Visium spot.
#
# LOCKED DESIGN
# 1) Candidate selection is inherited from frozen M3B-B results.
# 2) Only PRIMARY M3B-B replicated members can affect the M3B-C decision.
# 3) No gene selection/reweighting is performed here.
# 4) The anchor spot itself is ALWAYS excluded from neighborhood scores.
# 5) Primary spatial scale = 6 nearest neighbors (Visium first-ring proxy).
# 6) Sensitivity scale = 18 nearest neighbors (larger local neighborhood).
# 7) Tumor1/SP1 and Tumor2/SP2 remain the biological replication units.
# 8) Spot-level statistics are descriptive spatial effect sizes only.
# 9) Every formal figure is exported as 600-dpi PNG + vector PDF.
#
# IMPORTANT
# M3B-B was CONDITIONAL_GO_TO_M3B_C. This script is a validation/refinement
# stage; it cannot rescue a program that was NOT_REPLICATED in M3B-B.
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
M3BB_DIR <- file.path(
  PROJECT_DIR,
  "04_M3B_Spatial_Ecotype",
  "02_M3B_B_Spatial_Mapping"
)
M3BB_TABLE_DIR <- file.path(M3BB_DIR, "01_tables")
M3BB_RDS_DIR <- file.path(M3BB_DIR, "03_RDS")

REPLICATION_FILE <- file.path(
  M3BB_TABLE_DIR,
  "M3B_B_program_replication_summary.csv"
)
DECISION_FILE <- file.path(
  M3BB_TABLE_DIR,
  "M3B_B_GO_NOGO_decision.csv"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "04_M3B_Spatial_Ecotype",
  "03_M3B_C_Neighborhood"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M3B_C_console_log.txt")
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
log_msg("VASCAPE-HCC M3B-C - SPATIAL NEIGHBORHOOD ANALYSIS")
log_msg("============================================================")
log_msg("Start: ", as.character(Sys.time()))

# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------
required_pkgs <- c(
  "Seurat", "SeuratObject", "data.table", "dplyr", "tidyr",
  "ggplot2", "patchwork", "RANN"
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
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(RANN)
})

# ------------------------------------------------------------
# 2. Pre-specified M3B-C constants
# ------------------------------------------------------------
PRIMARY_TUMORS <- c("Tumor1", "Tumor2")
K_PRIMARY <- 6L
K_SENSITIVITY <- 18L
K_SET <- c(K_PRIMARY, K_SENSITIVITY)
MIN_SPOTS <- 100L
MIN_HOTSPOT_ANCHORS <- 30L

# Keep the same magnitude gates used by the executed M3B-B script.
STRONG_PARTIAL_RHO <- 0.10
STRONG_AUC_SHIFT <- 0.05

# M3B-C candidates are frozen from M3B-B before neighborhood results exist.
M3BB_REPLICATED_CLASSES <- c(
  "STRONG_REPLICATED_MEMBER",
  "SUPPORTIVE_REPLICATED_MEMBER"
)

DISPLAY_LABELS <- c(
  RMP3 = "RMP3",
  LYM_T_IL7R = "IL7R T cell",
  MYE_Kupffer_FOLR2_MARCO = "Kupffer / FOLR2-MARCO",
  MYE_TAM_C1Q_GPNMB = "C1Q-GPNMB TAM",
  STR_Pericyte_SMC_RGS5_ACTA2 = "Pericyte / SMC",
  LYM_NK_NKT_cytotoxic = "Cytotoxic NK/NKT",
  MYE_Monocyte_FCN1_S100A8A9 = "FCN1 monocyte",
  MYE_Neutrophil_FCGR3B_CXCR2 = "FCGR3B-CXCR2 neutrophil"
)

display_program <- function(x) {
  y <- unname(DISPLAY_LABELS[x])
  y[is.na(y)] <- x[is.na(y)]
  y
}

# ------------------------------------------------------------
# 3. Input checks and freeze the M3B-C candidate set
# ------------------------------------------------------------
required_files <- c(REPLICATION_FILE, DECISION_FILE)
for (s in PRIMARY_TUMORS) {
  required_files <- c(
    required_files,
    file.path(M3BB_RDS_DIR, paste0("M3B_B_", s, "_with_program_scores.rds"))
  )
}
for (f in required_files) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}

rep_b <- fread(REPLICATION_FILE, data.table = FALSE)
dec_b <- fread(DECISION_FILE, data.table = FALSE)

if (!all(c(
  "program_id", "compartment", "analysis_tier",
  "replicated_direction", "member_evidence"
) %in% colnames(rep_b))) {
  stop("M3B-B replication summary is missing required columns.")
}

m3bb_status <- unique(as.character(dec_b$M3B_B_status))
if (length(m3bb_status) != 1) {
  stop("Could not recover exactly one M3B-B status.")
}
if (!m3bb_status %in% c("GO_TO_M3B_C", "CONDITIONAL_GO_TO_M3B_C")) {
  stop("M3B-B did not permit M3B-C. Status: ", m3bb_status)
}

candidate_lock <- rep_b %>%
  filter(
    analysis_tier == "PRIMARY",
    member_evidence %in% M3BB_REPLICATED_CLASSES
  ) %>%
  mutate(
    M3BC_decision_eligible = TRUE,
    candidate_source = "M3B-B replicated PRIMARY member"
  ) %>%
  arrange(compartment, program_id)

if (nrow(candidate_lock) == 0) {
  stop("No PRIMARY M3B-B replicated member is available for M3B-C.")
}

# All PRIMARY programs are retained for descriptive audit, but only the locked
# candidate set above can contribute to the final M3B-C decision.
primary_programs <- rep_b %>%
  filter(analysis_tier == "PRIMARY") %>%
  arrange(compartment, program_id)

fwrite(
  candidate_lock,
  file.path(TABLE_DIR, "M3B_C_candidate_lock_from_M3B_B.csv")
)

log_msg("M3B-B status: ", m3bb_status)
log_msg(
  "Locked M3B-C decision candidates: ",
  paste(candidate_lock$program_id, collapse = ", ")
)

# ------------------------------------------------------------
# 4. Helpers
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

smd <- function(x1, x0) {
  x1 <- x1[is.finite(x1)]
  x0 <- x0[is.finite(x0)]
  if (length(x1) < 2 || length(x0) < 2) return(NA_real_)
  sp <- sqrt((stats::var(x1) + stats::var(x0)) / 2)
  if (!is.finite(sp) || sp <= 1e-8) return(0)
  (mean(x1) - mean(x0)) / sp
}

partial_spearman_multi <- function(x, y, covariates) {
  covariates <- as.data.frame(covariates)
  ok <- is.finite(x) & is.finite(y)
  if (ncol(covariates) > 0) {
    ok <- ok & apply(covariates, 1, function(z) all(is.finite(z)))
  }

  x <- x[ok]
  y <- y[ok]
  covariates <- covariates[ok, , drop = FALSE]
  if (length(x) < 30) return(NA_real_)

  rx <- rank(x, ties.method = "average")
  ry <- rank(y, ties.method = "average")

  if (ncol(covariates) == 0) {
    return(stats::cor(rx, ry, method = "pearson", use = "complete.obs"))
  }

  rcov <- as.data.frame(lapply(covariates, rank, ties.method = "average"))
  keep_cov <- vapply(rcov, function(z) stats::sd(z) > 1e-8, logical(1))
  rcov <- rcov[, keep_cov, drop = FALSE]

  if (ncol(rcov) == 0) {
    return(stats::cor(rx, ry, method = "pearson", use = "complete.obs"))
  }

  dx <- data.frame(resp = rx, rcov, check.names = FALSE)
  dy <- data.frame(resp = ry, rcov, check.names = FALSE)
  ex <- residuals(stats::lm(resp ~ ., data = dx))
  ey <- residuals(stats::lm(resp ~ ., data = dy))
  stats::cor(ex, ey, method = "pearson", use = "complete.obs")
}

extract_xy <- function(sobj) {
  coords <- tryCatch(
    Seurat::GetTissueCoordinates(sobj),
    error = function(e) NULL
  )
  if (is.null(coords)) stop("GetTissueCoordinates failed.")
  coords <- as.data.frame(coords)

  barcodes <- colnames(sobj)
  idx <- NULL

  if (!is.null(rownames(coords)) && all(barcodes %in% rownames(coords))) {
    idx <- match(barcodes, rownames(coords))
  } else {
    barcode_cols <- intersect(
      c("cell", "barcode", "Cell", "Barcode"),
      colnames(coords)
    )
    if (length(barcode_cols) > 0) {
      bcol <- barcode_cols[1]
      idx <- match(barcodes, as.character(coords[[bcol]]))
    }
  }

  if (is.null(idx) || anyNA(idx)) {
    stop("Could not align tissue coordinates to Seurat spot barcodes.")
  }
  coords <- coords[idx, , drop = FALSE]

  preferred <- list(
    c("imagerow", "imagecol"),
    c("pxl_row_in_fullres", "pxl_col_in_fullres"),
    c("row", "col"),
    c("y", "x"),
    c("x", "y")
  )

  chosen <- NULL
  for (pr in preferred) {
    if (all(pr %in% colnames(coords)) && all(vapply(coords[, pr, drop = FALSE], is.numeric, logical(1)))) {
      chosen <- pr
      break
    }
  }

  if (is.null(chosen)) {
    num_cols <- colnames(coords)[vapply(coords, is.numeric, logical(1))]
    if (length(num_cols) < 2) {
      stop("Could not identify two numeric spatial coordinate columns.")
    }
    chosen <- num_cols[1:2]
  }

  xy <- as.matrix(coords[, chosen, drop = FALSE])
  colnames(xy) <- c("coord1", "coord2")
  rownames(xy) <- barcodes

  if (any(!is.finite(xy))) stop("Non-finite tissue coordinates detected.")
  xy
}

build_knn <- function(xy, k) {
  n <- nrow(xy)
  if (n <= k) stop("Not enough spots for kNN: n=", n, ", k=", k)

  raw_idx <- RANN::nn2(
    data = xy,
    query = xy,
    k = min(n, k + 2L)
  )$nn.idx

  out <- matrix(NA_integer_, nrow = n, ncol = k)
  for (i in seq_len(n)) {
    z <- raw_idx[i, ]
    z <- z[is.finite(z) & z > 0 & z != i]
    z <- unique(z)
    if (length(z) < k) {
      # Rare fallback if duplicate coordinates prevent enough unique neighbors.
      raw2 <- RANN::nn2(
        data = xy,
        query = xy[i, , drop = FALSE],
        k = min(n, k + 10L)
      )$nn.idx[1, ]
      raw2 <- unique(raw2[raw2 > 0 & raw2 != i])
      z <- raw2
    }
    if (length(z) < k) stop("Could not recover ", k, " unique neighbors for spot ", i)
    out[i, ] <- z[seq_len(k)]
  }
  out
}

neighbor_mean <- function(x, nn_idx) {
  vapply(
    seq_len(nrow(nn_idx)),
    function(i) {
      z <- x[nn_idx[i, ]]
      if (all(!is.finite(z))) return(NA_real_)
      mean(z[is.finite(z)])
    },
    numeric(1)
  )
}

# Deterministic 1:1 nearest-PanEC matching without replacement.
# This is a sensitivity audit only; it does not select programs or genes.
greedy_panec_match <- function(panec, hotspot) {
  ok <- is.finite(panec) & !is.na(hotspot)
  h_idx <- which(ok & hotspot)
  c_idx <- which(ok & !hotspot)

  if (length(h_idx) == 0 || length(c_idx) == 0) {
    return(data.frame())
  }

  # Process the most extreme anchors first so difficult matches are not left last.
  center <- stats::median(panec[c_idx], na.rm = TRUE)
  h_order <- h_idx[order(abs(panec[h_idx] - center), decreasing = TRUE)]
  available <- c_idx
  out <- vector("list", min(length(h_order), length(available)))

  for (j in seq_along(h_order)) {
    if (length(available) == 0) break
    h <- h_order[j]
    dist <- abs(panec[available] - panec[h])
    pick_pos <- which.min(dist)
    c0 <- available[pick_pos]
    out[[j]] <- data.frame(
      pair_id = j,
      hotspot_index = h,
      control_index = c0,
      hotspot_PanEC = panec[h],
      control_PanEC = panec[c0],
      abs_PanEC_difference = abs(panec[h] - panec[c0]),
      stringsAsFactors = FALSE
    )
    available <- available[-pick_pos]
  }

  bind_rows(out)
}

# ------------------------------------------------------------
# 5. Load tumor objects and validate metadata/program columns
# ------------------------------------------------------------
slide_objects <- list()
coords_list <- list()
match_tables <- list()

for (s in PRIMARY_TUMORS) {
  f <- file.path(M3BB_RDS_DIR, paste0("M3B_B_", s, "_with_program_scores.rds"))
  sobj <- readRDS(f)

  req_meta <- c("VRI_EC_core", "PanEC_score", "ECcore_hotspot")
  miss_meta <- setdiff(req_meta, colnames(sobj@meta.data))
  if (length(miss_meta) > 0) {
    stop(s, " missing required M3B-B metadata: ", paste(miss_meta, collapse = ", "))
  }

  missing_programs <- setdiff(primary_programs$program_id, colnames(sobj@meta.data))
  if (length(missing_programs) > 0) {
    stop(s, " missing PRIMARY program score(s): ", paste(missing_programs, collapse = ", "))
  }

  if (ncol(sobj) < MIN_SPOTS) stop(s, " has too few spots for M3B-C.")
  if (sum(as.logical(sobj$ECcore_hotspot), na.rm = TRUE) < MIN_HOTSPOT_ANCHORS) {
    stop(s, " has too few VRI-high anchors for M3B-C.")
  }

  xy <- extract_xy(sobj)
  if (!identical(rownames(xy), colnames(sobj))) {
    stop(s, ": coordinate order is not aligned to Seurat spot order.")
  }

  slide_objects[[s]] <- sobj
  coords_list[[s]] <- xy

  mt <- greedy_panec_match(
    panec = as.numeric(sobj$PanEC_score),
    hotspot = as.logical(sobj$ECcore_hotspot)
  )
  mt$sample <- s
  match_tables[[s]] <- mt

  log_msg(
    s, ": spots=", ncol(sobj),
    "; VRI-high anchors=", sum(as.logical(sobj$ECcore_hotspot), na.rm = TRUE),
    "; matched controls=", nrow(mt)
  )
}

match_table <- bind_rows(match_tables)
fwrite(match_table, file.path(TABLE_DIR, "M3B_C_PanEC_matching_pairs.csv"))

matching_audit <- bind_rows(lapply(PRIMARY_TUMORS, function(s) {
  sobj <- slide_objects[[s]]
  h <- as.logical(sobj$ECcore_hotspot)
  p <- as.numeric(sobj$PanEC_score)
  mt <- match_tables[[s]]

  data.frame(
    sample = s,
    n_hotspot = sum(h, na.rm = TRUE),
    n_nonhotspot = sum(!h, na.rm = TRUE),
    n_matched_pairs = nrow(mt),
    PanEC_SMD_all_hotspot_vs_nonhotspot = smd(p[h], p[!h]),
    PanEC_SMD_after_matching = if (nrow(mt) > 1) smd(mt$hotspot_PanEC, mt$control_PanEC) else NA_real_,
    median_abs_PanEC_match_difference = if (nrow(mt) > 0) median(mt$abs_PanEC_difference) else NA_real_,
    stringsAsFactors = FALSE
  )
}))
fwrite(matching_audit, file.path(TABLE_DIR, "M3B_C_PanEC_matching_audit.csv"))

# ------------------------------------------------------------
# 6. Build kNN graphs once per tumor and calculate neighborhood scores
# ------------------------------------------------------------
knn_list <- list()
for (s in PRIMARY_TUMORS) {
  xy <- coords_list[[s]]
  knn_list[[paste0(s, "_k", K_PRIMARY)]] <- build_knn(xy, K_PRIMARY)
  knn_list[[paste0(s, "_k", K_SENSITIVITY)]] <- build_knn(xy, K_SENSITIVITY)
}

anchor_rows <- list()
assoc_rows <- list()
kk <- 0L

for (s in PRIMARY_TUMORS) {
  sobj <- slide_objects[[s]]
  md <- sobj@meta.data
  barcodes <- colnames(sobj)
  vri <- as.numeric(md$VRI_EC_core)
  panec <- as.numeric(md$PanEC_score)
  hotspot <- as.logical(md$ECcore_hotspot)
  mt <- match_tables[[s]]

  for (k_use in K_SET) {
    nn_idx <- knn_list[[paste0(s, "_k", k_use)]]
    local_panec <- neighbor_mean(panec, nn_idx)

    for (pid in primary_programs$program_id) {
      pm <- primary_programs[primary_programs$program_id == pid, , drop = FALSE]
      y <- as.numeric(md[[pid]])
      ny <- neighbor_mean(y, nn_idx)

      # Per-anchor export for reproducibility/diagnostics.
      kk <- kk + 1L
      anchor_rows[[kk]] <- data.frame(
        sample = s,
        barcode = barcodes,
        program_id = pid,
        compartment = pm$compartment[1],
        analysis_tier = pm$analysis_tier[1],
        k_neighbors = k_use,
        VRI_EC_core_anchor = vri,
        PanEC_anchor = panec,
        PanEC_neighbor_mean = local_panec,
        ECcore_hotspot_anchor = hotspot,
        program_same_spot = y,
        program_neighbor_mean = ny,
        anchor_excluded_from_neighbor = TRUE,
        stringsAsFactors = FALSE
      )

      ok <- is.finite(vri) & is.finite(ny) & is.finite(panec) & is.finite(local_panec) & !is.na(hotspot)
      vv <- vri[ok]
      yy <- ny[ok]
      pp <- panec[ok]
      lp <- local_panec[ok]
      hh <- hotspot[ok]

      rho <- if (length(vv) >= 3) {
        stats::cor(vv, yy, method = "spearman", use = "complete.obs")
      } else {
        NA_real_
      }

      prho <- partial_spearman_multi(
        vv,
        yy,
        data.frame(anchor_PanEC = pp, neighbor_PanEC = lp)
      )

      yh <- yy[hh]
      yn <- yy[!hh]

      # PanEC-matched sensitivity at the primary 6-neighbor scale.
      matched_delta <- NA_real_
      matched_auc <- NA_real_
      n_pairs <- 0L
      if (k_use == K_PRIMARY && nrow(mt) > 0) {
        mh <- ny[mt$hotspot_index]
        mc <- ny[mt$control_index]
        mok <- is.finite(mh) & is.finite(mc)
        mh <- mh[mok]
        mc <- mc[mok]
        n_pairs <- length(mh)
        if (n_pairs > 0) {
          matched_delta <- mean(mh) - mean(mc)
          matched_auc <- rank_auc(mh, mc)
        }
      }

      assoc_rows[[paste(s, pid, k_use, sep = "||")]] <- data.frame(
        sample = s,
        program_id = pid,
        compartment = pm$compartment[1],
        analysis_tier = pm$analysis_tier[1],
        M3BB_member_evidence = pm$member_evidence[1],
        M3BB_replicated_direction = pm$replicated_direction[1],
        M3BC_decision_eligible = pid %in% candidate_lock$program_id,
        k_neighbors = k_use,
        n_spots = length(vv),
        n_hotspot_anchors = length(yh),
        n_nonhotspot_anchors = length(yn),
        anchorVRI_vs_neighborProgram_spearman = rho,
        partial_spearman_given_anchor_and_neighbor_PanEC = prho,
        mean_neighbor_score_hotspot = if (length(yh) > 0) mean(yh) else NA_real_,
        mean_neighbor_score_nonhotspot = if (length(yn) > 0) mean(yn) else NA_real_,
        delta_neighbor_hotspot_minus_non = if (length(yh) > 0 && length(yn) > 0) mean(yh) - mean(yn) else NA_real_,
        neighborhood_hotspot_AUC = rank_auc(yh, yn),
        n_PanEC_matched_pairs = n_pairs,
        matched_delta_neighbor_hotspot_minus_control = matched_delta,
        matched_neighborhood_AUC = matched_auc,
        stringsAsFactors = FALSE
      )
    }
  }
}

anchor_table <- bind_rows(anchor_rows)
association_table <- bind_rows(assoc_rows)

fwrite(
  anchor_table,
  file.path(TABLE_DIR, "M3B_C_anchor_level_neighborhood_scores.csv")
)
fwrite(
  association_table,
  file.path(TABLE_DIR, "M3B_C_neighborhood_associations.csv")
)

# ------------------------------------------------------------
# 7. Candidate replication across tumors and scales
# ------------------------------------------------------------
direction_at_scale <- function(d, expected_direction) {
  d <- d[match(PRIMARY_TUMORS, d$sample), , drop = FALSE]
  if (nrow(d) != 2) return(FALSE)

  rho <- d$partial_spearman_given_anchor_and_neighbor_PanEC
  delta <- d$delta_neighbor_hotspot_minus_non
  auc <- d$neighborhood_hotspot_AUC
  if (any(!is.finite(c(rho, delta, auc)))) return(FALSE)

  if (expected_direction == "ENRICHED_IN_VRI_HIGH") {
    all(rho > 0) && all(delta > 0) && all(auc > 0.5)
  } else if (expected_direction == "DEPLETED_IN_VRI_HIGH") {
    all(rho < 0) && all(delta < 0) && all(auc < 0.5)
  } else {
    FALSE
  }
}

matched_direction_primary <- function(d, expected_direction) {
  d <- d[match(PRIMARY_TUMORS, d$sample), , drop = FALSE]
  if (nrow(d) != 2) return(FALSE)
  delta <- d$matched_delta_neighbor_hotspot_minus_control
  auc <- d$matched_neighborhood_AUC
  if (any(!is.finite(c(delta, auc)))) return(FALSE)

  if (expected_direction == "ENRICHED_IN_VRI_HIGH") {
    all(delta > 0) && all(auc > 0.5)
  } else if (expected_direction == "DEPLETED_IN_VRI_HIGH") {
    all(delta < 0) && all(auc < 0.5)
  } else {
    FALSE
  }
}

rep_rows <- list()
for (pid in primary_programs$program_id) {
  pm <- primary_programs[primary_programs$program_id == pid, , drop = FALSE]
  expected <- pm$replicated_direction[1]

  d6 <- association_table %>%
    filter(program_id == pid, k_neighbors == K_PRIMARY)
  d18 <- association_table %>%
    filter(program_id == pid, k_neighbors == K_SENSITIVITY)

  primary_concordant <- direction_at_scale(d6, expected)
  sensitivity_concordant <- direction_at_scale(d18, expected)
  matched_concordant <- matched_direction_primary(d6, expected)

  med_rho6 <- median(d6$partial_spearman_given_anchor_and_neighbor_PanEC, na.rm = TRUE)
  med_auc6 <- median(d6$neighborhood_hotspot_AUC, na.rm = TRUE)
  med_delta6 <- median(d6$delta_neighbor_hotspot_minus_non, na.rm = TRUE)
  med_rho18 <- median(d18$partial_spearman_given_anchor_and_neighbor_PanEC, na.rm = TRUE)
  med_auc18 <- median(d18$neighborhood_hotspot_AUC, na.rm = TRUE)

  strong_magnitude <- FALSE
  if (expected == "ENRICHED_IN_VRI_HIGH") {
    strong_magnitude <- is.finite(med_rho6) && is.finite(med_auc6) &&
      med_rho6 >= STRONG_PARTIAL_RHO &&
      med_auc6 >= 0.5 + STRONG_AUC_SHIFT
  } else if (expected == "DEPLETED_IN_VRI_HIGH") {
    strong_magnitude <- is.finite(med_rho6) && is.finite(med_auc6) &&
      med_rho6 <= -STRONG_PARTIAL_RHO &&
      med_auc6 <= 0.5 - STRONG_AUC_SHIFT
  }

  decision_eligible <- pid %in% candidate_lock$program_id

  evidence <- if (!decision_eligible) {
    "NOT_M3BB_CANDIDATE"
  } else if (primary_concordant && sensitivity_concordant && matched_concordant && strong_magnitude) {
    "STRONG_NEIGHBOR_REPLICATED"
  } else if (primary_concordant && sensitivity_concordant) {
    "SUPPORTIVE_NEIGHBOR_REPLICATED"
  } else if (primary_concordant) {
    "PRIMARY_SCALE_ONLY"
  } else {
    "NOT_NEIGHBOR_REPLICATED"
  }

  rep_rows[[pid]] <- data.frame(
    program_id = pid,
    compartment = pm$compartment[1],
    analysis_tier = pm$analysis_tier[1],
    M3BB_member_evidence = pm$member_evidence[1],
    expected_M3BB_direction = expected,
    M3BC_decision_eligible = decision_eligible,
    Tumor1_k6_partial_rho = d6$partial_spearman_given_anchor_and_neighbor_PanEC[d6$sample == "Tumor1"],
    Tumor2_k6_partial_rho = d6$partial_spearman_given_anchor_and_neighbor_PanEC[d6$sample == "Tumor2"],
    Tumor1_k6_AUC = d6$neighborhood_hotspot_AUC[d6$sample == "Tumor1"],
    Tumor2_k6_AUC = d6$neighborhood_hotspot_AUC[d6$sample == "Tumor2"],
    Tumor1_k18_partial_rho = d18$partial_spearman_given_anchor_and_neighbor_PanEC[d18$sample == "Tumor1"],
    Tumor2_k18_partial_rho = d18$partial_spearman_given_anchor_and_neighbor_PanEC[d18$sample == "Tumor2"],
    primary_k6_direction_concordant = primary_concordant,
    sensitivity_k18_direction_concordant = sensitivity_concordant,
    PanEC_matched_direction_concordant = matched_concordant,
    median_k6_partial_rho = med_rho6,
    median_k6_AUC = med_auc6,
    median_k6_delta = med_delta6,
    median_k18_partial_rho = med_rho18,
    median_k18_AUC = med_auc18,
    strong_magnitude_gate = strong_magnitude,
    M3BC_neighborhood_evidence = evidence,
    stringsAsFactors = FALSE
  )
}

replication_summary <- bind_rows(rep_rows)
fwrite(
  replication_summary,
  file.path(TABLE_DIR, "M3B_C_neighborhood_replication_summary.csv")
)

# ------------------------------------------------------------
# 8. Final M3B-C decision
# ------------------------------------------------------------
eligible_rep <- replication_summary %>%
  filter(M3BC_decision_eligible)

strong_rep <- eligible_rep %>%
  filter(M3BC_neighborhood_evidence == "STRONG_NEIGHBOR_REPLICATED")

supportive_rep <- eligible_rep %>%
  filter(M3BC_neighborhood_evidence %in% c(
    "STRONG_NEIGHBOR_REPLICATED",
    "SUPPORTIVE_NEIGHBOR_REPLICATED"
  ))

has_malignant_strong <- any(strong_rep$compartment == "Malignant")
has_nonmalignant_strong <- any(strong_rep$compartment != "Malignant")
has_malignant_supportive <- any(supportive_rep$compartment == "Malignant")
has_nonmalignant_supportive <- any(supportive_rep$compartment != "Malignant")
n_supportive_compartments <- dplyr::n_distinct(supportive_rep$compartment)

m3bc_status <- if (has_malignant_strong && has_nonmalignant_strong) {
  "GO_VASCULAR_CENTERED_SPATIAL_ECOTYPE"
} else if (
  has_malignant_supportive &&
  has_nonmalignant_supportive &&
  n_supportive_compartments >= 2
) {
  "SUPPORTIVE_GO_VASCULAR_CENTERED_SPATIAL_ECOTYPE"
} else if (n_supportive_compartments >= 2) {
  "CONDITIONAL_NONMALIGNANT_NEIGHBORHOOD_STRUCTURE"
} else {
  "NO_GO_FOR_REPLICATED_SPATIAL_ECOTYPE"
}

decision <- data.frame(
  criterion = c(
    "M3B-B permitted M3B-C",
    "At least one locked M3B-B candidate is neighborhood-replicated at k=6 and k=18",
    "At least two decision-eligible compartments are neighborhood-replicated",
    "A malignant candidate and a non-malignant candidate are both neighborhood-replicated",
    "A malignant candidate and a non-malignant candidate are both STRONG neighborhood-replicated"
  ),
  pass = c(
    m3bb_status %in% c("GO_TO_M3B_C", "CONDITIONAL_GO_TO_M3B_C"),
    nrow(supportive_rep) >= 1,
    n_supportive_compartments >= 2,
    has_malignant_supportive && has_nonmalignant_supportive,
    has_malignant_strong && has_nonmalignant_strong
  ),
  M3B_C_status = m3bc_status,
  stringsAsFactors = FALSE
)

fwrite(decision, file.path(TABLE_DIR, "M3B_C_GO_NOGO_decision.csv"))

# ------------------------------------------------------------
# 9. Figures - every formal plot: PNG 600 dpi + PDF
# ------------------------------------------------------------
candidate_display_order <- display_program(candidate_lock$program_id)

plot_data6 <- association_table %>%
  filter(
    k_neighbors == K_PRIMARY,
    program_id %in% candidate_lock$program_id
  ) %>%
  mutate(
    program_label = display_program(program_id),
    program_label = factor(program_label, levels = rev(candidate_display_order))
  )

p_a <- ggplot(
  plot_data6,
  aes(
    x = sample,
    y = program_label,
    fill = partial_spearman_given_anchor_and_neighbor_PanEC
  )
) +
  geom_tile() +
  geom_text(
    aes(label = sprintf("%.2f", partial_spearman_given_anchor_and_neighbor_PanEC)),
    size = 3
  ) +
  scale_fill_gradient2(midpoint = 0) +
  labs(
    title = "a  First-ring neighbor association",
    subtitle = "Anchor excluded; partial Spearman adjusts anchor + local PanEC",
    x = NULL,
    y = NULL,
    fill = "Partial rho"
  ) +
  theme_bw(base_size = 10)

p_b <- ggplot(
  plot_data6,
  aes(
    x = neighborhood_hotspot_AUC,
    y = program_label,
    shape = sample
  )
) +
  geom_vline(xintercept = 0.5, linetype = 2) +
  geom_vline(xintercept = c(0.45, 0.55), linetype = 3) +
  geom_point(size = 2.8) +
  labs(
    title = "b  Neighbor enrichment around VRI-high anchors",
    subtitle = "AUC >0.5 enriched; <0.5 depleted",
    x = "Hotspot-anchor vs non-hotspot-anchor neighborhood AUC",
    y = NULL,
    shape = "Tumor"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

sens_plot <- replication_summary %>%
  filter(M3BC_decision_eligible) %>%
  mutate(
    program_label = display_program(program_id),
    program_label = factor(program_label, levels = rev(candidate_display_order))
  )

p_c <- ggplot(
  sens_plot,
  aes(
    x = median_k6_partial_rho,
    y = median_k18_partial_rho,
    shape = M3BC_neighborhood_evidence
  )
) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_point(size = 3) +
  geom_text(aes(label = program_label), hjust = -0.05, vjust = -0.35, size = 2.8, check_overlap = TRUE) +
  labs(
    title = "c  Neighborhood-scale robustness",
    subtitle = "Median PanEC-adjusted partial rho across Tumor1/Tumor2",
    x = "k=6 first-ring proxy",
    y = "k=18 larger-neighborhood sensitivity",
    shape = "Evidence"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

p_d <- ggplot(
  sens_plot,
  aes(
    x = median_k6_partial_rho,
    y = program_label,
    shape = M3BC_neighborhood_evidence
  )
) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = c(-STRONG_PARTIAL_RHO, STRONG_PARTIAL_RHO), linetype = 3) +
  geom_point(size = 3) +
  labs(
    title = "d  Replicated neighborhood effect",
    subtitle = paste0("Final M3B-C decision: ", m3bc_status),
    x = "Median k=6 PanEC-adjusted partial rho",
    y = NULL,
    shape = "Evidence"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

summary_fig <- (p_a | p_b) / (p_c | p_d) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M3B-C | Spatial neighborhood organization around VRI-high vascular territory"
  )

summary_png <- file.path(PLOT_DIR, "M3B_C_neighborhood_replication_summary.png")
summary_pdf <- file.path(PLOT_DIR, "M3B_C_neighborhood_replication_summary.pdf")

ggsave(summary_png, summary_fig, width = 14, height = 10, dpi = 600, bg = "white")
ggsave(summary_pdf, summary_fig, width = 14, height = 10, bg = "white")

# Anchor maps: VRI-high anchors, PanEC-matched controls, and other spots.
# H&E background remains raster inside PDF; overlaid spots/text are vector.
for (s in PRIMARY_TUMORS) {
  sobj <- slide_objects[[s]]
  mt <- match_tables[[s]]
  cls <- rep("Other", ncol(sobj))
  cls[mt$control_index] <- "PanEC-matched control"
  cls[which(as.logical(sobj$ECcore_hotspot))] <- "VRI-high anchor"
  sobj$M3BC_anchor_class <- factor(
    cls,
    levels = c("Other", "PanEC-matched control", "VRI-high anchor")
  )

  p_map_list <- Seurat::SpatialDimPlot(
    sobj,
    group.by = "M3BC_anchor_class",
    images = s,
    combine = FALSE,
    pt.size.factor = 1.4
  )
  if (!is.list(p_map_list) || length(p_map_list) < 1) {
    stop(s, ": SpatialDimPlot did not return a plot list.")
  }
  p_map <- p_map_list[[1]] +
    ggtitle(paste0("VASCAPE-HCC M3B-C | ", s, " VRI-high anchors and PanEC-matched controls")) +
    theme(plot.title = element_text(size = 11))

  ggsave(
    file.path(PLOT_DIR, paste0("M3B_C_", s, "_anchor_matching_map.png")),
    p_map,
    width = 8.5,
    height = 7.2,
    dpi = 600,
    bg = "white"
  )
  ggsave(
    file.path(PLOT_DIR, paste0("M3B_C_", s, "_anchor_matching_map.pdf")),
    p_map,
    width = 8.5,
    height = 7.2,
    bg = "white"
  )
}

# ------------------------------------------------------------
# 10. Save results and report
# ------------------------------------------------------------
saveRDS(
  list(
    M3BB_status = m3bb_status,
    candidate_lock = candidate_lock,
    matching_audit = matching_audit,
    neighborhood_associations = association_table,
    neighborhood_replication_summary = replication_summary,
    decision = decision,
    M3B_C_status = m3bc_status,
    K_PRIMARY = K_PRIMARY,
    K_SENSITIVITY = K_SENSITIVITY
  ),
  file.path(RDS_DIR, "M3B_C_neighborhood_results.rds"),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M3B_C_sessionInfo.txt")
)

strong_ids <- strong_rep$program_id
supportive_ids <- supportive_rep$program_id

report <- c(
  "============================================================",
  "VASCAPE-HCC M3B-C REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Entry M3B-B status: ", m3bb_status),
  paste0("Locked decision candidates: ", paste(candidate_lock$program_id, collapse = ";")),
  "",
  "NEIGHBORHOOD DESIGN:",
  paste0("Primary neighborhood = ", K_PRIMARY, " nearest physical neighbors; anchor excluded."),
  paste0("Sensitivity neighborhood = ", K_SENSITIVITY, " nearest physical neighbors; anchor excluded."),
  "Primary association = anchor EC-core VRI vs mean neighboring program score.",
  "PanEC-adjusted partial Spearman controls both anchor PanEC and neighboring mean PanEC.",
  "Hotspot contrast compares neighboring program scores around VRI-high vs non-hotspot anchors.",
  "PanEC-matched 1:1 controls are a sensitivity audit and do not select genes/programs.",
  "",
  "STRONG NEIGHBOR RULE:",
  "Expected M3B-B direction must replicate in Tumor1 and Tumor2 at k=6,",
  "remain directionally concordant at k=18, and remain concordant in the PanEC-matched contrast;",
  paste0("median k=6 |partial rho| >= ", STRONG_PARTIAL_RHO, "; median k=6 AUC shifted >= ", STRONG_AUC_SHIFT, " from 0.5."),
  "",
  paste0("Strong neighborhood-replicated candidates: ", ifelse(length(strong_ids) > 0, paste(strong_ids, collapse = ";"), "none")),
paste0("Supportive-or-strong neighborhood candidates: ", ifelse(length(supportive_ids) > 0, paste(supportive_ids, collapse = ";"), "none")),
  paste0("M3B-C STATUS: ", m3bc_status),
  "",
  "INTERPRETATION BOUNDARY:",
  "Two independent tumors are the biological replication units.",
  "Spot-level neighborhood effects are spatial localization/effect-size evidence, not patient-level inference.",
  "M3B-C cannot rescue any PRIMARY program that was NOT_REPLICATED in M3B-B.",
  "",
  "FIGURE EXPORT STANDARD:",
  "Every formal figure is written as 600-dpi PNG and PDF.",
  "Spatial PDFs retain vector overlays/text, while the H&E tissue image remains an embedded raster layer.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M3B_C_candidate_lock_from_M3B_B.csv",
  "2) 01_tables/M3B_C_PanEC_matching_audit.csv",
  "3) 01_tables/M3B_C_neighborhood_associations.csv",
  "4) 01_tables/M3B_C_neighborhood_replication_summary.csv",
  "5) 01_tables/M3B_C_GO_NOGO_decision.csv",
  "6) 02_plots/M3B_C_neighborhood_replication_summary.png",
  "7) 02_plots/M3B_C_Tumor1_anchor_matching_map.png",
  "8) 02_plots/M3B_C_Tumor2_anchor_matching_map.png"
)

writeLines(report, file.path(OUT_DIR, "M3B_C_REPORT.txt"))

log_msg("============================================================")
log_msg("M3B-C COMPLETE")
log_msg("M3B-C STATUS: ", m3bc_status)
log_msg("Strong candidates: ", ifelse(length(strong_ids) > 0, paste(strong_ids, collapse = ", "), "none"))
log_msg("Supportive-or-strong candidates: ", ifelse(length(supportive_ids) > 0, paste(supportive_ids, collapse = ", "), "none"))
log_msg("Output: ", OUT_DIR)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M3B-C COMPLETE\n")
cat("============================================================\n")
cat("M3B-C STATUS:", m3bc_status, "\n")
cat("Strong candidates:", ifelse(length(strong_ids) > 0, paste(strong_ids, collapse = ", "), "none"), "\n")
cat("Supportive-or-strong candidates:", ifelse(length(supportive_ids) > 0, paste(supportive_ids, collapse = ", "), "none"), "\n")
cat("Output:", OUT_DIR, "\n")
