# ==============================================================================
# VASCAPE-HCC M7R4 v1.0
# ORTHOGONAL MICROVASCULAR-INVASION VALIDATION
#
# SCIENTIFIC QUESTION
#   Is the already-frozen, fully held-out H&E-derived VASCAPE score associated
#   with the independently locked microscopic vascular-invasion phenotype?
#
# IMPORTANT
#   - This is NOT a new MVI classifier.
#   - The pathology model is NOT refit.
#   - No UNI features are reopened.
#   - No lambda/model/cutoff is tuned to MVI.
#   - The ONLY pathology exposure is each patient's previously generated,
#     outer-fold-held-out M7R3B predicted_frozen_Core score.
#
# PRIMARY POPULATION
#   M7R1 primary_MVI_eligible == TRUE:
#       Micro  vs  No Vascular Invasion
#   Macro and Unresolved are excluded by the upstream frozen definition.
#
# PRIMARY ASSOCIATION
#   Logistic regression:
#       Micro(1) ~ held-out pathology-predicted VASCAPE score per 1 SD
#
# SECONDARY / SENSITIVITY
#   - rank-based AUC of the frozen pathology score
#   - stratified bootstrap AUC CI (patient-level, outcome-stratified)
#   - outer-fold-adjusted logistic sensitivity
#   - TSS-cluster-robust SE sensitivity
#   - same association for the observed frozen molecular Core score as an
#     orthogonal molecular reference (never used to tune pathology)
#
# PRE-OPENING ADJUDICATION
#   ORTHOGONAL_SUPPORT:
#       pathology OR/SD > 1
#       AND pathology two-sided Wald P < 0.05
#       AND pathology AUC > 0.50
#       AND outer-fold-adjusted pathology OR/SD > 1
#       AND observed molecular Core OR/SD > 1
#
#   DIRECTIONAL_ONLY:
#       not ORTHOGONAL_SUPPORT
#       AND pathology OR/SD > 1
#       AND pathology AUC > 0.50
#       AND outer-fold-adjusted pathology OR/SD > 1
#       AND observed molecular Core OR/SD > 1
#
#   NO_ORTHOGONAL_SUPPORT:
#       otherwise
#
# M7R4 CANNOT RESCUE OR INVALIDATE M7R3B.
# ==============================================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)
set.seed(260914)

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())

# ----------------------------- frozen inputs ----------------------------------

R1_TABLE <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "01_M7R1_Molecular_Target_Lock",
  "01_tables"
)

MVI_FILE <- file.path(
  R1_TABLE,
  "M7R1_secondary_MVI_labels_LOCKED_NOT_FOR_TUNING.csv"
)

R3_TABLE <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "15_M7R3B_Five_Fold_HeldOut_Ridge",
  "01_tables"
)

R3_DEC <- file.path(R3_TABLE, "M7R3B_GO_NOGO_decision.csv")
R3_EXPORT <- file.path(R3_TABLE, "M7R3B_EXPORT_COMPLETE.csv")
R3_PRED <- file.path(R3_TABLE, "M7R3B_heldout_patient_predictions.csv")

OUT_DIR <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "16_M7R4_Orthogonal_MVI"
)

TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
LOG_DIR <- file.path(OUT_DIR, "03_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, LOG_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

ALLOWED_R3 <- c(
  "STRONG_SUPPORT_M7R_FULLRES_VASCAPE_RECOVERY",
  "SUPPORTIVE_M7R_FULLRES_VASCAPE_RECOVERY"
)

required <- c(MVI_FILE, R3_DEC, R3_EXPORT, R3_PRED)
missing <- required[!file.exists(required)]
if (length(missing)) {
  stop(
    "Missing required frozen input(s):\n",
    paste(missing, collapse = "\n"),
    call. = FALSE
  )
}

# ----------------------------- helpers ----------------------------------------

one_status <- function(path, col) {
  x <- read.csv(path, check.names = FALSE)
  if (!col %in% names(x)) stop("Missing status column: ", col)
  z <- unique(trimws(as.character(x[[col]])))
  z <- z[nzchar(z)]
  if (length(z) != 1L) stop("Expected one unique status in ", path)
  z[[1]]
}

normalize_logical <- function(x) {
  if (is.logical(x)) return(x)
  z <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(z))
  out[z %in% c("TRUE","T","1","YES","Y")] <- TRUE
  out[z %in% c("FALSE","F","0","NO","N")] <- FALSE
  out
}

safe_auc <- function(y, score) {
  ok <- is.finite(y) & is.finite(score)
  y <- y[ok]
  score <- score[ok]

  if (!all(y %in% c(0,1))) return(NA_real_)
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  if (n1 < 1L || n0 < 1L) return(NA_real_)

  rr <- rank(score, ties.method = "average")
  (sum(rr[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

auc_bootstrap_stratified <- function(y, score, B = 2000L, seed = 260914L) {
  i1 <- which(y == 1 & is.finite(score))
  i0 <- which(y == 0 & is.finite(score))

  if (length(i1) < 2L || length(i0) < 2L) {
    return(c(low = NA_real_, high = NA_real_))
  }

  set.seed(seed)
  vals <- numeric(B)

  for (b in seq_len(B)) {
    s1 <- sample(i1, length(i1), replace = TRUE)
    s0 <- sample(i0, length(i0), replace = TRUE)
    ii <- c(s1, s0)
    vals[b] <- safe_auc(y[ii], score[ii])
  }

  stats::quantile(
    vals[is.finite(vals)],
    probs = c(0.025, 0.975),
    names = FALSE,
    type = 6
  ) |> setNames(c("low","high"))
}

extract_glm_exposure <- function(fit, term = "score_z") {
  sm <- summary(fit)$coefficients
  if (!term %in% rownames(sm)) {
    return(data.frame(
      beta = NA_real_, se = NA_real_, OR = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, p = NA_real_,
      converged = isTRUE(fit$converged)
    ))
  }

  beta <- sm[term, "Estimate"]
  se <- sm[term, "Std. Error"]
  p <- sm[term, "Pr(>|z|)"]

  data.frame(
    beta = beta,
    se = se,
    OR = exp(beta),
    CI_low = exp(beta - 1.96 * se),
    CI_high = exp(beta + 1.96 * se),
    p = p,
    converged = isTRUE(fit$converged)
  )
}

cluster_robust_glm <- function(fit, cluster, term = "score_z") {
  X <- stats::model.matrix(fit)
  y <- stats::model.response(stats::model.frame(fit))
  mu <- stats::fitted(fit)

  if (length(cluster) != nrow(X)) {
    stop("Cluster vector length does not match glm model rows.")
  }

  w <- as.numeric(mu * (1 - mu))
  bread_inv <- crossprod(X, X * w)

  bread <- tryCatch(
    solve(bread_inv),
    error = function(e) qr.solve(bread_inv, diag(ncol(bread_inv)), tol = 1e-10)
  )

  score_rows <- X * as.numeric(y - mu)
  U <- rowsum(score_rows, group = as.character(cluster), reorder = FALSE)
  meat <- crossprod(U)

  G <- nrow(U)
  N <- nrow(X)
  p <- ncol(X)

  correction <- if (G > 1L && N > p) {
    (G / (G - 1)) * ((N - 1) / (N - p))
  } else {
    1
  }

  V <- correction * bread %*% meat %*% bread

  idx <- match(term, colnames(X))
  if (is.na(idx)) {
    return(data.frame(
      beta = NA_real_, robust_se = NA_real_, OR = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, p = NA_real_,
      n_clusters = G
    ))
  }

  beta <- stats::coef(fit)[idx]
  se <- sqrt(V[idx, idx])
  z <- beta / se
  pval <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)

  data.frame(
    beta = beta,
    robust_se = se,
    OR = exp(beta),
    CI_low = exp(beta - 1.96 * se),
    CI_high = exp(beta + 1.96 * se),
    p = pval,
    n_clusters = G
  )
}

group_summary <- function(dat, score_col, score_name) {
  do.call(
    rbind,
    lapply(
      c("No Vascular Invasion","Micro"),
      function(g) {
        x <- dat[dat$vascular_invasion_M7R == g, score_col]
        data.frame(
          score = score_name,
          MVI_group = g,
          n = length(x),
          mean = mean(x),
          sd = stats::sd(x),
          median = stats::median(x),
          Q1 = as.numeric(stats::quantile(x, 0.25, names = FALSE)),
          Q3 = as.numeric(stats::quantile(x, 0.75, names = FALSE)),
          stringsAsFactors = FALSE
        )
      }
    )
  )
}

analyze_score <- function(dat, score_col, score_label) {
  score <- as.numeric(dat[[score_col]])

  if (any(!is.finite(score))) {
    stop("Non-finite score values in ", score_col)
  }

  score_sd <- stats::sd(score)
  if (!is.finite(score_sd) || score_sd <= 0) {
    stop("Non-positive SD for ", score_col)
  }

  score_z <- as.numeric(scale(score))
  y <- dat$MVI_micro

  fit <- suppressWarnings(
    stats::glm(
      y ~ score_z,
      family = stats::binomial(),
      data = data.frame(y = y, score_z = score_z),
      y = TRUE
    )
  )

  primary <- extract_glm_exposure(fit, "score_z")
  primary$score <- score_label
  primary$model <- "Micro ~ score_per_SD"

  fit_fold <- suppressWarnings(
    stats::glm(
      y ~ score_z + factor(outer_fold),
      family = stats::binomial(),
      data = data.frame(
        y = y,
        score_z = score_z,
        outer_fold = dat$outer_fold
      ),
      y = TRUE
    )
  )

  fold_adjusted <- extract_glm_exposure(fit_fold, "score_z")
  fold_adjusted$score <- score_label
  fold_adjusted$model <- "Micro ~ score_per_SD + outer_fold"

  robust <- cluster_robust_glm(
    fit,
    cluster = dat$TSS,
    term = "score_z"
  )
  robust$score <- score_label
  robust$model <- "Micro ~ score_per_SD; TSS-cluster-robust SE"

  auc <- safe_auc(y, score)
  auc_ci <- auc_bootstrap_stratified(y, score, B = 2000L, seed = 260914L)

  auc_tab <- data.frame(
    score = score_label,
    AUC = auc,
    bootstrap_CI_low = unname(auc_ci["low"]),
    bootstrap_CI_high = unname(auc_ci["high"]),
    rank_biserial = 2 * auc - 1,
    bootstrap_replicates = 2000L,
    stringsAsFactors = FALSE
  )

  list(
    primary = primary,
    fold_adjusted = fold_adjusted,
    robust = robust,
    auc = auc_tab,
    group = group_summary(dat, score_col, score_label)
  )
}

# ---------------------- M7R3B eligibility gate --------------------------------

r3_status <- one_status(R3_DEC, "M7R3B_status")

if (!r3_status %in% ALLOWED_R3) {
  stop(
    "M7R4 is permitted only after STRONG or SUPPORTIVE M7R3B. ",
    "Observed: ", r3_status,
    call. = FALSE
  )
}

r3_export <- read.csv(R3_EXPORT, check.names = FALSE)
if (
  nrow(r3_export) != 1L ||
  as.logical(r3_export$MVI_opened[1]) ||
  as.logical(r3_export$recurrence_survival_opened[1]) ||
  as.logical(r3_export$posthoc_rescue[1])
) {
  stop("M7R3B firewall audit failed before MVI opening.", call. = FALSE)
}

pred <- read.csv(R3_PRED, check.names = FALSE)

pred_required <- c(
  "patient","TSS","outer_fold","file_id",
  "observed_frozen_Core","predicted_frozen_Core"
)
if (!all(pred_required %in% names(pred))) {
  stop(
    "M7R3B held-out prediction file lacks: ",
    paste(setdiff(pred_required, names(pred)), collapse = ", ")
  )
}

for (nm in c("patient","TSS","outer_fold","file_id")) {
  pred[[nm]] <- trimws(as.character(pred[[nm]]))
}

if (
  nrow(pred) != 350L ||
  anyDuplicated(pred$patient) ||
  any(!is.finite(pred$observed_frozen_Core)) ||
  any(!is.finite(pred$predicted_frozen_Core)) ||
  !identical(sort(unique(pred$outer_fold)), paste0("F",1:5))
) {
  stop("M7R3B held-out prediction integrity gate failed.", call. = FALSE)
}

# ==============================================================================
# PRE-OPENING LOCK -- WRITTEN BEFORE MVI_FILE IS READ
# ==============================================================================

analysis_lock <- data.frame(
  field = c(
    "analysis_role",
    "M7R3B_prerequisite",
    "pathology_exposure",
    "pathology_model_refit",
    "primary_population",
    "MVI_positive",
    "MVI_negative",
    "excluded_MVI_labels",
    "primary_model",
    "primary_effect",
    "primary_inference",
    "secondary_AUC",
    "AUC_CI",
    "outer_fold_sensitivity",
    "TSS_cluster_sensitivity",
    "molecular_reference",
    "minimum_group_size",
    "forbidden_rescue"
  ),
  locked_value = c(
    "orthogonal confirmation only; cannot rescue or invalidate M7R3B",
    "STRONG or SUPPORTIVE full-resolution VASCAPE recovery",
    "M7R3B predicted_frozen_Core: one previously generated outer-fold-held-out score per patient",
    "FALSE",
    "M7R1 primary_MVI_eligible == TRUE only",
    "Micro",
    "No Vascular Invasion",
    "Macro; Unresolved; missing; any non-primary label",
    "logistic regression: Micro ~ held-out pathology score standardized per 1 SD",
    "OR per 1 SD increase with 95% Wald CI and two-sided Wald P",
    "standard patient-level logistic regression; TSS-cluster-robust inference is prespecified sensitivity",
    "rank-based AUC of frozen held-out pathology score; descriptive discrimination only",
    "2000-replicate outcome-stratified patient bootstrap percentile CI",
    "Micro ~ pathology score per SD + factor(outer_fold); exposure OR direction is sensitivity criterion",
    "same unadjusted pathology coefficient with TSS-cluster-robust sandwich SE",
    "repeat identical association using observed_frozen_Core only as molecular reference; never used to tune pathology",
    "at least 20 Micro and at least 20 No Vascular Invasion patients",
    "no refit; no new image model; no feature selection; no cutoff; no subgroup rescue; no direct MVI classifier"
  ),
  stringsAsFactors = FALSE
)

adjudication_lock <- data.frame(
  status = c(
    "ORTHOGONAL_SUPPORT_M7R4_MVI",
    "DIRECTIONAL_ONLY_M7R4_MVI",
    "NO_ORTHOGONAL_SUPPORT_M7R4_MVI"
  ),
  rule = c(
    paste0(
      "pathology OR/SD >1 AND pathology Wald P<0.05 AND pathology AUC>0.50 ",
      "AND outer-fold-adjusted pathology OR/SD >1 AND observed molecular Core OR/SD >1"
    ),
    paste0(
      "not ORTHOGONAL_SUPPORT; pathology OR/SD >1 AND pathology AUC>0.50 ",
      "AND outer-fold-adjusted pathology OR/SD >1 AND observed molecular Core OR/SD >1"
    ),
    "otherwise"
  ),
  interpretation = c(
    "held-out pathology-derived VASCAPE score shows statistically supported orthogonal association with locked Micro-vs-None vascular invasion",
    "association is directionally consistent but does not satisfy the prespecified statistical-support gate",
    "no orthogonal MVI support under the frozen route; M7R3B result remains unchanged"
  ),
  stringsAsFactors = FALSE
)

LOCK1 <- file.path(TABLE_DIR, "M7R4_ANALYSIS_LOCK_PRE_MVI_OPEN.csv")
LOCK2 <- file.path(TABLE_DIR, "M7R4_ADJUDICATION_LOCK_PRE_MVI_OPEN.csv")

write_or_verify_lock <- function(dat, path) {
  dat_chr <- dat
  dat_chr[] <- lapply(dat_chr, as.character)

  if (file.exists(path)) {
    old <- read.csv(path, check.names = FALSE, colClasses = "character")
    if (!identical(old, dat_chr)) {
      stop(
        "Existing M7R4 pre-opening lock differs from this script: ",
        path,
        call. = FALSE
      )
    }
  } else {
    write.csv(dat_chr, path, row.names = FALSE)
  }
}

write_or_verify_lock(analysis_lock, LOCK1)
write_or_verify_lock(adjudication_lock, LOCK2)

preopen_audit <- data.frame(
  item = c(
    "M7R3B_status",
    "M7R3B_predictions",
    "M7R3B_MVI_opened",
    "M7R3B_posthoc_rescue",
    "M7R4_analysis_lock_written",
    "M7R4_adjudication_lock_written",
    "MVI_file_read_before_lock"
  ),
  value = c(
    r3_status,
    nrow(pred),
    FALSE,
    FALSE,
    file.exists(LOCK1),
    file.exists(LOCK2),
    FALSE
  ),
  stringsAsFactors = FALSE
)

write.csv(
  preopen_audit,
  file.path(TABLE_DIR, "M7R4_PRE_MVI_OPEN_AUDIT.csv"),
  row.names = FALSE
)

cat("============================================================\n")
cat("VASCAPE-HCC M7R4 ORTHOGONAL MVI ANALYSIS\n")
cat("============================================================\n")
cat("M7R3B status: ", r3_status, "\n", sep = "")
cat("Held-out pathology predictions: 350/350\n")
cat("M7R4 analysis/adjudication lock written: TRUE\n")
cat("MVI VALUES OPENED BEFORE LOCK: FALSE\n")
cat("------------------------------------------------------------\n")

# ==============================================================================
# MVI OPENS HERE -- ONLY AFTER ANALYSIS + ADJUDICATION LOCKS EXIST
# ==============================================================================

mvi <- read.csv(MVI_FILE, check.names = FALSE)

mvi_required <- c(
  "patient",
  "vascular_invasion_M7R",
  "primary_MVI_eligible"
)

if (!all(mvi_required %in% names(mvi))) {
  stop(
    "Locked MVI file lacks: ",
    paste(setdiff(mvi_required, names(mvi)), collapse = ", ")
  )
}

mvi$patient <- trimws(as.character(mvi$patient))
mvi$vascular_invasion_M7R <- trimws(as.character(mvi$vascular_invasion_M7R))
mvi$primary_MVI_eligible <- normalize_logical(mvi$primary_MVI_eligible)

if (
  nrow(mvi) != 350L ||
  anyDuplicated(mvi$patient) ||
  anyNA(mvi$patient) ||
  anyNA(mvi$primary_MVI_eligible)
) {
  stop("Locked MVI label-table identity/eligibility gate failed.", call. = FALSE)
}

expected_eligible <- mvi$vascular_invasion_M7R %in%
  c("Micro","No Vascular Invasion")

if (!identical(expected_eligible, mvi$primary_MVI_eligible)) {
  bad <- which(expected_eligible != mvi$primary_MVI_eligible)
  stop(
    "primary_MVI_eligible does not exactly match frozen Micro/No-Vascular-Invasion definition; first row=",
    bad[1],
    call. = FALSE
  )
}

# Full label audit before filtering.
label_counts <- as.data.frame(
  table(
    MVI_label = mvi$vascular_invasion_M7R,
    primary_MVI_eligible = mvi$primary_MVI_eligible,
    useNA = "ifany"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  label_counts,
  file.path(TABLE_DIR, "M7R4_locked_MVI_label_audit.csv"),
  row.names = FALSE
)

# Join all 350 first, then restrict only by the upstream frozen eligibility flag.
dat <- merge(
  pred,
  mvi[, mvi_required],
  by = "patient",
  all = TRUE,
  sort = FALSE
)

if (
  nrow(dat) != 350L ||
  anyDuplicated(dat$patient) ||
  anyNA(dat$vascular_invasion_M7R) ||
  anyNA(dat$primary_MVI_eligible)
) {
  stop("M7R3B/M7R1 MVI patient join failed exact 350-patient identity.", call. = FALSE)
}

eligible <- dat[dat$primary_MVI_eligible %in% TRUE, , drop = FALSE]

if (!all(eligible$vascular_invasion_M7R %in%
         c("Micro","No Vascular Invasion"))) {
  stop("Non-primary MVI label leaked into eligible analysis population.")
}

eligible$MVI_micro <- ifelse(
  eligible$vascular_invasion_M7R == "Micro",
  1L,
  0L
)

n_micro <- sum(eligible$MVI_micro == 1L)
n_none <- sum(eligible$MVI_micro == 0L)

if (n_micro < 20L || n_none < 20L) {
  stop(
    "Prespecified minimum MVI group size failed: Micro=", n_micro,
    "; None=", n_none,
    call. = FALSE
  )
}

population_audit <- data.frame(
  metric = c(
    "M7R3B total held-out patients",
    "Locked MVI rows",
    "Primary Micro/None eligible patients",
    "Micro patients",
    "No Vascular Invasion patients",
    "Excluded Macro/Unresolved/non-primary patients",
    "Distinct TSS in primary MVI population",
    "Distinct outer folds in primary MVI population"
  ),
  value = c(
    nrow(pred),
    nrow(mvi),
    nrow(eligible),
    n_micro,
    n_none,
    nrow(dat) - nrow(eligible),
    length(unique(eligible$TSS)),
    length(unique(eligible$outer_fold))
  ),
  stringsAsFactors = FALSE
)

write.csv(
  population_audit,
  file.path(TABLE_DIR, "M7R4_population_audit.csv"),
  row.names = FALSE
)

# ----------------------------- analyses ---------------------------------------

path_res <- analyze_score(
  eligible,
  "predicted_frozen_Core",
  "Held-out pathology-predicted VASCAPE"
)

mol_res <- analyze_score(
  eligible,
  "observed_frozen_Core",
  "Observed frozen molecular Core"
)

primary_logistic <- rbind(
  path_res$primary,
  mol_res$primary
)

fold_adjusted <- rbind(
  path_res$fold_adjusted,
  mol_res$fold_adjusted
)

tss_cluster <- rbind(
  path_res$robust,
  mol_res$robust
)

auc_results <- rbind(
  path_res$auc,
  mol_res$auc
)

group_results <- rbind(
  path_res$group,
  mol_res$group
)

write.csv(
  primary_logistic,
  file.path(TABLE_DIR, "M7R4_primary_logistic_associations.csv"),
  row.names = FALSE
)

write.csv(
  fold_adjusted,
  file.path(TABLE_DIR, "M7R4_outer_fold_adjusted_sensitivity.csv"),
  row.names = FALSE
)

write.csv(
  tss_cluster,
  file.path(TABLE_DIR, "M7R4_TSS_cluster_robust_sensitivity.csv"),
  row.names = FALSE
)

write.csv(
  auc_results,
  file.path(TABLE_DIR, "M7R4_rank_AUC_results.csv"),
  row.names = FALSE
)

write.csv(
  group_results,
  file.path(TABLE_DIR, "M7R4_group_score_summary.csv"),
  row.names = FALSE
)

analysis_table <- eligible[
  ,
  c(
    "patient","TSS","outer_fold","file_id",
    "vascular_invasion_M7R","primary_MVI_eligible",
    "MVI_micro","predicted_frozen_Core","observed_frozen_Core"
  ),
  drop = FALSE
]

write.csv(
  analysis_table,
  file.path(TABLE_DIR, "M7R4_patient_analysis_table.csv"),
  row.names = FALSE
)

# --------------------------- adjudication -------------------------------------

path_primary <- primary_logistic[
  primary_logistic$score == "Held-out pathology-predicted VASCAPE",
  ,
  drop = FALSE
]

mol_primary <- primary_logistic[
  primary_logistic$score == "Observed frozen molecular Core",
  ,
  drop = FALSE
]

path_fold <- fold_adjusted[
  fold_adjusted$score == "Held-out pathology-predicted VASCAPE",
  ,
  drop = FALSE
]

path_auc <- auc_results$AUC[
  auc_results$score == "Held-out pathology-predicted VASCAPE"
]

if (
  nrow(path_primary) != 1L ||
  nrow(mol_primary) != 1L ||
  nrow(path_fold) != 1L ||
  length(path_auc) != 1L
) {
  stop("M7R4 result extraction failed.", call. = FALSE)
}

orthogonal_support <- all(
  is.finite(path_primary$OR),
  path_primary$OR > 1,
  is.finite(path_primary$p),
  path_primary$p < 0.05,
  is.finite(path_auc),
  path_auc > 0.50,
  is.finite(path_fold$OR),
  path_fold$OR > 1,
  is.finite(mol_primary$OR),
  mol_primary$OR > 1
)

directional_only <- !orthogonal_support && all(
  is.finite(path_primary$OR),
  path_primary$OR > 1,
  is.finite(path_auc),
  path_auc > 0.50,
  is.finite(path_fold$OR),
  path_fold$OR > 1,
  is.finite(mol_primary$OR),
  mol_primary$OR > 1
)

M7R4_status <- if (orthogonal_support) {
  "ORTHOGONAL_SUPPORT_M7R4_MVI"
} else if (directional_only) {
  "DIRECTIONAL_ONLY_M7R4_MVI"
} else {
  "NO_ORTHOGONAL_SUPPORT_M7R4_MVI"
}

decision <- data.frame(
  criterion = c(
    "M7R3B was STRONG or SUPPORTIVE before MVI opening",
    "Exactly one frozen held-out pathology prediction exists for all 350 patients",
    "Primary MVI population uses only upstream-locked Micro/No-Vascular-Invasion eligibility",
    "Primary MVI population has at least 20 patients in each class",
    "Pathology-predicted VASCAPE OR per SD is >1",
    "Pathology-predicted VASCAPE two-sided Wald P is <0.05",
    "Pathology-predicted VASCAPE rank AUC is >0.50",
    "Outer-fold-adjusted pathology OR per SD remains >1",
    "Observed frozen molecular Core OR per SD is >1",
    "No pathology refit, direct MVI classifier, cutoff optimization or subgroup rescue was performed"
  ),
  pass = c(
    r3_status %in% ALLOWED_R3,
    nrow(pred) == 350L && !anyDuplicated(pred$patient),
    all(eligible$primary_MVI_eligible) &&
      all(eligible$vascular_invasion_M7R %in% c("Micro","No Vascular Invasion")),
    n_micro >= 20L && n_none >= 20L,
    is.finite(path_primary$OR) && path_primary$OR > 1,
    is.finite(path_primary$p) && path_primary$p < 0.05,
    is.finite(path_auc) && path_auc > 0.50,
    is.finite(path_fold$OR) && path_fold$OR > 1,
    is.finite(mol_primary$OR) && mol_primary$OR > 1,
    TRUE
  ),
  detail = c(
    r3_status,
    "350/350 frozen outer-held-out predictions",
    paste0(
      "eligible=", nrow(eligible),
      "; Micro=", n_micro,
      "; No Vascular Invasion=", n_none
    ),
    paste0("Micro=", n_micro, "; None=", n_none),
    paste0("OR/SD=", signif(path_primary$OR, 6)),
    paste0("P=", signif(path_primary$p, 6)),
    paste0("AUC=", signif(path_auc, 6)),
    paste0("fold-adjusted OR/SD=", signif(path_fold$OR, 6)),
    paste0("molecular Core OR/SD=", signif(mol_primary$OR, 6)),
    "Frozen score association only"
  ),
  M7R4_status = rep(M7R4_status, 10L),
  stringsAsFactors = FALSE
)

write.csv(
  decision,
  file.path(TABLE_DIR, "M7R4_GO_NOGO_decision.csv"),
  row.names = FALSE
)

export_complete <- data.frame(
  M7R4_status = M7R4_status,
  upstream_M7R3B_status = r3_status,
  n_primary_MVI = nrow(eligible),
  n_Micro = n_micro,
  n_No_Vascular_Invasion = n_none,
  pathology_OR_per_SD = path_primary$OR,
  pathology_CI_low = path_primary$CI_low,
  pathology_CI_high = path_primary$CI_high,
  pathology_Wald_p = path_primary$p,
  pathology_AUC = path_auc,
  pathology_outer_fold_adjusted_OR = path_fold$OR,
  molecular_Core_OR_per_SD = mol_primary$OR,
  molecular_Core_p = mol_primary$p,
  MVI_opened = TRUE,
  pathology_model_refit = FALSE,
  direct_MVI_classifier_fit = FALSE,
  posthoc_rescue = FALSE,
  stringsAsFactors = FALSE
)

write.csv(
  export_complete,
  file.path(TABLE_DIR, "M7R4_EXPORT_COMPLETE.csv"),
  row.names = FALSE
)

# ------------------------- optional technical plots ----------------------------

if (requireNamespace("ggplot2", quietly = TRUE)) {
  suppressPackageStartupMessages(library(ggplot2))

  pdat <- rbind(
    data.frame(
      patient = eligible$patient,
      MVI = eligible$vascular_invasion_M7R,
      score_type = "Held-out pathology-predicted VASCAPE",
      score = eligible$predicted_frozen_Core,
      stringsAsFactors = FALSE
    ),
    data.frame(
      patient = eligible$patient,
      MVI = eligible$vascular_invasion_M7R,
      score_type = "Observed frozen molecular Core",
      score = eligible$observed_frozen_Core,
      stringsAsFactors = FALSE
    )
  )

  pdat$MVI <- factor(
    pdat$MVI,
    levels = c("No Vascular Invasion","Micro")
  )

  p <- ggplot2::ggplot(
    pdat,
    ggplot2::aes(x = MVI, y = score)
  ) +
    ggplot2::geom_violin(
      trim = FALSE,
      linewidth = 0.35,
      alpha = 0.28
    ) +
    ggplot2::geom_boxplot(
      width = 0.22,
      outlier.shape = NA,
      linewidth = 0.4
    ) +
    ggplot2::facet_wrap(
      ~ score_type,
      scales = "free_y",
      nrow = 1
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Frozen score",
      title = NULL
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(size = 8)
    )

  ggplot2::ggsave(
    file.path(PLOT_DIR, "M7R4_MVI_score_distributions.pdf"),
    p,
    width = 7.2,
    height = 3.5,
    units = "in",
    device = cairo_pdf
  )

  ggplot2::ggsave(
    file.path(PLOT_DIR, "M7R4_MVI_score_distributions.png"),
    p,
    width = 7.2,
    height = 3.5,
    units = "in",
    dpi = 600
  )
}

# ------------------------------- logs -----------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M7R4_sessionInfo.txt")
)

cat("============================================================\n")
cat("M7R4 ORTHOGONAL MVI ANALYSIS COMPLETE\n")
cat("============================================================\n")
cat("Status: ", M7R4_status, "\n", sep = "")
cat("Primary MVI population: ", nrow(eligible), "\n", sep = "")
cat("Micro: ", n_micro, "\n", sep = "")
cat("No Vascular Invasion: ", n_none, "\n", sep = "")
cat(
  "Pathology-predicted VASCAPE OR/SD: ",
  signif(path_primary$OR, 6),
  " [",
  signif(path_primary$CI_low, 6),
  ", ",
  signif(path_primary$CI_high, 6),
  "]",
  "; P=",
signif(path_primary$p, 6),
  "\n",
  sep = ""
)
cat("Pathology rank AUC: ", signif(path_auc, 6), "\n", sep = "")
cat(
  "Outer-fold-adjusted pathology OR/SD: ",
  signif(path_fold$OR, 6),
  "\n",
  sep = ""
)
cat(
  "Observed molecular Core OR/SD: ",
  signif(mol_primary$OR, 6),
  "; P=",
  signif(mol_primary$p, 6),
  "\n",
  sep = ""
)
cat("Pathology model refit: FALSE\n")
cat("Direct MVI classifier fit: FALSE\n")
cat("Post-hoc rescue: FALSE\n")
cat("============================================================\n")

if (identical(M7R4_status, "ORTHOGONAL_SUPPORT_M7R4_MVI")) {
  cat(
    "Interpretation: the previously held-out H&E-derived VASCAPE score shows ",
    "prespecified orthogonal association with locked Micro-vs-None vascular invasion.\n",
    sep = ""
  )
} else if (identical(M7R4_status, "DIRECTIONAL_ONLY_M7R4_MVI")) {
  cat(
    "Interpretation: the MVI association is directionally concordant but does ",
    "not satisfy the prespecified statistical-support gate.\n",
    sep = ""
  )
} else {
  cat(
    "Interpretation: no orthogonal MVI support under the frozen route. ",
    "Do not alter M7R3B and do not add a rescue classifier.\n",
    sep = ""
  )
}
