# ==============================================================================
# VASCAPE-HCC M7R3B v1.0
# FIRST AND ONLY PRIMARY FULL-RESOLUTION H&E -> FROZEN VASCAPE VALIDATION
#
# This is the FIRST stage allowed to open the frozen molecular target.
#
# PRIMARY TARGET
#   M7R1 frozen_Core_score_raw
#
# IMAGE REPRESENTATION
#   M7R2F2 frozen 1024-d patient/slide mean UNI-v1 embedding
#
# VALIDATION
#   Five pre-frozen TSS-exclusive outer folds F1-F5
#   Exact M7R3A v1.0 inner mappings preserved by v1.1 target-blind amendment
#
# MODEL
#   Ridge regression only
#   Fixed lambda grid: 1e-4 ... 1e3
#   Inner selection: mean inner-fold Spearman rho
#   Tie: larger lambda
#
# PREPROCESSING
#   TRAIN ONLY:
#     - retain feature dimensions finite and SD > 1e-12
#     - z-score features by training mean/SD
#     - z-score molecular target by training mean/SD
#   Validation/test use training transformations only.
#
# RIDGE OBJECTIVE (implementation lock before data are read)
#   minimize:
#       mean((y - X beta)^2) + lambda * sum(beta^2)
#   after training-only centering/scaling.
#   Equivalent dual solution:
#       beta = X' solve(X X' + n*lambda*I, y)
#
# PRIMARY METRIC
#   Median Spearman rho across five outer held-out folds.
#
# ADJUDICATION -- copied from M7R3A, NOT changed here:
#   STRONG:
#     median rho >= 0.25 AND >=4/5 fold rhos >0 AND no fold rho < -0.10
#   SUPPORTIVE:
#     not STRONG; median rho >=0.15 AND >=3/5 fold rhos >0
#   NO-GO:
#     otherwise
#
# FIREWALL
#   - MVI file is NOT read.
#   - recurrence/survival are NOT read.
#   - no alternative feature/model family.
#   - no cutoff optimization.
#   - no subgroup rescue.
#   - no redefinition after held-out results are opened.
# ==============================================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)
set.seed(260914)

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())

# ------------------------------ input paths -----------------------------------

R1_TABLE <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "01_M7R1_Molecular_Target_Lock",
  "01_tables"
)

TARGET_FILE <- file.path(
  R1_TABLE,
  "M7R1_primary_WSI_frozen_Core_target_manifest.csv"
)

F2_TABLE <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "13_M7R2F2_Full_UNI_Embedding",
  "01_tables"
)

EMBED_FILE <- file.path(
  F2_TABLE,
  "M7R2F2_slide_mean_embeddings.csv.gz"
)

F2_DEC <- file.path(
  F2_TABLE,
  "M7R2F2_GO_NOGO_decision.csv"
)

A_TABLE <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "14_M7R3A_Final_Model_Evaluation_Lock_v1.1",
  "01_tables"
)

A_DEC <- file.path(
  A_TABLE,
  "M7R3A_v1.1_GO_NOGO_decision.csv"
)

A_INNER_PAT <- file.path(
  A_TABLE,
  "M7R3A_inner_patient_fold_manifest.csv"
)

A_MODEL_LOCK <- file.path(
  A_TABLE,
  "M7R3A_MODEL_EVALUATION_LOCK.csv"
)

A_ADJ_LOCK <- file.path(
  A_TABLE,
  "M7R3A_ADJUDICATION_LOCK.csv"
)

A_AMEND <- file.path(
  A_TABLE,
  "M7R3A_v1.1_TARGET_BLIND_AMENDMENT.csv"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "15_M7R3B_Five_Fold_HeldOut_Ridge"
)

TABLE_DIR <- file.path(OUT_DIR, "01_tables")
RDS_DIR <- file.path(OUT_DIR, "02_RDS")
LOG_DIR <- file.path(OUT_DIR, "03_logs")

for (d in c(OUT_DIR, TABLE_DIR, RDS_DIR, LOG_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

EXPECTED_F2 <- paste0(
  "GO_M7R2F2_FULL_FROZEN_UNI_EMBEDDING__",
  "PROCEED_M7R3_TARGET_LOCK_AND_OUTER_FOLD_PREDICTION"
)
EXPECTED_A <- "GO_M7R3A_FINAL_LOCK__OPEN_FROZEN_TARGET_FOR_M7R3B"

required <- c(
  TARGET_FILE, EMBED_FILE, F2_DEC, A_DEC, A_INNER_PAT,
  A_MODEL_LOCK, A_ADJ_LOCK, A_AMEND
)

missing <- required[!file.exists(required)]
if (length(missing)) {
  stop(
    "Missing required frozen input(s):\n",
    paste(missing, collapse = "\n"),
    call. = FALSE
  )
}

# ------------------------------- logging --------------------------------------

LOG_FILE <- file.path(LOG_DIR, "M7R3B_console_log.txt")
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
log_msg("VASCAPE-HCC M7R3B FIVE-FOLD HELD-OUT RIDGE VALIDATION")
log_msg("FIRST TARGET-OPENING STAGE")
log_msg("NO MVI | NO RECURRENCE | NO SURVIVAL | NO MODEL SWITCHING")
log_msg("============================================================")

# ------------------------------ helpers ---------------------------------------

one_status <- function(path, col) {
  x <- read.csv(path, check.names = FALSE)
  if (!col %in% names(x)) stop("Missing status column: ", col)
  z <- unique(trimws(as.character(x[[col]])))
  z <- z[nzchar(z)]
  if (length(z) != 1L) {
    stop("Expected one unique status in ", path)
  }
  z[[1]]
}

safe_spearman <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3L) return(NA_real_)
  if (stats::sd(a[ok]) <= 0 || stats::sd(b[ok]) <= 0) return(NA_real_)
  suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman"))
}

safe_pearson <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3L) return(NA_real_)
  if (stats::sd(a[ok]) <= 0 || stats::sd(b[ok]) <= 0) return(NA_real_)
  suppressWarnings(stats::cor(a[ok], b[ok], method = "pearson"))
}

safe_rmse <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  if (!any(ok)) return(NA_real_)
  sqrt(mean((obs[ok] - pred[ok])^2))
}

# Exact ridge objective:
# mean squared error + lambda * ||beta||^2
# after training-only feature and target standardization.
fit_ridge_dual <- function(X, y, lambda) {
  n <- nrow(X)
  if (n < 2L) stop("Ridge training split has <2 patients.")
  if (!is.finite(lambda) || lambda <= 0) stop("Invalid ridge lambda.")

  K <- tcrossprod(X)
  diag(K) <- diag(K) + n * lambda

  alpha <- tryCatch(
    solve(K, y),
    error = function(e) {
      qr.solve(K, y, tol = 1e-10)
    }
  )

  beta <- as.vector(crossprod(X, alpha))

  if (length(beta) != ncol(X) || any(!is.finite(beta))) {
    stop("Non-finite ridge coefficients.")
  }

  beta
}

prepare_train_validation <- function(X_train_raw, X_val_raw, y_train_raw) {
  if (
    any(!is.finite(X_train_raw)) ||
    any(!is.finite(X_val_raw)) ||
    any(!is.finite(y_train_raw))
  ) {
    stop("Non-finite input encountered before preprocessing.")
  }

  mu_x <- colMeans(X_train_raw)
  sd_x <- apply(X_train_raw, 2, stats::sd)

  keep <- is.finite(mu_x) & is.finite(sd_x) & sd_x > 1e-12

  if (sum(keep) < 1L) {
    stop("No feature dimensions survive training-only variance gate.")
  }

  Xtr <- sweep(X_train_raw[, keep, drop = FALSE], 2, mu_x[keep], "-")
  Xtr <- sweep(Xtr, 2, sd_x[keep], "/")

  Xva <- sweep(X_val_raw[, keep, drop = FALSE], 2, mu_x[keep], "-")
  Xva <- sweep(Xva, 2, sd_x[keep], "/")

  mu_y <- mean(y_train_raw)
  sd_y <- stats::sd(y_train_raw)

  if (!is.finite(mu_y) || !is.finite(sd_y) || sd_y <= 0) {
    stop("Training target has invalid variance.")
  }

  ytr <- (y_train_raw - mu_y) / sd_y

  list(
    X_train = Xtr,
    X_validation = Xva,
    y_train = ytr,
    x_mean = mu_x,
    x_sd = sd_x,
    feature_keep = keep,
    y_mean = mu_y,
    y_sd = sd_y
  )
}

# ---------------------------- frozen status gate -------------------------------

status_f2 <- one_status(F2_DEC, "M7R2F2_status")
status_a <- one_status(A_DEC, "M7R3A_status")

if (!identical(status_f2, EXPECTED_F2)) {
  stop("M7R2F2 status does not permit target opening: ", status_f2)
}

if (!identical(status_a, EXPECTED_A)) {
  stop("M7R3A status does not permit target opening: ", status_a)
}

# Verify v1.1 amendment occurred before target opening.
amend <- read.csv(A_AMEND, check.names = FALSE)
lookup_amend <- function(field) {
  z <- as.character(amend$value[as.character(amend$field) == field])
  if (length(z) != 1L) stop("Missing amendment field: ", field)
  z[[1]]
}

must_false <- c(
  "inner_fold_assignments_changed",
  "lambda_grid_changed",
  "lambda_selection_changed",
  "model_family_changed",
  "outer_folds_changed",
  "adjudication_thresholds_changed",
  "target_values_opened_before_amendment",
  "MVI_opened_before_amendment",
  "model_fitted_before_amendment"
)

if (!all(vapply(
  must_false,
  function(z) identical(toupper(lookup_amend(z)), "FALSE"),
  logical(1)
))) {
  stop("M7R3A v1.1 amendment provenance no longer preserves frozen analysis.")
}

# Copy exact lock files into M7R3B output BEFORE target data are read.
file.copy(
  A_MODEL_LOCK,
  file.path(TABLE_DIR, "M7R3B_MODEL_EVALUATION_LOCK_COPY.csv"),
  overwrite = TRUE
)
file.copy(
  A_ADJ_LOCK,
  file.path(TABLE_DIR, "M7R3B_ADJUDICATION_LOCK_COPY.csv"),
  overwrite = TRUE
)
file.copy(
  A_INNER_PAT,
  file.path(TABLE_DIR, "M7R3B_inner_patient_fold_manifest_COPY.csv"),
  overwrite = TRUE
)

implementation_lock <- data.frame(
  item = c(
    "target",
    "features",
    "ridge objective",
    "ridge solver",
    "invalid inner-fold correlation handling",
    "lambda selection",
    "outer prediction",
    "MVI/outcomes"
  ),
  value = c(
    "M7R1 frozen_Core_score_raw",
    "all 1024 M7R2F2 mean UNI dimensions surviving training-only SD>1e-12",
    "mean((y-Xb)^2) + lambda*sum(b^2), after training-only X/y z-scaling",
    "dual closed-form beta = X' solve(XX' + n*lambda*I, y)",
    "if ANY of 5 inner-fold Spearman rhos is non-finite, that lambda receives selection score -Inf",
    "maximum mean inner-fold Spearman; exact ties choose larger lambda",
    "single prediction for every patient from his/her frozen outer held-out fold only",
    "MVI, recurrence and survival not read anywhere in M7R3B"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  implementation_lock,
  file.path(TABLE_DIR, "M7R3B_IMPLEMENTATION_LOCK.csv"),
  row.names = FALSE
)

log_msg("Frozen status gates PASS.")
log_msg("Implementation lock written BEFORE target is read.")

# ==============================================================================
# TARGET OPENS HERE FOR THE FIRST TIME
# ==============================================================================

target <- read.csv(TARGET_FILE, check.names = FALSE)
emb <- read.csv(EMBED_FILE, check.names = FALSE)
inner_manifest <- read.csv(A_INNER_PAT, check.names = FALSE)

target_required <- c(
  "patient","TSS","outer_fold","file_id","file_name","frozen_Core_score_raw"
)
emb_required <- c(
  "patient","TSS","outer_fold","file_id","file_name","n_tiles_embedded"
)

if (!all(target_required %in% names(target))) {
  stop(
    "Target manifest lacks: ",
    paste(setdiff(target_required, names(target)), collapse = ", ")
  )
}
if (!all(emb_required %in% names(emb))) {
  stop(
    "Embedding table lacks: ",
    paste(setdiff(emb_required, names(emb)), collapse = ", ")
  )
}

feature_cols <- grep("^UNI_[0-9]{4}$", names(emb), value = TRUE)

if (length(feature_cols) != 1024L) {
  stop("Expected exactly 1024 UNI features; found ", length(feature_cols))
}

# Canonical identity.
for (nm in c("patient","TSS","outer_fold","file_id","file_name")) {
  target[[nm]] <- trimws(as.character(target[[nm]]))
  emb[[nm]] <- trimws(as.character(emb[[nm]]))
}
for (nm in c("patient","TSS","outer_fold","file_id")) {
  inner_manifest[[nm]] <- trimws(as.character(inner_manifest[[nm]]))
}

target$frozen_Core_score_raw <- suppressWarnings(
  as.numeric(target$frozen_Core_score_raw)
)

# Exact frozen cohort gate.
if (
  nrow(target) != 350L ||
  nrow(emb) != 350L ||
  anyDuplicated(target$patient) ||
  anyDuplicated(emb$patient) ||
  any(!is.finite(target$frozen_Core_score_raw))
) {
  stop("Frozen target / embedding cohort identity gate failed.")
}

# Join by patient only, then independently verify all identity fields.
m <- merge(
  target[, target_required],
  emb[, c(emb_required, feature_cols)],
  by = "patient",
  suffixes = c("_target","_emb"),
  all = TRUE,
  sort = FALSE
)

if (nrow(m) != 350L || anyDuplicated(m$patient)) {
  stop("Patient join failed exact 350-patient identity.")
}

for (base in c("TSS","outer_fold","file_id","file_name")) {
  a <- as.character(m[[paste0(base, "_target")]])
  b <- as.character(m[[paste0(base, "_emb")]])
  if (!identical(a, b)) {
    bad <- which(a != b | is.na(a) | is.na(b))
    stop(
      "Target/embedding identity mismatch for ", base,
      "; first mismatch row=", bad[1]
    )
  }
}

names(m)[names(m) == "TSS_target"] <- "TSS"
names(m)[names(m) == "outer_fold_target"] <- "outer_fold"
names(m)[names(m) == "file_id_target"] <- "file_id"
names(m)[names(m) == "file_name_target"] <- "file_name"

drop_cols <- c(
  "TSS_emb","outer_fold_emb","file_id_emb","file_name_emb"
)
m <- m[, setdiff(names(m), drop_cols), drop = FALSE]

if (!identical(sort(unique(m$outer_fold)), paste0("F",1:5))) {
  stop("Outer fold identity changed after target opening.")
}

X_all <- as.matrix(m[, feature_cols, drop = FALSE])
storage.mode(X_all) <- "double"

if (any(!is.finite(X_all))) {
  stop("M7R2F2 slide embeddings contain non-finite values.")
}

y_all <- m$frozen_Core_score_raw

log_msg("TARGET OPENED: TRUE")
log_msg("Patients joined target + image embedding: ", nrow(m))
log_msg("UNI feature dimensions: ", ncol(X_all))
log_msg("Raw frozen Core SD: ", signif(stats::sd(y_all), 6))

# -------------------------- exact inner-CV tuning ------------------------------

lambda_grid <- 10^seq(-4, 3, by = 1)

all_inner <- list()
all_outer_metrics <- list()
all_predictions <- list()
all_coef <- list()
all_preprocess <- list()
all_selected <- list()

outer_folds <- paste0("F",1:5)

for (of in outer_folds) {
  log_msg("------------------------------------------------------------")
  log_msg("Outer held-out TSS fold: ", of)

  outer_test_idx <- which(m$outer_fold == of)
  outer_train_idx <- which(m$outer_fold != of)

  if (
    length(outer_test_idx) < 1L ||
    length(outer_train_idx) < 2L
  ) {
    stop("Invalid outer split ", of)
  }

  train_patients <- m$patient[outer_train_idx]
  test_patients <- m$patient[outer_test_idx]

  # Retrieve EXACT pre-target M7R3A inner patient assignments for this outer split.
  im <- inner_manifest[
    inner_manifest$outer_test_fold == of,
    ,
    drop = FALSE
  ]

  if (
    nrow(im) != length(train_patients) ||
    !setequal(im$patient, train_patients) ||
    anyDuplicated(im$patient)
  ) {
    stop("Frozen inner patient mapping mismatch for outer fold ", of)
  }

  inner_folds <- paste0("I",1:5)

  for (lam in lambda_grid) {
    inner_rhos <- rep(NA_real_, length(inner_folds))
    inner_ns <- integer(length(inner_folds))

    for (j in seq_along(inner_folds)) {
      infold <- inner_folds[j]

      val_pat <- im$patient[im$inner_fold == infold]
      tr_pat <- setdiff(train_patients, val_pat)

      ii_tr <- match(tr_pat, m$patient)
      ii_va <- match(val_pat, m$patient)

      if (
        anyNA(ii_tr) ||
        anyNA(ii_va) ||
        length(ii_va) < 3L ||
        length(ii_tr) < 2L
      ) {
        stop("Frozen inner split resolution failed: ", of, " / ", infold)
      }

      pp <- prepare_train_validation(
        X_all[ii_tr,,drop=FALSE],
        X_all[ii_va,,drop=FALSE],
        y_all[ii_tr]
      )

      beta <- fit_ridge_dual(
        pp$X_train,
        pp$y_train,
        lam
      )

      pred_z <- as.vector(pp$X_validation %*% beta)
      pred_raw <- pred_z * pp$y_sd + pp$y_mean

      inner_rhos[j] <- safe_spearman(
        y_all[ii_va],
        pred_raw
      )
      inner_ns[j] <- length(ii_va)
    }

    all_finite_inner <- all(is.finite(inner_rhos))

    selection_score <- if (all_finite_inner) {
      mean(inner_rhos)
    } else {
      -Inf
    }

    all_inner[[length(all_inner)+1L]] <- data.frame(
      outer_test_fold = of,
      lambda = lam,
      inner_I1_rho = inner_rhos[1],
      inner_I2_rho = inner_rhos[2],
      inner_I3_rho = inner_rhos[3],
      inner_I4_rho = inner_rhos[4],
      inner_I5_rho = inner_rhos[5],
      inner_I1_n = inner_ns[1],
      inner_I2_n = inner_ns[2],
      inner_I3_n = inner_ns[3],
      inner_I4_n = inner_ns[4],
      inner_I5_n = inner_ns[5],
      all_finite_inner = all_finite_inner,
      mean_inner_spearman = selection_score,
      stringsAsFactors = FALSE
    )
  }

  inner_this <- do.call(
    rbind,
    all_inner[vapply(
      all_inner,
      function(z) identical(as.character(z$outer_test_fold[1]), of),
      logical(1)
    )]
  )

  valid <- is.finite(inner_this$mean_inner_spearman)

  if (!any(valid)) {
    stop("No lambda has five finite inner-fold correlations for outer fold ", of)
  }

  best_score <- max(inner_this$mean_inner_spearman[valid])

  # Numerical tie tolerance, then choose larger lambda.
  tied <- valid &
    abs(inner_this$mean_inner_spearman - best_score) <= 1e-12

  selected_lambda <- max(inner_this$lambda[tied])

  all_selected[[length(all_selected)+1L]] <- data.frame(
    outer_test_fold = of,
    n_outer_train = length(outer_train_idx),
    n_outer_test = length(outer_test_idx),
    selected_lambda = selected_lambda,
    best_mean_inner_spearman = best_score,
    stringsAsFactors = FALSE
  )

  # ----------------------- final outer-train refit -----------------------------

  pp_outer <- prepare_train_validation(
    X_all[outer_train_idx,,drop=FALSE],
    X_all[outer_test_idx,,drop=FALSE],
    y_all[outer_train_idx]
  )

  beta_outer <- fit_ridge_dual(
    pp_outer$X_train,
    pp_outer$y_train,
    selected_lambda
  )

  pred_test_z <- as.vector(
    pp_outer$X_validation %*% beta_outer
  )

  pred_test_raw <- pred_test_z * pp_outer$y_sd + pp_outer$y_mean

  rho <- safe_spearman(
    y_all[outer_test_idx],
    pred_test_raw
  )
  pear <- safe_pearson(
    y_all[outer_test_idx],
    pred_test_raw
  )
  rmse <- safe_rmse(
    y_all[outer_test_idx],
    pred_test_raw
  )

  if (!is.finite(rho)) {
    stop("Non-finite OUTER held-out Spearman rho for ", of)
  }

  all_outer_metrics[[length(all_outer_metrics)+1L]] <- data.frame(
    outer_test_fold = of,
    n_test_patients = length(outer_test_idx),
    n_test_TSS = length(unique(m$TSS[outer_test_idx])),
    selected_lambda = selected_lambda,
    n_features_retained = sum(pp_outer$feature_keep),
    spearman_rho = rho,
    pearson_r = pear,
    rmse_raw_Core = rmse,
    stringsAsFactors = FALSE
  )

  all_predictions[[length(all_predictions)+1L]] <- data.frame(
    patient = m$patient[outer_test_idx],
    TSS = m$TSS[outer_test_idx],
    outer_fold = m$outer_fold[outer_test_idx],
    file_id = m$file_id[outer_test_idx],
    observed_frozen_Core = y_all[outer_test_idx],
    predicted_frozen_Core = pred_test_raw,
    predicted_target_z = pred_test_z,
    selected_lambda = selected_lambda,
    stringsAsFactors = FALSE
  )

  all_coef[[length(all_coef)+1L]] <- data.frame(
    outer_test_fold = of,
    feature = feature_cols[pp_outer$feature_keep],
    beta_standardized = beta_outer,
    selected_lambda = selected_lambda,
    stringsAsFactors = FALSE
  )

  all_preprocess[[length(all_preprocess)+1L]] <- data.frame(
    outer_test_fold = of,
    n_outer_train = length(outer_train_idx),
    n_outer_test = length(outer_test_idx),
    n_features_total = length(feature_cols),
    n_features_retained = sum(pp_outer$feature_keep),
    n_features_dropped = sum(!pp_outer$feature_keep),
    target_train_mean = pp_outer$y_mean,
    target_train_sd = pp_outer$y_sd,
    stringsAsFactors = FALSE
  )

  log_msg(
    of,
    " | n_test=", length(outer_test_idx),
    " | lambda=", format(selected_lambda, scientific=TRUE),
    " | rho=", signif(rho, 5),
    " | Pearson=", signif(pear, 5),
    " | RMSE=", signif(rmse, 5)
  )
}

# ------------------------------ combine outputs --------------------------------

inner_results <- do.call(rbind, all_inner)
outer_metrics <- do.call(rbind, all_outer_metrics)
predictions <- do.call(rbind, all_predictions)
coefficients <- do.call(rbind, all_coef)
preprocess_audit <- do.call(rbind, all_preprocess)
selected_lambdas <- do.call(rbind, all_selected)

if (
  nrow(outer_metrics) != 5L ||
  nrow(predictions) != 350L ||
  anyDuplicated(predictions$patient) ||
  !setequal(predictions$patient, m$patient)
) {
  stop("Held-out prediction completeness gate failed.")
}

# ----------------------------- primary summary ---------------------------------

fold_rho <- outer_metrics$spearman_rho

median_rho <- stats::median(fold_rho)
mean_rho <- mean(fold_rho)
n_positive <- sum(fold_rho > 0)
min_rho <- min(fold_rho)

pooled_spearman <- safe_spearman(
  predictions$observed_frozen_Core,
  predictions$predicted_frozen_Core
)
pooled_pearson <- safe_pearson(
  predictions$observed_frozen_Core,
  predictions$predicted_frozen_Core
)
pooled_rmse <- safe_rmse(
  predictions$observed_frozen_Core,
  predictions$predicted_frozen_Core
)

strong <- (
  is.finite(median_rho) &&
  median_rho >= 0.25 &&
  n_positive >= 4L &&
  is.finite(min_rho) &&
  min_rho >= -0.10
)

supportive <- (
  !strong &&
  is.finite(median_rho) &&
  median_rho >= 0.15 &&
  n_positive >= 3L
)

final_status <- if (strong) {
  "STRONG_SUPPORT_M7R_FULLRES_VASCAPE_RECOVERY"
} else if (supportive) {
  "SUPPORTIVE_M7R_FULLRES_VASCAPE_RECOVERY"
} else {
  "NO_GO_M7R_FULLRES_VASCAPE_RECOVERY"
}

summary_tab <- data.frame(
  metric = c(
    "Primary: median outer-fold Spearman rho",
    "Secondary: mean outer-fold Spearman rho",
    "Positive outer folds",
    "Minimum outer-fold Spearman rho",
    "Pooled held-out Spearman rho",
    "Pooled held-out Pearson r",
    "Pooled held-out RMSE",
    "Held-out patients",
    "Distinct TSS",
    "MVI used"
  ),
  value = c(
    median_rho,
    mean_rho,
    n_positive,
    min_rho,
    pooled_spearman,
    pooled_pearson,
    pooled_rmse,
    nrow(predictions),
    length(unique(predictions$TSS)),
    0
  ),
  role = c(
    "PRIMARY",
    "SECONDARY",
    "ADJUDICATION",
    "ADJUDICATION",
    "DESCRIPTIVE_SECONDARY",
    "DESCRIPTIVE_SECONDARY",
    "DESCRIPTIVE_SECONDARY",
    "QC",
    "QC",
    "FIREWALL"
  ),
  stringsAsFactors = FALSE
)

# ---------------------------- formal adjudication -------------------------------

decision <- data.frame(
  criterion = c(
    "M7R3A final pre-target lock remained GO before target opening",
    "Exactly 350 patients received one and only one frozen outer held-out prediction",
    "Five TSS-exclusive outer folds F1-F5 were evaluated",
    "Only the 1024-d frozen UNI representation and ridge model were used",
    "Lambda was selected only within frozen TSS-grouped inner CV",
    "Primary median outer-fold Spearman rho >= 0.25",
    "At least 4/5 outer fold Spearman rhos are positive",
    "No outer fold Spearman rho < -0.10",
    "Supportive floor: median outer-fold Spearman rho >= 0.15",
    "Supportive directional floor: at least 3/5 outer fold rhos are positive",
    "MVI was not read or used anywhere in M7R3B",
    "No post-hoc model, feature, cutoff, subgroup, or outcome rescue was performed"
  ),
  pass = c(
    TRUE,
    nrow(predictions) == 350L && !anyDuplicated(predictions$patient),
    nrow(outer_metrics) == 5L &&
      identical(sort(outer_metrics$outer_test_fold), paste0("F",1:5)),
    all(preprocess_audit$n_features_total == 1024L),
    nrow(selected_lambdas) == 5L,
    median_rho >= 0.25,
    n_positive >= 4L,
    min_rho >= -0.10,
    median_rho >= 0.15,
    n_positive >= 3L,
    TRUE,
    TRUE
  ),
  detail = c(
    status_a,
    "350/350 unique held-out predictions",
    paste(
      paste0(
        outer_metrics$outer_test_fold, "=",
        signif(outer_metrics$spearman_rho, 4)
      ),
      collapse = "; "
    ),
    "All 1024 dimensions available; only train-SD<=1e-12 dimensions may be removed within a split",
    paste(
      paste0(
        selected_lambdas$outer_test_fold,
        "=",
        format(selected_lambdas$selected_lambda, scientific=TRUE)
      ),
      collapse = "; "
    ),
    paste0("median rho=", signif(median_rho, 6)),
    paste0("positive folds=", n_positive, "/5"),
    paste0("minimum rho=", signif(min_rho, 6)),
    paste0("median rho=", signif(median_rho, 6)),
    paste0("positive folds=", n_positive, "/5"),
    "M7R1 secondary MVI label file was never read",
    "Frozen route only"
  ),
  M7R3B_status = rep(final_status, 12L),
  stringsAsFactors = FALSE
)

# ------------------------------- save ------------------------------------------

write.csv(
  outer_metrics,
  file.path(TABLE_DIR, "M7R3B_outer_fold_metrics.csv"),
  row.names = FALSE
)

write.csv(
  predictions,
  file.path(TABLE_DIR, "M7R3B_heldout_patient_predictions.csv"),
  row.names = FALSE
)

write.csv(
  inner_results,
  file.path(TABLE_DIR, "M7R3B_inner_lambda_CV.csv"),
  row.names = FALSE
)

write.csv(
  selected_lambdas,
  file.path(TABLE_DIR, "M7R3B_selected_lambda_by_outer_fold.csv"),
  row.names = FALSE
)

write.csv(
  preprocess_audit,
  file.path(TABLE_DIR, "M7R3B_outer_preprocessing_audit.csv"),
  row.names = FALSE
)

write.csv(
  coefficients,
  file.path(TABLE_DIR, "M7R3B_outer_ridge_coefficients.csv"),
  row.names = FALSE
)

write.csv(
  summary_tab,
  file.path(TABLE_DIR, "M7R3B_primary_summary.csv"),
  row.names = FALSE
)

write.csv(
  decision,
  file.path(TABLE_DIR, "M7R3B_GO_NOGO_decision.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    M7R3B_status = final_status,
    primary_metric = "median outer-fold Spearman rho",
    primary_value = median_rho,
    positive_outer_folds = n_positive,
    minimum_outer_fold_rho = min_rho,
    pooled_heldout_spearman_descriptive = pooled_spearman,
    pooled_heldout_pearson_descriptive = pooled_pearson,
    pooled_heldout_RMSE_descriptive = pooled_rmse,
    n_heldout_patients = 350L,
    MVI_opened = FALSE,
    recurrence_survival_opened = FALSE,
    posthoc_rescue = FALSE,
    stringsAsFactors = FALSE
  ),
  file.path(TABLE_DIR, "M7R3B_EXPORT_COMPLETE.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    implementation_lock = implementation_lock,
    outer_metrics = outer_metrics,
    heldout_predictions = predictions,
    inner_lambda_CV = inner_results,
    selected_lambdas = selected_lambdas,
    preprocessing_audit = preprocess_audit,
    coefficients = coefficients,
    primary_summary = summary_tab,
    decision = decision
  ),
  file.path(RDS_DIR, "M7R3B_complete_results.rds")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M7R3B_sessionInfo.txt")
)

# ------------------------------- console ---------------------------------------

log_msg("============================================================")
log_msg("M7R3B COMPLETE")
log_msg("============================================================")
log_msg("FINAL STATUS: ", final_status)
log_msg("Primary median outer-fold Spearman rho: ", signif(median_rho, 6))
log_msg("Mean outer-fold Spearman rho: ", signif(mean_rho, 6))
log_msg("Positive folds: ", n_positive, "/5")
log_msg("Minimum fold rho: ", signif(min_rho, 6))
log_msg(
  "Fold rhos: ",
  paste(
    paste0(
outer_metrics$outer_test_fold,
      "=",
      signif(outer_metrics$spearman_rho, 5)
    ),
    collapse = "; "
  )
)
log_msg("Pooled held-out Spearman (descriptive): ", signif(pooled_spearman, 6))
log_msg("Pooled held-out Pearson (descriptive): ", signif(pooled_pearson, 6))
log_msg("Pooled held-out RMSE (descriptive): ", signif(pooled_rmse, 6))
log_msg("MVI OPENED: FALSE")
log_msg("POST-HOC RESCUE: FALSE")
log_msg("============================================================")

cat("\nInterpretation:\n")
if (identical(final_status, "STRONG_SUPPORT_M7R_FULLRES_VASCAPE_RECOVERY")) {
  cat(
    "Full-resolution H&E contains strong patient-transferable information ",
    "related to the frozen VASCAPE molecular state under the locked route.\n",
    sep = ""
  )
  cat("Next permitted stage: M7R4 orthogonal Micro-vs-None MVI analysis.\n")
} else if (identical(final_status, "SUPPORTIVE_M7R_FULLRES_VASCAPE_RECOVERY")) {
  cat(
    "Full-resolution H&E provides supportive, but not strong, patient-transferable ",
    "recovery of the frozen VASCAPE molecular state.\n",
    sep = ""
  )
  cat(
    "Next permitted stage: M7R4 prespecified orthogonal MVI confirmation, ",
    "with pathology recovery labelled SUPPORTIVE.\n",
    sep = ""
  )
} else {
  cat(
    "The preregistered full-resolution H&E route did not satisfy the locked ",
    "VASCAPE recovery gate.\n",
    sep = ""
  )
  cat(
    "Do NOT switch model/feature families post hoc and do NOT use M7R4 as a rescue.\n"
  )
}
