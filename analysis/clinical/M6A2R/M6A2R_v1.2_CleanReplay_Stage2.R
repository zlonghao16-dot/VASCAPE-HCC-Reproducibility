# =============================================================================
# VASCAPE-HCC | M6A2 Firth repair using direct Jeffreys-penalized likelihood plus Newton polishing
# Version: 1.2
#
# This version replaces the failed logistf Newton-Raphson fitting path with a
# base-R L-BFGS-B initialization followed by finite-difference Newton polishing of the adjusted score.
# It uses the locked 60-case GSE10141 complete-case manifest and the unchanged
# covariate specification: MVI ~ CORE_REDUCED_SD + HBsAg + HCV.
#
# No data are downloaded. No covariates are removed. Rank-deficient bootstrap
# resamples are recorded as non-estimable and are never simplified.
#
# INPUT:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#   03_M6A1R_GSE10141_Viral_Adjusted_MVI/01_tables/
#   M6A1R_GSE10141_adjusted_complete_case_manifest.csv
#
# OUTPUT:
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#   07_M6A2_Firth_Repair_BaseR_v1.2_NewtonPolish/
# =============================================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)
options(timeout = max(3600, getOption("timeout")))

# Clean replay paths: run from the folder containing this script and the reconstructed input CSV.
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
INPUT_FILE <- file.path(PROJECT_DIR, "M6A2R_v1.2_60case_input_RECONSTRUCTED.csv")
OUT_DIR <- file.path(PROJECT_DIR, "M6A2R_v1.2_CleanReplay_Output")
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
LOG_DIR <- file.path(OUT_DIR, "02_logs")
for (d in c(OUT_DIR, TABLE_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M6A2R_v1.2_console_log.txt")
cat("", file = LOG_FILE)
log_msg <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", msg, "\n",
      file = LOG_FILE, append = TRUE, sep = "")
}

log_msg("============================================================")
log_msg("VASCAPE-HCC M6A2R Base-R Firth repair v1.2 CLEAN REPLAY")
log_msg("Direct Jeffreys-penalized likelihood; no external packages")
log_msg("============================================================")

if (!file.exists(INPUT_FILE)) {
  stop("Required local manifest is missing:\n", INPUT_FILE,
       "\nNo download will be attempted.")
}

# ------------------------------ 1. Load and lock data -------------------------
dat <- read.csv(INPUT_FILE, stringsAsFactors = FALSE, check.names = FALSE)
needed <- c("gsm", "MVI_bin", "CORE_REDUCED_SD", "HBsAg", "HCV")
missing_cols <- setdiff(needed, names(dat))
if (length(missing_cols)) {
  stop("Manifest missing required columns: ", paste(missing_cols, collapse = ", "))
}
dat <- dat[, needed, drop = FALSE]
dat$MVI_bin <- as.integer(dat$MVI_bin)
dat$CORE_REDUCED_SD <- as.numeric(dat$CORE_REDUCED_SD)
dat$HBsAg <- as.character(dat$HBsAg)
dat$HCV <- as.character(dat$HCV)

if (nrow(dat) != 60L || sum(dat$MVI_bin == 1L) != 15L ||
    sum(dat$MVI_bin == 0L) != 45L || anyDuplicated(dat$gsm) ||
    any(!complete.cases(dat))) {
  stop("Input does not match the locked 60-case / 15-event complete-case manifest.")
}
if (!all(dat$HBsAg %in% c("Negative", "Positive")) ||
    !all(dat$HCV %in% c("Negative", "Positive"))) {
  stop("Unexpected HBsAg/HCV coding. Expected Negative/Positive only.")
}

# Explicit treatment coding: Negative is the reference level.
X <- cbind(
  Intercept = rep(1, nrow(dat)),
  CORE_REDUCED_SD = dat$CORE_REDUCED_SD,
  HBsAgPositive = as.integer(dat$HBsAg == "Positive"),
  HCVPositive = as.integer(dat$HCV == "Positive")
)
y <- dat$MVI_bin

if (qr(X, tol = 1e-10)$rank != ncol(X)) {
  stop("The locked full-model design matrix is rank deficient in the original 60 cases.")
}

sparse_tab <- as.data.frame(
  table(HBsAg = dat$HBsAg, HCV = dat$HCV, MVI = dat$MVI_bin),
  stringsAsFactors = FALSE
)
sparse_tab <- sparse_tab[sparse_tab$Freq > 0, , drop = FALSE]
write.csv(sparse_tab,
          file.path(TABLE_DIR, "M6A2R_BaseR_viral_sparse_strata.csv"),
          row.names = FALSE)

# ------------------------------ 2. Firth objective and score -----------------
softplus <- function(z) {
  out <- numeric(length(z))
  pos <- z > 0
  out[pos] <- z[pos] + log1p(exp(-z[pos]))
  out[!pos] <- log1p(exp(z[!pos]))
  out
}

firth_eval <- function(beta, Xmat, yvec) {
  eta <- as.vector(Xmat %*% beta)
  p <- plogis(eta)
  w <- pmax(p * (1 - p), 1e-14)
  info <- crossprod(Xmat, Xmat * w)
  ch <- tryCatch(chol(info), error = function(e) NULL)
  if (is.null(ch)) return(NULL)
  logdet <- 2 * sum(log(diag(ch)))
  ll <- sum(yvec * eta - softplus(eta))
  inv_info <- chol2inv(ch)
  leverage <- w * rowSums((Xmat %*% inv_info) * Xmat)
  adjusted_score <- as.vector(crossprod(
    Xmat, yvec - p + leverage * (0.5 - p)
  ))
  list(
    loglik = ll,
    penalized_loglik = ll + 0.5 * logdet,
    gradient = adjusted_score,
    probability = p,
    information = info,
    covariance = inv_info,
    leverage = leverage
  )
}

# Numerical Jacobian of the Firth adjusted score (the penalized-likelihood Hessian).
score_jacobian <- function(beta, Xmat, yvec, free_idx = seq_along(beta)) {
  p <- length(beta)
  H <- matrix(NA_real_, nrow = p, ncol = p)
  for (j in seq_len(p)) {
    h <- 1e-5 * (1 + abs(beta[j]))
    bp <- beta
    bm <- beta
    bp[j] <- bp[j] + h
    bm[j] <- bm[j] - h
    ep <- firth_eval(bp, Xmat, yvec)
    em <- firth_eval(bm, Xmat, yvec)
    if (is.null(ep) || is.null(em)) return(NULL)
    H[, j] <- (ep$gradient - em$gradient) / (2 * h)
  }
  (H + t(H)) / 2
}

# Polish an optimizer solution by solving the adjusted-score equations directly.
# free_idx identifies parameters allowed to move; all other coefficients stay fixed.
newton_polish <- function(beta, Xmat, yvec,
                          free_idx = seq_along(beta),
                          tol = 1e-8, maxit = 60L) {
  b <- as.numeric(beta)
  last_step <- NA_real_
  for (it in seq_len(maxit)) {
    ev <- firth_eval(b, Xmat, yvec)
    if (is.null(ev) || !is.finite(ev$penalized_loglik)) {
      return(list(ok = FALSE, beta = b, status = "INVALID_INFORMATION", iterations = it))
    }
    g <- ev$gradient[free_idx]
    gnorm <- max(abs(g))
    if (is.finite(gnorm) && gnorm < tol) {
      H <- score_jacobian(b, Xmat, yvec)
      if (is.null(H)) {
        return(list(ok = FALSE, beta = b, status = "HESSIAN_FAILED", iterations = it,
                    gradient_max_abs = gnorm))
      }
      Hf <- H[free_idx, free_idx, drop = FALSE]
      eig <- tryCatch(eigen(Hf, symmetric = TRUE, only.values = TRUE)$values,
                      error = function(e) NA_real_)
      local_maximum <- all(is.finite(eig)) && max(eig) < 1e-6
      return(list(ok = local_maximum, beta = b,
                  status = if (local_maximum) "CONVERGED_SCORE_AND_LOCAL_MAXIMUM" else "NOT_LOCAL_MAXIMUM",
                  iterations = it, gradient_max_abs = gnorm,
                  hessian_max_eigenvalue = if (all(is.finite(eig))) max(eig) else NA_real_,
                  last_step = last_step))
    }

    H <- score_jacobian(b, Xmat, yvec)
    if (is.null(H)) {
      return(list(ok = FALSE, beta = b, status = "HESSIAN_FAILED", iterations = it,
                  gradient_max_abs = gnorm))
    }
    Hf <- H[free_idx, free_idx, drop = FALSE]
    delta <- tryCatch(solve(Hf, g), error = function(e) NULL)
    if (is.null(delta) || any(!is.finite(delta))) {
      return(list(ok = FALSE, beta = b, status = "SINGULAR_NEWTON_SYSTEM", iterations = it,
                  gradient_max_abs = gnorm))
    }

    step <- 1
    accepted <- FALSE
    while (step >= 2^-30) {
      b_try <- b
      b_try[free_idx] <- b[free_idx] - step * delta
      ev_try <- firth_eval(b_try, Xmat, yvec)
      if (!is.null(ev_try) && is.finite(ev_try$penalized_loglik) &&
          ev_try$penalized_loglik >= ev$penalized_loglik - 1e-12) {
        b <- b_try
        last_step <- step
        accepted <- TRUE
        break
      }
      step <- step / 2
    }
    if (!accepted) {
      return(list(ok = FALSE, beta = b, status = "NEWTON_LINE_SEARCH_FAILED", iterations = it,
                  gradient_max_abs = gnorm, last_step = last_step))
    }
  }

  ev <- firth_eval(b, Xmat, yvec)
  gnorm <- if (is.null(ev)) Inf else max(abs(ev$gradient[free_idx]))
  list(ok = FALSE, beta = b, status = "NEWTON_MAX_ITERATIONS", iterations = maxit,
       gradient_max_abs = gnorm, last_step = last_step)
}

fit_firth <- function(Xmat, yvec, start = NULL) {
  if (qr(Xmat, tol = 1e-10)$rank != ncol(Xmat)) {
    return(list(ok = FALSE, status = "RANK_DEFICIENT", beta = rep(NA_real_, ncol(Xmat))))
  }
  if (length(unique(yvec)) < 2L) {
    return(list(ok = FALSE, status = "ONE_OUTCOME_CLASS", beta = rep(NA_real_, ncol(Xmat))))
  }
  if (is.null(start)) start <- rep(0, ncol(Xmat))

  fn <- function(b) {
    z <- firth_eval(b, Xmat, yvec)
    if (is.null(z) || !is.finite(z$penalized_loglik)) return(1e100)
    -z$penalized_loglik
  }
  gr <- function(b) {
    z <- firth_eval(b, Xmat, yvec)
    if (is.null(z)) return(rep(0, ncol(Xmat)))
    -z$gradient
  }

  opt <- tryCatch(
    optim(
      par = start, fn = fn, gr = gr, method = "L-BFGS-B",
      control = list(maxit = 50000, factr = 1e3, pgtol = 1e-12, lmm = 20)
    ),
    error = function(e) e
  )
  if (inherits(opt, "error")) {
    return(list(ok = FALSE, status = paste0("OPTIM_ERROR: ", conditionMessage(opt)),
                beta = rep(NA_real_, ncol(Xmat))))
  }

  polish <- newton_polish(opt$par, Xmat, yvec, tol = 1e-8, maxit = 60L)
  ev <- firth_eval(polish$beta, Xmat, yvec)
  if (is.null(ev)) {
    return(list(ok = FALSE, status = "NON_POSITIVE_INFORMATION", beta = polish$beta,
                convergence = opt$convergence, message = opt$message,
                polish_status = polish$status))
  }
  grad_norm <- max(abs(ev$gradient))
  ok <- isTRUE(polish$ok) && is.finite(ev$penalized_loglik) && grad_norm < 1e-8
  list(
    ok = ok,
    status = if (ok) "CONVERGED_NEWTON_POLISHED" else polish$status,
    beta = polish$beta,
    eval = ev,
    convergence = opt$convergence,
    message = opt$message,
    iterations = opt$counts[1],
    gradient_before_polish = max(abs(firth_eval(opt$par, Xmat, yvec)$gradient)),
    gradient_max_abs = grad_norm,
    polish_iterations = polish$iterations,
    polish_status = polish$status,
    hessian_max_eigenvalue = polish$hessian_max_eigenvalue,
    newton_last_step = polish$last_step
  )
}

# ------------------------------ 3. Full and Core-only Firth models ------------
fit_full <- fit_firth(X, y)
if (!isTRUE(fit_full$ok)) {
  stop("Base-R full Firth model did not pass the gradient convergence gate. Status: ",
       fit_full$status, "; max gradient: ", fit_full$gradient_max_abs)
}

X_core <- X[, c("Intercept", "CORE_REDUCED_SD"), drop = FALSE]
fit_core <- fit_firth(X_core, y)
if (!isTRUE(fit_core$ok)) {
  stop("Base-R Core-only Firth model did not converge. Status: ", fit_core$status)
}

beta <- fit_full$beta
se <- sqrt(diag(fit_full$eval$covariance))
core_idx <- match("CORE_REDUCED_SD", colnames(X))
wald_z <- beta[core_idx] / se[core_idx]
wald_p <- 2 * pnorm(-abs(wald_z))

# ------------------------------ 4. Profile penalized likelihood ----------------
profile_fit <- function(beta_fixed, Xmat, yvec, target_idx, start_beta) {
  nuisance_idx <- setdiff(seq_len(ncol(Xmat)), target_idx)
  make_beta <- function(theta) {
    b <- numeric(ncol(Xmat))
    b[target_idx] <- beta_fixed
    b[nuisance_idx] <- theta
    b
  }
  fn <- function(theta) {
    z <- firth_eval(make_beta(theta), Xmat, yvec)
    if (is.null(z)) return(1e100)
    -z$penalized_loglik
  }
  gr <- function(theta) {
    z <- firth_eval(make_beta(theta), Xmat, yvec)
    if (is.null(z)) return(rep(0, length(nuisance_idx)))
    -z$gradient[nuisance_idx]
  }
  opt <- optim(
    par = start_beta[nuisance_idx], fn = fn, gr = gr,
    method = "L-BFGS-B",
    control = list(maxit = 50000, factr = 1e3, pgtol = 1e-12, lmm = 20)
  )
  b0 <- make_beta(opt$par)
  polish <- newton_polish(b0, Xmat, yvec, free_idx = nuisance_idx,
                          tol = 1e-8, maxit = 60L)
  b <- polish$beta
  ev <- firth_eval(b, Xmat, yvec)
  if (is.null(ev)) {
    return(list(ok = FALSE, pll = -Inf, beta = b, gradient_max_abs = Inf,
                convergence = opt$convergence, polish_status = polish$status))
  }
  gnorm <- max(abs(ev$gradient[nuisance_idx]))
  list(
    ok = isTRUE(polish$ok) && is.finite(ev$penalized_loglik) && gnorm < 1e-8,
    pll = ev$penalized_loglik,
    beta = b,
    gradient_max_abs = gnorm,
    convergence = opt$convergence,
    polish_status = polish$status
  )
}

pl_max <- fit_full$eval$penalized_loglik
profile_cut <- pl_max - qchisq(0.95, df = 1) / 2
profile_zero <- profile_fit(0, X, y, core_idx, beta)
if (!isTRUE(profile_zero$ok)) stop("Profile fit at Core beta=0 did not converge.")
plr_stat <- 2 * (pl_max - profile_zero$pll)
plr_p <- pchisq(plr_stat, df = 1, lower.tail = FALSE)

find_profile_bound <- function(direction) {
  center <- beta[core_idx]
  step <- 0.2
  previous <- center
  repeat {
    candidate <- previous + direction * step
    z <- profile_fit(candidate, X, y, core_idx, beta)
    if (!isTRUE(z$ok)) {
      stop("Profile optimization failed while bracketing the CI at beta=", candidate)
    }
    if (z$pll <= profile_cut) break
    previous <- candidate
    step <- step * 1.5
    if (step > 100) stop("Could not bracket profile-likelihood confidence limit.")
  }
  interval <- sort(c(previous, candidate))
  root_fn <- function(v) {
    z <- profile_fit(v, X, y, core_idx, beta)
    if (!isTRUE(z$ok)) stop("Profile optimization failed during CI root search at beta=", v)
    z$pll - profile_cut
  }
  uniroot(root_fn, interval = interval, tol = 1e-9)$root
}

ci_beta_low <- find_profile_bound(-1)
ci_beta_high <- find_profile_bound(1)

# ------------------------------ 5. Apparent performance ------------------------
rank_auc <- function(yvec, score) {
  ok <- is.finite(yvec) & is.finite(score)
  yy <- as.integer(yvec[ok])
  ss <- as.numeric(score[ok])
  if (length(unique(yy)) != 2L) return(NA_real_)
  rr <- rank(ss, ties.method = "average")
  n1 <- sum(yy == 1L)
  n0 <- sum(yy == 0L)
  (sum(rr[yy == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

brier_score <- function(yvec, prob) mean((as.numeric(yvec) - as.numeric(prob))^2)
calibration_metrics <- function(yvec, lp) {
  dcal <- data.frame(y = as.integer(yvec), lp = as.numeric(lp))
  fit <- suppressWarnings(glm(y ~ lp, data = dcal, family = binomial()))
  fit_i <- suppressWarnings(glm(y ~ 1, data = dcal, family = binomial(), offset = lp))
  c(intercept = unname(coef(fit_i)[1]), slope = unname(coef(fit)["lp"]))
}

p_full <- as.vector(plogis(X %*% beta))
p_core <- as.vector(plogis(X_core %*% fit_core$beta))
lp_full <- as.vector(X %*% beta)
cal_full <- calibration_metrics(y, lp_full)

apparent <- data.frame(
  metric = c(
    "Core-only apparent AUC",
    "Firth full-model apparent AUC",
    "Firth full-model apparent Brier",
    "Calibration-in-the-large intercept",
    "Calibration slope"
  ),
  value = c(
    rank_auc(y, p_core),
    rank_auc(y, p_full),
    brier_score(y, p_full),
    cal_full["intercept"],
    cal_full["slope"]
  ),
  stringsAsFactors = FALSE
)
write.csv(apparent, file.path(TABLE_DIR, "M6A2R_BaseR_apparent_metrics.csv"), row.names = FALSE)

# ------------------------------ 6. Parametric bootstrap -------------------------
B_PARAM <- 2000L
set.seed(20261116)
param_rows <- vector("list", B_PARAM)
log_msg("Starting conditional parametric bootstrap: ", B_PARAM, " replicates.")

for (b in seq_len(B_PARAM)) {
  yb <- rbinom(length(y), size = 1L, prob = p_full)
  if (length(unique(yb)) < 2L) {
    param_rows[[b]] <- data.frame(
      replicate = b, status = "ONE_OUTCOME_CLASS", core_beta = NA_real_,
      core_OR = NA_real_, AUC_train = NA_real_, AUC_test = NA_real_,
      Brier_train = NA_real_, Brier_test = NA_real_,
      cal_slope_train = NA_real_, cal_slope_test = NA_real_
    )
    next
  }
  fb <- fit_firth(X, yb, start = beta)
  if (!isTRUE(fb$ok)) {
    param_rows[[b]] <- data.frame(
      replicate = b, status = fb$status, core_beta = NA_real_,
      core_OR = NA_real_, AUC_train = NA_real_, AUC_test = NA_real_,
      Brier_train = NA_real_, Brier_test = NA_real_,
      cal_slope_train = NA_real_, cal_slope_test = NA_real_
    )
    next
  }
  pred_train <- as.vector(plogis(X %*% fb$beta))
  lp_train <- as.vector(X %*% fb$beta)
  cal_train <- calibration_metrics(yb, lp_train)
  cal_test <- calibration_metrics(y, lp_train)
  param_rows[[b]] <- data.frame(
    replicate = b,
    status = "CONVERGED_EXACT_MODEL",
    core_beta = fb$beta[core_idx],
    core_OR = exp(fb$beta[core_idx]),
    AUC_train = rank_auc(yb, pred_train),
    AUC_test = rank_auc(y, pred_train),
    Brier_train = brier_score(yb, pred_train),
    Brier_test = brier_score(y, pred_train),
    cal_slope_train = unname(cal_train["slope"]),
    cal_slope_test = unname(cal_test["slope"]),
    stringsAsFactors = FALSE
  )
  if (b %% 250L == 0L) {
    log_msg("Parametric bootstrap: ", b, "/", B_PARAM, " | checkpoint saved")
    write.csv(
      do.call(rbind, param_rows[seq_len(b)]),
      file.path(TABLE_DIR, "M6A2R_BaseR_parametric_bootstrap_checkpoint.csv"),
      row.names = FALSE
    )
  }
}

param_df <- do.call(rbind, param_rows)
write.csv(param_df,
          file.path(TABLE_DIR, "M6A2R_BaseR_parametric_bootstrap_replicates.csv"),
          row.names = FALSE)
param_ok <- param_df[param_df$status == "CONVERGED_EXACT_MODEL", , drop = FALSE]
if (nrow(param_ok) < 0.8 * B_PARAM) {
  log_msg("WARNING: fewer than 80% of parametric bootstrap fits converged.")
}
auc_optimism <- param_ok$AUC_train - param_ok$AUC_test
brier_optimism <- param_ok$Brier_train - param_ok$Brier_test
slope_optimism <- param_ok$cal_slope_train - param_ok$cal_slope_test

param_summary <- data.frame(
  metric = c(
    "requested_replicates", "converged_exact_model_replicates", "converged_fraction",
    "adjusted_OR_bootstrap_q025", "adjusted_OR_bootstrap_median", "adjusted_OR_bootstrap_q975",
    "AUC_test_q025", "AUC_test_median", "AUC_test_q975",
    "mean_AUC_optimism", "optimism_corrected_AUC",
    "Brier_test_q025", "Brier_test_median", "Brier_test_q975",
    "mean_Brier_optimism", "optimism_corrected_Brier",
    "optimism_corrected_calibration_slope"
  ),
  value = c(
    B_PARAM, nrow(param_ok), nrow(param_ok) / B_PARAM,
    quantile(param_ok$core_OR, 0.025, na.rm = TRUE),
    median(param_ok$core_OR, na.rm = TRUE),
    quantile(param_ok$core_OR, 0.975, na.rm = TRUE),
    quantile(param_ok$AUC_test, 0.025, na.rm = TRUE),
    median(param_ok$AUC_test, na.rm = TRUE),
    quantile(param_ok$AUC_test, 0.975, na.rm = TRUE),
    mean(auc_optimism, na.rm = TRUE),
    rank_auc(y, p_full) - mean(auc_optimism, na.rm = TRUE),
    quantile(param_ok$Brier_test, 0.025, na.rm = TRUE),
    median(param_ok$Brier_test, na.rm = TRUE),
    quantile(param_ok$Brier_test, 0.975, na.rm = TRUE),
    mean(brier_optimism, na.rm = TRUE),
    brier_score(y, p_full) - mean(brier_optimism, na.rm = TRUE),
    cal_full["slope"] - mean(slope_optimism, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)
write.csv(param_summary,
          file.path(TABLE_DIR, "M6A2R_BaseR_parametric_bootstrap_summary.csv"),
          row.names = FALSE)

# ------------------------------ 7. Stratified exact-model bootstrap ------------
# Resampling is stratified by outcome. The full locked model is always retained.
# A rank-deficient resample is not simplified and is recorded as non-estimable.
B_STRAT <- 500L
set.seed(20261116)
pos_idx <- which(y == 1L)
neg_idx <- which(y == 0L)
strat_rows <- vector("list", B_STRAT)
log_msg("Starting strict stratified bootstrap: ", B_STRAT, " replicates.")

for (b in seq_len(B_STRAT)) {
  idx <- c(
    sample(pos_idx, length(pos_idx), replace = TRUE),
    sample(neg_idx, length(neg_idx), replace = TRUE)
  )
  idx <- sample(idx, length(idx), replace = FALSE)
  Xb <- X[idx, , drop = FALSE]
  yb <- y[idx]
  if (qr(Xb, tol = 1e-10)$rank != ncol(Xb)) {
    strat_rows[[b]] <- data.frame(
      replicate = b,
      status = "RANK_DEFICIENT_FULL_SPECIFICATION",
      design_rank = qr(Xb, tol = 1e-10)$rank,
      design_columns = ncol(Xb),
      core_beta = NA_real_, core_OR = NA_real_,
      stringsAsFactors = FALSE
    )
    next
  }
  fb <- fit_firth(Xb, yb, start = beta)
  strat_rows[[b]] <- data.frame(
    replicate = b,
    status = if (isTRUE(fb$ok)) "CONVERGED_EXACT_MODEL" else fb$status,
    design_rank = qr(Xb, tol = 1e-10)$rank,
    design_columns = ncol(Xb),
    core_beta = if (isTRUE(fb$ok)) fb$beta[core_idx] else NA_real_,
    core_OR = if (isTRUE(fb$ok)) exp(fb$beta[core_idx]) else NA_real_,
    stringsAsFactors = FALSE
  )
  if (b %% 100L == 0L) {
    log_msg("Stratified bootstrap: ", b, "/", B_STRAT, " | checkpoint saved")
    write.csv(
      do.call(rbind, strat_rows[seq_len(b)]),
      file.path(TABLE_DIR, "M6A2R_BaseR_stratified_bootstrap_checkpoint.csv"),
      row.names = FALSE
    )
  }
}

strat_df <- do.call(rbind, strat_rows)
write.csv(strat_df,
          file.path(TABLE_DIR, "M6A2R_BaseR_stratified_bootstrap_replicates.csv"),
          row.names = FALSE)
strat_ok <- strat_df[strat_df$status == "CONVERGED_EXACT_MODEL", , drop = FALSE]
strat_summary <- data.frame(
  metric = c(
    "requested_replicates",
    "rank_deficient_full_specification",
    "rank_deficient_fraction",
    "other_nonconverged_or_failed_exact_fits",
    "converged_exact_model",
    "converged_exact_model_fraction",
    "conditional_adjusted_OR_q025",
    "conditional_adjusted_OR_median",
    "conditional_adjusted_OR_q975"
  ),
  value = c(
    B_STRAT,
    sum(strat_df$status == "RANK_DEFICIENT_FULL_SPECIFICATION"),
    mean(strat_df$status == "RANK_DEFICIENT_FULL_SPECIFICATION"),
    sum(!(strat_df$status %in% c("RANK_DEFICIENT_FULL_SPECIFICATION", "CONVERGED_EXACT_MODEL"))),
    nrow(strat_ok),
    nrow(strat_ok) / B_STRAT,
    if (nrow(strat_ok)) quantile(strat_ok$core_OR, 0.025) else NA_real_,
    if (nrow(strat_ok)) median(strat_ok$core_OR) else NA_real_,
    if (nrow(strat_ok)) quantile(strat_ok$core_OR, 0.975) else NA_real_
  ),
  stringsAsFactors = FALSE
)
write.csv(strat_summary,
          file.path(TABLE_DIR, "M6A2R_BaseR_stratified_bootstrap_summary.csv"),
          row.names = FALSE)

# Optimizer/polishing diagnostics for the primary full model.
optimizer_diag <- data.frame(
  metric = c(
    "L-BFGS-B convergence code",
    "L-BFGS-B message",
    "Gradient max before Newton polish",
    "Gradient max after Newton polish",
    "Newton polish status",
    "Newton polish iterations",
    "Hessian maximum eigenvalue",
    "Final penalized log-likelihood"
  ),
  value = c(
    fit_full$convergence,
    fit_full$message,
    fit_full$gradient_before_polish,
    fit_full$gradient_max_abs,
    fit_full$polish_status,
    fit_full$polish_iterations,
    fit_full$hessian_max_eigenvalue,
    fit_full$eval$penalized_loglik
  ),
  stringsAsFactors = FALSE
)
write.csv(optimizer_diag,
          file.path(TABLE_DIR, "M6A2R_BaseR_optimizer_polish_diagnostics.csv"),
          row.names = FALSE)

# ------------------------------ 8. Model results and claim boundary ------------
full_result <- data.frame(
  model = "Firth Jeffreys-penalized logistic regression",
  n = nrow(dat),
  events = sum(y),
  nonevents = sum(y == 0L),
  term = "CORE_REDUCED_SD",
  beta = beta[core_idx],
  SE = se[core_idx],
  OR_per_SD = exp(beta[core_idx]),
  profile_CI_low = exp(ci_beta_low),
  profile_CI_high = exp(ci_beta_high),
  Wald_P = wald_p,
  penalized_LR_statistic = plr_stat,
  penalized_LR_P = plr_p,
  max_abs_adjusted_score = fit_full$gradient_max_abs,
  optimizer_convergence = fit_full$convergence,
  stringsAsFactors = FALSE
)
write.csv(full_result,
          file.path(TABLE_DIR, "M6A2R_BaseR_Firth_primary_effect.csv"),
          row.names = FALSE)

core_result <- data.frame(
  model = "Firth Core-only comparator",
  n = nrow(dat),
  events = sum(y),
  beta = fit_core$beta[2],
  SE = sqrt(diag(fit_core$eval$covariance))[2],
  OR_per_SD = exp(fit_core$beta[2]),
  AUC = rank_auc(y, p_core),
  stringsAsFactors = FALSE
)
write.csv(core_result,
          file.path(TABLE_DIR, "M6A2R_BaseR_Core_only_comparator.csv"),
          row.names = FALSE)

claim <- c(
  "GSE10141 M6A2R Base-R Firth repair v1.2 claim boundary",
  "",
  "The full locked model is MVI ~ CORE_REDUCED_SD + HBsAg + HCV.",
  "Firth estimation maximizes the binomial log-likelihood plus one-half the log determinant of the expected information matrix.
  The L-BFGS-B solution is polished by Newton iterations on the exact Firth adjusted-score equations.
  Acceptance requires an adjusted-score maximum absolute value below 1e-8 and a negative-definite local Hessian.",
  "The Core coefficient is reported per 1-SD increase in the frozen reduced-common-gene Core.",
  "Profile penalized-likelihood CI and penalized LR P are computed by profiling the same full-model penalized likelihood.",
  "The Firth result is a bias-reduced sensitivity analysis, not an independent external validation.",
  "The joint HBsAg/HCV strata are sparse; the baseline HBsAg-negative/HCV-negative stratum contains one MVI-positive case and no MVI-negative cases.",
  "The 2,000-replicate parametric bootstrap is conditional on the observed covariate design and is internal assessment only.",
  "The 500-replicate stratified bootstrap never drops a locked covariate; rank-deficient resamples are reported as non-estimable.",
  "No previous VASCAPE output is overwritten.",
  "This is a new clean replay using the reconstructed 60-case input manifest; it does not replace the historical 2026-11-17 Return ZIP."
)
writeLines(claim, file.path(OUT_DIR, "M6A2R_BaseR_CLAIM_BOUNDARY.txt"), useBytes = TRUE)

report <- c(
  "VASCAPE-HCC M6A2R Base-R Firth repair v1.2 CLEAN REPLAY",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Input n = ", nrow(dat), "; MVI+ = ", sum(y), "; MVI- = ", sum(y == 0L)),
  paste0("Full-model design rank = ", qr(X)$rank, "/", ncol(X)),
  paste0("Firth optimizer convergence = ", fit_full$convergence),
  paste0("Gradient before Newton polish = ", signif(fit_full$gradient_before_polish, 7)),
  paste0("Maximum absolute adjusted score after polish = ", signif(fit_full$gradient_max_abs, 7)),
  paste0("Newton polish status = ", fit_full$polish_status),
  paste0("Newton polish iterations = ", fit_full$polish_iterations),
  paste0("Hessian maximum eigenvalue = ", signif(fit_full$hessian_max_eigenvalue, 7)),
  paste0("Adjusted OR per SD = ", signif(full_result$OR_per_SD, 7)),
  paste0("Profile penalized-likelihood 95% CI = ",
         signif(full_result$profile_CI_low, 7), " to ",
         signif(full_result$profile_CI_high, 7)),
  paste0("Wald P = ", signif(full_result$Wald_P, 7)),
  paste0("Penalized LR P = ", signif(full_result$penalized_LR_P, 7)),
  paste0("Core-only AUC = ", signif(core_result$AUC, 7)),
  paste0("Firth full-model apparent AUC = ", signif(rank_auc(y, p_full), 7)),
  paste0("Firth full-model apparent Brier = ", signif(brier_score(y, p_full), 7)),
  paste0("Parametric bootstrap exact fits = ", nrow(param_ok), "/", B_PARAM),
  paste0("Stratified bootstrap exact fits = ", nrow(strat_ok), "/", B_STRAT),
  "No covariate was dropped and no previous output was overwritten."
)
writeLines(report, file.path(OUT_DIR, "M6A2R_BaseR_REPORT.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(LOG_DIR, "M6A2R_BaseR_sessionInfo.txt"))
writeLines(capture.output(RNGkind()), file.path(LOG_DIR, "M6A2R_RNGkind.txt"))
writeLines(capture.output(list(R_version = R.version.string, platform = R.version$platform)), file.path(LOG_DIR, "M6A2R_R_runtime.txt"))

# ------------------------------ 9. Return ZIP ---------------------------------
zip_path <- file.path(OUT_DIR, "M6A2R_v1.2_CleanReplay_Return.zip")
return_files <- list.files(OUT_DIR, recursive = TRUE, full.names = TRUE)
return_files <- return_files[normalizePath(return_files, winslash = "/", mustWork = FALSE) !=
                                normalizePath(zip_path, winslash = "/", mustWork = FALSE)]
if (file.exists(zip_path)) file.remove(zip_path)
zip_ok <- tryCatch({
  utils::zip(zipfile = zip_path, files = return_files)
  file.exists(zip_path)
}, error = function(e) {
  log_msg("ZIP creation failed: ", conditionMessage(e))
  FALSE
})

log_msg("============================================================")
log_msg("M6A2R Base-R v1.2 Newton-polish repair complete")
log_msg("Output: ", OUT_DIR)
if (zip_ok) {
  log_msg("Return ZIP: ", zip_path)
} else {
  log_msg("ZIP was not created; compress the output folder manually.")
}
log_msg("============================================================")

cat("\nM6A2R BASE-R v1.2 NEWTON-POLISH FIRTH REPAIR COMPLETE\n")
cat("Output folder: ", OUT_DIR, "\n", sep = "")
if (zip_ok) {
  cat("Return ZIP: ", zip_path, "\n", sep = "")
} else {
  cat("ZIP not created; compress the output folder manually.\n")
}
