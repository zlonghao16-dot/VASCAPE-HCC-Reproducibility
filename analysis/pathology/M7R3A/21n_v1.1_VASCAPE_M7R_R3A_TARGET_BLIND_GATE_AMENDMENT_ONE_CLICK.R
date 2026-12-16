# ==============================================================================
# VASCAPE-HCC M7R3A v1.1
# TARGET-BLIND TECHNICAL GATE AMENDMENT
#
# WHY THIS AMENDMENT EXISTS
#   M7R3A v1.0 constructed the prespecified TSS-grouped inner-CV mapping correctly,
#   but added an extra implementation gate requiring >=2 complete TSS groups in
#   every inner validation fold. That >=2-TSS floor was NOT part of the earlier
#   M7R2C model lock. In the frozen 350-patient cohort, one very large TSS has
#   144 patients and therefore legitimately occupies a single whole-TSS inner
#   validation fold in outer training sets F2-F5.
#
#   Splitting that TSS would violate the higher-priority frozen rule:
#     "TSS grouped; no TSS or patient crosses inner validation folds."
#
#   Therefore v1.1 makes a TARGET-BLIND technical amendment:
#     - preserve the exact v1.0 inner TSS assignments;
#     - preserve >=20 validation patients per inner fold;
#     - require >=1 complete TSS group per inner validation fold;
#     - preserve whole-TSS exclusivity with no TSS splitting;
#     - do NOT read target values, MVI, recurrence, survival, or fit any model.
#
#   The molecular target remains unopened. This is NOT result-guided rescue.
# ==============================================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())

V10_DIR <- file.path(
  PROJECT_DIR, "11_M7R_Full_Resolution_Pathology",
  "14_M7R3A_Final_Model_Evaluation_Lock"
)
V10_TABLE <- file.path(V10_DIR, "01_tables")

V10_DEC <- file.path(V10_TABLE, "M7R3A_GO_NOGO_decision.csv")
V10_INNER_TSS <- file.path(V10_TABLE, "M7R3A_inner_TSS_fold_manifest.csv")
V10_INNER_PAT <- file.path(V10_TABLE, "M7R3A_inner_patient_fold_manifest.csv")
V10_INNER_SUM <- file.path(V10_TABLE, "M7R3A_inner_fold_summary.csv")
V10_MODEL_LOCK <- file.path(V10_TABLE, "M7R3A_MODEL_EVALUATION_LOCK.csv")
V10_ADJ_LOCK <- file.path(V10_TABLE, "M7R3A_ADJUDICATION_LOCK.csv")
V10_ADJ_PROV <- file.path(V10_TABLE, "M7R3A_ADJUDICATION_PROVENANCE.csv")
V10_READY <- file.path(V10_TABLE, "M7R3A_READY_FOR_TARGET_OPEN.csv")

OUT_DIR <- file.path(
  PROJECT_DIR, "11_M7R_Full_Resolution_Pathology",
  "14_M7R3A_Final_Model_Evaluation_Lock_v1.1"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
LOG_DIR <- file.path(OUT_DIR, "02_logs")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

GO_STATUS <- "GO_M7R3A_FINAL_LOCK__OPEN_FROZEN_TARGET_FOR_M7R3B"

required <- c(
  V10_DEC, V10_INNER_TSS, V10_INNER_PAT, V10_INNER_SUM,
  V10_MODEL_LOCK, V10_ADJ_LOCK, V10_ADJ_PROV, V10_READY
)
missing <- required[!file.exists(required)]
if (length(missing)) {
  stop(
    "Missing M7R3A v1.0 audit file(s):\n",
    paste(missing, collapse = "\n"),
    call. = FALSE
  )
}

dec0 <- read.csv(V10_DEC, check.names = FALSE)
sum0 <- read.csv(V10_INNER_SUM, check.names = FALSE)
tss0 <- read.csv(V10_INNER_TSS, check.names = FALSE)
pat0 <- read.csv(V10_INNER_PAT, check.names = FALSE)
ready0 <- read.csv(V10_READY, check.names = FALSE)
model_lock <- read.csv(V10_MODEL_LOCK, check.names = FALSE)
adj_lock <- read.csv(V10_ADJ_LOCK, check.names = FALSE)
adj_prov <- read.csv(V10_ADJ_PROV, check.names = FALSE)

# ------------------------------------------------------------------------------
# 1. Prove that v1.0 HOLD had exactly one failed criterion.
# ------------------------------------------------------------------------------

if (!all(c("criterion","pass","detail","M7R3A_status") %in% names(dec0))) {
  stop("M7R3A v1.0 decision schema mismatch.", call. = FALSE)
}

p0 <- as.logical(dec0$pass)
failed <- dec0[is.na(p0) | !p0, , drop = FALSE]

EXPECTED_FAILED_CRITERION <-
  "Every inner validation fold has >=20 patients and >=2 complete TSS groups"

gate_single_known_failure <-
  nrow(failed) == 1L &&
  identical(as.character(failed$criterion[[1]]), EXPECTED_FAILED_CRITERION)

if (!gate_single_known_failure) {
  stop(
    "v1.1 amendment is permitted only when the sole v1.0 failure is the ",
    "extra >=2-TSS-per-inner-validation-fold implementation floor.\n",
    "Observed failed criteria:\n",
    paste(as.character(failed$criterion), collapse = "\n"),
    call. = FALSE
  )
}

# ------------------------------------------------------------------------------
# 2. Prove target / outcomes / model were still unopened after v1.0.
# ------------------------------------------------------------------------------

logical_scalar <- function(x, nm) {
  if (!nm %in% names(x) || nrow(x) != 1L) {
    stop("Missing/non-scalar readiness field: ", nm)
  }
  as.logical(x[[nm]][1])
}

gate_target_blind <-
  !logical_scalar(ready0, "target_values_opened") &&
  !logical_scalar(ready0, "MVI_opened") &&
  !logical_scalar(ready0, "recurrence_or_survival_opened") &&
  !logical_scalar(ready0, "model_fitted")

if (!gate_target_blind) {
  stop(
    "Target/outcome/model firewall is no longer intact. ",
    "Do not amend the preregistration after target opening.",
    call. = FALSE
  )
}

# ------------------------------------------------------------------------------
# 3. Preserve the EXACT v1.0 inner mapping; do not rebalance or resample.
# ------------------------------------------------------------------------------

required_sum <- c(
  "outer_test_fold","inner_fold","n_validation_patients","n_validation_TSS"
)
if (!all(required_sum %in% names(sum0))) {
  stop("v1.0 inner-fold summary schema mismatch.", call. = FALSE)
}

gate_25_folds <-
  nrow(sum0) == 25L &&
  identical(sort(unique(as.character(sum0$outer_test_fold))),
            paste0("F",1:5)) &&
  identical(sort(unique(as.character(sum0$inner_fold))),
            paste0("I",1:5)) &&
  all(table(as.character(sum0$outer_test_fold)) == 5L)

gate_patient_floor <-
  all(is.finite(as.numeric(sum0$n_validation_patients))) &&
  all(as.numeric(sum0$n_validation_patients) >= 20L)

# v1.1 amendment: one or more COMPLETE TSS groups is sufficient.
# Whole-TSS validation is the point of this site-aware inner CV.
gate_nonempty_TSS <-
  all(is.finite(as.numeric(sum0$n_validation_TSS))) &&
  all(as.numeric(sum0$n_validation_TSS) >= 1L)

# Verify no TSS is split across inner folds within any outer training set.
needed_pat <- c("outer_test_fold","TSS","inner_fold","patient")
if (!all(needed_pat %in% names(pat0))) {
  stop("v1.0 inner-patient manifest schema mismatch.", call. = FALSE)
}

split_by_outer <- split(pat0, as.character(pat0$outer_test_fold))
gate_TSS_exclusive <- all(vapply(
  split_by_outer,
  function(z) {
    m <- unique(z[, c("TSS","inner_fold"), drop = FALSE])
    !anyDuplicated(as.character(m$TSS))
  },
  logical(1)
))

gate_patient_unique_within_outer <- all(vapply(
  split_by_outer,
  function(z) !anyDuplicated(as.character(z$patient)),
  logical(1)
))

# Confirm the specific structural reason for the amendment:
# at least one validation fold consists of exactly one whole TSS but still has
# >=20 patients. This is descriptive topology only, not target information.
single_TSS_rows <- sum0[as.numeric(sum0$n_validation_TSS) == 1L, , drop = FALSE]
gate_observed_single_TSS_structure <-
  nrow(single_TSS_rows) >= 1L &&
  all(as.numeric(single_TSS_rows$n_validation_patients) >= 20L)

# ------------------------------------------------------------------------------
# 4. Preserve every model/evaluation/adjudication rule from v1.0 byte-for-byte
#    at the table level. No threshold or model-family change is allowed here.
# ------------------------------------------------------------------------------

write.csv(model_lock,
          file.path(TABLE_DIR, "M7R3A_MODEL_EVALUATION_LOCK.csv"),
          row.names = FALSE)
write.csv(adj_lock,
          file.path(TABLE_DIR, "M7R3A_ADJUDICATION_LOCK.csv"),
          row.names = FALSE)
write.csv(adj_prov,
          file.path(TABLE_DIR, "M7R3A_ADJUDICATION_PROVENANCE.csv"),
          row.names = FALSE)

write.csv(tss0,
          file.path(TABLE_DIR, "M7R3A_inner_TSS_fold_manifest.csv"),
          row.names = FALSE)
write.csv(pat0,
          file.path(TABLE_DIR, "M7R3A_inner_patient_fold_manifest.csv"),
          row.names = FALSE)
write.csv(sum0,
          file.path(TABLE_DIR, "M7R3A_inner_fold_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Formal amendment record
# ------------------------------------------------------------------------------

amendment <- data.frame(
  field = c(
    "version",
    "amendment_type",
    "v1.0_HOLD_reason",
    "higher_priority_existing_lock",
    "v1.1_gate",
    "inner_fold_assignments_changed",
    "lambda_grid_changed",
    "lambda_selection_changed",
    "model_family_changed",
    "outer_folds_changed",
    "adjudication_thresholds_changed",
    "target_values_opened_before_amendment",
    "MVI_opened_before_amendment",
    "model_fitted_before_amendment",
    "scientific_rationale"
  ),
  value = c(
    "M7R3A v1.1",
    "target-blind technical implementation amendment",
    "v1.0 added an extra >=2 complete TSS groups per inner validation fold floor",
    "TSS grouped; no TSS or patient crosses inner validation folds",
    "each inner validation fold must contain >=20 patients and >=1 complete TSS; whole-TSS exclusivity remains mandatory",
    "FALSE",
    "FALSE",
    "FALSE",
    "FALSE",
    "FALSE",
    "FALSE",
    "FALSE",
    "FALSE",
    "FALSE",
    paste0(
      "A frozen TSS contains 144 patients and therefore legitimately forms a ",
      "single whole-TSS inner validation fold in several outer-training sets. ",
      "Splitting it would create site leakage. The >=2-TSS floor was not part ",
      "of M7R2C and is removed before any molecular target or outcome is opened."
    )
  ),
  stringsAsFactors = FALSE
)

write.csv(
  amendment,
  file.path(TABLE_DIR, "M7R3A_v1.1_TARGET_BLIND_AMENDMENT.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 6. GO / HOLD
# ------------------------------------------------------------------------------

gate_all <- all(
  gate_single_known_failure,
  gate_target_blind,
  gate_25_folds,
  gate_patient_floor,
  gate_nonempty_TSS,
  gate_TSS_exclusive,
  gate_patient_unique_within_outer,
  gate_observed_single_TSS_structure
)

status <- if (gate_all) GO_STATUS else "HOLD_M7R3A_V1_1_AMENDMENT"

decision <- data.frame(
  criterion = c(
    "v1.0 had exactly one known failed implementation criterion",
    "Molecular target, MVI, recurrence/survival and model fitting remain unopened",
    "The exact v1.0 5x5 inner-fold mapping is preserved without rebalancing",
    "Every inner validation fold retains at least 20 patients",
    "Every inner validation fold contains at least one complete TSS group",
    "No TSS is split across inner folds within any outer-training set",
    "Each patient occurs once within each applicable outer-training inner-CV manifest",
    "Observed one-TSS validation folds are large whole-site folds, not empty/undersized folds",
    "Ridge family, 1024 features, lambda grid/selection/tie rule are unchanged",
    "Outer F1-F5 folds and primary median-Spearman metric are unchanged",
    "Strong/supportive/no-go adjudication thresholds are unchanged"
  ),
  pass = c(
    gate_single_known_failure,
    gate_target_blind,
    gate_25_folds,
    gate_patient_floor,
    gate_nonempty_TSS,
    gate_TSS_exclusive,
    gate_patient_unique_within_outer,
    gate_observed_single_TSS_structure,
    TRUE,
    TRUE,
    TRUE
  ),
  detail = c(
    EXPECTED_FAILED_CRITERION,
    "target=FALSE; MVI=FALSE; recurrence/survival=FALSE; model_fitted=FALSE",
    "25 inner validation folds copied exactly from v1.0",
    paste0("minimum validation patients=", min(as.numeric(sum0$n_validation_patients))),
    paste0("minimum validation TSS=", min(as.numeric(sum0$n_validation_TSS))),
    "whole-TSS assignment preserved",
    "patient uniqueness checked within each outer-training manifest",
    paste(
      paste0(
        single_TSS_rows$outer_test_fold, "/",
        single_TSS_rows$inner_fold, "=",
        single_TSS_rows$n_validation_patients, " patients / 1 TSS"
      ),
      collapse = "; "
    ),
    "copied from v1.0 lock",
    "copied from v1.0 lock",
    "copied from v1.0 lock"
  ),
  amendment_version = "v1.1",
  M7R3A_status = status,
  stringsAsFactors = FALSE
)

write.csv(
  decision,
  file.path(TABLE_DIR, "M7R3A_v1.1_GO_NOGO_decision.csv"),
  row.names = FALSE
)

ready <- data.frame(
  M7R3A_status = status,
  amendment_version = "v1.1",
  target_values_opened = FALSE,
  MVI_opened = FALSE,
  recurrence_or_survival_opened = FALSE,
  model_fitted = FALSE,
  next_if_GO =
    "M7R3B: open frozen M7R1 Core target and run exactly the locked five outer TSS folds with the preserved v1.0 inner mappings",
  stringsAsFactors = FALSE
)
write.csv(
  ready,
  file.path(TABLE_DIR, "M7R3A_v1.1_READY_FOR_TARGET_OPEN.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# M7R3A v1.1 target-blind amendment",
    "",
    paste0("Status: `", status, "`"),
    "",
    "The v1.0 inner-fold mapping is unchanged.",
    "The only amendment removes the extra >=2-TSS validation-fold floor.",
    "A validation fold may contain one complete TSS if it contains >=20 patients.",
    "No TSS may be split. No target/outcome/model result was opened before this amendment.",
    "",
    "This amendment is required to preserve the higher-priority site-exclusivity lock."
  ),
  file.path(OUT_DIR, "M7R3A_v1.1_AMENDMENT_NOTE.md"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M7R3A_v1.1_sessionInfo.txt")
)

cat("============================================================\n")
cat("VASCAPE-HCC M7R3A v1.1 TARGET-BLIND GATE AMENDMENT\n")
cat("============================================================\n")
cat("Decision: ", status, "\n", sep = "")
cat("v1.0 sole failed gate: ", EXPECTED_FAILED_CRITERION, "\n", sep = "")
cat("Inner assignments changed: FALSE\n")
cat("Minimum inner validation patients: ",
    min(as.numeric(sum0$n_validation_patients)), "\n", sep = "")
cat("Minimum complete TSS per inner validation fold: ",
    min(as.numeric(sum0$n_validation_TSS)), "\n", sep = "")
cat("Whole-TSS exclusivity preserved: ", gate_TSS_exclusive, "\n", sep = "")
cat("TARGET VALUES OPENED: FALSE\n")
cat("MVI OPENED: FALSE\n")
cat("MODEL FITTED: FALSE\n")
cat("============================================================\n")
cat("If GO: proceed to M7R3B without changing folds, model, lambda rules, or thresholds.\n")
