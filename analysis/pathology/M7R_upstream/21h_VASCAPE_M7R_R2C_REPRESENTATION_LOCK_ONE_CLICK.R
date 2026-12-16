# ============================================================================
# VASCAPE-HCC M7R2C v1.0
# Full-resolution pathology representation lock (ONE-CLICK R)
# ----------------------------------------------------------------------------
# PURPOSE
#   Freeze the full-resolution WSI representation protocol BEFORE any frozen
#   VASCAPE/Core target, MVI, recurrence, or survival outcome is opened against
#   image-derived features.
#
# ENTRY
#   M7R2B5 must be:
#   GO_M7R2B5_FULL_COHORT_WSI_TECHNICAL_QC__PROCEED_REPRESENTATION_LOCK
#
# THIS SCRIPT DOES
#   - audit the B5 350-WSI technical-QC table and magnification metadata;
#   - verify the frozen five outer folds are still present;
#   - freeze a single primary tile/encoder/pooling/model protocol;
#   - write machine-readable lock files and a GO/NO-GO decision.
#
# THIS SCRIPT DOES NOT
#   - read frozen VASCAPE/Core values;
#   - read MVI, recurrence, or survival labels;
#   - open WSI pixels;
#   - generate tiles or embeddings;
#   - fit any image-to-molecular model;
#   - optimize magnification, tile size, sampling density, or model family.
# ============================================================================

options(stringsAsFactors = FALSE)

PROJECT <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
B5_DIR <- file.path(
  PROJECT,
  "11_M7R_Full_Resolution_Pathology",
  "07_M7R2B5_Full_350_WSI_Technical_QC"
)
B5_TABLE <- file.path(B5_DIR, "01_tables")

B5_DEC <- file.path(B5_TABLE, "M7R2B5_GO_NOGO_decision.csv")
B5_QC  <- file.path(B5_TABLE, "M7R2B5_full_WSI_technical_QC.csv")
B5_SUM <- file.path(B5_TABLE, "M7R2B5_full_WSI_technical_summary.csv")

OUT_DIR <- file.path(
  PROJECT,
  "11_M7R_Full_Resolution_Pathology",
  "08_M7R2C_Representation_Lock"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
LOG_DIR   <- file.path(OUT_DIR, "02_logs")
DOC_DIR   <- file.path(OUT_DIR, "03_lock_documents")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DOC_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "M7R2C_console_log.txt")
cat("", file = LOG_FILE)
log_msg <- function(...) {
  x <- paste0(...)
  cat(x, "\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", x, "\n",
      file = LOG_FILE, append = TRUE, sep = "")
}

stopf <- function(...) stop(sprintf(...), call. = FALSE)
trim <- function(x) trimws(as.character(x))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))

required <- c(B5_DEC, B5_QC, B5_SUM)
missing <- required[!file.exists(required)]
if (length(missing)) {
  stop("Missing required B5 file(s):\n", paste(missing, collapse = "\n"), call. = FALSE)
}

log_msg("============================================================")
log_msg("VASCAPE-HCC M7R2C REPRESENTATION LOCK v1.0")
log_msg("TARGET BLIND | NO WSI PIXELS | NO MODEL FIT")
log_msg("============================================================")
log_msg("Project: ", PROJECT)
log_msg("Start: ", as.character(Sys.time()))

# ----------------------------- B5 gate ---------------------------------------
dec <- read.csv(B5_DEC, check.names = FALSE)
if (!"M7R2B5_status" %in% names(dec)) stopf("B5 decision lacks M7R2B5_status")
status_b5 <- unique(trim(dec$M7R2B5_status))
status_b5 <- status_b5[nzchar(status_b5)]
if (length(status_b5) != 1L) stopf("B5 decision has non-scalar status")
expected_b5 <- "GO_M7R2B5_FULL_COHORT_WSI_TECHNICAL_QC__PROCEED_REPRESENTATION_LOCK"
if (!identical(status_b5, expected_b5)) {
  stopf("B5 does not permit representation lock. Status: %s", status_b5)
}

qc <- read.csv(B5_QC, check.names = FALSE)
if (nrow(qc) != 350L) stopf("B5 full QC must contain exactly 350 rows; observed %d", nrow(qc))

need_cols <- c(
  "patient", "TSS", "outer_fold", "file_id", "file_name",
  "readable", "thumbnail_ok", "width_level0", "height_level0",
  "mpp_x", "mpp_y", "objective_power", "thumbnail_tissue_fraction"
)
miss_cols <- setdiff(need_cols, names(qc))
if (length(miss_cols)) stopf("B5 QC missing column(s): %s", paste(miss_cols, collapse = ", "))

if (anyDuplicated(trim(qc$patient))) stopf("Duplicate patient in B5 QC")
if (anyDuplicated(trim(qc$file_id))) stopf("Duplicate file_id in B5 QC")
if (!all(tolower(trim(qc$readable)) %in% c("true", "1"))) stopf("Not all 350 slides are OpenSlide-readable")
if (!all(tolower(trim(qc$thumbnail_ok)) %in% c("true", "1"))) stopf("Not all 350 slides are thumbnail-renderable")

folds <- sort(unique(trim(qc$outer_fold)))
expected_folds <- paste0("F", 1:5)
fold_ok <- identical(folds, expected_folds)
if (!fold_ok) stopf("Frozen outer folds changed: %s", paste(folds, collapse = ","))

n_tss <- length(unique(trim(qc$TSS)))
if (n_tss < 10L) stopf("Unexpectedly few TSS groups: %d", n_tss)

# ---------------------- target-blind magnification audit ---------------------
mpp_x <- num(qc$mpp_x)
mpp_y <- num(qc$mpp_y)
obj   <- num(qc$objective_power)

mpp_complete <- is.finite(mpp_x) & is.finite(mpp_y) & mpp_x > 0 & mpp_y > 0
obj_complete <- is.finite(obj) & obj > 0

# Primary physical target is 20x-equivalent / approximately 0.50 um/px.
# For metadata routing only:
#   1) use MPP when finite;
#   2) otherwise use objective power (20x -> 0.50 um/px; 40x -> 0.25 um/px)
# A non-20/40x objective without usable MPP is a HOLD, not a silent assumption.
source_route <- ifelse(mpp_complete, "MPP", ifelse(obj_complete, "OBJECTIVE_POWER", "MISSING"))
base_mpp_est <- rep(NA_real_, nrow(qc))
base_mpp_est[mpp_complete] <- (mpp_x[mpp_complete] + mpp_y[mpp_complete]) / 2
idx_obj_only <- !mpp_complete & obj_complete
base_mpp_est[idx_obj_only & abs(obj - 20) < 1e-6] <- 0.50
base_mpp_est[idx_obj_only & abs(obj - 40) < 1e-6] <- 0.25

unresolved_mag <- !is.finite(base_mpp_est) | base_mpp_est <= 0
n_unresolved_mag <- sum(unresolved_mag)

mag_audit <- data.frame(
  patient = trim(qc$patient),
  TSS = trim(qc$TSS),
  outer_fold = trim(qc$outer_fold),
  file_id = trim(qc$file_id),
  mpp_x = mpp_x,
  mpp_y = mpp_y,
  objective_power = obj,
  magnification_metadata_route = source_route,
  estimated_level0_mpp = base_mpp_est,
  target_mpp = 0.50,
  required_downsample_to_20x = 0.50 / base_mpp_est,
  magnification_resolved = !unresolved_mag,
  stringsAsFactors = FALSE
)
write.csv(mag_audit, file.path(TABLE_DIR, "M7R2C_magnification_feasibility.csv"), row.names = FALSE, na = "")

obj_tab <- as.data.frame(table(ifelse(is.finite(obj), sprintf("%.6g", obj), "NA")), stringsAsFactors = FALSE)
names(obj_tab) <- c("objective_power", "n_WSI")
write.csv(obj_tab, file.path(TABLE_DIR, "M7R2C_objective_power_distribution.csv"), row.names = FALSE)

# ------------------------- immutable protocol lock ---------------------------
# Scientific rationale:
# - Use a frozen pathology foundation encoder to test transferable morphology,
#   not an end-to-end outcome-trained CNN.
# - Use a simple patient/slide-level mean embedding + ridge regression in M7R3
#   to limit degrees of freedom.
# - No stain normalization in the primary route; modern foundation encoders are
#   intended to tolerate routine H&E variation, and normalization could itself
#   create a second representation family.
# - Tile sampling is deterministic and spatially covering, never target-guided.
# - Primary encoder is UNI v1 (frozen). Failure to obtain/load it is a technical
#   HOLD; do not silently swap encoders after seeing target performance.

lock <- data.frame(
  lock_domain = c(
    "cohort", "physical_resolution", "tile_geometry", "tile_geometry",
    "tissue_gate", "artifact_gate", "artifact_gate", "artifact_gate",
    "sampling", "sampling", "sampling", "stain_processing",
    "encoder", "encoder", "encoder", "slide_pooling",
    "M7R3_model", "M7R3_model", "validation", "validation",
    "primary_metric", "outcome_firewall"
  ),
  parameter = c(
    "WSI cohort", "target resolution", "tile size", "stride",
    "minimum tissue occupancy", "maximum white-pixel fraction",
    "maximum near-black-pixel fraction", "pen-like blue/green screen",
    "maximum tiles per slide", "candidate ordering", "subsampling",
    "stain normalization", "primary frozen encoder", "encoder input",
    "encoder training in this study", "slide embedding",
    "regressor", "ridge lambda selection", "outer validation",
    "inner tuning groups", "M7R3 primary metric", "MVI / outcomes"
  ),
  locked_value = c(
    "350 frozen diagnostic WSI; one per patient",
    "20x-equivalent; target 0.50 um/px",
    "224 x 224 pixels at target resolution", "224 pixels (non-overlapping primary grid)",
    "0.50 of tile area under frozen B5-compatible tissue mask",
    "0.40", "0.05",
    "exclude only if highly saturated blue/green pen-like pixels exceed 0.02 of tile; fixed target-blind rule",
    "1024 eligible tiles per slide", "spatial Morton/Z-order by tile center",
    "if >1024 eligible, take approximately equally spaced ranks across ordered candidates; otherwise use all",
    "NONE in primary route",
    "UNI v1 / MahmoodLab UNI; frozen pathology foundation encoder",
    "224 x 224 RGB at 20x-equivalent", "NONE; encoder weights frozen",
    "arithmetic mean of retained tile embeddings",
    "ridge regression on training-fold slide embeddings",
    "fixed log10 lambda grid -4,-3,-2,-1,0,1,2,3; select by grouped inner CV within outer-training data",
    "five pre-frozen TSS-exclusive outer folds F1-F5",
    "TSS grouped; no TSS or patient crosses inner validation folds",
    "median Spearman rho across the five outer held-out folds",
    "not read for representation/tile/encoder selection; MVI opened only after M7R3 freeze"
  ),
  stringsAsFactors = FALSE
)

lock_file <- file.path(TABLE_DIR, "M7R2C_REPRESENTATION_PROTOCOL_LOCK.csv")
if (file.exists(lock_file)) {
  old <- read.csv(lock_file, check.names = FALSE)
  if (!identical(old, lock)) {
    stop(
      "Existing M7R2C representation lock differs from this script. Refusing to overwrite.\n",
      "Resolve as a formal preregistration amendment before continuing.",
      call. = FALSE
    )
  }
} else {
  write.csv(lock, lock_file, row.names = FALSE)
}

lambda_lock <- data.frame(
  lambda = 10^seq(-4, 3, by = 1),
  selection_metric = "mean inner-fold Spearman rho",
  tie_break = "larger lambda (stronger regularization)",
  stringsAsFactors = FALSE
)
write.csv(lambda_lock, file.path(TABLE_DIR, "M7R2C_RIDGE_LAMBDA_GRID_LOCK.csv"), row.names = FALSE)

# ----------------------------- GO / HOLD -------------------------------------
gate_b5 <- identical(status_b5, expected_b5)
gate_n <- nrow(qc) == 350L && !anyDuplicated(trim(qc$patient)) && !anyDuplicated(trim(qc$file_id))
gate_folds <- fold_ok
gate_tss <- n_tss == 34L
gate_mag <- n_unresolved_mag == 0L
gate_target_blind <- TRUE

overall_go <- gate_b5 && gate_n && gate_folds && gate_tss && gate_mag && gate_target_blind
status <- if (overall_go) {
  "GO_M7R2C_REPRESENTATION_LOCK__PROCEED_TARGET_BLIND_TILE_MANIFEST"
} else {
  "HOLD_M7R2C_REPRESENTATION_LOCK"
}

decision <- data.frame(
  criterion = c(
    "M7R2B5 full-cohort technical QC remains GO",
    "Exactly 350 unique frozen patients/WSI remain in B5 QC",
    "Five frozen TSS-exclusive outer folds F1-F5 are unchanged",
    "The frozen cohort still contains 34 TSS groups",
    "Every WSI has a resolvable 20x-equivalent magnification route without outcome information",
    "A single primary tile/encoder/pooling/regression protocol is frozen before target access",
    "No frozen VASCAPE/Core, MVI, recurrence, or survival value is read by M7R2C"
  ),
  pass = c(gate_b5, gate_n, gate_folds, gate_tss, gate_mag, TRUE, gate_target_blind),
  detail = c(
    status_b5,
    paste0("patients=", length(unique(trim(qc$patient))), "; WSI=", nrow(qc)),
    paste(folds, collapse = ","),
    paste0("TSS=", n_tss),
    paste0("MPP-complete=", sum(mpp_complete), "/350; objective-power available=", sum(obj_complete), "/350; unresolved=", n_unresolved_mag),
    "20x / 224px / <=1024 deterministic tissue tiles / frozen UNI / mean pooling / grouped-CV ridge",
    "B5 acquisition+technical metadata only"
  ),
  M7R2C_status = status,
  stringsAsFactors = FALSE
)
write.csv(decision, file.path(TABLE_DIR, "M7R2C_GO_NOGO_decision.csv"), row.names = FALSE)

summary <- data.frame(
  metric = c(
    "Frozen WSI", "Distinct TSS", "Frozen outer folds",
    "WSI with finite MPP-X/Y", "WSI with objective power",
    "WSI with resolved 20x route", "Unresolved 20x route",
    "Primary target MPP", "Primary tile pixels", "Maximum primary tiles per slide"
  ),
  value = c(
    350, n_tss, length(folds), sum(mpp_complete), sum(obj_complete),
    sum(!unresolved_mag), n_unresolved_mag, 0.50, 224, 1024
  ),
  stringsAsFactors = FALSE
)
write.csv(summary, file.path(TABLE_DIR, "M7R2C_representation_lock_summary.csv"), row.names = FALSE)

# Human-readable preregistration note
note <- c(
  "# VASCAPE-HCC M7R2C representation lock v1.0",
  "",
  paste0("Frozen: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "## Status",
  paste0("`", status, "`"),
  "",
  "## Scientific role",
  "Freeze a single target-blind full-resolution H&E representation before any image-derived feature is compared with the frozen VASCAPE/Core molecular target.",
  "",
  "## Primary representation",
  "- 350 frozen diagnostic WSI; one per patient.",
  "- 20x-equivalent physical resolution (~0.50 um/px).",
  "- 224 x 224 non-overlapping candidate tiles.",
  "- Tile tissue occupancy >=0.50.",
  "- Target-blind extreme-white / near-black / blue-green pen screen only.",
  "- At most 1024 eligible tiles per slide using deterministic spatial coverage; no random outcome-guided sampling.",
  "- No primary stain normalization.",
  "- Frozen UNI v1 pathology foundation encoder; no fine-tuning.",
  "- Arithmetic mean tile-embedding pooling to one slide/patient vector.",
  "",
  "## M7R3 model lock",
  "- Ridge regression only.",
  "- Fixed lambda grid 1e-4 ... 1e3.",
  "- Lambda chosen only inside each outer-training set using TSS-grouped inner CV.",
  "- Outer test folds remain the five pre-frozen TSS-exclusive folds.",
  "- Primary metric remains median outer-fold Spearman rho.",
  "",
  "## Firewall",
  "M7R2C does not read VASCAPE/Core values, MVI, recurrence, or survival. MVI remains locked until M7R3 is fully frozen.",
  "",
  "## No rescue",
  "If the locked primary representation fails M7R3, do not switch encoders, magnification, tile density, pooling family, or regression family post hoc to rescue the result."
)
writeLines(note, file.path(DOC_DIR, "VASCAPE_HCC_M7R2C_Representation_Lock_v1.0.md"), useBytes = TRUE)

writeLines(capture.output(sessionInfo()), file.path(LOG_DIR, "M7R2C_sessionInfo.txt"))

log_msg("------------------------------------------------------------")
log_msg("M7R2C COMPLETE")
log_msg("Decision: ", status)
log_msg("B5: ", status_b5)
log_msg("350 frozen WSI: YES")
log_msg("TSS: ", n_tss, " | folds: ", paste(folds, collapse = ","))
log_msg("MPP complete: ", sum(mpp_complete), "/350")
log_msg("Objective power available: ", sum(obj_complete), "/350")
log_msg("Resolved 20x route: ", sum(!unresolved_mag), "/350")
log_msg("Protocol: 20x | 224px | <=1024 deterministic tiles | frozen UNI | mean pool | grouped-CV ridge")
log_msg("IMPORTANT: no molecular target or clinical outcome was read.")
log_msg("Output: ", OUT_DIR)
log_msg("============================================================")

cat("\n")
cat("M7R2C status: ", status, "\n", sep = "")
cat("Resolved 20x route: ", sum(!unresolved_mag), "/350\n", sep = "")
if (overall_go) {
  cat("NEXT: M7R2D target-blind tile-manifest + UNI environment/acquisition preflight.\n")
} else {
  cat("HOLD: inspect M7R2C_GO_NOGO_decision.csv before any tile/embedding stage.\n")
}
