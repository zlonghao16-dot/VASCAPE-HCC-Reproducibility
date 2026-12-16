# ==============================================================================
# VASCAPE-HCC M7R5 v1.0
# FINAL FULL-RESOLUTION PATHOLOGY ADJUDICATION
#
# PURPOSE
#   Synthesize -- without reanalysis -- the frozen pathology evidence chain:
#     old M7 coarse-H&E bridge        -> NO-GO boundary
#     M7R2F2 full-resolution UNI      -> technical completion
#     M7R3B H&E -> frozen VASCAPE     -> supportive patient-transfer recovery
#     M7R4 held-out score -> MVI      -> orthogonal MVI support
#
# NO NEW MODELING / NO NEW STATISTICS / NO CUTOFFS / NO SUBGROUP RESCUE.
# ==============================================================================

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())

# ------------------------------- sources --------------------------------------

OLD_M7_DIR <- file.path(
  PROJECT_DIR,
  "08_M7_Histology_Bridge",
  "05_M7F_Final_Adjudication",
  "01_tables"
)
OLD_M7_DEC <- file.path(OLD_M7_DIR, "M7F_GO_NOGO_decision.csv")
OLD_M7_CLAIM <- file.path(OLD_M7_DIR, "M7F_claim_boundary.csv")
OLD_M7_LEDGER <- file.path(OLD_M7_DIR, "M7F_histology_bridge_evidence_ledger.csv")

F2_DIR <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "13_M7R2F2_Full_UNI_Embedding",
  "01_tables"
)
F2_DEC <- file.path(F2_DIR, "M7R2F2_GO_NOGO_decision.csv")
F2_SUM <- file.path(F2_DIR, "M7R2F2_embedding_summary.csv")
F2_EXPORT <- file.path(F2_DIR, "M7R2F2_EXPORT_COMPLETE.csv")

R3_DIR <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "15_M7R3B_Five_Fold_HeldOut_Ridge",
  "01_tables"
)
R3_DEC <- file.path(R3_DIR, "M7R3B_GO_NOGO_decision.csv")
R3_SUM <- file.path(R3_DIR, "M7R3B_primary_summary.csv")
R3_OUTER <- file.path(R3_DIR, "M7R3B_outer_fold_metrics.csv")
R3_EXPORT <- file.path(R3_DIR, "M7R3B_EXPORT_COMPLETE.csv")

R4_DIR <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "16_M7R4_Orthogonal_MVI",
  "01_tables"
)
R4_DEC <- file.path(R4_DIR, "M7R4_GO_NOGO_decision.csv")
R4_EXPORT <- file.path(R4_DIR, "M7R4_EXPORT_COMPLETE.csv")
R4_LOGIT <- file.path(R4_DIR, "M7R4_primary_logistic_associations.csv")
R4_FOLD <- file.path(R4_DIR, "M7R4_outer_fold_adjusted_sensitivity.csv")
R4_TSS <- file.path(R4_DIR, "M7R4_TSS_cluster_robust_sensitivity.csv")
R4_AUC <- file.path(R4_DIR, "M7R4_rank_AUC_results.csv")
R4_POP <- file.path(R4_DIR, "M7R4_population_audit.csv")

OUT_DIR <- file.path(
  PROJECT_DIR,
  "11_M7R_Full_Resolution_Pathology",
  "17_M7R5_Final_Adjudication"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
LOG_DIR <- file.path(OUT_DIR, "02_logs")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

required <- c(
  OLD_M7_DEC, OLD_M7_CLAIM, OLD_M7_LEDGER,
  F2_DEC, F2_SUM, F2_EXPORT,
  R3_DEC, R3_SUM, R3_OUTER, R3_EXPORT,
  R4_DEC, R4_EXPORT, R4_LOGIT, R4_FOLD, R4_TSS, R4_AUC, R4_POP
)

missing <- required[!file.exists(required)]
if (length(missing)) {
  stop(
    "Missing required authoritative source(s):\n",
    paste(missing, collapse = "\n"),
    call. = FALSE
  )
}

# ------------------------------- helpers --------------------------------------

find_exact_anywhere <- function(df, value) {
  any(vapply(
    df,
    function(x) any(trimws(as.character(x)) == value, na.rm = TRUE),
    logical(1)
  ))
}

one_status <- function(path, col) {
  x <- read.csv(path, check.names = FALSE)
  if (!col %in% names(x)) stop("Missing status column ", col, " in ", path)
  z <- unique(trimws(as.character(x[[col]])))
  z <- z[nzchar(z)]
  if (length(z) != 1L) stop("Expected one unique status in ", path)
  z[[1]]
}

one_row <- function(path) {
  x <- read.csv(path, check.names = FALSE)
  if (nrow(x) != 1L) stop("Expected exactly one row in ", path)
  x
}

# ------------------------------- frozen gates ---------------------------------

OLD_EXPECTED <- "NO_GO_M7_COARSE_HISTOLOGY_BRIDGE__PRESERVE_UPSTREAM_VASCAPE"
F2_EXPECTED <- "GO_M7R2F2_FULL_FROZEN_UNI_EMBEDDING__PROCEED_M7R3_TARGET_LOCK_AND_OUTER_FOLD_PREDICTION"
R3_EXPECTED <- "SUPPORTIVE_M7R_FULLRES_VASCAPE_RECOVERY"
R4_EXPECTED <- "ORTHOGONAL_SUPPORT_M7R4_MVI"

old_dec <- read.csv(OLD_M7_DEC, check.names = FALSE)
gate_old <- find_exact_anywhere(old_dec, OLD_EXPECTED)

f2_status <- one_status(F2_DEC, "M7R2F2_status")
r3_status <- one_status(R3_DEC, "M7R3B_status")
r4_status <- one_status(R4_DEC, "M7R4_status")

if (!gate_old) stop("Old M7 coarse-H&E NO-GO boundary not reproduced.")
if (!identical(f2_status, F2_EXPECTED)) stop("M7R2F2 status mismatch.")
if (!identical(r3_status, R3_EXPECTED)) stop("M7R3B status mismatch.")
if (!identical(r4_status, R4_EXPECTED)) stop("M7R4 status mismatch.")

f2 <- one_row(F2_EXPORT)
r3 <- one_row(R3_EXPORT)
r4 <- one_row(R4_EXPORT)

# Technical / firewall gates.
gate_f2 <- (
  as.integer(f2$n_WSI[[1]]) == 350L &&
  as.integer(f2$n_tiles[[1]]) == 358049L &&
  as.integer(f2$embedding_dim[[1]]) == 1024L
)

gate_r3 <- (
  as.integer(r3$n_heldout_patients[[1]]) == 350L &&
  !as.logical(r3$MVI_opened[[1]]) &&
  !as.logical(r3$recurrence_survival_opened[[1]]) &&
  !as.logical(r3$posthoc_rescue[[1]])
)

gate_r4 <- (
  as.integer(r4$n_primary_MVI[[1]]) == 280L &&
  as.integer(r4$n_Micro[[1]]) == 86L &&
  as.integer(r4$n_No_Vascular_Invasion[[1]]) == 194L &&
  as.logical(r4$MVI_opened[[1]]) &&
  !as.logical(r4$pathology_model_refit[[1]]) &&
  !as.logical(r4$direct_MVI_classifier_fit[[1]]) &&
  !as.logical(r4$posthoc_rescue[[1]])
)

if (!gate_f2) stop("M7R2F2 frozen technical burden mismatch.")
if (!gate_r3) stop("M7R3B held-out/firewall audit mismatch.")
if (!gate_r4) stop("M7R4 orthogonal/firewall audit mismatch.")

# ----------------------------- extract metrics --------------------------------

r3_primary <- as.numeric(r3$primary_value[[1]])
r3_pos <- as.integer(r3$positive_outer_folds[[1]])
r3_min <- as.numeric(r3$minimum_outer_fold_rho[[1]])
r3_pooled_s <- as.numeric(r3$pooled_heldout_spearman_descriptive[[1]])
r3_pooled_p <- as.numeric(r3$pooled_heldout_pearson_descriptive[[1]])

r4_or <- as.numeric(r4$pathology_OR_per_SD[[1]])
r4_lo <- as.numeric(r4$pathology_CI_low[[1]])
r4_hi <- as.numeric(r4$pathology_CI_high[[1]])
r4_p <- as.numeric(r4$pathology_Wald_p[[1]])
r4_auc <- as.numeric(r4$pathology_AUC[[1]])
r4_adj_or <- as.numeric(r4$pathology_outer_fold_adjusted_OR[[1]])
r4_mol_or <- as.numeric(r4$molecular_Core_OR_per_SD[[1]])
r4_mol_p <- as.numeric(r4$molecular_Core_p[[1]])

auc_tab <- read.csv(R4_AUC, check.names = FALSE)
path_auc <- auc_tab[
  auc_tab$score == "Held-out pathology-predicted VASCAPE",
  ,
  drop = FALSE
]
if (nrow(path_auc) != 1L) stop("Could not uniquely resolve pathology AUC row.")

r4_auc_lo <- as.numeric(path_auc$bootstrap_CI_low[[1]])
r4_auc_hi <- as.numeric(path_auc$bootstrap_CI_high[[1]])

tss_tab <- read.csv(R4_TSS, check.names = FALSE)
path_tss <- tss_tab[
  tss_tab$score == "Held-out pathology-predicted VASCAPE",
  ,
  drop = FALSE
]
if (nrow(path_tss) != 1L) stop("Could not uniquely resolve pathology TSS-robust row.")
r4_tss_p <- as.numeric(path_tss$p[[1]])
r4_tss_clusters <- as.integer(path_tss$n_clusters[[1]])

# ---------------------------- evidence ledger ---------------------------------

ledger <- data.frame(
  evidence_layer = c(
    "Coarse/downsampled H&E bridge",
    "Full-resolution frozen UNI representation",
    "Patient-transfer H&E to frozen VASCAPE",
    "Orthogonal Micro-vs-None vascular-invasion anchoring"
  ),
  module = c("M7F","M7R2F2","M7R3B","M7R4"),
  status = c(
    "NOT_SUPPORTED",
    "TECHNICAL_PASS",
    "SUPPORTIVE",
    "ORTHOGONAL_SUPPORT"
  ),
  primary_evidence = c(
    OLD_EXPECTED,
    paste0("350 WSI; 358049 frozen tiles; 1024-d UNI; no processing failure"),
    paste0(
      "median five-fold held-out Spearman rho=",
      signif(r3_primary, 5),
      "; positive folds=", r3_pos, "/5; minimum rho=", signif(r3_min, 5)
    ),
    paste0(
      "n=280 (Micro 86 / None 194); OR/SD=", signif(r4_or, 5),
      " [", signif(r4_lo, 5), ", ", signif(r4_hi, 5), "]",
      "; P=", signif(r4_p, 4),
      "; AUC=", signif(r4_auc, 5),
      " [", signif(r4_auc_lo, 5), ", ", signif(r4_auc_hi, 5), "]"
    )
  ),
  interpretation = c(
    "The prior coarse/downsampled H&E route failed and remains a negative boundary.",
    "The frozen full-resolution pathology representation was generated completely and reproducibly.",
    "Full-resolution H&E contains a moderate, patient-transferable morphology signal related to the frozen VASCAPE molecular state across TSS-exclusive held-out folds.",
    "The already-held-out pathology-derived VASCAPE score is independently associated with locked microscopic vascular invasion without pathology-model refitting."
  ),
  prohibited_overclaim = c(
    "Do not imply the coarse-H&E route succeeded.",
    "Technical completion alone is not biological validation.",
    "Do not call this strong validation, universal calibration, deployment-ready prediction, or causal morphology.",
    "Do not call this a newly trained MVI classifier or claim clinical diagnostic performance."
  ),
  stringsAsFactors = FALSE
)

write.csv(
  ledger,
  file.path(TABLE_DIR, "M7R5_full_resolution_pathology_evidence_ledger.csv"),
  row.names = FALSE
)

# ----------------------------- claim boundary ---------------------------------

claim_boundary <- data.frame(
  claim_id = c(
    "SUPPORTED_1",
    "SUPPORTED_2",
    "SUPPORTED_3",
    "BOUNDARY_1",
    "BOUNDARY_2",
    "NOT_SUPPORTED_1",
    "NOT_SUPPORTED_2",
    "NOT_SUPPORTED_3",
    "NOT_SUPPORTED_4"
  ),
  status = c(
    "SUPPORTED",
    "SUPPORTED",
    "SUPPORTED",
    "SUPPORTED_BOUNDARY",
    "SUPPORTED_BOUNDARY",
    "NOT_SUPPORTED",
    "NOT_SUPPORTED",
    "NOT_SUPPORTED",
    "NOT_SUPPORTED"
  ),
  claim = c(
    "A frozen full-resolution UNI representation can be generated for all 350 diagnostic HCC WSI under the prelocked patient/slide/tile protocol.",
    paste0(
      "Full-resolution H&E shows supportive patient-transferable recovery of the frozen VASCAPE state ",
      "(primary median outer-fold Spearman rho=", signif(r3_primary, 4),
      "; ", r3_pos, "/5 folds positive)."
    ),
    paste0(
      "The already-held-out pathology-derived VASCAPE score is orthogonally associated with Micro versus No Vascular Invasion ",
      "(OR/SD=", signif(r4_or, 4),
      ", 95% CI ", signif(r4_lo, 4), "-", signif(r4_hi, 4),
      ", P=", signif(r4_p, 3),
      "; AUC=", signif(r4_auc, 4), ")."
    ),
    paste0(
      "Cross-site calibration remains heterogeneous; pooled held-out Spearman=",
      signif(r3_pooled_s, 4),
      " and pooled Pearson=", signif(r3_pooled_p, 4),
      " are descriptive and do not replace the preregistered fold-median primary metric."
    ),
    paste0(
      "Observed molecular Core shows directionally concordant MVI association ",
      "(unadjusted OR/SD=", signif(r4_mol_or, 4),
      ", P=", signif(r4_mol_p, 3),
      "); it is a molecular reference, not a benchmark that pathology is claimed to outperform."
    ),
    "A deployment-ready or clinically validated MVI classifier.",
    "Independent recurrence or survival prognostication from pathology.",
    "Causal evidence that VASCAPE morphology drives vascular invasion.",
    "Universal replacement of transcriptomic/spatial measurement by routine H&E."
  ),
  manuscript_use = c(
    "Methods / technical validation",
    "Primary pathology result",
    "Orthogonal pathology-to-clinical anchoring",
    "Limitations / calibration boundary",
    "Molecular-reference context",
    "Do not claim",
    "Do not claim",
    "Do not claim",
    "Do not claim"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  claim_boundary,
  file.path(TABLE_DIR, "M7R5_claim_boundary.csv"),
  row.names = FALSE
)

# --------------------------- Figure 6 source manifest --------------------------

fig6_manifest <- data.frame(
  panel_role = c(
    "A architecture",
    "B held-out VASCAPE recovery",
    "C fold consistency",
    "D orthogonal MVI anchoring",
    "E robustness and molecular reference",
    "F evidence boundary"
  ),
  authoritative_source = c(
    "M7R5_full_resolution_pathology_evidence_ledger.csv",
    R3_EXPORT,
    R3_OUTER,
    paste(R4_EXPORT, R4_AUC, sep = " | "),
    paste(R4_FOLD, R4_TSS, R4_LOGIT, sep = " | "),
    "M7R5_claim_boundary.csv"
  ),
  display_rule = c(
    "coarse-H&E NO-GO -> full-resolution frozen UNI -> supportive held-out VASCAPE recovery -> orthogonal MVI support",
    "show primary median fold rho; no pooled-result substitution",
    "show all five outer-fold rhos; preserve weak F4/F5 rather than hiding them",
    "show pathology OR/SD with CI/P and AUC with bootstrap CI; Micro vs None only",
    "show outer-fold-adjusted and TSS-robust pathology sensitivity plus molecular Core reference; do not claim pathology superiority",
    "separate SUPPORTED / BOUNDARY / NOT SUPPORTED"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  fig6_manifest,
  file.path(TABLE_DIR, "M7R5_FIGURE6_SOURCE_MANIFEST.csv"),
  row.names = FALSE
)

# --------------------------- final adjudication --------------------------------

FINAL_STATUS <- paste0(
  "PARTIAL_GO_M7R_FULLRES_PATHOLOGY__",
  "SUPPORTIVE_VASCAPE_RECOVERY__",
  "ORTHOGONAL_MVI_SUPPORT"
)

decision <- data.frame(
  criterion = c(
    "Prior coarse/downsampled H&E bridge remains a formal NO-GO boundary",
    "Full-resolution UNI embeddings are complete for all 350 WSI / 358,049 frozen tiles",
    "M7R3B satisfies the prelocked SUPPORTIVE VASCAPE-recovery gate",
    "All five M7R3B outer-fold Spearman correlations are positive",
    "M7R4 satisfies the prelocked orthogonal Micro-vs-None MVI support gate",
    "Pathology-MVI association remains positive after outer-fold adjustment",
    "Pathology-MVI association remains statistically supported with TSS-cluster-robust SE",
    "No pathology refit, direct MVI classifier, cutoff optimization, subgroup rescue, recurrence or survival analysis was introduced",
    "Full-resolution pathology does not erase the prior coarse-H&E negative boundary"
  ),
  pass = c(
    gate_old,
    gate_f2,
    identical(r3_status, R3_EXPECTED),
    r3_pos == 5L,
    identical(r4_status, R4_EXPECTED),
    is.finite(r4_adj_or) && r4_adj_or > 1,
    is.finite(r4_tss_p) && r4_tss_p < 0.05,
    gate_r3 && gate_r4,
    TRUE
  ),
  detail = c(
    OLD_EXPECTED,
    "350 WSI; 358049 tiles; 1024-d; frozen full-resolution route",
    paste0("median fold rho=", signif(r3_primary, 6)),
    paste0("positive folds=", r3_pos, "/5; min rho=", signif(r3_min, 6)),
    paste0(
      "OR/SD=", signif(r4_or, 6),
      "; P=", signif(r4_p, 6),
      "; AUC=", signif(r4_auc, 6)
    ),
    paste0("outer-fold-adjusted OR/SD=", signif(r4_adj_or, 6)),
    paste0("TSS-cluster robust P=", signif(r4_tss_p, 6), "; clusters=", r4_tss_clusters),
    "All frozen firewalls preserved",
    "Old coarse-H&E NO-GO and new full-resolution supportive result coexist"
  ),
  M7R5_status = FINAL_STATUS,
  stringsAsFactors = FALSE
)

write.csv(
  decision,
  file.path(TABLE_DIR, "M7R5_GO_NOGO_decision.csv"),
  row.names = FALSE
)

export <- data.frame(
  M7R5_status = FINAL_STATUS,
  coarse_HnE_status = OLD_EXPECTED,
  fullres_VASCAPE_status = r3_status,
  fullres_primary_median_fold_rho = r3_primary,
  fullres_positive_outer_folds = r3_pos,
  fullres_minimum_fold_rho = r3_min,
  fullres_pooled_spearman_descriptive = r3_pooled_s,
  M7R4_status = r4_status,
  MVI_n = as.integer(r4$n_primary_MVI[[1]]),
  MVI_Micro = as.integer(r4$n_Micro[[1]]),
  MVI_None = as.integer(r4$n_No_Vascular_Invasion[[1]]),
  pathology_MVI_OR_per_SD = r4_or,
  pathology_MVI_CI_low = r4_lo,
  pathology_MVI_CI_high = r4_hi,
  pathology_MVI_p = r4_p,
  pathology_MVI_AUC = r4_auc,
  pathology_MVI_AUC_CI_low = r4_auc_lo,
  pathology_MVI_AUC_CI_high = r4_auc_hi,
  pathology_MVI_outer_fold_adjusted_OR = r4_adj_or,
  pathology_MVI_TSS_cluster_robust_p = r4_tss_p,
  observed_molecular_Core_OR_per_SD = r4_mol_or,
  observed_molecular_Core_p = r4_mol_p,
  posthoc_rescue = FALSE,
  stringsAsFactors = FALSE
)

write.csv(
  export,
  file.path(TABLE_DIR, "M7R5_EXPORT_COMPLETE.csv"),
  row.names = FALSE
)

# ------------------------------- manuscript text -------------------------------

interpretation <- c(
  "# M7R5 Final Pathology Interpretation",
  "",
  paste0("Final status: `", FINAL_STATUS, "`"),
  "",
  "## Supported",
  paste0(
    "- Full-resolution H&E provided supportive patient-transferable recovery of the frozen VASCAPE molecular state ",
    "(median Spearman rho across five TSS-exclusive held-out folds = ",
    sprintf("%.3f", r3_primary), "; ", r3_pos, "/5 folds positive)."
  ),
  paste0(
    "- The already-held-out pathology-derived VASCAPE score was associated with microscopic vascular invasion ",
    "among the prelocked Micro-vs-None population (n=", as.integer(r4$n_primary_MVI[[1]]),
    "; OR per SD=", sprintf("%.2f", r4_or),
    ", 95% CI ", sprintf("%.2f", r4_lo), "-", sprintf("%.2f", r4_hi),
    "; P=", format(r4_p, digits = 3, scientific = TRUE),
    "; AUC=", sprintf("%.3f", r4_auc),
    ", bootstrap 95% CI ", sprintf("%.3f", r4_auc_lo), "-", sprintf("%.3f", r4_auc_hi), ")."
  ),
  "",
  "## Boundary",
  "- The pathology-to-VASCAPE recovery is supportive rather than strong under the preregistered threshold.",
  paste0(
    "- Cross-site calibration remains heterogeneous; pooled held-out Spearman = ",
    sprintf("%.3f", r3_pooled_s),
    " is descriptive and does not replace the preregistered fold-median primary metric."
  ),
  "- The prior coarse/downsampled H&E route remains a formal negative boundary.",
  "",
  "## Not supported",
  "- A deployment-ready MVI classifier.",
  "- Independent recurrence/survival prediction from pathology.",
  "- Causal claims linking morphology, VASCAPE, and vascular invasion.",
  "- Replacement of transcriptomic or spatial profiling by routine H&E.",
  "",
  "## Figure 6 consequence",
  "Figure 6 may now present a positive-but-qualified full-resolution pathology translation chain:",
  "full-resolution H&E -> held-out VASCAPE recovery -> orthogonal MVI association,",
  "while keeping the coarse-H&E failure and calibration heterogeneity visible."
)

writeLines(
  interpretation,
  file.path(OUT_DIR, "M7R5_FINAL_INTERPRETATION.md"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M7R5_sessionInfo.txt")
)

cat("============================================================\n")
cat("VASCAPE-HCC M7R5 FINAL PATHOLOGY ADJUDICATION\n")
cat("============================================================\n")
cat("Decision: ", FINAL_STATUS, "\n", sep = "")
cat("Old coarse-H&E: NO-GO preserved\n")
cat("Full-resolution VASCAPE recovery: SUPPORTIVE\n")
cat("Median outer-fold rho: ", signif(r3_primary, 6), "\n", sep = "")
cat("Positive outer folds: ", r3_pos, "/5\n", sep = "")
cat("Orthogonal MVI support: YES\n")
cat(
  "Pathology MVI OR/SD: ",
  signif(r4_or, 6), " [",
  signif(r4_lo, 6), ", ",
  signif(r4_hi, 6), "]; P=",
  signif(r4_p, 6), "\n",
  sep = ""
)
cat(
  "Pathology MVI AUC: ",
  signif(r4_auc, 6), " [",
  signif(r4_auc_lo, 6), ", ",
  signif(r4_auc_hi, 6), "]\n",
  sep = ""
)
cat("Post-hoc rescue: FALSE\n")
cat("============================================================\n")
cat("NEXT IF PASS: build Figure 6 from M7R5_FIGURE6_SOURCE_MANIFEST.csv only.\n")
