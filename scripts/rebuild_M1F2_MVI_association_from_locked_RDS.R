# Reconstruct only the M1F2 patient-pseudobulk MVI association output.
# This does NOT rerun CopyKAT, NMF, cross-patient clustering or signature discovery.
# It is a reconstruction from the historically fingerprinted M1F2 RDS and
# the byte-verified M1F2 top30-gene and metadata CSVs. It is NOT the missing
# original historical CSV and must be labelled as reconstructed.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop(paste(
    "Usage:",
    "Rscript --vanilla rebuild_M1F2_MVI_association_from_locked_RDS.R",
    "<M1F2_RDS> <top30_genes.csv> <metadata.csv> <output_dir>"
  ))
}

RDS_FILE <- args[[1]]
SIGNATURE_FILE <- args[[2]]
META_FILE <- args[[3]]
OUT_DIR <- args[[4]]

EXPECTED_R <- "4.5.2"
EXPECTED_EDGER <- "4.8.2"
EXPECTED_MATRIX <- "1.7-5"
EXPECTED_SEURATOBJECT <- "5.4.0"
EXPECTED_RDS_SIZE <- 1161824448
EXPECTED_RDS_SHA256 <- "033a0c1f9726d0569571023771eb225ecf89b3ea739021253cc3b5088e1164b4"
EXPECTED_SIGNATURE_SIZE <- 5946
EXPECTED_SIGNATURE_SHA256 <- "e3d6283688219aa041e53401b2b630066ca29e7d57670e6d89b5dc598f7f90b3"
EXPECTED_META_SIZE <- 363
EXPECTED_META_SHA256 <- "18e55bf401a2b4fa0b094f6613c99348d25b9bc93ab53572b4a2ac979b146aee"

sha256_windows <- function(path) {
  out <- system2(
    "certutil.exe",
    args = c("-hashfile", shQuote(normalizePath(path, winslash = "\\", mustWork = TRUE), type = "cmd"), "SHA256"),
    stdout = TRUE,
    stderr = TRUE
  )
  hits <- unlist(regmatches(out, gregexpr("[A-Fa-f0-9]{64}", out, perl = TRUE)))
  hits <- hits[nchar(hits) == 64L]
  if (length(hits) < 1L) stop("Could not parse SHA256 from certutil for: ", path)
  tolower(hits[[1]])
}

required_packages <- c("SeuratObject", "Matrix", "edgeR")
missing <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))

versions <- c(
  R = as.character(getRversion()),
  edgeR = as.character(utils::packageVersion("edgeR")),
  Matrix = as.character(utils::packageVersion("Matrix")),
  SeuratObject = as.character(utils::packageVersion("SeuratObject"))
)
expected_versions <- c(R = EXPECTED_R, edgeR = EXPECTED_EDGER, Matrix = EXPECTED_MATRIX, SeuratObject = EXPECTED_SEURATOBJECT)
if (!identical(unname(versions), unname(expected_versions))) {
  stop("Environment mismatch. Expected R/edgeR/Matrix/SeuratObject = ",
       paste(expected_versions, collapse = "/"), "; observed = ",
       paste(versions, collapse = "/"),
       ". Do not run this reconstruction in a different environment.")
}

for (p in c(RDS_FILE, SIGNATURE_FILE, META_FILE)) {
  if (!file.exists(p)) stop("Required input not found: ", p)
}

actual_sizes <- file.info(c(RDS_FILE, SIGNATURE_FILE, META_FILE))$size
expected_sizes <- c(EXPECTED_RDS_SIZE, EXPECTED_SIGNATURE_SIZE, EXPECTED_META_SIZE)
if (!identical(as.numeric(actual_sizes), as.numeric(expected_sizes))) {
  stop("Input size mismatch. Expected RDS/signature/metadata sizes: ",
       paste(expected_sizes, collapse = ","), "; observed: ", paste(actual_sizes, collapse = ","))
}

actual_hashes <- c(
  RDS = sha256_windows(RDS_FILE),
  signature = sha256_windows(SIGNATURE_FILE),
  metadata = sha256_windows(META_FILE)
)
expected_hashes <- c(
  RDS = EXPECTED_RDS_SHA256,
  signature = EXPECTED_SIGNATURE_SHA256,
  metadata = EXPECTED_META_SHA256
)
if (!identical(unname(actual_hashes), unname(expected_hashes))) {
  stop("Input SHA256 mismatch. Refusing to reconstruct from unverified inputs.")
}

if (dir.exists(OUT_DIR) && length(list.files(OUT_DIR, all.files = TRUE, no.. = TRUE)) > 0L) {
  stop("Output directory is not empty. Choose a new output directory; no files will be overwritten.")
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PATIENTS <- paste0("P", 1:5)
MVI <- c(P1 = "MVI+", P2 = "MVI+", P3 = "MVI+", P4 = "MVI-", P5 = "MVI-")

get_rna_layer <- function(sobj, layer_name) {
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    lays <- SeuratObject::Layers(sobj[["RNA"]], search = paste0("^", layer_name, "$"))
    if (length(lays) == 0L) {
      lays <- SeuratObject::Layers(sobj[["RNA"]], search = paste0("^", layer_name))
    }
    if (length(lays) < 1L) stop("RNA layer not found: ", layer_name)
    SeuratObject::LayerData(sobj, assay = "RNA", layer = lays[[1]])
  } else {
    SeuratObject::GetAssayData(sobj, assay = "RNA", slot = layer_name)
  }
}

pairwise_auc <- function(pos, neg) {
  comp <- outer(pos, neg, FUN = function(a, b) ifelse(a > b, 1, ifelse(a == b, 0.5, 0)))
  mean(comp)
}

lopo_consistency <- function(scores, mvi) {
  full_delta <- mean(scores[mvi == "MVI+"]) - mean(scores[mvi == "MVI-"])
  full_sign <- sign(full_delta)
  if (full_sign == 0) return(0)
  keep_direction <- logical(0)
  for (i in seq_along(scores)) {
    s <- scores[-i]
    g <- mvi[-i]
    if (sum(g == "MVI+") < 1 || sum(g == "MVI-") < 1) next
    d <- mean(s[g == "MVI+"]) - mean(s[g == "MVI-"])
    keep_direction <- c(keep_direction, sign(d) == full_sign)
  }
  mean(keep_direction)
}

exact_permutation_p <- function(scores, mvi) {
  n <- length(scores)
  n_pos <- sum(mvi == "MVI+")
  obs <- mean(scores[mvi == "MVI+"]) - mean(scores[mvi == "MVI-"])
  combs <- combn(seq_len(n), n_pos)
  perm_delta <- apply(combs, 2, function(idx) mean(scores[idx]) - mean(scores[-idx]))
  mean(abs(perm_delta) >= abs(obs) - 1e-12)
}

message("Loading historically fingerprinted M1F2 RDS...")
obj <- readRDS(RDS_FILE)
if (!"RNA" %in% names(obj@assays)) stop("RNA assay missing from M1F2 RDS.")

if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts")
  if (length(count_layers) > 1L) {
    obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  }
}

if (!all(c("patient_id", "MVI") %in% colnames(obj@meta.data))) {
  stop("M1F2 RDS does not contain patient_id and MVI metadata.")
}
obj$patient_id <- factor(as.character(obj$patient_id), levels = PATIENTS)
if (anyNA(obj$patient_id)) stop("Unexpected patient IDs in M1F2 RDS.")

counts <- get_rna_layer(obj, "counts")
patient_factor <- factor(as.character(obj$patient_id), levels = PATIENTS)
pb_design <- Matrix::sparse.model.matrix(~ 0 + patient_factor)
colnames(pb_design) <- PATIENTS
pb_counts <- counts %*% pb_design

y <- edgeR::DGEList(counts = round(pb_counts))
keep_pb <- edgeR::filterByExpr(y, min.count = 5)
y <- y[keep_pb, , keep.lib.sizes = FALSE]
y <- edgeR::normLibSizes(y)
logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)

metaprograms <- utils::read.csv(SIGNATURE_FILE, stringsAsFactors = FALSE, check.names = FALSE)
metaprogram_meta <- utils::read.csv(META_FILE, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("metaprogram", "rank", "gene") %in% names(metaprograms))) stop("Signature CSV schema mismatch.")
if (!all(c("metaprogram", "n_source_patients", "source_patients") %in% names(metaprogram_meta))) stop("Metadata CSV schema mismatch.")
if (!identical(sort(unique(metaprograms$metaprogram)), sort(unique(metaprogram_meta$metaprogram)))) stop("Signature/metadata RMP sets differ.")

patient_mp_rows <- list()
association_rows <- list()
for (i in seq_len(nrow(metaprogram_meta))) {
  mp <- metaprogram_meta$metaprogram[[i]]
  genes <- metaprograms$gene[metaprograms$metaprogram == mp]
  genes <- intersect(genes, rownames(logcpm))
  if (length(genes) < 8L) warning(mp, " has fewer than 8 genes in pseudobulk matrix.")
  X <- logcpm[genes, PATIENTS, drop = FALSE]
  Z <- t(scale(t(X), center = TRUE, scale = TRUE))
  Z[!is.finite(Z)] <- 0
  score <- colMeans(Z, na.rm = TRUE)
  meta_row <- metaprogram_meta[metaprogram_meta$metaprogram == mp, , drop = FALSE]

  patient_mp_rows[[i]] <- data.frame(
    metaprogram = mp,
    patient_id = PATIENTS,
    MVI = unname(MVI[PATIENTS]),
    pseudobulk_score = as.numeric(score[PATIENTS]),
    n_signature_genes_scored = length(genes),
    n_source_patients = meta_row$n_source_patients,
    source_patients = meta_row$source_patients,
    stringsAsFactors = FALSE
  )

  pos <- score[unname(MVI[names(score)]) == "MVI+"]
  neg <- score[unname(MVI[names(score)]) == "MVI-"]
  delta <- mean(pos) - mean(neg)
  association_rows[[i]] <- data.frame(
    metaprogram = mp,
    n_source_patients = meta_row$n_source_patients,
    source_patients = meta_row$source_patients,
    mean_score_MVI_pos = mean(pos),
    mean_score_MVI_neg = mean(neg),
    delta_score = delta,
    pairwise_AUC = pairwise_auc(pos, neg),
    LOPO_direction_consistency = lopo_consistency(score, unname(MVI[names(score)])),
    exact_permutation_p = exact_permutation_p(score, unname(MVI[names(score)])),
    stringsAsFactors = FALSE
  )
}

patient_mp <- do.call(rbind, patient_mp_rows)
mp_assoc <- do.call(rbind, association_rows)
mp_assoc$direction <- ifelse(mp_assoc$delta_score > 0, "MVI_high", ifelse(mp_assoc$delta_score < 0, "MVI_low", "neutral"))
mp_assoc$priority_tier <- "Tier_3_exploratory"
mp_assoc$priority_tier[
  mp_assoc$n_source_patients >= 2 &
    mp_assoc$LOPO_direction_consistency >= 0.80 &
    (mp_assoc$pairwise_AUC >= 0.833 | mp_assoc$pairwise_AUC <= 0.167) &
    abs(mp_assoc$delta_score) >= 0.30
] <- "Tier_2_recurrent_candidate"
mp_assoc$priority_tier[
  mp_assoc$n_source_patients >= 3 &
    mp_assoc$LOPO_direction_consistency == 1 &
    (mp_assoc$pairwise_AUC == 1 | mp_assoc$pairwise_AUC == 0) &
    abs(mp_assoc$delta_score) >= 0.50
] <- "Tier_1_high_priority_recurrent"

tier_order <- c("Tier_1_high_priority_recurrent", "Tier_2_recurrent_candidate", "Tier_3_exploratory")
mp_assoc <- mp_assoc[order(factor(mp_assoc$priority_tier, levels = tier_order), -abs(mp_assoc$delta_score), -mp_assoc$n_source_patients), , drop = FALSE]

utils::write.csv(patient_mp, file.path(OUT_DIR, "M1F2_patient_recurrent_metaprogram_scores_RECONSTRUCTED_NOT_HISTORICAL.csv"), row.names = FALSE, na = "")
utils::write.csv(mp_assoc, file.path(OUT_DIR, "M1F2_recurrent_metaprogram_MVI_association_RECONSTRUCTED_NOT_HISTORICAL.csv"), row.names = FALSE, na = "")

manifest <- data.frame(
  artifact = c("M1F2_RDS", "M1F2_top30_signature", "M1F2_metadata"),
  path = c(normalizePath(RDS_FILE, winslash = "/"), normalizePath(SIGNATURE_FILE, winslash = "/"), normalizePath(META_FILE, winslash = "/")),
  size_bytes = as.numeric(actual_sizes),
  sha256 = unname(actual_hashes),
  stringsAsFactors = FALSE
)
utils::write.csv(manifest, file.path(OUT_DIR, "RECONSTRUCTION_INPUT_SHA256.csv"), row.names = FALSE)

report <- c(
  "M1F2 MVI association post-hoc reconstruction",
  paste0("Completed: ", Sys.time()),
  "Status: RECONSTRUCTED_NOT_HISTORICAL_OUTPUT",
  "No CopyKAT, NMF, clustering, signature discovery or M3B analysis was rerun.",
  "Method: exact patient-pseudobulk scoring and association block from executed 08b source.",
  paste0("R: ", versions[["R"]]),
  paste0("edgeR: ", versions[["edgeR"]]),
  paste0("Matrix: ", versions[["Matrix"]]),
  paste0("SeuratObject: ", versions[["SeuratObject"]]),
  paste0("RMPs: ", nrow(metaprogram_meta)),
  paste0("Tier-1 count: ", sum(mp_assoc$priority_tier == "Tier_1_high_priority_recurrent")),
  paste0("Tier-2 count: ", sum(mp_assoc$priority_tier == "Tier_2_recurrent_candidate")),
  "Compare Tier-1/Tier-2 counts with the historical M1F2_REPORT.txt (expected 0/0).",
  "Do not replace a subsequently recovered historical CSV with these reconstructed outputs."
)
writeLines(report, file.path(OUT_DIR, "RECONSTRUCTION_REPORT.txt"))

message("Reconstruction complete. Output: ", OUT_DIR)
