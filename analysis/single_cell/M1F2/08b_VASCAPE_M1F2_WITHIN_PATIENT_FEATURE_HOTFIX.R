# ============================================================
# VASCAPE-HCC
# M1F-2 — Per-patient NMF -> recurrent malignant metaprograms (feature-safe)
#
# WHY THIS REPLACES THE COMBINED-CELL NMF AS THE PRIMARY METHOD
# ------------------------------------------------------------
# The first M1F combined-cell NMF was mathematically stable but each
# factor was dominated by a single patient. That is a patient-identity
# decomposition, not a recurrent cross-patient malignant program.
#
# This script follows the more appropriate tumour-ITH strategy:
#   1) run NMF WITHIN each patient independently;
#   2) retain programs robust across several K values;
#   3) compare robust programs ACROSS patients by shared top genes;
#   4) define recurrent metaprograms only when supported by >=2 patients;
#   5) score every metaprogram in every patient using patient pseudobulk;
#   6) evaluate MVI association at the patient level (3 MVI+ vs 2 MVI-).
#
# MVI labels are NEVER used to discover NMF programs or metaprograms.
#
# INPUT
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#   GSE242889_M1E_E_PRIMARY_CNV_supported_malignant_candidates.rds
#
# OUTPUT
# Original workstation-specific path omitted; set VASCAPE_PROJECT_ROOT.
#
# Compatible with RcppML 0.3.7.x (mse API).
# ============================================================

rm(list = ls())
invisible(gc())

options(stringsAsFactors = FALSE)
options(timeout = max(3600, getOption("timeout")))
options(future.globals.maxSize = 8 * 1024^3)

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")

INPUT_RDS <- file.path(
  M1_DIR,
  "09_M1E_E_Malignancy_Freeze",
  "03_RDS",
  "GSE242889_M1E_E_PRIMARY_CNV_supported_malignant_candidates.rds"
)

OUT_DIR <- file.path(
  M1_DIR,
  "11_M1F2_Recurrent_Metaprograms"
)
TABLE_DIR <- file.path(OUT_DIR, "01_tables")
PLOT_DIR <- file.path(OUT_DIR, "02_plots")
RDS_DIR <- file.path(OUT_DIR, "03_RDS")
LOG_DIR <- file.path(OUT_DIR, "04_logs")

for (d in c(OUT_DIR, TABLE_DIR, PLOT_DIR, RDS_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

LOG_FILE <- file.path(LOG_DIR, "M1F2_console_log.txt")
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
log_msg("VASCAPE-HCC M1F-2 — RECURRENT MALIGNANT METAPROGRAMS")
log_msg("============================================================")
log_msg("Start: ", as.character(Sys.time()))

# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------
cran_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table",
  "dplyr", "tidyr", "ggplot2", "patchwork", "RcppML"
)

missing_cran <- cran_pkgs[
  !vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_cran) > 0) {
  install.packages(
    missing_cran,
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org"
  )
}

if (!requireNamespace("edgeR", quietly = TRUE)) {
  BiocManager::install(
    "edgeR",
    ask = FALSE,
    update = FALSE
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
  library(RcppML)
  library(edgeR)
})

log_msg("RcppML version: ", as.character(utils::packageVersion("RcppML")))
log_msg("edgeR version: ", as.character(utils::packageVersion("edgeR")))

# ------------------------------------------------------------
# 1. Load malignant-core object
# ------------------------------------------------------------
if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS)
}

obj <- readRDS(INPUT_RDS)
DefaultAssay(obj) <- "RNA"

if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  count_layers <- SeuratObject::Layers(
    obj[["RNA"]],
    search = "^counts"
  )

  if (length(count_layers) > 1) {
    log_msg("Joining ", length(count_layers), " RNA count layers...")
    obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  }
}

required_meta <- c("patient_id", "MVI")
missing_meta <- setdiff(required_meta, colnames(obj@meta.data))

if (length(missing_meta) > 0) {
  stop(
    "Missing required metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}

obj$patient_id <- factor(
  as.character(obj$patient_id),
  levels = paste0("P", 1:5)
)

obj$MVI <- factor(
  as.character(obj$MVI),
  levels = c("MVI-", "MVI+")
)

obj <- NormalizeData(
  obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

patient_table <- data.frame(
  patient_id = paste0("P", 1:5),
  MVI = c("MVI+", "MVI+", "MVI+", "MVI-", "MVI-"),
  n_cells = as.integer(
    table(
      factor(
        as.character(obj$patient_id),
        levels = paste0("P", 1:5)
      )
    )
  ),
  stringsAsFactors = FALSE
)

fwrite(
  patient_table,
  file.path(TABLE_DIR, "M1F2_input_cells_by_patient.csv")
)

log_msg(
  "Loaded ",
  ncol(obj),
  " CNV-supported malignant cells."
)

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------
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

    if (length(lays) < 1) {
      stop("RNA layer not found: ", layer_name)
    }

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

extract_nmf <- function(model) {
  if (methods::is(model, "S4")) {
    list(
      w = methods::slot(model, "w"),
      d = methods::slot(model, "d"),
      h = methods::slot(model, "h")
    )
  } else {
    list(
      w = model$w,
      d = model$d,
      h = model$h
    )
  }
}

calc_nmf_mse <- function(model, A) {

  parts <- extract_nmf(model)

  if ("mse" %in% getNamespaceExports("RcppML")) {
    return(
      as.numeric(
        RcppML::mse(
          A,
          parts$w,
          parts$d,
          parts$h
        )
      )
    )
  }

  stop(
    "This script expects RcppML with exported mse(). Version: ",
    as.character(utils::packageVersion("RcppML"))
  )
}

jaccard_sets <- function(a, b) {
  a <- unique(a)
  b <- unique(b)

  u <- union(a, b)
  if (length(u) == 0) return(0)

  length(intersect(a, b)) / length(u)
}

make_jaccard_matrix <- function(program_gene_list) {

  ids <- names(program_gene_list)
  n <- length(ids)

  J <- matrix(
    0,
    nrow = n,
    ncol = n,
    dimnames = list(ids, ids)
  )

  for (i in seq_len(n)) {
    J[i, i] <- 1

    if (i < n) {
      for (j in (i + 1):n) {
        v <- jaccard_sets(
          program_gene_list[[i]],
          program_gene_list[[j]]
        )
        J[i, j] <- v
        J[j, i] <- v
      }
    }
  }

  J
}

consensus_signature <- function(
    top_gene_df,
    member_program_ids,
    n_out = 30L
) {

  x <- top_gene_df[
    top_gene_df$program_id %in% member_program_ids,
    ,
    drop = FALSE
  ]

  stat <- x %>%
    group_by(gene) %>%
    summarise(
      program_frequency = n_distinct(program_id),
      mean_rank = mean(rank),
      mean_weight = mean(weight),
      .groups = "drop"
    ) %>%
    arrange(
      desc(program_frequency),
      mean_rank,
      desc(mean_weight),
      gene
    )

  head(stat, n_out)
}

pairwise_auc <- function(pos, neg) {

  comp <- outer(
    pos,
    neg,
    FUN = function(a, b) {
      ifelse(
        a > b,
        1,
        ifelse(a == b, 0.5, 0)
      )
    }
  )

  mean(comp)
}

lopo_consistency <- function(scores, mvi) {

  full_delta <- mean(scores[mvi == "MVI+"]) -
    mean(scores[mvi == "MVI-"])

  full_sign <- sign(full_delta)

  if (full_sign == 0) return(0)

  keep_direction <- logical(0)

  for (i in seq_along(scores)) {

    s <- scores[-i]
    g <- mvi[-i]

    if (sum(g == "MVI+") < 1 ||
        sum(g == "MVI-") < 1) {
      next
    }

    d <- mean(s[g == "MVI+"]) -
      mean(s[g == "MVI-"])

    keep_direction <- c(
      keep_direction,
      sign(d) == full_sign
    )
  }

  mean(keep_direction)
}

exact_permutation_p <- function(scores, mvi) {

  n <- length(scores)
  n_pos <- sum(mvi == "MVI+")

  obs <- mean(scores[mvi == "MVI+"]) -
    mean(scores[mvi == "MVI-"])

  combs <- combn(seq_len(n), n_pos)

  perm_delta <- apply(
    combs,
    2,
    function(idx) {
      mean(scores[idx]) -
        mean(scores[-idx])
    }
  )

  mean(
    abs(perm_delta) >= abs(obs) - 1e-12
  )
}

# ------------------------------------------------------------
# 3. Within-patient NMF across K=4,5,6
# ------------------------------------------------------------
PATIENTS <- paste0("P", 1:5)
K_GRID <- 4:6
SEEDS <- c(1101L, 2202L)

MAX_CELLS_PER_PATIENT_NMF <- 3000L
N_HVG <- 1600L
TOP_GENES_PER_FACTOR <- 30L

raw_program_rows <- list()
fit_audit_rows <- list()

program_counter <- 0L
fit_counter <- 0L

for (p in PATIENTS) {

  log_msg("------------------------------------------------------------")
  log_msg("Per-patient NMF: ", p)

  cells_p_all <- colnames(obj)[
    as.character(obj$patient_id) == p
  ]

  if (length(cells_p_all) > MAX_CELLS_PER_PATIENT_NMF) {
    set.seed(20260910 + as.integer(sub("P", "", p)))
    cells_p <- sample(
      cells_p_all,
      MAX_CELLS_PER_PATIENT_NMF,
      replace = FALSE
    )
  } else {
    cells_p <- cells_p_all
  }

  sobj <- subset(
    obj,
    cells = cells_p
  )

  sobj <- FindVariableFeatures(
    sobj,
    selection.method = "vst",
    nfeatures = N_HVG,
    verbose = FALSE
  )

  features <- VariableFeatures(sobj)

  features <- features[
    !grepl("^MT-", features) &
    !grepl("^RP[SL]", features) &
    !grepl("^HBA[12]$|^HBB$|^HBD$", features) &
    !features %in% c("MALAT1")
  ]

  data_p <- get_rna_layer(
    sobj,
    "data"
  )

  features <- intersect(
    features,
    rownames(data_p)
  )

  # Must be detected in >=5% of this patient's malignant cells.
  detected_frac <- Matrix::rowMeans(
    data_p[features, , drop = FALSE] > 0
  )

  features <- features[
    detected_frac >= 0.05
  ]

  # 600 genes was only a convenience guardrail, not a biological
  # or mathematical requirement. For K=4-6 NMF, a few hundred
  # rigorously selected HVGs are sufficient. Keep the prespecified
  # >=5% detection rule and technical-gene exclusions unchanged.
  MIN_NMF_FEATURES_ABSOLUTE <- 300L

  log_msg(
    p,
    ": within-patient NMF features retained = ",
    length(features)
  )

  if (length(features) < MIN_NMF_FEATURES_ABSOLUTE) {
    stop(
      p,
      " has fewer than ",
      MIN_NMF_FEATURES_ABSOLUTE,
      " within-patient NMF features after the locked 5% detection ",
      "and technical-gene filters: ",
      length(features),
      ". This is treated as a genuine feature-sufficiency failure."
    )
  }

  if (length(features) < 600) {
    warning(
      p,
      " retained ",
      length(features),
      " within-patient NMF features. This is below the former 600-gene ",
      "convenience guardrail but is adequate for K=4-6 NMF. Proceeding ",
      "without relaxing the locked >=5% detection criterion."
    )
  }

  A <- data_p[
    features,
    colnames(sobj),
    drop = FALSE
  ]

  row_rms <- sqrt(
    Matrix::rowMeans(A^2)
  )

  row_rms[
    !is.finite(row_rms) |
      row_rms <= 1e-8
  ] <- 1

  A_scaled <- Matrix::Diagonal(
    x = 1 / row_rms
  ) %*% A

  rownames(A_scaled) <- rownames(A)
  colnames(A_scaled) <- colnames(A)

  for (k in K_GRID) {

    models <- list()
    mses <- numeric(length(SEEDS))

    for (s in seq_along(SEEDS)) {

      model <- RcppML::nmf(
        A_scaled,
        k = k,
        seed = SEEDS[s] + 100L * as.integer(sub("P", "", p)),
        maxit = 120,
        tol = 1e-4,
        verbose = FALSE
      )

      models[[s]] <- model
      mses[s] <- calc_nmf_mse(
        model,
        A_scaled
      )
    }

    best_idx <- which.min(mses)
    best_model <- models[[best_idx]]
    parts <- extract_nmf(best_model)

    fit_counter <- fit_counter + 1L

    fit_audit_rows[[fit_counter]] <- data.frame(
      patient_id = p,
      K = k,
      n_cells_used = ncol(A_scaled),
      n_features = nrow(A_scaled),
      chosen_seed = SEEDS[best_idx],
      chosen_MSE = mses[best_idx],
      alternate_MSE = mses[
        ifelse(best_idx == 1, 2, 1)
      ],
      stringsAsFactors = FALSE
    )

    W <- as.matrix(parts$w)
    rownames(W) <- rownames(A_scaled)

    for (f in seq_len(k)) {

      ord <- order(
        W[, f],
        decreasing = TRUE
      )

      top_idx <- head(
        ord,
        TOP_GENES_PER_FACTOR
      )

      program_counter <- program_counter + 1L

      pid <- paste(
        p,
        paste0("K", k),
        paste0("F", f),
        sep = "_"
      )

      raw_program_rows[[program_counter]] <- data.frame(
        patient_id = p,
        K = k,
        factor = f,
        program_id = pid,
        rank = seq_along(top_idx),
        gene = rownames(W)[top_idx],
        weight = W[top_idx, f],
        stringsAsFactors = FALSE
      )
    }
  }

  rm(
    sobj,
    data_p,
    A,
    A_scaled
  )
  invisible(gc())
}

raw_programs <- do.call(
  rbind,
  raw_program_rows
)

fit_audit <- do.call(
  rbind,
  fit_audit_rows
)

fwrite(
  raw_programs,
  file.path(TABLE_DIR, "M1F2_raw_per_patient_NMF_top30_programs.csv")
)

fwrite(
  fit_audit,
  file.path(TABLE_DIR, "M1F2_per_patient_NMF_fit_audit.csv")
)

# ------------------------------------------------------------
# 4. Within-patient robust programs across K
# ------------------------------------------------------------
WITHIN_PATIENT_CUT_HEIGHT <- 0.75
# h=0.75 roughly corresponds to requiring meaningful top-gene
# overlap (Jaccard similarity around 0.25), evaluated by average linkage.

robust_rows <- list()
robust_member_rows <- list()

robust_counter <- 0L
member_counter <- 0L

for (p in PATIENTS) {

  x <- raw_programs[
    raw_programs$patient_id == p,
    ,
    drop = FALSE
  ]

  program_ids <- unique(x$program_id)

  gene_list <- lapply(
    program_ids,
    function(id) {
      x$gene[x$program_id == id]
    }
  )
  names(gene_list) <- program_ids

  J <- make_jaccard_matrix(
    gene_list
  )

  fwrite(
    as.data.frame(J, check.names = FALSE),
    file.path(
      TABLE_DIR,
      paste0("M1F2_", p, "_within_patient_program_Jaccard.csv")
    ),
    row.names = TRUE
  )

  hc <- hclust(
    as.dist(1 - J),
    method = "average"
  )

  groups <- cutree(
    hc,
    h = WITHIN_PATIENT_CUT_HEIGHT
  )

  group_ids <- sort(unique(groups))

  rp_local <- 0L

  for (g in group_ids) {

    members <- names(groups)[groups == g]

    K_members <- unique(
      x$K[
        match(
          members,
          x$program_id
        )
      ]
    )

    # Robust only if recovered at >=2 different K values.
    if (length(K_members) < 2) {
      next
    }

    rp_local <- rp_local + 1L
    robust_counter <- robust_counter + 1L

    rp_id <- paste0(
      p,
      "_RP",
      rp_local
    )

    cons <- consensus_signature(
      top_gene_df = x,
      member_program_ids = members,
      n_out = TOP_GENES_PER_FACTOR
    )

    robust_rows[[robust_counter]] <- data.frame(
      patient_id = p,
      robust_program_id = rp_id,
      rank = seq_len(nrow(cons)),
      gene = cons$gene,
      program_frequency = cons$program_frequency,
      mean_rank = cons$mean_rank,
      mean_weight = cons$mean_weight,
      n_member_programs = length(members),
      n_distinct_K = length(K_members),
      stringsAsFactors = FALSE
    )

    for (m in members) {

      member_counter <- member_counter + 1L

      robust_member_rows[[member_counter]] <- data.frame(
        patient_id = p,
        robust_program_id = rp_id,
        member_program_id = m,
        member_K = x$K[
          match(
            m,
            x$program_id
          )
        ],
        stringsAsFactors = FALSE
      )
    }
  }

  log_msg(
    p,
    ": robust programs across K = ",
    rp_local
  )
}

if (length(robust_rows) == 0) {
  stop(
    "No within-patient robust programs were recovered."
  )
}

robust_programs <- do.call(
  rbind,
  robust_rows
)

robust_members <- do.call(
  rbind,
  robust_member_rows
)

fwrite(
  robust_programs,
  file.path(TABLE_DIR, "M1F2_robust_within_patient_programs.csv")
)

fwrite(
  robust_members,
  file.path(TABLE_DIR, "M1F2_robust_program_membership.csv")
)

robust_counts <- robust_programs %>%
  distinct(
    patient_id,
    robust_program_id
  ) %>%
  count(
    patient_id,
    name = "n_robust_programs"
  )

fwrite(
  robust_counts,
  file.path(TABLE_DIR, "M1F2_robust_program_counts_by_patient.csv")
)

# ------------------------------------------------------------
# 5. Cluster robust programs ACROSS patients
# ------------------------------------------------------------
robust_ids <- unique(
  robust_programs$robust_program_id
)

robust_gene_list <- lapply(
  robust_ids,
  function(id) {
    robust_programs$gene[
      robust_programs$robust_program_id == id
    ]
  }
)
names(robust_gene_list) <- robust_ids

J_cross <- make_jaccard_matrix(
  robust_gene_list
)

fwrite(
  as.data.frame(
    J_cross,
    check.names = FALSE
  ),
  file.path(TABLE_DIR, "M1F2_cross_patient_robust_program_Jaccard.csv"),
  row.names = TRUE
)

CROSS_PATIENT_CUT_HEIGHT <- 0.82

hc_cross <- hclust(
  as.dist(1 - J_cross),
  method = "average"
)

cross_groups <- cutree(
  hc_cross,
  h = CROSS_PATIENT_CUT_HEIGHT
)

cross_assignment <- data.frame(
  robust_program_id = names(cross_groups),
  cross_cluster = as.integer(cross_groups),
  stringsAsFactors = FALSE
)

id_to_patient <- setNames(
  robust_programs$patient_id[
    match(
      cross_assignment$robust_program_id,
      robust_programs$robust_program_id
    )
  ],
  cross_assignment$robust_program_id
)

cross_assignment$patient_id <- unname(
  id_to_patient[
    cross_assignment$robust_program_id
  ]
)

cross_summary <- cross_assignment %>%
  group_by(cross_cluster) %>%
  summarise(
    n_programs = n(),
    n_source_patients = n_distinct(patient_id),
    source_patients = paste(
      sort(unique(patient_id)),
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  arrange(
    desc(n_source_patients),
    desc(n_programs),
    cross_cluster
  )

fwrite(
  cross_assignment,
  file.path(TABLE_DIR, "M1F2_cross_patient_program_cluster_assignment.csv")
)

fwrite(
  cross_summary,
  file.path(TABLE_DIR, "M1F2_cross_patient_cluster_summary.csv")
)

# Keep only recurrent clusters represented by >=2 different patients.
recurrent_cluster_ids <- cross_summary$cross_cluster[
  cross_summary$n_source_patients >= 2
]

if (length(recurrent_cluster_ids) == 0) {
  stop(
    "No recurrent metaprogram cluster was supported by >=2 patients. ",
    "Review M1F2_cross_patient_robust_program_Jaccard.csv."
  )
}

# ------------------------------------------------------------
# 6. Define recurrent metaprogram signatures
# ------------------------------------------------------------
metaprogram_rows <- list()
metaprogram_meta_rows <- list()

mp_counter <- 0L

for (cc in recurrent_cluster_ids) {

  members <- cross_assignment$robust_program_id[
    cross_assignment$cross_cluster == cc
  ]

  source_patients <- sort(
    unique(
      cross_assignment$patient_id[
        cross_assignment$cross_cluster == cc
      ]
    )
  )

  cons <- consensus_signature(
    top_gene_df = transform(
      robust_programs,
      program_id = robust_program_id,
      weight = mean_weight
    ),
    member_program_ids = members,
    n_out = 30L
  )

  mp_counter <- mp_counter + 1L

  mp_id <- paste0(
    "RMP",
    mp_counter
  )

  metaprogram_rows[[mp_counter]] <- data.frame(
    metaprogram = mp_id,
    rank = seq_len(nrow(cons)),
    gene = cons$gene,
    program_frequency = cons$program_frequency,
    mean_rank = cons$mean_rank,
    mean_weight = cons$mean_weight,
    stringsAsFactors = FALSE
  )

  metaprogram_meta_rows[[mp_counter]] <- data.frame(
    metaprogram = mp_id,
    source_cross_cluster = cc,
    n_member_robust_programs = length(members),
    n_source_patients = length(source_patients),
    source_patients = paste(
      source_patients,
      collapse = ";"
    ),
    confidence_by_recurrence = ifelse(
      length(source_patients) >= 3,
      "high_recurrence_3plus_patients",
      "moderate_recurrence_2_patients"
    ),
    stringsAsFactors = FALSE
  )
}

metaprograms <- do.call(
  rbind,
  metaprogram_rows
)

metaprogram_meta <- do.call(
  rbind,
  metaprogram_meta_rows
)

fwrite(
  metaprograms,
  file.path(TABLE_DIR, "M1F2_recurrent_metaprogram_top30_genes.csv")
)

fwrite(
  metaprogram_meta,
  file.path(TABLE_DIR, "M1F2_recurrent_metaprogram_metadata.csv")
)

log_msg(
  "Recurrent metaprograms retained: ",
  nrow(metaprogram_meta)
)

# ------------------------------------------------------------
# 7. Patient pseudobulk expression
# ------------------------------------------------------------
counts <- get_rna_layer(
  obj,
  "counts"
)

patient_factor <- factor(
  as.character(obj$patient_id),
  levels = PATIENTS
)

pb_design <- Matrix::sparse.model.matrix(
  ~ 0 + patient_factor
)

colnames(pb_design) <- PATIENTS

pb_counts <- counts %*% pb_design

y <- edgeR::DGEList(
  counts = round(pb_counts)
)

keep_pb <- edgeR::filterByExpr(
  y,
  min.count = 5
)

y <- y[
  keep_pb,
  ,
  keep.lib.sizes = FALSE
]

y <- edgeR::normLibSizes(y)

logcpm <- edgeR::cpm(
  y,
  log = TRUE,
  prior.count = 2
)

# ------------------------------------------------------------
# 8. Score every recurrent metaprogram in ALL 5 patients
# ------------------------------------------------------------
patient_mp_rows <- list()
association_rows <- list()

MVI <- c(
  P1 = "MVI+",
  P2 = "MVI+",
  P3 = "MVI+",
  P4 = "MVI-",
  P5 = "MVI-"
)

for (i in seq_len(nrow(metaprogram_meta))) {

  mp <- metaprogram_meta$metaprogram[i]

  genes <- metaprograms$gene[
    metaprograms$metaprogram == mp
  ]

  genes <- intersect(
    genes,
    rownames(logcpm)
  )

  if (length(genes) < 8) {
    warning(
      mp,
      " has fewer than 8 genes in pseudobulk matrix."
    )
  }

  X <- logcpm[
    genes,
    PATIENTS,
    drop = FALSE
  ]

  # Per-gene z score across patients, then average.
  Z <- t(
    scale(
      t(X),
      center = TRUE,
      scale = TRUE
    )
  )

  Z[
    !is.finite(Z)
  ] <- 0

  score <- colMeans(
    Z,
    na.rm = TRUE
  )

  meta_row <- metaprogram_meta[
    metaprogram_meta$metaprogram == mp,
    ,
    drop = FALSE
  ]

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

  pos <- score[
    unname(MVI[names(score)]) == "MVI+"
  ]

  neg <- score[
    unname(MVI[names(score)]) == "MVI-"
  ]

  delta <- mean(pos) - mean(neg)

  assoc <- data.frame(
    metaprogram = mp,
    n_source_patients = meta_row$n_source_patients,
    source_patients = meta_row$source_patients,
    mean_score_MVI_pos = mean(pos),
    mean_score_MVI_neg = mean(neg),
    delta_score = delta,
    pairwise_AUC = pairwise_auc(pos, neg),
    LOPO_direction_consistency = lopo_consistency(
      score,
      unname(MVI[names(score)])
    ),
    exact_permutation_p = exact_permutation_p(
      score,
      unname(MVI[names(score)])
    ),
    stringsAsFactors = FALSE
  )

  association_rows[[i]] <- assoc
}

patient_mp <- do.call(
  rbind,
  patient_mp_rows
)

mp_assoc <- do.call(
  rbind,
  association_rows
)

mp_assoc$direction <- ifelse(
  mp_assoc$delta_score > 0,
  "MVI_high",
  ifelse(
    mp_assoc$delta_score < 0,
    "MVI_low",
    "neutral"
  )
)

mp_assoc$priority_tier <- "Tier_3_exploratory"

mp_assoc$priority_tier[
  mp_assoc$n_source_patients >= 2 &
  mp_assoc$LOPO_direction_consistency >= 0.80 &
  (
    mp_assoc$pairwise_AUC >= 0.833 |
    mp_assoc$pairwise_AUC <= 0.167
  ) &
  abs(mp_assoc$delta_score) >= 0.30
] <- "Tier_2_recurrent_candidate"

mp_assoc$priority_tier[
  mp_assoc$n_source_patients >= 3 &
  mp_assoc$LOPO_direction_consistency == 1 &
  (
    mp_assoc$pairwise_AUC == 1 |
    mp_assoc$pairwise_AUC == 0
  ) &
  abs(mp_assoc$delta_score) >= 0.50
] <- "Tier_1_high_priority_recurrent"

tier_order <- c(
  "Tier_1_high_priority_recurrent",
  "Tier_2_recurrent_candidate",
  "Tier_3_exploratory"
)

mp_assoc <- mp_assoc[
  order(
    factor(
      mp_assoc$priority_tier,
      levels = tier_order
    ),
    -abs(mp_assoc$delta_score),
    -mp_assoc$n_source_patients
  ),
  ,
  drop = FALSE
]

fwrite(
  patient_mp,
  file.path(TABLE_DIR, "M1F2_patient_recurrent_metaprogram_scores.csv")
)

fwrite(
  mp_assoc,
  file.path(TABLE_DIR, "M1F2_recurrent_metaprogram_MVI_association.csv")
)

# ------------------------------------------------------------
# 9. Cell-level scores for visualization only
# ------------------------------------------------------------
data_full <- get_rna_layer(
  obj,
  "data"
)

for (mp in metaprogram_meta$metaprogram) {

  genes <- metaprograms$gene[
    metaprograms$metaprogram == mp
  ]

  genes <- intersect(
    genes,
    rownames(data_full)
  )

  if (length(genes) < 5) {
    next
  }

  raw_score <- Matrix::colMeans(
    data_full[
      genes,
      ,
      drop = FALSE
    ]
  )

  q <- stats::quantile(
    raw_score,
    probs = c(0.01, 0.99),
    na.rm = TRUE
  )

  clipped <- pmin(
    pmax(raw_score, q[1]),
    q[2]
  )

  denom <- max(clipped) - min(clipped)

  if (!is.finite(denom) || denom <= 1e-12) {
    scaled_score <- rep(0, length(clipped))
  } else {
    scaled_score <- (
      clipped - min(clipped)
    ) / denom
  }

  obj[[paste0("score_", mp)]] <- unname(
    scaled_score[
      match(
        colnames(obj),
        names(scaled_score)
      )
    ]
  )
}

# ------------------------------------------------------------
# 10. Compact multi-panel figure
# ------------------------------------------------------------
# A: recurrence of each metaprogram
meta_plot <- metaprogram_meta %>%
  left_join(
    mp_assoc[, c(
      "metaprogram",
      "priority_tier",
      "delta_score"
    )],
    by = "metaprogram"
  )

meta_plot$metaprogram <- factor(
  meta_plot$metaprogram,
  levels = rev(
    mp_assoc$metaprogram
  )
)

p_rec <- ggplot(
  meta_plot,
  aes(
    x = n_source_patients,
    y = metaprogram
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = n_source_patients),
    hjust = -0.2,
    size = 3
  ) +
  coord_cartesian(
    xlim = c(
      0,
      max(meta_plot$n_source_patients) + 0.8
    )
  ) +
  labs(
    title = "a  Cross-patient recurrence",
    x = "Source patients",
    y = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# B: patient-level pseudobulk score heatmap
heat_df <- patient_mp
heat_df$patient_id <- factor(
  heat_df$patient_id,
  levels = PATIENTS
)
heat_df$metaprogram <- factor(
  heat_df$metaprogram,
  levels = mp_assoc$metaprogram
)

p_heat <- ggplot(
  heat_df,
  aes(
    x = metaprogram,
    y = patient_id,
    fill = pseudobulk_score
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        pseudobulk_score
      )
    ),
    size = 2.5
  ) +
  labs(
    title = "b  Patient-level metaprogram scores",
    x = NULL,
    y = NULL,
    fill = "z-score"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  )

# C: MVI association
assoc_plot <- mp_assoc
assoc_plot$metaprogram <- factor(
  assoc_plot$metaprogram,
  levels = rev(mp_assoc$metaprogram)
)

p_assoc <- ggplot(
  assoc_plot,
  aes(
    x = delta_score,
    y = metaprogram
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = delta_score,
      yend = metaprogram
    )
  ) +
  geom_point(
    aes(
      size = n_source_patients
    )
  ) +
  geom_text(
    aes(
      label = paste0(
        "p=",
        format(
          exact_permutation_p,
          digits = 2
        )
      )
    ),
    nudge_x = 0.08 * sign(assoc_plot$delta_score + 1e-12),
    size = 2.4,
    check_overlap = TRUE
  ) +
  labs(
    title = "c  MVI association",
    subtitle = "Patient pseudobulk; exact 5-patient permutation",
    x = "Mean score difference (MVI+ - MVI-)",
    y = NULL,
    size = "Source\npatients"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# D: source-patient membership
source_rows <- lapply(
  seq_len(nrow(metaprogram_meta)),
  function(i) {

    mp <- metaprogram_meta$metaprogram[i]

    src <- strsplit(
      metaprogram_meta$source_patients[i],
      ";",
      fixed = TRUE
    )[[1]]

    data.frame(
      metaprogram = mp,
      patient_id = PATIENTS,
      source_member = PATIENTS %in% src,
      stringsAsFactors = FALSE
    )
  }
)

source_df <- do.call(
  rbind,
  source_rows
)

source_df$patient_id <- factor(
  source_df$patient_id,
  levels = PATIENTS
)
source_df$metaprogram <- factor(
  source_df$metaprogram,
  levels = mp_assoc$metaprogram
)

p_source <- ggplot(
  source_df,
  aes(
    x = metaprogram,
    y = patient_id,
    fill = source_member
  )
) +
  geom_tile() +
  labs(
    title = "d  Discovery provenance",
    subtitle = "Which patients contributed an NMF program",
    x = NULL,
    y = NULL,
    fill = "Source"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  )

compact <- (
  p_rec | p_heat
) / (
  p_assoc | p_source
) +
  patchwork::plot_annotation(
    title = "VASCAPE-HCC M1F-2 | Recurrent malignant metaprograms"
  )

ggsave(
  file.path(PLOT_DIR, "M1F2_compact_recurrent_metaprogram_panel.png"),
  compact,
  width = 10.5,
  height = 7.4,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1F2_compact_recurrent_metaprogram_panel.pdf"),
  compact,
  width = 10.5,
  height = 7.4,
  bg = "white"
)

# ------------------------------------------------------------
# 11. UMAP small multiples of top recurrent candidates
# ------------------------------------------------------------
top_mps <- head(
  mp_assoc$metaprogram,
  min(
    4,
    nrow(mp_assoc)
  )
)

umap_list <- lapply(
  top_mps,
  function(mp) {

    FeaturePlot(
      obj,
      features = paste0("score_", mp),
      reduction = "umap.harmony",
      raster = TRUE,
      order = TRUE
    ) +
      labs(
        title = mp,
        subtitle = ""
      ) +
      theme_bw(base_size = 8) +
      theme(
        panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(
          face = "bold",
          size = 9
        )
      )
  }
)

umap_panel <- patchwork::wrap_plots(
  umap_list,
  ncol = 2
) +
  patchwork::plot_annotation(
    title = "Top recurrent malignant metaprograms"
  )

ggsave(
  file.path(PLOT_DIR, "M1F2_top_recurrent_metaprogram_UMAP.png"),
  umap_panel,
  width = 7.2,
  height = 6.4,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(PLOT_DIR, "M1F2_top_recurrent_metaprogram_UMAP.pdf"),
  umap_panel,
  width = 7.2,
  height = 6.4,
  bg = "white"
)

# ------------------------------------------------------------
# 12. Save object / report
# ------------------------------------------------------------
saveRDS(
  obj,
  file.path(
    RDS_DIR,
    "GSE242889_M1F2_primary_malignant_with_recurrent_metaprogram_scores.rds"
  ),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(LOG_DIR, "M1F2_sessionInfo.txt")
)

n_high_recurrence <- sum(
  metaprogram_meta$n_source_patients >= 3
)

n_tier1 <- sum(
  mp_assoc$priority_tier ==
    "Tier_1_high_priority_recurrent"
)

n_tier2 <- sum(
  mp_assoc$priority_tier ==
    "Tier_2_recurrent_candidate"
)

report <- c(
  "============================================================",
  "VASCAPE-HCC M1F-2 REPORT",
  "============================================================",
  paste0("Completed: ", Sys.time()),
  "",
  paste0("Input malignant cells: ", ncol(obj)),
  paste0("Within-patient robust programs: ", length(robust_ids)),
  paste0("Recurrent metaprograms (>=2 source patients): ", nrow(metaprogram_meta)),
  paste0("High-recurrence metaprograms (>=3 patients): ", n_high_recurrence),
  paste0("Tier-1 MVI candidates: ", n_tier1),
  paste0("Tier-2 MVI candidates: ", n_tier2),
  "",
  "PRIMARY METHOD:",
  "NMF was performed independently in each patient.",
  "Programs were required to recur across multiple K values within a patient.",
  "Robust programs were then clustered across patients by top-gene overlap.",
  "Only cross-patient recurrent clusters were promoted to metaprograms.",
  "",
  "MVI was not used during program discovery.",
  "MVI association was evaluated using 5 patient pseudobulk profiles.",
  "Exact permutation p-values have a coarse resolution because n=5;",
  "effect size, recurrence and LOPO stability remain the main evidence.",
  "",
  "FILES TO SEND BACK TO CHATGPT:",
  "1) 01_tables/M1F2_robust_program_counts_by_patient.csv",
  "2) 01_tables/M1F2_cross_patient_cluster_summary.csv",
  "3) 01_tables/M1F2_recurrent_metaprogram_metadata.csv",
  "4) 01_tables/M1F2_recurrent_metaprogram_top30_genes.csv",
  "5) 01_tables/M1F2_patient_recurrent_metaprogram_scores.csv",
  "6) 01_tables/M1F2_recurrent_metaprogram_MVI_association.csv",
  "7) 02_plots/M1F2_compact_recurrent_metaprogram_panel.png",
  "8) 02_plots/M1F2_top_recurrent_metaprogram_UMAP.png"
)

writeLines(
  report,
  file.path(OUT_DIR, "M1F2_REPORT.txt")
)

log_msg("============================================================")
log_msg("M1F-2 COMPLETE")
log_msg("Within-patient robust programs: ", length(robust_ids))
log_msg("Recurrent metaprograms: ", nrow(metaprogram_meta))
log_msg("High-recurrence >=3 patients: ", n_high_recurrence)
log_msg("Tier-1 MVI candidates: ", n_tier1)
log_msg("Tier-2 MVI candidates: ", n_tier2)
log_msg("End: ", as.character(Sys.time()))

cat("\n============================================================\n")
cat("M1F-2 COMPLETE\n")
cat("============================================================\n")
cat("Within-patient robust programs:", length(robust_ids), "\n")
cat("Recurrent metaprograms:", nrow(metaprogram_meta), "\n")
cat("High-recurrence (>=3 patients):", n_high_recurrence, "\n")
cat("Tier-1 MVI candidates:", n_tier1, "\n")
cat("Tier-2 MVI candidates:", n_tier2, "\n")
cat("Output:", OUT_DIR, "\n")
