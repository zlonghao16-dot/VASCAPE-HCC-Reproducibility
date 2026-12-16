# VASCAPE-HCC M8-1 | synthetic software smoke test
# This test uses no patient data and does not create or modify figures.

main <- function() {
  options(stringsAsFactors = FALSE)

  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(script_arg)) stop("Run with Rscript --vanilla so the test script path is known.")
  test_script <- normalizePath(sub("^--file=", "", script_arg[1]),
                               winslash = "/", mustWork = TRUE)
  test_dir <- dirname(test_script)

  find_repository_root <- function(start_dir) {
    current <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)
    repeat {
      if (all(file.exists(c(
        file.path(current, "analysis", "spatial_mre", "run_M3A_single_section_VRI_MRE.R"),
        file.path(current, "config", "signatures"),
        file.path(current, "docs", "release")
      )))) return(current)
      parent <- dirname(current)
      if (identical(parent, current)) break
      current <- parent
    }
    stop("Could not locate the VASCAPE repository root from the smoke-test script.")
  }

  repo_root <- find_repository_root(test_dir)
  mre_script <- file.path(repo_root, "analysis", "spatial_mre",
                          "run_M3A_single_section_VRI_MRE.R")
  required_packages <- c("Seurat", "SeuratObject", "Matrix", "data.table", "digest")
  missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                                 logical(1), quietly = TRUE)]
  if (length(missing_packages)) {
    stop("Missing package(s) required by the smoke test: ",
         paste(missing_packages, collapse = ", "))
  }

  fixture_root <- tempfile("vascape_mre_smoke_fixture_")
  dir.create(fixture_root, recursive = TRUE)
  on.exit(unlink(fixture_root, recursive = TRUE, force = TRUE), add = TRUE)

  # The 58 synthetic genes are intentionally artificial. These lists only test
  # the software contract (25/25 Full50, 13/13 EC-core), not biological content.
  genes <- paste0("G", sprintf("%03d", seq_len(58L)))
  full50 <- data.frame(
    gene = c(genes[1:25], genes[26:50]),
    VRI_arm = c(rep("TEC", 25L), rep("HOME", 25L)),
    stringsAsFactors = FALSE
  )
  ec_core <- data.frame(
    gene = c(genes[1:13], genes[c(26:30, 51:58)]),
    VRI_arm = c(rep("TEC", 13L), rep("HOME", 13L)),
    stringsAsFactors = FALSE
  )
  reference <- data.frame(
    gene = genes,
    pooled_mean_log_normalized_expression = seq(0.10, 0.67, length.out = 58L),
    applied_sd_for_z_scaling = seq(0.70, 1.40, length.out = 58L),
    stringsAsFactors = FALSE
  )

  counts <- outer(seq_len(58L), seq_len(24L), function(i, j) ((i * 13L + j * 7L) %% 97L) + 1L)
  storage.mode(counts) <- "integer"
  rownames(counts) <- genes
  colnames(counts) <- paste0("SMOKE_SPOT_", sprintf("%03d", seq_len(ncol(counts))))

  object_raw <- Seurat::CreateSeuratObject(counts = counts, assay = "Spatial",
                                           project = "VASCAPE_MRE_SYNTHETIC_SMOKE")
  object_normalized <- Seurat::NormalizeData(object_raw, assay = "Spatial",
                                             normalization.method = "LogNormalize",
                                             scale.factor = 10000, verbose = FALSE)

  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    data_layers <- SeuratObject::Layers(object_normalized[["Spatial"]], search = "^data$")
    if (length(data_layers) != 1L) stop("Synthetic fixture did not produce exactly one normalized data layer.")
    expr <- SeuratObject::LayerData(object_normalized, assay = "Spatial", layer = data_layers[1])
  } else {
    expr <- SeuratObject::GetAssayData(object_normalized, assay = "Spatial", slot = "data")
  }

  z <- sweep(as.matrix(expr[genes, , drop = FALSE]), 1,
             reference$pooled_mean_log_normalized_expression, "-")
  z <- sweep(z, 1, reference$applied_sd_for_z_scaling, "/")
  score_arm <- function(gene_set) colMeans(z[gene_set, , drop = FALSE])
  object_raw$VRI_full50 <- unname(score_arm(full50$gene[full50$VRI_arm == "TEC"]) -
                                    score_arm(full50$gene[full50$VRI_arm == "HOME"]))
  object_raw$VRI_EC_core <- unname(score_arm(ec_core$gene[ec_core$VRI_arm == "TEC"]) -
                                     score_arm(ec_core$gene[ec_core$VRI_arm == "HOME"]))

  rds_file <- file.path(fixture_root, "synthetic_Tumor1_with_VRI.rds")
  reference_file <- file.path(fixture_root, "synthetic_scaling_reference.csv")
  full50_file <- file.path(fixture_root, "synthetic_Full50_signature.csv")
  ec_core_file <- file.path(fixture_root, "synthetic_EC_core_signature.csv")
  saveRDS(object_raw, rds_file)
  utils::write.csv(reference, reference_file, row.names = FALSE)
  utils::write.csv(full50, full50_file, row.names = FALSE)
  utils::write.csv(ec_core, ec_core_file, row.names = FALSE)

  local_runs <- file.path(repo_root, "reproducibility", "local_runs")
  dir.create(local_runs, recursive = TRUE, showWarnings = FALSE)
  run_id <- paste0("M8-1_MRE_SMOKE_", format(Sys.time(), "%Y%m%d_%H%M%S"),
                   "_", basename(tempfile()))
  output_dir <- file.path(local_runs, paste0(run_id, "_outputs"))
  report_file <- file.path(local_runs, paste0(run_id, "_report.txt"))
  child_stdout_log <- file.path(fixture_root, "mre_child_process.stdout.log")
  child_stderr_log <- file.path(fixture_root, "mre_child_process.stderr.log")

  # Force script-root discovery by unsetting the optional override and changing
  # the child process working directory away from the repository.
  Sys.unsetenv("VASCAPE_PROJECT_ROOT")
  Sys.setenv(
    VASCAPE_MRE_SAMPLE = "Tumor1",
    VASCAPE_MRE_RDS = rds_file,
    VASCAPE_MRE_REFERENCE = reference_file,
    VASCAPE_MRE_FULL50_SIGNATURE = full50_file,
    VASCAPE_MRE_ECCORE_SIGNATURE = ec_core_file,
    VASCAPE_MRE_OUTPUT_DIR = output_dir,
    VASCAPE_MRE_VERIFY_INPUT_HASHES = "false",
    VASCAPE_MRE_STRICT_ENVIRONMENT = "false"
  )

  rscript_name <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  rscript <- file.path(R.home("bin"), rscript_name)
  if (!file.exists(rscript)) stop("Could not locate Rscript executable: ", rscript)

  original_wd <- getwd()
  on.exit(setwd(original_wd), add = TRUE)
  setwd(tempdir())
  status <- system2(rscript, args = c("--vanilla", shQuote(mre_script)),
                    stdout = child_stdout_log, stderr = child_stderr_log)
  read_child_log <- function(path) {
    if (file.exists(path)) paste(readLines(path, warn = FALSE), collapse = "\n") else ""
  }
  child_output <- paste(read_child_log(child_stdout_log),
                        read_child_log(child_stderr_log), sep = "\n")
  if (!identical(as.integer(status), 0L)) {
    if (!nzchar(child_output)) child_output <- "(no child stdout/stderr captured)"
    stop("Portable MRE child process failed (status ", status, "):\n", child_output)
  }

  reconciliation_file <- file.path(output_dir, "M8-1_MRE_Tumor1_reconciliation.csv")
  coverage_file <- file.path(output_dir, "M8-1_MRE_Tumor1_gene_coverage.csv")
  spot_file <- file.path(output_dir, "M8-1_MRE_Tumor1_spot_scores.csv")
  output_manifest_file <- file.path(output_dir, "M8-1_MRE_Tumor1_output_SHA256_manifest.csv")
  required_outputs <- c(reconciliation_file, coverage_file, spot_file,
                        output_manifest_file,
                        file.path(output_dir, "M8-1_MRE_Tumor1_sessionInfo.txt"),
                        file.path(output_dir, "M8-1_MRE_Tumor1_runtime_manifest.csv"),
                        file.path(output_dir, "M8-1_MRE_Tumor1_run_report.txt"),
                        file.path(output_dir, "M8-1_MRE_run.log"))
  if (!all(file.exists(required_outputs))) {
    stop("MRE completed without all expected outputs. Missing: ",
         paste(required_outputs[!file.exists(required_outputs)], collapse = "; "))
  }

  reconciliation <- utils::read.csv(reconciliation_file, stringsAsFactors = FALSE)
  coverage <- utils::read.csv(coverage_file, stringsAsFactors = FALSE)
  spot_scores <- utils::read.csv(spot_file, stringsAsFactors = FALSE)
  if (nrow(reconciliation) != 2L || any(reconciliation$status != "PASS") ||
      any(reconciliation$max_absolute_error > 1e-8)) {
    stop("Synthetic MRE reconciliation did not pass the 1e-8 acceptance threshold.")
  }
  if (nrow(coverage) != 4L || any(coverage$coverage < 0.70)) {
    stop("Synthetic MRE gene-coverage acceptance failed.")
  }
  if (nrow(spot_scores) != 24L || anyDuplicated(spot_scores$barcode)) {
    stop("Synthetic MRE spot output should contain 24 unique spot barcodes.")
  }

  output_manifest <- utils::read.csv(output_manifest_file, stringsAsFactors = FALSE)
  manifest_ok <- vapply(seq_len(nrow(output_manifest)), function(i) {
    path <- output_manifest$file[i]
    if (!file.exists(path)) return(FALSE)
    size_ok <- as.numeric(file.info(path)$size) == as.numeric(output_manifest$size_bytes[i])
    hash_now <- digest::digest(path, algo = "sha256", serialize = FALSE, file = TRUE)
    size_ok && identical(tolower(hash_now), tolower(output_manifest$sha256[i]))
  }, logical(1))
  if (!all(manifest_ok)) stop("One or more MRE output SHA256 manifest entries failed verification.")

  # A second attempt to target the same non-empty output directory must stop
  # before writing or replacing any prior run evidence.
  snapshot_output_tree <- function(path) {
    files <- list.files(path, recursive = TRUE, full.names = TRUE,
                        all.files = TRUE, no.. = TRUE)
    if (!length(files)) {
      return(data.frame(relative_path = character(), size_bytes = numeric(),
                        sha256 = character(), stringsAsFactors = FALSE))
    }
    info <- file.info(files)
    files <- files[!is.na(info$isdir) & !info$isdir]
    if (!length(files)) {
      return(data.frame(relative_path = character(), size_bytes = numeric(),
                        sha256 = character(), stringsAsFactors = FALSE))
    }
    root_norm <- normalizePath(path, winslash = "/", mustWork = TRUE)
    files_norm <- normalizePath(files, winslash = "/", mustWork = TRUE)
    data.frame(
      relative_path = substring(files_norm, nchar(root_norm) + 2L),
      size_bytes = as.numeric(file.info(files_norm)$size),
      sha256 = vapply(files_norm, function(f) digest::digest(f, algo = "sha256",
                      serialize = FALSE, file = TRUE), character(1)),
      stringsAsFactors = FALSE
    )
  }
  guard_snapshot_before <- snapshot_output_tree(output_dir)
  overwrite_stdout_log <- file.path(fixture_root, "mre_overwrite_guard.stdout.log")
  overwrite_stderr_log <- file.path(fixture_root, "mre_overwrite_guard.stderr.log")
  overwrite_status <- system2(rscript, args = c("--vanilla", shQuote(mre_script)),
                               stdout = overwrite_stdout_log, stderr = overwrite_stderr_log)
  overwrite_text <- paste(read_child_log(overwrite_stdout_log),
                          read_child_log(overwrite_stderr_log), sep = "\n")
  guard_snapshot_after <- snapshot_output_tree(output_dir)
  if (identical(as.integer(overwrite_status), 0L) ||
      !grepl("Output directory is not empty", overwrite_text, fixed = TRUE)) {
    stop("MRE did not refuse to overwrite the non-empty output directory. Captured child output:\n",
         overwrite_text)
  }
  if (!identical(guard_snapshot_before, guard_snapshot_after)) {
    stop("The non-empty output directory changed during the rejected overwrite attempt.")
  }

  report_lines <- c(
    "VASCAPE-HCC M8-1 synthetic software smoke test",
    paste0("Status: PASS"),
    paste0("R version: ", R.version.string),
    paste0("Repository root: ", repo_root),
    paste0("MRE script: ", mre_script),
    "Working directory during child execution: outside the repository",
    "Input type: fully synthetic; no patient data used",
    paste0("Synthetic spots: ", nrow(spot_scores)),
    paste0("Full50 maximum absolute error: ", reconciliation$max_absolute_error[reconciliation$score == "VRI_full50"]),
    paste0("EC-core maximum absolute error: ", reconciliation$max_absolute_error[reconciliation$score == "VRI_EC_core"]),
    "All four signature arms met >=70% coverage.",
    paste0("Output manifest rows verified: ", sum(manifest_ok), "/", length(manifest_ok)),
    "Non-empty output-directory overwrite guard: PASS",
    paste0("MRE output directory: ", output_dir),
    paste0("Child stdout log: ", child_stdout_log),
    paste0("Child stderr log: ", child_stderr_log),
    paste0("Overwrite-guard stdout log: ", overwrite_stdout_log),
    paste0("Overwrite-guard stderr log: ", overwrite_stderr_log),
    "Non-empty output-directory file/hash snapshot unchanged: PASS"
  )
  writeLines(report_lines, report_file)
  cat(paste(report_lines, collapse = "\n"), "\n")
  cat("Smoke-test report: ", report_file, "\n", sep = "")
  invisible(TRUE)
}

main()
