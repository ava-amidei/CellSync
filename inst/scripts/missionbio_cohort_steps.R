#!/usr/bin/env Rscript

get_arg_value <- function(args, flag, default = NULL) {
  flag_eq <- paste0("^", flag, "=")
  hit <- grep(flag_eq, args, value = TRUE)
  if (length(hit) > 0) {
    return(sub(flag_eq, "", hit[[1]]))
  }
  pos <- match(flag, args)
  if (!is.na(pos) && pos < length(args)) {
    return(args[[pos + 1]])
  }
  default
}

has_flag <- function(args, flag) {
  flag %in% args
}

log_msg <- function(...) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(ts, "-", ..., "\n")
}

sample_id_from_path <- function(path) {
  base <- basename(path)
  base <- sub("\\.h5$", "", base, ignore.case = TRUE)
  base <- sub("\\.(sce|qc|cnv|somatic)\\.rds$", "", base, ignore.case = TRUE)
  base <- sub("\\.rds$", "", base, ignore.case = TRUE)
  base
}

load_scynergy <- function() {
  if (requireNamespace("SCynergy", quietly = TRUE)) {
    suppressPackageStartupMessages(library(SCynergy))
    return(invisible(TRUE))
  }

  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- cmd_args[grep("^--file=", cmd_args)]
  script_path <- if (length(file_arg)) sub("^--file=", "", file_arg) else NULL
  script_dir <- if (!is.null(script_path)) dirname(normalizePath(script_path)) else getwd()
  package_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
  r_dir <- file.path(package_root, "R")

  if (!dir.exists(r_dir)) {
    stop("SCynergy is not installed and source R/ directory was not found at ", r_dir)
  }

  if (requireNamespace("devtools", quietly = TRUE)) {
    devtools::load_all(package_root, quiet = TRUE)
  } else {
    r_files <- list.files(r_dir, pattern = "\\.R$", full.names = TRUE)
    for (f in r_files) {
      source(f)
    }
  }

  invisible(TRUE)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  input_dir <- get_arg_value(args, "--input")
  results_dir <- get_arg_value(args, "--results", "results")
  plot_mode <- get_arg_value(args, "--plot-mode", "summary")
  dry_run <- has_flag(args, "--dry-run")

  import_dir <- file.path(results_dir, "01_import")
  qc_dir <- file.path(results_dir, "02_qc")
  cnv_dir <- file.path(results_dir, "03_cnv")
  somatic_dir <- file.path(results_dir, "04_somatic")
  qc_plot_dir <- file.path(qc_dir, "qc_plots")

  dir.create(import_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cnv_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(somatic_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(qc_plot_dir, recursive = TRUE, showWarnings = FALSE)

  load_scynergy()

  if (is.null(input_dir) || identical(input_dir, "")) {
    stop("Provide --input <dir> pointing to a directory of Mission Bio .h5 files.")
  }

  if (!dir.exists(input_dir)) {
    stop("Input directory not found: ", input_dir)
  }

  h5_files <- list.files(input_dir, pattern = "\\.h5$", full.names = TRUE)
  if (length(h5_files) == 0) {
    log_msg("No .h5 files found in ", input_dir)
  }

  if (dry_run) {
    log_msg("Dry run enabled.")
    log_msg("Found ", length(h5_files), " .h5 file(s) in ", input_dir)
    log_msg("Results directory: ", normalizePath(results_dir, mustWork = FALSE))
    return(invisible(TRUE))
  }

  log_msg("Step 1: Import")
  for (h5_path in h5_files) {
    sample_id <- sample_id_from_path(h5_path)
    out_path <- file.path(import_dir, paste0(sample_id, ".sce.rds"))

    if (file.exists(out_path)) {
      log_msg("Step 1 skip (exists): ", out_path)
      next
    }

    tryCatch({
      log_msg("Importing ", h5_path)
      sce <- create_sce_from_h5(h5_path = h5_path, run_qc = FALSE)
      saveRDS(sce, out_path)
      log_msg("Saved ", out_path)
    }, error = function(e) {
      log_msg("Step 1 error for ", h5_path, ": ", conditionMessage(e))
    })
  }

  log_msg("Step 2: QC")
  import_rds <- list.files(import_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(import_rds) == 0) {
    log_msg("No .rds files found in ", import_dir)
  }

  for (rds_path in import_rds) {
    sample_id <- sample_id_from_path(rds_path)
    out_path <- file.path(qc_dir, paste0(sample_id, ".qc.rds"))

    if (file.exists(out_path)) {
      log_msg("Step 2 skip (exists): ", out_path)
      next
    }

    tryCatch({
      log_msg("QC for ", rds_path)
      sce <- readRDS(rds_path)
      sce <- qc_compute(sce)
      qc_plot(sce, out_dir = qc_plot_dir, prefix = sample_id, plot_mode = plot_mode)

      if ("low_quality" %in% colnames(SummarizedExperiment::colData(sce))) {
        low_quality <- SummarizedExperiment::colData(sce)$low_quality
        keep <- is.na(low_quality) | !low_quality
        sce <- sce[, keep, drop = FALSE]
      }

      saveRDS(sce, out_path)
      log_msg("Saved ", out_path)
    }, error = function(e) {
      log_msg("Step 2 error for ", rds_path, ": ", conditionMessage(e))
    })
  }

  log_msg("Step 3: CNV")
  qc_rds <- list.files(qc_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(qc_rds) == 0) {
    log_msg("No .rds files found in ", qc_dir)
  }

  for (rds_path in qc_rds) {
    sample_id <- sample_id_from_path(rds_path)
    out_path <- file.path(cnv_dir, paste0(sample_id, ".cnv.rds"))

    if (file.exists(out_path)) {
      log_msg("Step 3 skip (exists): ", out_path)
      next
    }

    tryCatch({
      log_msg("CNV for ", rds_path)
      sce <- readRDS(rds_path)
      sce <- calculate_SC_CN_PaperMethod_Centered(sce)
      saveRDS(sce, out_path)
      log_msg("Saved ", out_path)
    }, error = function(e) {
      log_msg("Step 3 error for ", rds_path, ": ", conditionMessage(e))
    })
  }

  log_msg("Step 4: Somatic")
  cnv_rds <- list.files(cnv_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(cnv_rds) == 0) {
    log_msg("No .rds files found in ", cnv_dir)
  }

  for (rds_path in cnv_rds) {
    sample_id <- sample_id_from_path(rds_path)
    out_path <- file.path(somatic_dir, paste0(sample_id, ".somatic.rds"))

    if (file.exists(out_path)) {
      log_msg("Step 4 skip (exists): ", out_path)
      next
    }

    tryCatch({
      log_msg("Somatic classification for ", rds_path)
      sce <- readRDS(rds_path)
      somatic_res <- classify_variants_and_collect(sce)
      saveRDS(somatic_res, out_path)
      log_msg("Saved ", out_path)
    }, error = function(e) {
      log_msg("Step 4 error for ", rds_path, ": ", conditionMessage(e))
    })
  }

  log_msg("Pipeline complete.")
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  main()
}
