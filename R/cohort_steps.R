#' @title Derive a sample identifier from a file path
#'
#' @description
#'
#' Strip known extensions/suffixes to produce a stable sample identifier.
#'
#' @param path character(1); file path.
#' @return character(1) sample identifier.
#' @keywords internal
.cohort_sample_id <- function(path) {
  base <- basename(path)
  base <- sub("\\.h5$", "", base, ignore.case = TRUE)
  base <- sub("\\.(sce|qc|protein|cnv|somatic|celltypes|celltype|cell_types|celltype_vis|celltypes_vis)\\.rds$",
              "", base, ignore.case = TRUE)
  base <- sub("\\.rds$", "", base, ignore.case = TRUE)
  tap_match <- regexpr("TAP-[0-9]+", base)
  if (!is.na(tap_match) && tap_match > 0) {
    tap_len <- attr(tap_match, "match.length")
    return(substr(base, tap_match, tap_match + tap_len - 1))
  }
  base
}

#' @title Build cell-type configuration from args
#'
#' @description
#'
#' Merge default cell classification config with overrides passed via args.
#'
#' @param args list; arguments passed to cell type functions.
#' @param out_dir character(1) or NULL; output directory for config defaults.
#' @return list; configuration list.
#' @keywords internal
.cohort_celltype_cfg_from_args <- function(args, out_dir = NULL) {
  args <- .coerce_list_arg(args, "args")
  cfg <- default_cell_classification_config(out_dir = out_dir)
  if (!length(args)) return(cfg)

  cfg_args <- args
  if (!is.null(cfg_args$cfg)) {
    cfg <- .merge_arg_lists(cfg, cfg_args$cfg, name = "cfg")
    cfg_args$cfg <- NULL
  }
  cfg <- .merge_arg_lists(cfg, cfg_args, name = "cfg_overrides")

  protein_normalization <- cfg_args$protein_normalization %||% cfg$protein_normalization
  if (!is.null(protein_normalization)) {
    protein_normalization <- match.arg(as.character(protein_normalization), c("dsb", "clr"))
    cfg$protein_assay <- unique(c(protein_normalization, cfg$protein_assay %||% character(0)))
  }
  if (!is.null(cfg_args$protein_assay)) {
    cfg$protein_assay <- as.character(cfg_args$protein_assay)
  }

  cfg
}

#' @title Compute silhouette summary for tumor/reference labels
#'
#' @description
#'
#' Compute mean silhouette for tumor/reference labels using UMAP coordinates.
#'
#' @param umap_df data.frame; must include `UMAP1`, `UMAP2`, and `cell`.
#' @param label_vec named character vector; tumor/reference labels per cell.
#' @return list with `mean_silhouette`, `status`, `n_cells`, `n_tumor`, and `n_reference`.
#' @keywords internal
.cohort_silhouette_summary <- function(umap_df, label_vec) {
  out <- list(
    mean_silhouette = NA_real_,
    status = "missing_labels",
    n_cells = 0L,
    n_tumor = 0L,
    n_reference = 0L
  )
  if (is.null(umap_df) || !is.data.frame(umap_df)) {
    out$status <- "invalid_umap"
    return(out)
  }
  if (!all(c("UMAP1", "UMAP2", "cell") %in% colnames(umap_df))) {
    out$status <- "invalid_umap_cols"
    return(out)
  }
  if (is.null(label_vec) || !length(label_vec)) {
    out$status <- "missing_labels"
    return(out)
  }
  if (!requireNamespace("cluster", quietly = TRUE)) {
    out$status <- "missing_cluster_pkg"
    return(out)
  }

  df <- umap_df[is.finite(umap_df$UMAP1) & is.finite(umap_df$UMAP2), , drop = FALSE]
  if (!nrow(df)) {
    out$status <- "no_umap_coords"
    return(out)
  }

  if (is.null(names(label_vec)) || !length(names(label_vec))) {
    if (length(label_vec) == nrow(df)) {
      labels <- label_vec
    } else {
      out$status <- "missing_label_names"
      return(out)
    }
  } else {
    labels <- label_vec[match(df$cell, names(label_vec))]
  }

  keep <- !is.na(labels) & labels %in% c("tumor", "reference")
  df <- df[keep, , drop = FALSE]
  labels <- labels[keep]

  out$n_cells <- nrow(df)
  out$n_tumor <- sum(labels == "tumor")
  out$n_reference <- sum(labels == "reference")

  if (out$n_cells < 3 || out$n_tumor < 2 || out$n_reference < 2) {
    out$status <- "insufficient_cells"
    return(out)
  }

  coords <- as.matrix(df[, c("UMAP1", "UMAP2")])
  dist_mat <- tryCatch(stats::dist(coords, method = "euclidean"), error = function(e) NULL)
  if (is.null(dist_mat)) {
    out$status <- "distance_error"
    return(out)
  }
  cluster_factor <- factor(labels, levels = c("reference", "tumor"))
  sil <- tryCatch(cluster::silhouette(as.integer(cluster_factor), dist_mat), error = function(e) NULL)
  if (is.null(sil)) {
    out$status <- "silhouette_error"
    return(out)
  }
  sil_df <- as.data.frame(sil)
  out$mean_silhouette <- mean(sil_df$sil_width)
  out$status <- "ok"
  out
}

#' @title Import Mission Bio H5 files for a cohort
#'
#' @description
#'
#' Iterate over H5 files and create one SingleCellExperiment per sample.
#'
#' @param h5_dir character(1); directory containing `.h5` files.
#' @param out_dir character(1); output directory for SCE `.rds` files.
#' @param pattern character(1); regex used to identify H5 files.
#' @param recursive logical(1); whether to search subdirectories.
#' @param run_qc logical(1); whether to run QC during import (default FALSE).
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... named arguments passed to `create_sce_from_h5()`.
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, and `error`.
#' @examples
#' base <- tempfile("cellsync_")
#' h5_dir <- file.path(base, "h5_files")
#' dir.create(h5_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.h5", package = "CellSync"), h5_dir))
#' res <- cohort_import_h5(h5_dir, out_dir = file.path(base, "01_import"),
#'                         verbose = FALSE)
#' res[, c("sample_id", "status")]
#' @export
cohort_import_h5 <- function(
  h5_dir,
  out_dir = file.path(.default_results_dir(), "01_import"),
  pattern = "\\.h5$",
  recursive = FALSE,
  run_qc = FALSE,
  overwrite = FALSE,
  verbose = TRUE,
  ...
) {
  .validate_character_scalar(h5_dir, "h5_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(pattern, "pattern")
  .validate_logical_scalar(recursive, "recursive")
  .validate_logical_scalar(run_qc, "run_qc")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  if (!dir.exists(h5_dir)) {
    stop("h5_dir not found: ", h5_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  files <- list.files(h5_dir, pattern = pattern, full.names = TRUE, recursive = recursive)
  if (!length(files)) {
    .vmsg(verbose, "No H5 files found in ", h5_dir)
  }
  total <- length(files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  dot_args <- list(...)
  if ("run_qc" %in% names(dot_args)) {
    dot_args$run_qc <- NULL
  }
  for (i in seq_along(files)) {
    h5_path <- files[[i]]
    .vmsg(verbose, "Processing file ", h5_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(h5_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".sce.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = h5_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "Importing ", h5_path)
      sce <- do.call(create_sce_from_h5, c(list(h5_path = h5_path, run_qc = run_qc), dot_args))
      saveRDS(sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = h5_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Import error for ", h5_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = h5_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    })
  }

  res
}

#' @title Run QC for a cohort of SCE files
#'
#' @description
#'
#' Compute QC metrics, save plots, and optionally filter low-quality cells.
#'
#' @param import_dir character(1); directory with imported `.rds` files.
#' @param out_dir character(1); output directory for QC-filtered `.rds` files.
#' @param plot_dir character(1); output directory for QC plots (ignored if
#'   `make_plots` is FALSE).
#' @param plot_mode character(1); passed to `qc_plot()`.
#' @param filter_low_quality logical(1); whether to drop `low_quality` cells.
#' @param DP_THRESH numeric(1) or NULL; depth threshold passed to `qc_compute()`/`qc_plot()`.
#' @param GQ_THRESH numeric(1) or NULL; genotype quality threshold passed to `qc_compute()`/`qc_plot()`.
#' @param VAF_THRESH numeric(1) or NULL; callable VAF threshold passed to `qc_compute()`/`qc_plot()`.
#' @param AF_CUTOFF numeric(1) or NULL; deprecated and ignored.
#' @param vaf_threshold numeric(1) or NULL; alias for `VAF_THRESH` (if `VAF_THRESH` is NULL).
#' @param cell_mutated_rate_hi_quantile numeric(1) or NULL; passed to `qc_compute()`.
#' @param vaf_assay character vector or NULL; passed to `qc_compute()`.
#' @param dp_assay character vector or NULL; passed to `qc_compute()`.
#' @param gq_assay character vector or NULL; passed to `qc_compute()`.
#' @param ngt_assay character vector or NULL; passed to `qc_compute()`.
#' @param ... optional overrides forwarded to `qc_compute()` (unprefixed) and
#'   `qc_plot()` (use the `qc_plot_` prefix for plot arguments).
#' @param write_report logical(1); whether to run `cohort_qc_report()` after QC.
#' @param report_dir character(1) or NULL; output directory for the QC report.
#' @param report_args list; extra arguments passed to `cohort_qc_report()`.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param qc_args list; extra arguments passed to `qc_compute()`.
#' @param qc_plot_args list; extra arguments passed to `qc_plot()`.
#' @param make_plots logical(1); whether to generate QC plots (default TRUE).
#' @param gc_after_each logical(1); run garbage collection after each sample
#'   (default TRUE).
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, and `error`.
#' @examples
#' base <- tempfile("cellsync_")
#' import_dir <- file.path(base, "01_import")
#' dir.create(import_dir, recursive = TRUE)
#' h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
#' saveRDS(create_sce_from_h5(h5_path = h5, verbose = FALSE),
#'         file.path(import_dir, "TAP-0000.sce.rds"))
#' res <- cohort_qc(import_dir = import_dir,
#'                  out_dir = file.path(base, "02_qc"), verbose = FALSE)
#' res[, c("sample_id", "status")]
#' @export
cohort_qc <- function(
  import_dir = file.path(.default_results_dir(), "01_import"),
  out_dir = file.path(.default_results_dir(), "02_qc"),
  plot_dir = file.path(out_dir, "qc_plots"),
  plot_mode = "summary",
  filter_low_quality = TRUE,
  DP_THRESH = NULL,
  GQ_THRESH = NULL,
  VAF_THRESH = NULL,
  AF_CUTOFF = NULL,
  vaf_threshold = NULL,
  cell_mutated_rate_hi_quantile = NULL,
  vaf_assay = NULL,
  dp_assay = NULL,
  gq_assay = NULL,
  ngt_assay = NULL,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list(),
  overwrite = FALSE,
  verbose = TRUE,
  qc_args = list(),
  qc_plot_args = list(),
  ...,
  make_plots = TRUE,
  gc_after_each = TRUE
) {
  .validate_character_scalar(import_dir, "import_dir")
  .validate_character_scalar(out_dir, "out_dir")
  if (isTRUE(make_plots)) .validate_character_scalar(plot_dir, "plot_dir")
  .validate_character_scalar(plot_mode, "plot_mode")
  .validate_logical_scalar(filter_low_quality, "filter_low_quality")
  if (!is.null(DP_THRESH)) .validate_numeric_scalar(DP_THRESH, "DP_THRESH", min = 0)
  if (!is.null(GQ_THRESH)) .validate_numeric_scalar(GQ_THRESH, "GQ_THRESH", min = 0)
  if (!is.null(VAF_THRESH)) .validate_numeric_scalar(VAF_THRESH, "VAF_THRESH", min = 0)
  if (!is.null(AF_CUTOFF)) .validate_numeric_scalar(AF_CUTOFF, "AF_CUTOFF", min = 0)
  if (!is.null(vaf_threshold)) .validate_numeric_scalar(vaf_threshold, "vaf_threshold", min = 0)
  if (!is.null(cell_mutated_rate_hi_quantile)) {
    .validate_numeric_scalar(cell_mutated_rate_hi_quantile, "cell_mutated_rate_hi_quantile", min = 0, max = 1)
  }
  if (!is.null(vaf_assay)) .validate_character_vec(vaf_assay, "vaf_assay")
  if (!is.null(dp_assay)) .validate_character_vec(dp_assay, "dp_assay")
  if (!is.null(gq_assay)) .validate_character_vec(gq_assay, "gq_assay")
  if (!is.null(ngt_assay)) .validate_character_vec(ngt_assay, "ngt_assay", allow_null = TRUE)
  .validate_logical_scalar(write_report, "write_report")
  .validate_character_scalar(report_dir, "report_dir", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  .validate_logical_scalar(make_plots, "make_plots")
  .validate_logical_scalar(gc_after_each, "gc_after_each")
  verbose <- .get_verbose(verbose)
  qc_args <- .coerce_list_arg(qc_args, "qc_args")
  qc_plot_args <- .coerce_list_arg(qc_plot_args, "qc_plot_args")
  report_args <- .coerce_list_arg(report_args, "report_args")
  if ("out_dir" %in% names(qc_plot_args)) qc_plot_args$out_dir <- NULL

  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "qc_plot_")
    qc_plot_args <- .merge_arg_lists(qc_plot_args, res$args, "qc_plot_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "qc_")
    qc_args <- .merge_arg_lists(qc_args, res$args, "qc_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      qc_args <- .merge_arg_lists(qc_args, dot_args, "qc_args")
    }
  }
  if (!is.null(vaf_threshold) && is.null(VAF_THRESH)) VAF_THRESH <- vaf_threshold
  if (!is.null(DP_THRESH)) {
    qc_args$DP_THRESH <- DP_THRESH
    qc_plot_args$DP_THRESH <- DP_THRESH
  }
  if (!is.null(GQ_THRESH)) {
    qc_args$GQ_THRESH <- GQ_THRESH
    qc_plot_args$GQ_THRESH <- GQ_THRESH
  }
  if (!is.null(VAF_THRESH)) {
    qc_args$VAF_THRESH <- VAF_THRESH
    qc_plot_args$VAF_THRESH <- VAF_THRESH
  }
  if (!is.null(AF_CUTOFF)) {
    warning("AF_CUTOFF is deprecated in QC and is ignored.", call. = FALSE)
  }
  if (!is.null(cell_mutated_rate_hi_quantile)) qc_args$cell_mutated_rate_hi_quantile <- cell_mutated_rate_hi_quantile
  if (!is.null(vaf_assay)) qc_args$vaf_assay <- vaf_assay
  if (!is.null(dp_assay)) qc_args$dp_assay <- dp_assay
  if (!is.null(gq_assay)) qc_args$gq_assay <- gq_assay
  if (!is.null(ngt_assay)) qc_args$ngt_assay <- ngt_assay

  if (!dir.exists(import_dir)) {
    stop("import_dir not found: ", import_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  if (isTRUE(make_plots)) {
    plot_dir <- .ensure_out_dir(plot_dir)
  }

  rds_files <- list.files(import_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", import_dir)
  }
  total <- length(rds_files)

  if (is.null(qc_plot_args$plot_mode)) {
    qc_plot_args$plot_mode <- plot_mode
  }

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".qc.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "QC for ", rds_path)
      sce <- readRDS(rds_path)
      sce <- do.call(qc_compute, c(list(sce = sce), qc_args))
      if (isTRUE(make_plots)) {
        do.call(qc_plot, c(list(sce = sce, out_dir = plot_dir, prefix = sample_id), qc_plot_args))
      }

      if (isTRUE(filter_low_quality)) {
        cd <- SummarizedExperiment::colData(sce)
        if ("low_quality" %in% colnames(cd)) {
          low_quality <- cd$low_quality
          keep <- is.na(low_quality) | !low_quality
          sce <- sce[, keep, drop = FALSE]
        }
      }

      saveRDS(sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("QC error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    }, finally = {
      if (isTRUE(gc_after_each)) {
        rm(list = intersect(c("sce", "cd", "low_quality", "keep"), ls()), envir = environment())
        gc(verbose = FALSE)
      }
    })
  }

  if (isTRUE(write_report) && exists("cohort_qc_report", mode = "function")) {
    if (is.null(report_dir) || !nzchar(report_dir)) {
      report_dir <- file.path(dirname(out_dir), "cohort_report", "01_qc")
    }
    celltypes_dir_use <- file.path(dirname(out_dir), "cell_types")
    if (!dir.exists(celltypes_dir_use)) {
      alt <- file.path(dirname(out_dir), "celltype")
      if (dir.exists(alt)) celltypes_dir_use <- alt
    }
    report_args <- report_args %||% list()
    report_res <- tryCatch(
      do.call(
        cohort_qc_report,
        c(list(
          import_dir = import_dir,
          qc_dir = out_dir,
          celltypes_dir = celltypes_dir_use,
          out_dir = report_dir,
          overwrite = overwrite,
          verbose = verbose
        ), report_args)
      ),
      error = function(e) {
        warning("QC report generation failed: ", conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    attr(res, "qc_report") <- report_res
  }

  res
}

#' @title Annotate variants for a cohort
#'
#' @description
#'
#' Run variant annotation per sample, writing annotated SCEs to `out_dir`.
#' Defaults to the in-R basic annotation (`annotate_variants_basic()`).
#'
#' @param qc_dir character(1); directory with input `.rds` files.
#' @param out_dir character(1); output directory for annotated `.rds` files.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param annotation character(1); `"basic"` or `"annovar"`.
#' @param basic_args list; extra arguments passed to `annotate_variants_basic()`.
#' @param annovar_args list; extra arguments passed to `add_annovar_annotations()`.
#' @param annovar_multianno_dir character(1) or NULL; directory containing per-sample
#'   ANNOVAR multianno files.
#' @param annovar_multianno_path character vector or NULL; single multianno path or
#'   named vector/list with per-sample paths.
#' @param write_annovar_input logical(1) or NULL; when using annovar, write per-sample
#'   input files (default TRUE).
#' @param annovar_input_dir character(1) or NULL; directory for ANNOVAR input files.
#' @param sample_ids character vector or NULL; optional sample IDs to process.
#' @param ... optional overrides forwarded to the selected annotation function.
#'   Unprefixed arguments are applied to the active `annotation` path. Use
#'   `basic_` or `annovar_` prefixes to target a specific backend.
#' @param summary_path character(1) or NULL; output CSV path for the cohort summary
#'   (set to NULL to skip writing).
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, and `error`.
#' @examples
#' \donttest{
#' base <- tempfile("cellsync_")
#' pkgs <- c("TxDb.Hsapiens.UCSC.hg38.knownGene", "BSgenome.Hsapiens.UCSC.hg38",
#'           "org.Hs.eg.db")
#' if (all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE))) {
#'     qc_dir <- file.path(base, "02_qc")
#'     dir.create(qc_dir, recursive = TRUE)
#'     invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'               file.path(qc_dir, "TAP-0000.qc.rds")))
#'     res <- cohort_annotate_variants(qc_dir = qc_dir,
#'                                     out_dir = file.path(base, "02_annotated"),
#'                                     annotate_alphamissense = FALSE,
#'                                     verbose = FALSE)
#'     res[, c("sample_id", "status")]
#' }
#' }
#' @export
cohort_annotate_variants <- function(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_annotated"),
  overwrite = FALSE,
  verbose = TRUE,
  annotation = c("basic", "annovar"),
  basic_args = list(),
  annovar_args = list(),
  annovar_multianno_dir = NULL,
  annovar_multianno_path = NULL,
  write_annovar_input = NULL,
  annovar_input_dir = NULL,
  sample_ids = NULL,
  ...,
  summary_path = file.path(out_dir, "cohort_annotate_variants_summary.csv")
) {
  .validate_character_scalar(qc_dir, "qc_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_vec(sample_ids, "sample_ids", allow_null = TRUE, allow_empty = TRUE)
  if (!is.null(summary_path) && length(summary_path) == 1L && is.na(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path) && !nzchar(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path)) .validate_character_scalar(summary_path, "summary_path")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  annotation <- match.arg(annotation)
  basic_args <- .coerce_list_arg(basic_args, "basic_args")
  annovar_args <- .coerce_list_arg(annovar_args, "annovar_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "basic_")
    basic_args <- .merge_arg_lists(basic_args, res$args, "basic_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "annovar_")
    annovar_args <- .merge_arg_lists(annovar_args, res$args, "annovar_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      if (annotation == "basic") {
        basic_args <- .merge_arg_lists(basic_args, dot_args, "basic_args")
      } else {
        annovar_args <- .merge_arg_lists(annovar_args, dot_args, "annovar_args")
      }
    }
  }

  if (!dir.exists(qc_dir)) {
    stop("qc_dir not found: ", qc_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  if (!is.null(summary_path) && !grepl("[/\\\\]", summary_path)) {
    summary_path <- file.path(out_dir, summary_path)
  }

  if (annotation == "annovar") {
    if (is.null(write_annovar_input)) write_annovar_input <- TRUE
    .validate_logical_scalar(write_annovar_input, "write_annovar_input")
    if (!is.null(annovar_multianno_dir)) {
      .validate_character_scalar(annovar_multianno_dir, "annovar_multianno_dir")
    }
    if (!is.null(annovar_input_dir)) {
      .validate_character_scalar(annovar_input_dir, "annovar_input_dir")
    }
    if (is.null(annovar_input_dir)) {
      annovar_input_dir <- file.path(out_dir, "annovar")
    }
    if (isTRUE(write_annovar_input)) {
      annovar_input_dir <- .ensure_out_dir(annovar_input_dir)
    }
  }

  rds_files <- list.files(qc_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", qc_dir)
  } else if (!is.null(sample_ids)) {
    sample_ids <- unique(as.character(sample_ids))
    sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
    if (!length(sample_ids)) {
      rds_files <- character(0)
    } else {
      rds_samples <- vapply(rds_files, .cohort_sample_id, character(1))
      keep <- rds_samples %in% sample_ids
      if (!any(keep)) {
        .vmsg(verbose, "No matching samples found for sample_ids in ", qc_dir)
      }
      rds_files <- rds_files[keep]
    }
  }
  total <- length(rds_files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".annotated.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "Variant annotation for ", rds_path)
      sce <- readRDS(rds_path)

      if (annotation == "basic") {
        sce <- do.call(annotate_variants_basic, c(list(sce = sce, verbose = verbose), basic_args))
      } else {
        ann_in <- NULL
        if (isTRUE(write_annovar_input)) {
          ann_in <- file.path(annovar_input_dir, paste0(sample_id, "_annovar_input.txt"))
          ann_in <- write_annovar_input(sce, out_path = ann_in, verbose = verbose)
        } else if (!is.null(annovar_args$annovar_input_path)) {
          ann_in <- annovar_args$annovar_input_path
        }

        multi_path <- NULL
        if (!is.null(annovar_multianno_path)) {
          if (is.list(annovar_multianno_path) && !is.data.frame(annovar_multianno_path)) {
            if (!is.null(names(annovar_multianno_path)) && sample_id %in% names(annovar_multianno_path)) {
              multi_path <- annovar_multianno_path[[sample_id]]
            }
          } else if (is.character(annovar_multianno_path)) {
            if (length(annovar_multianno_path) == 1L) {
              multi_path <- annovar_multianno_path
            } else {
              hit <- annovar_multianno_path[grepl(sample_id, annovar_multianno_path, fixed = TRUE)]
              if (length(hit)) multi_path <- hit[[1]]
            }
          }
        }
        if (is.null(multi_path) && !is.null(annovar_multianno_dir)) {
          files <- list.files(annovar_multianno_dir, full.names = TRUE)
          files <- files[grepl("multianno", basename(files), ignore.case = TRUE)]
          hit <- files[grepl(sample_id, basename(files), fixed = TRUE)]
          if (length(hit)) multi_path <- hit[[1]]
        }

        if (is.null(multi_path) || !file.exists(multi_path)) {
          stop("ANNOVAR multianno file not found for sample ", sample_id, ".", call. = FALSE)
        }
        if (is.null(ann_in) || !file.exists(ann_in)) {
          stop("ANNOVAR input path missing for sample ", sample_id, ".", call. = FALSE)
        }

        annovar_args_local <- annovar_args
        annovar_args_local$annovar_input_path <- ann_in
        annovar_args_local$annovar_multianno_path <- multi_path
        sce <- do.call(add_annovar_annotations, c(list(sce = sce, verbose = verbose), annovar_args_local))
      }

      saveRDS(sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Variant annotation error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    })
  }

  if (!is.null(summary_path)) {
    dir.create(dirname(summary_path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(res, summary_path, row.names = FALSE)
  }

  res
}

#' @title Run protein processing for a cohort
#'
#' @description
#'
#' Run `process_protein()` for each sample and save the updated SCE.
#'
#' @param qc_dir character(1); directory with QC `.rds` files.
#' @param out_dir character(1); output directory for protein-processed `.rds` files.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param protein_args list; extra arguments passed to `process_protein()`.
#' @param ... optional overrides forwarded to `process_protein()`. You can also
#'   prefix arguments with `protein_` to avoid name collisions.
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, and `error`.
#' @examples
#' base <- tempfile("cellsync_")
#' qc_dir <- file.path(base, "02_qc")
#' dir.create(qc_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(qc_dir, "TAP-0000.qc.rds")))
#' res <- cohort_process_protein(qc_dir = qc_dir,
#'                               out_dir = file.path(base, "02_protein"),
#'                               verbose = FALSE)
#' res[, c("sample_id", "status")]
#' @export
cohort_process_protein <- function(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_protein"),
  overwrite = FALSE,
  verbose = TRUE,
  protein_args = list(),
  ...
) {
  .validate_character_scalar(qc_dir, "qc_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  protein_args <- .coerce_list_arg(protein_args, "protein_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "protein_")
    protein_args <- .merge_arg_lists(protein_args, res$args, "protein_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      protein_args <- .merge_arg_lists(protein_args, dot_args, "protein_args")
    }
  }

  if (!dir.exists(qc_dir)) {
    stop("qc_dir not found: ", qc_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)

  rds_files <- list.files(qc_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", qc_dir)
  }
  total <- length(rds_files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".protein.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "Protein processing for ", rds_path)
      sce <- readRDS(rds_path)
      protein_args_local <- protein_args
      if (is.null(protein_args_local$plot_out_dir) || !nzchar(protein_args_local$plot_out_dir)) {
        protein_args_local$plot_out_dir <- out_dir
      }
      if (is.null(protein_args_local$plot_out_png) || !nzchar(protein_args_local$plot_out_png)) {
        protein_args_local$plot_out_png <- paste0("protein_umap_", sample_id, ".png")
      }
      sce <- do.call(process_protein, c(list(sce = sce), protein_args_local))
      saveRDS(sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Protein processing error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    })
  }

  res
}

#' @title Run VDJ processing for a cohort
#'
#' @description
#'
#' Run `add_vdj_to_coldata()` for each sample and save the updated SCE.
#'
#' @param qc_dir character(1); directory with QC `.rds` files.
#' @param out_dir character(1); output directory for VDJ-processed `.rds` files.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param vdj_chain character(1); "full" (default), "heavy", or "light" to set
#'   selected-chain mirror columns (`selected_*`). Canonical full/heavy/light
#'   clonotype columns are always added.
#' @param light_chain_only logical(1); convenience alias for `vdj_chain = "light"`.
#' @param vdj_args list; extra arguments passed to `add_vdj_to_coldata()`.
#' @param ... optional overrides forwarded to `add_vdj_to_coldata()`. You can
#'   prefix arguments with `vdj_` to avoid name collisions.
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, and `error`.
#' @examples
#' base <- tempfile("cellsync_")
#' qc_dir <- file.path(base, "02_qc")
#' dir.create(qc_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(qc_dir, "TAP-0000.qc.rds")))
#' res <- cohort_add_vdj(qc_dir = qc_dir, out_dir = file.path(base, "02_vdj"),
#'                       verbose = FALSE)
#' res[, c("sample_id", "status")]
#' @export
cohort_add_vdj <- function(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_vdj"),
  overwrite = FALSE,
  verbose = TRUE,
  vdj_chain = "full",
  light_chain_only = FALSE,
  vdj_args = list(),
  ...
) {
  .validate_character_scalar(qc_dir, "qc_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  .validate_character_scalar(vdj_chain, "vdj_chain")
  .validate_logical_scalar(light_chain_only, "light_chain_only")
  verbose <- .get_verbose(verbose)
  vdj_args <- .coerce_list_arg(vdj_args, "vdj_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "vdj_")
    vdj_args <- .merge_arg_lists(vdj_args, res$args, "vdj_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      vdj_args <- .merge_arg_lists(vdj_args, dot_args, "vdj_args")
    }
  }
  if (!missing(vdj_chain)) {
    vdj_args$vdj_chain <- vdj_chain
  }
  if (!missing(light_chain_only)) {
    vdj_args$light_chain_only <- light_chain_only
  }

  if (!dir.exists(qc_dir)) {
    stop("qc_dir not found: ", qc_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)

  rds_files <- list.files(qc_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", qc_dir)
  }
  total <- length(rds_files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".vdj.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "VDJ processing for ", rds_path)
      sce <- readRDS(rds_path)
      vdj_res <- do.call(add_vdj_to_coldata, c(list(sce = sce, verbose = verbose), vdj_args))
      if (!is.null(vdj_res$sce)) {
        sce <- vdj_res$sce
      }
      saveRDS(sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("VDJ processing error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    })
  }

  res
}

#' @title Run cell type visualization for a cohort
#'
#' @description
#'
#' Run `visualize_cell_types()` for each sample and save the visualization output.
#'
#' @param qc_dir character(1); directory with QC `.rds` files.
#' @param out_dir character(1); output directory for visualization `.rds` files.
#' @param plot_dir character(1); base directory for visualization outputs.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param vis_args list; extra arguments passed to `visualize_cell_types()`.
#' @param vdj_chain character(1) or NULL; VDJ chain mode for clonotype-based
#'   seeding/plots: `"full"`, `"heavy"`, or `"light"`.
#' @param ... optional overrides forwarded to `visualize_cell_types()`. You can
#'   prefix arguments with `vis_` or `cell_type_` to avoid name collisions.
#' @param sample_ids character vector or NULL; optional sample IDs to process.
#' @param summary_path character(1) or NULL; output CSV path for the cohort summary
#'   (set to NULL to skip writing).
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, and `error`.
#' @examples
#' base <- tempfile("cellsync_")
#' qc_dir <- file.path(base, "02_qc")
#' dir.create(qc_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(qc_dir, "TAP-0000.qc.rds")))
#' res <- cohort_visualize_cell_types(
#'     qc_dir = qc_dir,
#'     out_dir = file.path(base, "02_cell_types_visualization"),
#'     verbose = FALSE)
#' res[, c("sample_id", "status")]
#' @export
cohort_visualize_cell_types <- function(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_cell_types_visualization"),
  plot_dir = file.path(out_dir, "cell_classification"),
  overwrite = FALSE,
  verbose = TRUE,
  vis_args = list(),
  sample_ids = NULL,
  ...,
  vdj_chain = NULL,
  summary_path = NULL
) {
  .validate_character_scalar(qc_dir, "qc_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(plot_dir, "plot_dir")
  .validate_character_vec(sample_ids, "sample_ids", allow_null = TRUE, allow_empty = TRUE)
  if (!is.null(summary_path) && length(summary_path) == 1L && is.na(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path) && !nzchar(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path)) .validate_character_scalar(summary_path, "summary_path")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  if (!is.null(vdj_chain)) .validate_character_scalar(vdj_chain, "vdj_chain")
  verbose <- .get_verbose(verbose)
  vis_args <- .coerce_list_arg(vis_args, "vis_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "vis_")
    vis_args <- .merge_arg_lists(vis_args, res$args, "vis_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "cell_type_")
    vis_args <- .merge_arg_lists(vis_args, res$args, "vis_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      vis_args <- .merge_arg_lists(vis_args, dot_args, "vis_args")
    }
  }
  if (!is.null(vdj_chain)) {
    vis_args$vdj_chain <- .resolve_vdj_chain(vdj_chain)
  }

  if (!dir.exists(qc_dir)) {
    stop("qc_dir not found: ", qc_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  plot_dir <- .ensure_out_dir(plot_dir)
  if (!is.null(summary_path) && !grepl("[/\\\\]", summary_path)) {
    summary_path <- file.path(out_dir, summary_path)
  }

  rds_files <- list.files(qc_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", qc_dir)
  } else if (!is.null(sample_ids)) {
    sample_ids <- unique(as.character(sample_ids))
    sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
    if (!length(sample_ids)) {
      rds_files <- character(0)
    } else {
      rds_samples <- vapply(rds_files, .cohort_sample_id, character(1))
      keep <- rds_samples %in% sample_ids
      if (!any(keep)) {
        .vmsg(verbose, "No matching samples found for sample_ids in ", qc_dir)
      }
      rds_files <- rds_files[keep]
    }
  }
  total <- length(rds_files)
  total <- length(rds_files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".celltypes_vis.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "Cell type visualization for ", rds_path)
      sce <- readRDS(rds_path)

      vis_args_local <- vis_args
      if ("out_dir" %in% names(vis_args_local)) vis_args_local$out_dir <- NULL
      if (is.null(vis_args_local$panel_path) || !nzchar(vis_args_local$panel_path)) {
        vis_args_local$panel_path <- paste0("cell_type_vis_umap_vaf_", sample_id, ".png")
      }
      if (is.null(vis_args_local$cluster_assay_label) || !nzchar(vis_args_local$cluster_assay_label)) {
        vis_args_local$cluster_assay_label <- "VAF assay clustering"
      }
      vis <- do.call(visualize_cell_types, c(list(sce = sce, out_dir = plot_dir), vis_args_local))

      saveRDS(vis, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Cell type visualization error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    })
  }

  if (!is.null(summary_path)) {
    dir.create(dirname(summary_path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(res, summary_path, row.names = FALSE)
  }

  res
}

#' @title Run cell type assignment for a cohort
#'
#' @description
#'
#' Run `assign_cell_types()` for each sample using saved visualization outputs.
#'
#' @param vis_dir character(1); directory with visualization `.rds` files.
#' @param out_dir character(1); output directory for assigned `.rds` files.
#' @param plot_dir character(1); base directory for assignment outputs.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param assign_args list; extra arguments passed to `assign_cell_types()`.
#' @param vdj_chain character(1) or NULL; VDJ chain mode for clonotype-based
#'   seeding/plots: `"full"`, `"heavy"`, or `"light"`.
#' @param ... optional overrides forwarded to `assign_cell_types()`. You can
#'   prefix arguments with `assign_` to avoid name collisions.
#' @param sample_ids character vector or NULL; optional sample IDs to process.
#' @param summary_path character(1) or NULL; output CSV path for the cohort summary
#'   (set to NULL to skip writing).
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, `error`, and silhouette metrics.
#' @examples
#' \donttest{
#' base <- tempfile("cellsync_")
#' qc_dir <- file.path(base, "02_qc")
#' vis_dir <- file.path(base, "02_cell_types_visualization")
#' dir.create(qc_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(qc_dir, "TAP-0000.qc.rds")))
#' cohort_visualize_cell_types(qc_dir = qc_dir, out_dir = vis_dir, verbose = FALSE)
#' res <- cohort_assign_cell_types(vis_dir = vis_dir,
#'                                 out_dir = file.path(base, "02_cell_types"),
#'                                 verbose = FALSE)
#' res[, c("sample_id", "status")]
#' }
#' @export
cohort_assign_cell_types <- function(
  vis_dir = file.path(.default_results_dir(), "02_cell_types_visualization"),
  out_dir = file.path(.default_results_dir(), "02_cell_types"),
  plot_dir = file.path(out_dir, "cell_classification"),
  overwrite = FALSE,
  verbose = TRUE,
  assign_args = list(),
  sample_ids = NULL,
  ...,
  vdj_chain = NULL,
  summary_path = file.path(out_dir, "cohort_assign_cell_types_summary.csv")
) {
  .validate_character_scalar(vis_dir, "vis_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(plot_dir, "plot_dir")
  .validate_character_vec(sample_ids, "sample_ids", allow_null = TRUE, allow_empty = TRUE)
  if (!is.null(summary_path) && length(summary_path) == 1L && is.na(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path) && !nzchar(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path)) .validate_character_scalar(summary_path, "summary_path")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  if (!is.null(vdj_chain)) .validate_character_scalar(vdj_chain, "vdj_chain")
  verbose <- .get_verbose(verbose)
  assign_args <- .coerce_list_arg(assign_args, "assign_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "assign_")
    assign_args <- .merge_arg_lists(assign_args, res$args, "assign_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      assign_args <- .merge_arg_lists(assign_args, dot_args, "assign_args")
    }
  }
  if (!is.null(vdj_chain)) {
    assign_args$vdj_chain <- .resolve_vdj_chain(vdj_chain)
  }

  if (!dir.exists(vis_dir)) {
    stop("vis_dir not found: ", vis_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  plot_dir <- .ensure_out_dir(plot_dir)
  if (!is.null(summary_path) && !grepl("[/\\\\]", summary_path)) {
    summary_path <- file.path(out_dir, summary_path)
  }

  rds_files <- list.files(vis_dir, pattern = "\\.celltypes_vis\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No visualization files found in ", vis_dir)
  } else if (!is.null(sample_ids)) {
    sample_ids <- unique(as.character(sample_ids))
    sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
    if (!length(sample_ids)) {
      rds_files <- character(0)
    } else {
      rds_samples <- vapply(rds_files, .cohort_sample_id, character(1))
      keep <- rds_samples %in% sample_ids
      if (!any(keep)) {
        .vmsg(verbose, "No matching samples found for sample_ids in ", vis_dir)
      }
      rds_files <- rds_files[keep]
    }
  }
  total <- length(rds_files)

  if (is.null(assign_args$assignment_mode)) {
    assign_args$assignment_mode <- "manual"
  }
  if (is.null(assign_args$write_plots)) {
    assign_args$write_plots <- TRUE
  }

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    mean_silhouette = numeric(0),
    silhouette_status = character(0),
    silhouette_n_cells = integer(0),
    silhouette_n_tumor = integer(0),
    silhouette_n_reference = integer(0),
    silhouette_label_source = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".celltypes.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        mean_silhouette = NA_real_,
        silhouette_status = "skipped",
        silhouette_n_cells = NA_integer_,
        silhouette_n_tumor = NA_integer_,
        silhouette_n_reference = NA_integer_,
        silhouette_label_source = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "Cell type assignment for ", rds_path)
      vis <- readRDS(rds_path)
      if (is.null(vis$sce) || is.null(vis$umap) || is.null(vis$clusters)) {
        stop("Visualization output missing sce/umap/clusters.")
      }

      assign_args_local <- assign_args
      if ("out_dir" %in% names(assign_args_local)) assign_args_local$out_dir <- NULL
      panel_path_default <- FALSE
      if (is.null(assign_args_local$panel_path) || !nzchar(assign_args_local$panel_path)) {
        assign_args_local$panel_path <- paste0("cell_type_assign_umap_vaf_", sample_id, ".png")
        panel_path_default <- TRUE
      }
      if (is.null(assign_args_local$cluster_assay_label) || !nzchar(assign_args_local$cluster_assay_label)) {
        assign_args_local$cluster_assay_label <- "VAF assay clustering"
      }
      if (is.null(assign_args_local$cfg)) {
        assign_args_local$cfg <- list(qc_plot_dir = plot_dir, cluster_assay_tag = "vaf")
      } else if (is.list(assign_args_local$cfg) && is.null(assign_args_local$cfg$qc_plot_dir)) {
        assign_args_local$cfg$qc_plot_dir <- plot_dir
      }
      if (is.list(assign_args_local$cfg) && is.null(assign_args_local$cfg$cluster_assay_tag)) {
        assign_args_local$cfg$cluster_assay_tag <- "vaf"
      }
      assign <- do.call(assign_cell_types, c(list(
        sce = vis$sce,
        umap_coords = vis$umap,
        clusters = vis$clusters,
        out_dir = plot_dir
      ), assign_args_local))

      if (!is.null(assign$biology_qc_plot) && file.exists(assign$biology_qc_plot)) {
        bio_ext <- tools::file_ext(assign$biology_qc_plot)
        if (is.null(bio_ext) || !nzchar(bio_ext)) bio_ext <- "png"
        bio_out <- file.path(plot_dir, paste0("qc_biology_panel_", sample_id, ".", bio_ext))
        file.rename(assign$biology_qc_plot, bio_out)
      }

      sil_label_source <- "final"
      sil_summary <- tryCatch({
        cfg_panel <- if (!is.null(assign$config) && is.list(assign$config)) {
          assign$config
        } else {
          default_cell_classification_config(out_dir = plot_dir)
        }

        sil_label_vec <- NULL
        if (!is.null(assign$per_cell) && is.data.frame(assign$per_cell) &&
            all(c("cell", "final_label") %in% colnames(assign$per_cell))) {
          sil_label_vec <- as.character(assign$per_cell$final_label)
          names(sil_label_vec) <- assign$per_cell$cell
        } else if (!is.null(assign$sce)) {
          cd <- tryCatch(SummarizedExperiment::colData(assign$sce), error = function(e) NULL)
          if (!is.null(cd)) {
            if ("final_label" %in% colnames(cd)) {
              sil_label_vec <- as.character(cd$final_label)
              names(sil_label_vec) <- colnames(assign$sce)
            } else if ("cell_classification" %in% colnames(cd)) {
              sil_label_vec <- as.character(cd$cell_classification)
              names(sil_label_vec) <- colnames(assign$sce)
            }
          }
        }

        umap_df <- vis$umap
        if (is.data.frame(umap_df) && "sample" %in% colnames(umap_df) && sample_id %in% umap_df$sample) {
          umap_df <- umap_df[umap_df$sample == sample_id, , drop = FALSE]
        }

        sil_summary <- .cohort_silhouette_summary(umap_df, sil_label_vec)
        sil_label <- ifelse(is.na(sil_summary$mean_silhouette), "NA", sprintf("%.2f", sil_summary$mean_silhouette))
        if (!identical(sil_summary$status, "ok")) {
          sil_label <- paste0(sil_label, " (", sil_summary$status, ")")
        }
        panel_annotation <- paste0("Silhouette (tumor/reference): ", sil_label)
        message("Silhouette (tumor/reference) for ", sample_id, ": ", sil_label)

        if (!is.null(assign$sce)) {
          S4Vectors::metadata(assign$sce)$silhouette <- list(
            mean_silhouette = sil_summary$mean_silhouette,
            status = sil_summary$status,
            n_cells = sil_summary$n_cells,
            n_tumor = sil_summary$n_tumor,
            n_reference = sil_summary$n_reference,
            label_source = sil_label_source,
            sample_id = sample_id
          )
        }

        panel_path <- assign$panel_path
        if (is.character(panel_path) && length(panel_path) == 1L &&
            isTRUE(nzchar(panel_path)) && !is.null(assign$plots) && length(assign$plots)) {
          panel_width <- assign_args_local$panel_width
          panel_height <- assign_args_local$panel_height
          panel_dpi <- suppressWarnings(as.integer(assign_args_local$panel_dpi))
          if (length(panel_dpi) != 1L || !is.finite(panel_dpi) || panel_dpi <= 0) {
            panel_dpi <- 300
          }
          tryCatch(
            .save_umap_panel(
              assign$plots,
              cfg = cfg_panel,
              path = panel_path,
              include_final = TRUE,
              panel_annotation = panel_annotation,
              width = panel_width,
              height = panel_height,
              dpi = panel_dpi
            ),
            error = function(e) {
              message("Panel save warning for ", sample_id, ": ", conditionMessage(e))
              NULL
            }
          )
        }
        sil_summary
      }, error = function(e) {
        message("Silhouette scoring warning for ", sample_id, ": ", conditionMessage(e))
        list(
          mean_silhouette = NA_real_,
          status = "error",
          n_cells = NA_integer_,
          n_tumor = NA_integer_,
          n_reference = NA_integer_
        )
      })

      saveRDS(assign$sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        mean_silhouette = sil_summary$mean_silhouette,
        silhouette_status = sil_summary$status,
        silhouette_n_cells = sil_summary$n_cells,
        silhouette_n_tumor = sil_summary$n_tumor,
        silhouette_n_reference = sil_summary$n_reference,
        silhouette_label_source = sil_label_source,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Cell type assignment error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        mean_silhouette = NA_real_,
        silhouette_status = NA_character_,
        silhouette_n_cells = NA_integer_,
        silhouette_n_tumor = NA_integer_,
        silhouette_n_reference = NA_integer_,
        silhouette_label_source = NA_character_,
        stringsAsFactors = FALSE
      ))
    })
  }

  if (!is.null(summary_path)) {
    dir.create(dirname(summary_path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(res, summary_path, row.names = FALSE)
  }

  res
}

#' @title Run rescue reclustering for a cohort
#'
#' @description
#'
#' Run `assign_cell_types()` and rescue reclustering steps for each sample using
#' saved visualization outputs.
#'
#' @param vis_dir character(1); directory with visualization `.rds` files.
#' @param out_dir character(1); output directory for assigned `.rds` files.
#' @param plot_dir character(1); base directory for assignment outputs.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param vis_args list; extra arguments passed to `visualize_cell_types()` when
#'   recomputing UMAPs/clusters (non-empty triggers recomputation).
#' @param assign_args list; extra arguments passed to `assign_cell_types()`.
#' @param rescue_args list; extra arguments passed to `rescue_recluster_visualize()`.
#' @param ... optional overrides for the rescue workflow. Unprefixed arguments
#'   are applied to `rescue_args` by default. Use `vis_`, `assign_`, or `rescue_`
#'   prefixes to target a specific step.
#' @param sample_ids character vector or NULL; optional sample IDs to process.
#' @param summary_path character(1) or NULL; output CSV path for the cohort summary
#'   (set to NULL to skip writing).
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, `error`, `final_panel_assay`, rescue flag, and silhouette metrics.
#' @examples
#' \donttest{
#' base <- tempfile("cellsync_")
#' qc_dir <- file.path(base, "02_qc")
#' vis_dir <- file.path(base, "02_cell_types_visualization")
#' dir.create(qc_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(qc_dir, "TAP-0000.qc.rds")))
#' cohort_visualize_cell_types(qc_dir = qc_dir, out_dir = vis_dir, verbose = FALSE)
#' ## force_samples re-clusters a sample even when it would not be flagged.
#' res <- cohort_rescue_recluster(vis_dir = vis_dir,
#'                                out_dir = file.path(base, "02_cell_types"),
#'                                rescue_args = list(force_samples = "TAP-0000",
#'                                                   min_cells = 50L),
#'                                verbose = FALSE)
#' res[, c("sample_id", "status")]
#' }
#' @export
cohort_rescue_recluster <- function(
  vis_dir = file.path(.default_results_dir(), "02_cell_types_visualization"),
  out_dir = file.path(.default_results_dir(), "02_cell_types"),
  plot_dir = file.path(out_dir, "cell_classification"),
  overwrite = FALSE,
  verbose = TRUE,
  vis_args = list(),
  assign_args = list(),
  rescue_args = list(),
  sample_ids = NULL,
  ...,
  summary_path = file.path(out_dir, "cohort_rescue_recluster_summary.csv")
) {
  .validate_character_scalar(vis_dir, "vis_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(plot_dir, "plot_dir")
  .validate_character_vec(sample_ids, "sample_ids", allow_null = TRUE, allow_empty = TRUE)
  if (!is.null(summary_path) && length(summary_path) == 1L && is.na(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path) && !nzchar(summary_path)) {
    summary_path <- NULL
  }
  if (!is.null(summary_path)) .validate_character_scalar(summary_path, "summary_path")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  vis_args <- .coerce_list_arg(vis_args, "vis_args")
  assign_args <- .coerce_list_arg(assign_args, "assign_args")
  rescue_args <- .coerce_list_arg(rescue_args, "rescue_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "vis_")
    vis_args <- .merge_arg_lists(vis_args, res$args, "vis_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "assign_")
    assign_args <- .merge_arg_lists(assign_args, res$args, "assign_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "rescue_")
    rescue_args <- .merge_arg_lists(rescue_args, res$args, "rescue_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      rescue_args <- .merge_arg_lists(rescue_args, dot_args, "rescue_args")
    }
  }
  min_cells <- rescue_args$min_cells
  if (is.null(min_cells)) min_cells <- 100L
  .validate_integer_scalar(min_cells, "rescue_args$min_cells", min = 1)
  recompute_vis <- length(vis_args) > 0

  umap_overrides <- (function(args) {
    cfg_args <- if (is.list(args$cfg)) args$cfg else list()
    list(
      umap_min_dist = args$umap_min_dist %||% cfg_args$umap_min_dist,
      umap_n_neighbors = args$umap_n_neighbors %||% cfg_args$umap_n_neighbors,
      umap_metric = args$umap_metric %||% cfg_args$umap_metric
    )
  })(vis_args)

  if (!dir.exists(vis_dir)) {
    stop("vis_dir not found: ", vis_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  plot_dir <- .ensure_out_dir(plot_dir)
  if (!is.null(summary_path) && !grepl("[/\\\\]", summary_path)) {
    summary_path <- file.path(out_dir, summary_path)
  }

  rds_files <- list.files(vis_dir, pattern = "\\.celltypes_vis\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No visualization files found in ", vis_dir)
  } else if (!is.null(sample_ids)) {
    sample_ids <- unique(as.character(sample_ids))
    sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
    if (!length(sample_ids)) {
      rds_files <- character(0)
    } else {
      rds_samples <- vapply(rds_files, .cohort_sample_id, character(1))
      keep <- rds_samples %in% sample_ids
      if (!any(keep)) {
        .vmsg(verbose, "No matching samples found for sample_ids in ", vis_dir)
      }
      rds_files <- rds_files[keep]
    }
  }
  total <- length(rds_files)

  if (is.null(assign_args$assignment_mode)) {
    assign_args$assignment_mode <- "manual"
  }
  if (is.null(assign_args$write_plots)) {
    assign_args$write_plots <- TRUE
  }

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    rescued = logical(0),
    final_panel_assay = character(0),
    mean_silhouette_before = numeric(0),
    silhouette_status_before = character(0),
    silhouette_n_cells_before = integer(0),
    silhouette_n_tumor_before = integer(0),
    silhouette_n_reference_before = integer(0),
    silhouette_n_cells_total_before = integer(0),
    mean_silhouette_after = numeric(0),
    silhouette_status_after = character(0),
    silhouette_n_cells_after = integer(0),
    silhouette_n_tumor_after = integer(0),
    silhouette_n_reference_after = integer(0),
    silhouette_n_cells_total_after = integer(0),
    stringsAsFactors = FALSE
  )
  n_defined <- 0L
  n_rescue <- 0L
  n_skip <- 0L

  format_count <- function(n) {
    n <- suppressWarnings(as.integer(n))
    if (length(n) != 1L || is.na(n)) n <- 0L
    if (n == 1L) {
      "1 sample"
    } else {
      sprintf("%d samples", n)
    }
  }

  pick_silhouette <- function(scores, sample_id) {
    out <- list(
      mean_silhouette = NA_real_,
      status = NA_character_,
      n_cells = NA_integer_,
      n_tumor = NA_integer_,
      n_reference = NA_integer_,
      n_cells_total = NA_integer_
    )
    if (is.null(scores) || !is.data.frame(scores) || !nrow(scores)) {
      return(out)
    }
    row <- scores[scores$sample == sample_id, , drop = FALSE]
    if (!nrow(row)) row <- scores[1, , drop = FALSE]
    if ("mean_silhouette" %in% colnames(row)) out$mean_silhouette <- as.numeric(row$mean_silhouette[1])
    if ("status" %in% colnames(row)) out$status <- as.character(row$status[1])
    if ("n_cells" %in% colnames(row)) out$n_cells <- as.integer(row$n_cells[1])
    if ("n_tumor" %in% colnames(row)) out$n_tumor <- as.integer(row$n_tumor[1])
    if ("n_reference" %in% colnames(row)) out$n_reference <- as.integer(row$n_reference[1])
    if ("n_cells_total" %in% colnames(row)) out$n_cells_total <- as.integer(row$n_cells_total[1])
    out
  }

  build_silhouette_label <- function(sil) {
    label <- if (is.na(sil$mean_silhouette)) "NA" else sprintf("%.2f", sil$mean_silhouette)
    if (!is.null(sil$status) && !is.na(sil$status) && nzchar(sil$status) && !identical(sil$status, "ok")) {
      label <- paste0(label, " (", sil$status, ")")
    }
    label
  }

  compute_preflight_silhouette <- function(assign, umap_raw, sample_id) {
    sil_label_vec <- NULL
    if (!is.null(assign$per_cell) && is.data.frame(assign$per_cell) &&
        all(c("cell", "final_label") %in% colnames(assign$per_cell))) {
      sil_label_vec <- as.character(assign$per_cell$final_label)
      names(sil_label_vec) <- assign$per_cell$cell
    } else if (!is.null(assign$sce)) {
      cd <- tryCatch(SummarizedExperiment::colData(assign$sce), error = function(e) NULL)
      if (!is.null(cd)) {
        if ("final_label" %in% colnames(cd)) {
          sil_label_vec <- as.character(cd$final_label)
          names(sil_label_vec) <- colnames(assign$sce)
        } else if ("cell_classification" %in% colnames(cd)) {
          sil_label_vec <- as.character(cd$cell_classification)
          names(sil_label_vec) <- colnames(assign$sce)
        }
      }
    }

    umap_df <- umap_raw
    if (is.data.frame(umap_df) && "sample" %in% colnames(umap_df) && sample_id %in% umap_df$sample) {
      umap_df <- umap_df[umap_df$sample == sample_id, , drop = FALSE]
    }
    sil_summary <- .cohort_silhouette_summary(umap_df, sil_label_vec)

    n_cells_total <- NA_integer_
    if (!is.null(assign$per_cell) && is.data.frame(assign$per_cell)) {
      n_cells_total <- nrow(assign$per_cell)
    } else if (!is.null(assign$sce)) {
      n_cells_total <- ncol(assign$sce)
    }
    sil_summary$n_cells_total <- as.integer(n_cells_total)
    list(silhouette = sil_summary, n_cells_total = as.integer(n_cells_total))
  }

  inspect_existing_output <- function(path) {
    out <- list(
      has_output = FALSE,
      defined = FALSE,
      mean_silhouette = NA_real_,
      status = NA_character_,
      n_cells = NA_integer_,
      n_tumor = NA_integer_,
      n_reference = NA_integer_,
      n_cells_total = NA_integer_
    )
    if (!file.exists(path)) return(out)
    out$has_output <- TRUE

    obj <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.null(obj)) return(out)
    sce <- NULL
    if (inherits(obj, "SingleCellExperiment")) {
      sce <- obj
    } else if (is.list(obj) && !is.null(obj$sce)) {
      sce <- obj$sce
    }
    if (is.null(sce)) return(out)

    sil <- S4Vectors::metadata(sce)$silhouette
    if (is.list(sil)) {
      if (!is.null(sil$mean_silhouette)) {
        out$mean_silhouette <- suppressWarnings(as.numeric(sil$mean_silhouette))
      }
      if (!is.null(sil$status)) out$status <- as.character(sil$status)
      if (!is.null(sil$n_cells)) out$n_cells <- as.integer(sil$n_cells)
      if (!is.null(sil$n_tumor)) out$n_tumor <- as.integer(sil$n_tumor)
      if (!is.null(sil$n_reference)) out$n_reference <- as.integer(sil$n_reference)
      if (!is.null(sil$n_cells_total)) out$n_cells_total <- as.integer(sil$n_cells_total)
    }

    cd <- tryCatch(SummarizedExperiment::colData(sce), error = function(e) NULL)
    if (!is.null(cd)) {
      label_col <- NULL
      if ("final_label" %in% colnames(cd)) {
        label_col <- "final_label"
      } else if ("cell_classification" %in% colnames(cd)) {
        label_col <- "cell_classification"
      }
      if (!is.null(label_col)) {
        labels <- tolower(trimws(as.character(cd[[label_col]])))
        labels <- labels[!is.na(labels) & nzchar(labels)]
        if (length(labels)) {
          n_tumor <- sum(labels == "tumor")
          n_ref <- sum(labels %in% c("reference", "ref", "normal"))
          out$n_tumor <- if (is.na(out$n_tumor)) n_tumor else out$n_tumor
          out$n_reference <- if (is.na(out$n_reference)) n_ref else out$n_reference
          out$n_cells_total <- if (is.na(out$n_cells_total)) nrow(cd) else out$n_cells_total
          if (n_tumor > 0 && n_ref > 0) out$defined <- TRUE
        }
      }
    }

    if (!is.na(out$mean_silhouette)) out$defined <- TRUE
    out
  }

  panel_width <- assign_args$panel_width
  panel_height <- assign_args$panel_height
  panel_dpi <- suppressWarnings(as.integer(assign_args$panel_dpi))
  if (length(panel_dpi) != 1L || !is.finite(panel_dpi) || panel_dpi <= 0) {
    panel_dpi <- 300
  }
  marker_zscore <- assign_args$marker_zscore
  if (is.null(marker_zscore)) marker_zscore <- FALSE

  max_cells <- rescue_args$max_cells
  if (!is.null(max_cells)) .validate_integer_scalar(max_cells, "rescue_args$max_cells", min = 1)

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".celltypes.rds"))

    existing <- inspect_existing_output(out_path)
    if (!overwrite && isTRUE(existing$has_output) && isTRUE(existing$defined)) {
      .vmsg(verbose, "Skipping existing output with tumor/reference defined: ", out_path)
      n_defined <- n_defined + 1L
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = "tumor_reference_defined",
        rescued = NA,
        final_panel_assay = NA_character_,
        mean_silhouette_before = existing$mean_silhouette,
        silhouette_status_before = existing$status,
        silhouette_n_cells_before = existing$n_cells,
        silhouette_n_tumor_before = existing$n_tumor,
        silhouette_n_reference_before = existing$n_reference,
        silhouette_n_cells_total_before = existing$n_cells_total,
        mean_silhouette_after = NA_real_,
        silhouette_status_after = NA_character_,
        silhouette_n_cells_after = NA_integer_,
        silhouette_n_tumor_after = NA_integer_,
        silhouette_n_reference_after = NA_integer_,
        silhouette_n_cells_total_after = NA_integer_,
        stringsAsFactors = FALSE
      ))
      next
    }
    if (isTRUE(existing$has_output) && !isTRUE(existing$defined) && !overwrite) {
      .vmsg(verbose, "Existing output missing tumor/reference; overwriting: ", out_path)
    }

    tryCatch({
      .vmsg(verbose, "Cell type assignment (pre-rescue) for ", rds_path)
      vis <- readRDS(rds_path)
      if (is.null(vis$sce)) {
        stop("Visualization output missing sce.")
      }
      if (!recompute_vis && (is.null(vis$umap) || is.null(vis$clusters))) {
        stop("Visualization output missing umap/clusters.")
      }
      if (isTRUE(recompute_vis)) {
        .vmsg(verbose, "Recomputing visualization UMAPs/clusters for ", rds_path)
        vis_args_local <- vis_args
        if ("out_dir" %in% names(vis_args_local)) vis_args_local$out_dir <- NULL
        if (is.null(vis_args_local$save_panel)) vis_args_local$save_panel <- FALSE
        if (isTRUE(vis_args_local$save_panel) &&
            (is.null(vis_args_local$panel_path) || !nzchar(vis_args_local$panel_path))) {
          vis_args_local$panel_path <- paste0("cell_type_vis_umap_vaf_", sample_id, ".png")
        }
        if (is.null(vis_args_local$cluster_assay_label) || !nzchar(vis_args_local$cluster_assay_label)) {
          vis_args_local$cluster_assay_label <- "VAF assay clustering"
        }
        vis <- do.call(visualize_cell_types, c(list(sce = vis$sce, out_dir = plot_dir), vis_args_local))
      }
      if (is.null(vis$umap) || is.null(vis$clusters)) {
        stop("Visualization output missing umap/clusters.")
      }

      assign_args_local <- assign_args
      if ("out_dir" %in% names(assign_args_local)) assign_args_local$out_dir <- NULL
      panel_path_default <- FALSE
      if (is.null(assign_args_local$panel_path) || !nzchar(assign_args_local$panel_path)) {
        assign_args_local$panel_path <- paste0("cell_type_assign_umap_vaf_", sample_id, ".png")
        panel_path_default <- TRUE
      }
      if (is.null(assign_args_local$cluster_assay_label) || !nzchar(assign_args_local$cluster_assay_label)) {
        assign_args_local$cluster_assay_label <- "VAF assay clustering"
      }
      if (is.null(assign_args_local$cfg)) {
        assign_args_local$cfg <- list(qc_plot_dir = plot_dir, cluster_assay_tag = "vaf")
      } else if (is.list(assign_args_local$cfg) && is.null(assign_args_local$cfg$qc_plot_dir)) {
        assign_args_local$cfg$qc_plot_dir <- plot_dir
      }
      if (is.list(assign_args_local$cfg) && is.null(assign_args_local$cfg$cluster_assay_tag)) {
        assign_args_local$cfg$cluster_assay_tag <- "vaf"
      }

      assign <- do.call(assign_cell_types, c(list(
        sce = vis$sce,
        umap_coords = vis$umap,
        clusters = vis$clusters,
        out_dir = plot_dir
      ), assign_args_local))

      if (!is.null(assign$biology_qc_plot) && file.exists(assign$biology_qc_plot)) {
        bio_ext <- tools::file_ext(assign$biology_qc_plot)
        if (is.null(bio_ext) || !nzchar(bio_ext)) bio_ext <- "png"
        bio_out <- file.path(plot_dir, paste0("qc_biology_panel_", sample_id, ".", bio_ext))
        file.rename(assign$biology_qc_plot, bio_out)
        assign$biology_qc_plot <- bio_out
      }

      pre <- compute_preflight_silhouette(assign, vis$umap, sample_id)
      sil_before <- pre$silhouette
      n_cells_total <- pre$n_cells_total
      pre_panel_path <- assign$panel_path

      eligible_rescue <- is.na(sil_before$mean_silhouette) &&
        is.finite(n_cells_total) &&
        n_cells_total >= as.integer(min_cells)
      if (!is.null(max_cells)) {
        eligible_rescue <- eligible_rescue && n_cells_total <= as.integer(max_cells)
      }
      if (isTRUE(eligible_rescue)) {
        n_rescue <- n_rescue + 1L
      } else {
        n_skip <- n_skip + 1L
      }

      assay_tag <- if (isTRUE(eligible_rescue)) "protein" else "vaf"
      rescue_vis <- NULL
      rescue_assign <- NULL
      rescued_flag <- FALSE
      sil_after <- sil_before

      if (isTRUE(eligible_rescue)) {
        rescue_args_local <- rescue_args
        if (is.null(rescue_args_local$cfg)) rescue_args_local$cfg <- assign$config
        if (is.null(rescue_args_local$umap_coords)) rescue_args_local$umap_coords <- vis$umap
        if (is.list(rescue_args_local$cfg) && (is.null(rescue_args_local$cfg$cluster_assay_tag) ||
          !nzchar(rescue_args_local$cfg$cluster_assay_tag) ||
          tolower(rescue_args_local$cfg$cluster_assay_tag) == "vaf")) {
          rescue_args_local$cfg$cluster_assay_tag <- "protein"
        }
        if (is.list(rescue_args_local$cfg) && (is.null(rescue_args_local$cfg$cluster_assay_label) ||
          !nzchar(rescue_args_local$cfg$cluster_assay_label) ||
          grepl("vaf", tolower(rescue_args_local$cfg$cluster_assay_label)))) {
          rescue_args_local$cfg$cluster_assay_label <- "Protein assay clustering"
        }
        if (is.list(rescue_args_local$cfg)) {
          if (!is.null(umap_overrides$umap_min_dist) &&
              is.null(rescue_args_local$cfg$umap_min_dist)) {
            rescue_args_local$cfg$umap_min_dist <- umap_overrides$umap_min_dist
          }
          if (!is.null(umap_overrides$umap_n_neighbors) &&
              is.null(rescue_args_local$cfg$umap_n_neighbors)) {
            rescue_args_local$cfg$umap_n_neighbors <- umap_overrides$umap_n_neighbors
          }
          if (!is.null(umap_overrides$umap_metric) &&
              is.null(rescue_args_local$cfg$umap_metric)) {
            rescue_args_local$cfg$umap_metric <- umap_overrides$umap_metric
          }
        }

        rescue_vis_args <- rescue_args_local
        rescue_vis_args$write_plots <- NULL
        if (is.null(rescue_vis_args$save_panel)) rescue_vis_args$save_panel <- FALSE
        rescue_vis <- do.call(rescue_recluster_visualize,
                              c(list(clustered = assign, out_dir = plot_dir), rescue_vis_args))

        rescue_assign_args <- assign_args_local
        if ("out_dir" %in% names(rescue_assign_args)) rescue_assign_args$out_dir <- NULL
        if (is.null(rescue_assign_args$assignment_mode) ||
            (tolower(as.character(rescue_assign_args$assignment_mode)) == "manual" &&
             is.null(rescue_assign_args$assignment_spec))) {
          rescue_assign_args$assignment_mode <- "automatic"
        }
        if (is.null(rescue_assign_args$save_panel)) rescue_assign_args$save_panel <- FALSE
        sparsity_arg_names <- c(
          "vdj_sparsity_correction",
          "vdj_sparsity_tumor_seed_frac_min",
          "vdj_sparsity_non_seed_frac_min",
          "vdj_sparsity_min_seed_total",
          "vdj_sparsity_min_tumor_seed_n"
        )
        for (nm in sparsity_arg_names) {
          if (is.null(rescue_assign_args[[nm]]) && !is.null(rescue_args_local[[nm]])) {
            rescue_assign_args[[nm]] <- rescue_args_local[[nm]]
          }
        }
        if (is.null(rescue_assign_args$cfg)) rescue_assign_args$cfg <- rescue_args_local$cfg %||% assign$config
        if (is.null(rescue_assign_args$cluster_assay_label) || !nzchar(rescue_assign_args$cluster_assay_label) ||
            grepl("vaf", tolower(rescue_assign_args$cluster_assay_label))) {
          rescue_assign_args$cluster_assay_label <- "Protein assay clustering"
        }
        if (is.null(rescue_assign_args$cfg) || !is.list(rescue_assign_args$cfg)) {
          rescue_assign_args$cfg <- list()
        }
        rescue_assign_args$cfg$cluster_assay_tag <- "protein"
        rescue_assign_args$cfg$cluster_assay_label <- "Protein assay clustering"
        if (is.null(rescue_assign_args$protein_assay) && !is.null(rescue_args_local$protein_assay)) {
          rescue_assign_args$protein_assay <- rescue_args_local$protein_assay
        }
        if (is.null(rescue_assign_args$panel_path) || !nzchar(rescue_assign_args$panel_path) ||
            grepl("vaf", basename(rescue_assign_args$panel_path), ignore.case = TRUE)) {
          rescue_assign_args$panel_path <- paste0("cell_type_assign_umap_protein_", sample_id, ".png")
        }
        rescue_assign <- do.call(rescue_recluster_assign,
                                 c(list(clustered = assign, rescue_vis = rescue_vis, out_dir = plot_dir),
                                   rescue_assign_args))

        rescued_flag <- length(rescue_assign$rescued_samples %||% character(0)) > 0
        sil_after <- pick_silhouette(rescue_assign$silhouette_after$scores, sample_id)
      }
      if (isTRUE(eligible_rescue) && !isTRUE(rescued_flag)) {
        assay_tag <- "vaf"
      }

      final <- assign
      cfg_final <- assign$config
      plots <- assign$plots
      panel_path <- assign$panel_path
      if (panel_path_default) {
        panel_path <- file.path(plot_dir, paste0("cell_type_assign_umap_", assay_tag, "_", sample_id, ".png"))
      }

      if (isTRUE(eligible_rescue) && isTRUE(rescued_flag) && !is.null(rescue_assign)) {
        final <- rescue_assign
        cfg_final <- rescue_assign$config %||% assign$config
        plots <- rescue_assign$plots
      }

      if (isTRUE(rescued_flag)) {
        if (is.null(panel_path) || !nzchar(panel_path) ||
            identical(panel_path, pre_panel_path) ||
            grepl("vaf", basename(panel_path), ignore.case = TRUE)) {
          panel_path <- file.path(plot_dir, paste0("cell_type_assign_umap_protein_", sample_id, ".png"))
        }
      }

      if (!is.null(final$sce)) {
        S4Vectors::metadata(final$sce)$silhouette <- list(
          mean_silhouette = sil_after$mean_silhouette,
          status = sil_after$status,
          n_cells = sil_after$n_cells,
          n_tumor = sil_after$n_tumor,
          n_reference = sil_after$n_reference,
          label_source = "final",
          sample_id = sample_id
        )
      }

      sil_label <- build_silhouette_label(sil_after)
      panel_annotation <- paste0("Silhouette (tumor/reference): ", sil_label)
      score_origin <- if (isTRUE(rescued_flag)) "post-rescue (protein)" else "pre-rescue (vaf)"
      message("Silhouette (tumor/reference) for ", sample_id, " (", score_origin, "): ", sil_label)

      if (is.character(panel_path) && length(panel_path) == 1L &&
          isTRUE(nzchar(panel_path)) && !is.null(plots) && length(plots)) {
        tryCatch(
          .save_umap_panel(
            plots,
            cfg = cfg_final,
            path = panel_path,
            include_final = TRUE,
            panel_annotation = panel_annotation,
            width = panel_width,
            height = panel_height,
            dpi = panel_dpi
          ),
          error = function(e) {
            message("Panel save warning for ", sample_id, ": ", conditionMessage(e))
            NULL
          }
        )
      }

      if (!is.null(final$biology_qc_plot) && file.exists(final$biology_qc_plot)) {
        bio_ext <- tools::file_ext(final$biology_qc_plot)
        if (is.null(bio_ext) || !nzchar(bio_ext)) bio_ext <- "png"
        bio_out <- file.path(plot_dir, paste0("qc_biology_panel_", sample_id, ".", bio_ext))
        file.rename(final$biology_qc_plot, bio_out)
        final$biology_qc_plot <- bio_out
      }

      saveRDS(final$sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        rescued = rescued_flag,
        final_panel_assay = assay_tag,
        mean_silhouette_before = sil_before$mean_silhouette,
        silhouette_status_before = sil_before$status,
        silhouette_n_cells_before = sil_before$n_cells,
        silhouette_n_tumor_before = sil_before$n_tumor,
        silhouette_n_reference_before = sil_before$n_reference,
        silhouette_n_cells_total_before = sil_before$n_cells_total,
        mean_silhouette_after = sil_after$mean_silhouette,
        silhouette_status_after = sil_after$status,
        silhouette_n_cells_after = sil_after$n_cells,
        silhouette_n_tumor_after = sil_after$n_tumor,
        silhouette_n_reference_after = sil_after$n_reference,
        silhouette_n_cells_total_after = sil_after$n_cells_total,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Cell type rescue reclustering error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        rescued = NA,
        final_panel_assay = NA_character_,
        mean_silhouette_before = NA_real_,
        silhouette_status_before = NA_character_,
        silhouette_n_cells_before = NA_integer_,
        silhouette_n_tumor_before = NA_integer_,
        silhouette_n_reference_before = NA_integer_,
        silhouette_n_cells_total_before = NA_integer_,
        mean_silhouette_after = NA_real_,
        silhouette_status_after = NA_character_,
        silhouette_n_cells_after = NA_integer_,
        silhouette_n_tumor_after = NA_integer_,
        silhouette_n_reference_after = NA_integer_,
        silhouette_n_cells_total_after = NA_integer_,
        stringsAsFactors = FALSE
      ))
    })
  }

  if (total > 0) {
    .vmsg(verbose, format_count(n_defined), " already have tumor and reference cells defined.")
    .vmsg(verbose, format_count(n_rescue),
          " will be reclustered in attempt to identify tumor and reference cells.")
    if (is.null(max_cells)) {
      .vmsg(verbose, format_count(n_skip),
            " will not be reclustered because they do not meet the minimum cell requirement (minimum number of cells can be changed through the rescue argument \"min_cells\"; current min_cells = ",
            min_cells, ").")
    } else {
      .vmsg(verbose, format_count(n_skip),
            " will not be reclustered because they do not meet the rescue thresholds (min_cells = ",
            min_cells, ", max_cells = ", max_cells, ").")
    }
  }

  if (!is.null(summary_path)) {
    dir.create(dirname(summary_path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(res, summary_path, row.names = FALSE)
  }

  res
}

#' @title Run CNV for a cohort of QC-filtered SCE files
#'
#' @description
#'
#' Calculate single-cell CNV profiles for each sample.
#'
#' @param qc_dir character(1); directory with per-sample `.rds` files that carry
#'   a `cell_classification` column (the reference cells are the copy-number
#'   baseline). Defaults to the output of `cohort_assign_cell_types()`.
#' @param out_dir character(1); output directory for CNV `.rds` files.
#' @param plot_dir character(1); output directory for CNV plots.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param make_plots logical(1); whether to generate CNV plots.
#' @param plot_args list; extra arguments passed to `plot_sc_segmented_cnv_profile()`.
#' @param cnv_args list; extra arguments passed to `calculate_SC_CN_PaperMethod_Centered()`.
#' @param ... optional overrides forwarded to CNV computation/plotting. Unprefixed
#'   arguments are applied to `cnv_args`; use `plot_` to target plot arguments and
#'   `report_` to target report arguments.
#' @param sample_ids character vector or NULL; optional sample IDs to process.
#' @param write_report logical(1); whether to run `cohort_cnv_report()` after CNV.
#' @param report_dir character(1) or NULL; output directory for the CNV report.
#' @param report_args list; extra arguments passed to `cohort_cnv_report()`.
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `plot_path`, `status`, and `error`.
#' @examples
#' \donttest{
#' base <- tempfile("cellsync_")
#' ct_dir <- file.path(base, "02_cell_types")
#' dir.create(ct_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(ct_dir, "TAP-0000.celltypes.rds")))
#' res <- cohort_cnv(qc_dir = ct_dir, out_dir = file.path(base, "03_cnv"),
#'                   verbose = FALSE)
#' res[, c("sample_id", "status")]
#' }
#' @export
cohort_cnv <- function(
  qc_dir = file.path(.default_results_dir(), "02_cell_types"),
  out_dir = file.path(.default_results_dir(), "03_cnv"),
  plot_dir = file.path(out_dir, "segmented_profiles"),
  overwrite = FALSE,
  verbose = TRUE,
  make_plots = TRUE,
  plot_args = list(),
  cnv_args = list(),
  sample_ids = NULL,
  ...,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list()
) {
  .validate_character_scalar(qc_dir, "qc_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(plot_dir, "plot_dir")
  .validate_character_vec(sample_ids, "sample_ids", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  .validate_logical_scalar(make_plots, "make_plots")
  .validate_logical_scalar(write_report, "write_report")
  .validate_character_scalar(report_dir, "report_dir", allow_null = TRUE, allow_empty = TRUE)
  verbose <- .get_verbose(verbose)
  plot_args <- .coerce_list_arg(plot_args, "plot_args")
  cnv_args <- .coerce_list_arg(cnv_args, "cnv_args")
  report_args <- .coerce_list_arg(report_args, "report_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "plot_")
    plot_args <- .merge_arg_lists(plot_args, res$args, "plot_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "report_")
    report_args <- .merge_arg_lists(report_args, res$args, "report_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      cnv_args <- .merge_arg_lists(cnv_args, dot_args, "cnv_args")
    }
  }

  if (!dir.exists(qc_dir)) {
    stop("qc_dir not found: ", qc_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  if (isTRUE(make_plots)) {
    plot_dir <- .ensure_out_dir(plot_dir)
  }

  rds_files <- list.files(qc_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", qc_dir)
  } else if (!is.null(sample_ids)) {
    sample_ids <- unique(as.character(sample_ids))
    sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
    if (!length(sample_ids)) {
      rds_files <- character(0)
    } else {
      rds_samples <- vapply(rds_files, .cohort_sample_id, character(1))
      keep <- rds_samples %in% sample_ids
      if (!any(keep)) {
        .vmsg(verbose, "No matching samples found for sample_ids in ", qc_dir)
      }
      rds_files <- rds_files[keep]
    }
  }
  total <- length(rds_files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    plot_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".cnv.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        plot_path = NA_character_,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "CNV for ", rds_path)
      sce <- readRDS(rds_path)
      sce <- do.call(calculate_SC_CN_PaperMethod_Centered, c(list(sce = sce), cnv_args))
      plot_path <- NA_character_
      if (isTRUE(make_plots)) {
        plot_args_local <- plot_args
        if ("out_dir" %in% names(plot_args_local)) plot_args_local$out_dir <- NULL
        if ("sce" %in% names(plot_args_local)) plot_args_local$sce <- NULL
        if ("verbose" %in% names(plot_args_local)) plot_args_local$verbose <- NULL
        if (is.null(plot_args_local$cnv_altExp_name)) {
          plot_args_local$cnv_altExp_name <- cnv_args$cnv_altExp_name %||% "CNV"
        }
        plot_res <- do.call(plot_sc_segmented_cnv_profile,
                            c(list(sce = sce, out_dir = plot_dir, verbose = verbose), plot_args_local))
        if (!is.null(plot_res$paths) && is.list(plot_res$paths)) {
          if (sample_id %in% names(plot_res$paths)) {
            plot_path <- plot_res$paths[[sample_id]]
          } else if (length(plot_res$paths)) {
            plot_path <- plot_res$paths[[1]]
          }
        }
      }
      saveRDS(sce, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        plot_path = plot_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("CNV error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        plot_path = NA_character_,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    })
  }

  if (isTRUE(write_report) && exists("cohort_cnv_report", mode = "function")) {
    if (is.null(report_dir) || !nzchar(report_dir)) {
      report_dir <- file.path(dirname(out_dir), "cohort_report", "02_cnv")
    }
    report_res <- tryCatch(
      do.call(
        cohort_cnv_report,
        c(list(
          cnv_dir = out_dir,
          out_dir = report_dir,
          overwrite = overwrite,
          verbose = verbose
        ), report_args)
      ),
      error = function(e) {
        warning("CNV report generation failed: ", conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    attr(res, "cnv_report") <- report_res
  }

  res
}

#' @title Run clone inference for a cohort
#'
#' @description
#'
#' Run `infer_clones()` for each sample and save the full result list.
#'
#' @param somatic_dir character(1); directory with somatic `.rds` files
#'   (from `cohort_somatic()`), or SCE `.rds` files.
#' @param out_dir character(1); output directory for clone `.rds` files and
#'   clone output files.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param clone_args list; extra arguments passed to `infer_clones()`.
#' @param ... optional overrides forwarded to `infer_clones()`. You can prefix
#'   arguments with `clone_` to avoid name collisions, or `report_` to target the
#'   report step.
#' @param sample_ids character vector or NULL; optional sample IDs to process.
#' @param write_report logical(1); whether to run `cohort_clone_report()` after cloning.
#' @param report_dir character(1) or NULL; output directory for the clone report.
#' @param report_args list; extra arguments passed to `cohort_clone_report()`.
#' @param cn_subclones logical(1); whether to split SNV clones by subclonal
#'   copy-number losses/LOH with `add_cn_subclones()` after `infer_clones()`
#'   (default TRUE). The saved result then holds the final clones in
#'   `clone_info$cell2clone`, the SNV clones in `clone_info$cell2clone_snv`, and
#'   the CN evidence in `clone_info$cn_subclones`.
#' @param cn_subclone_args list; extra arguments passed to `add_cn_subclones()`
#'   (and from there to `infer_cn_subclones()`), e.g. `h5_path` or thresholds.
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `status`, and `error`.
#' @examples
#' res_dir <- tempfile("results_")
#' dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
#' cohort_somatic(cnv_dir = file.path(res_dir, "03_cnv"),
#'                out_dir = file.path(res_dir, "04_somatic"), verbose = FALSE)
#' res <- cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
#'                      out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
#' res[, c("sample_id", "status")]
#' @export
cohort_clones <- function(
  somatic_dir = file.path(.default_results_dir(), "04_somatic"),
  out_dir = file.path(.default_results_dir(), "05_clones"),
  overwrite = FALSE,
  verbose = TRUE,
  clone_args = list(),
  sample_ids = NULL,
  ...,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list(),
  cn_subclones = TRUE,
  cn_subclone_args = list()
) {
  .validate_character_scalar(somatic_dir, "somatic_dir")
  .validate_logical_scalar(cn_subclones, "cn_subclones")
  cn_subclone_args <- .coerce_list_arg(cn_subclone_args, "cn_subclone_args")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_vec(sample_ids, "sample_ids", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  .validate_logical_scalar(write_report, "write_report")
  .validate_character_scalar(report_dir, "report_dir", allow_null = TRUE, allow_empty = TRUE)
  verbose <- .get_verbose(verbose)
  clone_args <- .coerce_list_arg(clone_args, "clone_args")
  report_args <- .coerce_list_arg(report_args, "report_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "clone_")
    clone_args <- .merge_arg_lists(clone_args, res$args, "clone_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "report_")
    report_args <- .merge_arg_lists(report_args, res$args, "report_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      clone_args <- .merge_arg_lists(clone_args, dot_args, "clone_args")
    }
  }

  if (!dir.exists(somatic_dir)) {
    stop("somatic_dir not found: ", somatic_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)

  rds_files <- list.files(somatic_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", somatic_dir)
  } else if (!is.null(sample_ids)) {
    sample_ids <- unique(as.character(sample_ids))
    sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
    if (!length(sample_ids)) {
      rds_files <- character(0)
    } else {
      rds_samples <- vapply(rds_files, .cohort_sample_id, character(1))
      keep <- rds_samples %in% sample_ids
      if (!any(keep)) {
        .vmsg(verbose, "No matching samples found for sample_ids in ", somatic_dir)
      }
      rds_files <- rds_files[keep]
    }
  }
  total <- length(rds_files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".clones.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "Clone inference for ", rds_path)
      obj <- readRDS(rds_path)
      if (is.list(obj) && !is.null(obj$sce)) {
        sce <- obj$sce
      } else if (inherits(obj, "SingleCellExperiment")) {
        sce <- obj
      } else {
        stop("Input RDS does not contain a SingleCellExperiment.", call. = FALSE)
      }

      clone_args_use <- clone_args
      if (is.null(clone_args_use$out_dir)) clone_args_use$out_dir <- out_dir
      clone_res <- do.call(infer_clones, c(list(sce = sce, verbose = verbose), clone_args_use))
      if (isTRUE(cn_subclones)) {
        clone_res <- .run_cn_subclone_step(clone_res, cn_subclone_args, verbose = verbose)
      }
      saveRDS(clone_res, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Clone inference error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    })
  }

  if (isTRUE(write_report) && exists("cohort_clone_report", mode = "function")) {
    if (is.null(report_dir) || !nzchar(report_dir)) {
      report_dir <- file.path(dirname(out_dir), "cohort_report", "04_clones")
    }
    report_res <- tryCatch(
      do.call(
        cohort_clone_report,
        c(list(
          clones_dir = out_dir,
          out_dir = report_dir,
          overwrite = overwrite,
          verbose = verbose
        ), report_args)
      ),
      error = function(e) {
        warning("Clone report generation failed: ", conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    attr(res, "clone_report") <- report_res
  }

  res
}

#' @title Run somatic classification for a cohort
#'
#' @description
#'
#' Classify somatic variants for each sample and save the full result list.
#'
#' @param cnv_dir character(1); directory with CNV `.rds` files.
#' @param out_dir character(1); output directory for somatic `.rds` files.
#' @param plot_dir character(1); output directory for somatic enrichment plots.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param make_plots logical(1); whether to generate enrichment plots.
#' @param plot_width numeric(1); plot width in inches.
#' @param plot_height numeric(1); plot height in inches.
#' @param plot_dpi integer(1); plot DPI.
#' @param somatic_args list; extra arguments passed to `classify_variants_and_collect()`.
#' @param plot_args list; extra arguments passed to `make_variant_enrichment_plot()`.
#' @param ... optional overrides forwarded to somatic calling/plotting. Unprefixed
#'   arguments are applied to `somatic_args`; use `plot_` to target plot arguments
#'   and `report_` to target report arguments.
#' @param sample_ids character vector or NULL; optional sample IDs to process.
#' @param write_report logical(1); whether to run `cohort_genotype_protein_report()` after somatic calling.
#' @param report_dir character(1) or NULL; output directory for the genotype-protein report.
#' @param report_args list; extra arguments passed to `cohort_genotype_protein_report()`.
#' @param gc_after_each logical(1); run garbage collection after each sample (default TRUE).
#' @return data.frame with columns `sample_id`, `input_path`, `output_path`,
#'   `plot_path`, `status`, and `error`.
#' @examples
#' base <- tempfile("cellsync_")
#' cnv_dir <- file.path(base, "03_cnv")
#' dir.create(cnv_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(cnv_dir, "TAP-0000.cnv.rds")))
#' res <- cohort_somatic(cnv_dir = cnv_dir,
#'                       out_dir = file.path(base, "04_somatic"),
#'                       verbose = FALSE)
#' res[, c("sample_id", "status")]
#' @export
cohort_somatic <- function(
  cnv_dir = file.path(.default_results_dir(), "03_cnv"),
  out_dir = file.path(.default_results_dir(), "04_somatic"),
  plot_dir = file.path(out_dir, "somatic_plots"),
  overwrite = FALSE,
  verbose = TRUE,
  make_plots = TRUE,
  plot_width = 12,
  plot_height = 8,
  plot_dpi = 300,
  somatic_args = list(),
  plot_args = list(),
  sample_ids = NULL,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list(),
  ...,
  gc_after_each = TRUE
) {
  .validate_character_scalar(cnv_dir, "cnv_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(plot_dir, "plot_dir")
  .validate_character_vec(sample_ids, "sample_ids", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  .validate_logical_scalar(make_plots, "make_plots")
  .validate_numeric_scalar(plot_width, "plot_width", min = 0)
  .validate_numeric_scalar(plot_height, "plot_height", min = 0)
  .validate_integer_scalar(plot_dpi, "plot_dpi", min = 1)
  .validate_logical_scalar(write_report, "write_report")
  .validate_logical_scalar(gc_after_each, "gc_after_each")
  .validate_character_scalar(report_dir, "report_dir", allow_null = TRUE, allow_empty = TRUE)
  verbose <- .get_verbose(verbose)
  somatic_args <- .coerce_list_arg(somatic_args, "somatic_args")
  plot_args <- .coerce_list_arg(plot_args, "plot_args")
  report_args <- .coerce_list_arg(report_args, "report_args")
  dot_args <- list(...)
  if (length(dot_args)) {
    res <- .extract_prefixed_args(dot_args, "plot_")
    plot_args <- .merge_arg_lists(plot_args, res$args, "plot_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "report_")
    report_args <- .merge_arg_lists(report_args, res$args, "report_args")
    dot_args <- res$remaining
    res <- .extract_prefixed_args(dot_args, "somatic_")
    somatic_args <- .merge_arg_lists(somatic_args, res$args, "somatic_args")
    dot_args <- res$remaining
    if (length(dot_args)) {
      somatic_args <- .merge_arg_lists(somatic_args, dot_args, "somatic_args")
    }
  }

  if (!dir.exists(cnv_dir)) {
    stop("cnv_dir not found: ", cnv_dir, call. = FALSE)
  }

  out_dir <- .ensure_out_dir(out_dir)
  if (isTRUE(make_plots)) {
    plot_dir <- .ensure_out_dir(plot_dir)
  }

  rds_files <- list.files(cnv_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", cnv_dir)
  } else if (!is.null(sample_ids)) {
    sample_ids <- unique(as.character(sample_ids))
    sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
    if (!length(sample_ids)) {
      rds_files <- character(0)
    } else {
      rds_samples <- vapply(rds_files, .cohort_sample_id, character(1))
      keep <- rds_samples %in% sample_ids
      if (!any(keep)) {
        .vmsg(verbose, "No matching samples found for sample_ids in ", cnv_dir)
      }
      rds_files <- rds_files[keep]
    }
  }
  total <- length(rds_files)

  res <- data.frame(
    sample_id = character(0),
    input_path = character(0),
    output_path = character(0),
    plot_path = character(0),
    status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(rds_files)) {
    rds_path <- rds_files[[i]]
    .vmsg(verbose, "Processing file ", rds_path, " (sample ", i, " of ", total, ").")
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0(sample_id, ".somatic.rds"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        plot_path = NA_character_,
        status = "skipped",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
      next
    }

    tryCatch({
      .vmsg(verbose, "Somatic classification for ", rds_path)
      sce <- readRDS(rds_path)
      somatic_res <- do.call(classify_variants_and_collect, c(list(sce = sce), somatic_args))
      plot_path <- NA_character_
      if (isTRUE(make_plots)) {
        if (!requireNamespace("ggplot2", quietly = TRUE)) {
          warning("ggplot2 not available; somatic plot not saved for ", sample_id, ".", call. = FALSE)
        } else if (!is.null(somatic_res$plot.df) && nrow(somatic_res$plot.df)) {
          plot_args_local <- plot_args
          if ("plot.df" %in% names(plot_args_local)) plot_args_local$plot.df <- NULL
          if ("verbose" %in% names(plot_args_local)) plot_args_local$verbose <- NULL
          som_plot <- do.call(
            make_variant_enrichment_plot,
            c(list(plot.df = somatic_res$plot.df, verbose = verbose), plot_args_local)
          )
          if (!is.null(som_plot$plot)) {
            plot_path <- file.path(plot_dir, paste0("somatic_enrichment_", sample_id, ".png"))
            dims <- .cap_plot_dims(plot_width, plot_height)
            ggplot2::ggsave(plot_path, som_plot$plot, width = dims$width, height = dims$height, dpi = plot_dpi)
          } else {
            warning("Somatic plot object is NULL; no plot saved for ", sample_id, ".", call. = FALSE)
          }
        } else {
          warning("Somatic plot data is empty; no plot saved for ", sample_id, ".", call. = FALSE)
        }
      }
      saveRDS(somatic_res, out_path)
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        plot_path = plot_path,
        status = "saved",
        error = NA_character_,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      message("Somatic error for ", rds_path, ": ", conditionMessage(e))
      res <- rbind(res, data.frame(
        sample_id = sample_id,
        input_path = rds_path,
        output_path = out_path,
        plot_path = NA_character_,
        status = "error",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ))
    }, finally = {
      if (isTRUE(gc_after_each)) {
        rm(list = intersect(c("sce", "somatic_res", "som_plot"), ls()), envir = environment())
        gc(verbose = FALSE)
      }
    })
  }

  if (isTRUE(write_report) && exists("cohort_genotype_protein_report", mode = "function")) {
    if (is.null(report_dir) || !nzchar(report_dir)) {
      report_dir <- file.path(dirname(out_dir), "cohort_report", "03_geno_protein")
    }
    clones_dir_use <- file.path(dirname(out_dir), "clones")
    if (!dir.exists(clones_dir_use)) {
      alt <- file.path(dirname(out_dir), "05_clones")
      if (dir.exists(alt)) clones_dir_use <- alt
    }
    report_res <- tryCatch(
      do.call(
        cohort_genotype_protein_report,
        c(list(
          somatic_dir = out_dir,
          clones_dir = clones_dir_use,
          out_dir = report_dir,
          overwrite = overwrite,
          verbose = verbose
        ), report_args)
      ),
      error = function(e) {
        warning("Genotype-protein report generation failed: ", conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    attr(res, "geno_protein_report") <- report_res
  }

  res
}
