#' @title Run end-to-end MM analysis pipeline
#'
#' @description
#'
#' Orchestrate import, QC, annotation, protein/VDJ processing, CNV, somatic calls,
#' and clone inference.
#'
#' @param sce SingleCellExperiment or NULL; input object (if NULL, `h5_dir` is used).
#' @param h5_dir character(1) or NULL; directory or file path to Mission Bio H5.
#' @param out_dir character(1) or NULL; output directory for results.
#' @param run_qc logical(1); run QC metrics and plots.
#' @param run_basic_annotation logical(1); run in-R variant annotation.
#' @param run_annovar logical(1); run ANNOVAR-based annotation.
#' @param run_vdj logical(1); add VDJ-derived clonotypes.
#' @param run_protein logical(1); normalize Protein altExp.
#' @param run_cell_types logical(1); infer cell types.
#' @param run_cnv logical(1); run CNV processing.
#' @param run_somatic logical(1); run somatic classification.
#' @param run_clones logical(1); run clone inference.
#' @param chain_path character(1) or NULL; liftover chain file path.
#' @param chain_url character(1) or NULL; liftover chain file URL.
#' @param genome_from character(1); source build for liftover.
#' @param genome_to character(1); target build for liftover.
#' @param annovar_db_path character(1) or NULL; ANNOVAR humandb path.
#' @param annovar_protocols character vector or NULL; ANNOVAR protocols.
#' @param annovar_operations character vector or NULL; ANNOVAR operations.
#' @param annovar_multianno_path character(1) or NULL; precomputed multianno file.
#' @param qc_args list; arguments for `qc_compute()`.
#' @param qc_plot_args list; arguments for `qc_plot()`.
#' @param annovar_args list; arguments for `add_annovar_annotations()`.
#' @param basic_annotation_args list; arguments for `annotate_variants_basic()`.
#' @param vdj_args list; arguments for `add_vdj_to_coldata()`.
#' @param protein_args list; arguments for `process_protein()`.
#' @param cell_type_args list; arguments for `infer_cell_types()`.
#' @param gc_args list; arguments for `add_gc_content_to_cnv()`.
#' @param cnv_args list; arguments for `calculate_SC_CN_PaperMethod_Centered()`.
#' @param somatic_args list; arguments for `classify_variants_and_collect()`.
#' @param clone_args list; arguments for `infer_clones()`.
#' @param run_cn_subclones logical(1); when clones are inferred, also split SNV
#'   clones by subclonal copy-number losses/LOH with `add_cn_subclones()`
#'   (default TRUE).
#' @param cn_subclone_args list; arguments for `add_cn_subclones()`.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... prefixed arguments forwarded to sub-steps (e.g., `qc_`, `annovar_`).
#' @return list containing the updated `sce`, `paths`, and step-specific outputs.
#' @details Writes outputs under `out_dir` and may modify `sce` by adding assays,
#'   rowData/colData fields, and metadata from each step.
#' @examples
#' \donttest{
#' h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
#' res <- run_mm_pipeline(h5_dir = h5, out_dir = tempfile(),
#'                        run_basic_annotation = FALSE, run_cnv = FALSE,
#'                        verbose = FALSE)
#' table(res$sce$cell_classification)
#' }
#' @export
run_mm_pipeline <- function(
  sce = NULL,
  h5_dir = NULL,
  out_dir = NULL,
  run_qc = TRUE,
  run_basic_annotation = TRUE,
  run_annovar = FALSE,
  run_vdj = TRUE,
  run_protein = TRUE,
  run_cell_types = TRUE,
  run_cnv = TRUE,
  run_somatic = TRUE,
  run_clones = FALSE,
  chain_path = NULL,
  chain_url = NULL,
  genome_from = "hg19",
  genome_to = "hg38",
  annovar_db_path = NULL,
  annovar_protocols = NULL,
  annovar_operations = NULL,
  annovar_multianno_path = NULL,
  qc_args = list(),
  qc_plot_args = list(),
  annovar_args = list(),
  basic_annotation_args = list(),
  vdj_args = list(),
  protein_args = list(),
  cell_type_args = list(),
  gc_args = list(),
  cnv_args = list(),
  somatic_args = list(),
  clone_args = list(),
  run_cn_subclones = TRUE,
  cn_subclone_args = list(),
  verbose = TRUE,
  ...
) {
  .validate_logical_scalar(run_cn_subclones, "run_cn_subclones")
  cn_subclone_args <- .coerce_list_arg(cn_subclone_args, "cn_subclone_args")
  .validate_logical_scalar(run_qc, "run_qc")
  .validate_logical_scalar(run_basic_annotation, "run_basic_annotation")
  .validate_logical_scalar(run_annovar, "run_annovar")
  .validate_logical_scalar(run_vdj, "run_vdj")
  .validate_logical_scalar(run_protein, "run_protein")
  .validate_logical_scalar(run_cell_types, "run_cell_types")
  .validate_logical_scalar(run_cnv, "run_cnv")
  .validate_logical_scalar(run_somatic, "run_somatic")
  .validate_logical_scalar(run_clones, "run_clones")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Starting mm pipeline...")

  if (is.null(out_dir)) {
    out_dir <- file.path(.default_results_dir(), "mm_pipeline_outputs")
  }
  .validate_character_scalar(out_dir, "out_dir")
  out_dir <- .ensure_out_dir(out_dir)

  dot_args <- list(...)
  res <- .extract_prefixed_args(dot_args, "qc_plot_")
  qc_plot_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "qc_")
  qc_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "annovar_")
  annovar_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "basic_annotation_")
  basic_annotation_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "vdj_")
  vdj_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "protein_")
  protein_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "cell_type_")
  cell_type_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "gc_")
  gc_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "cnv_")
  cnv_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "somatic_")
  somatic_overrides <- res$args
  dot_args <- res$remaining
  res <- .extract_prefixed_args(dot_args, "clone_")
  clone_overrides <- res$args
  dot_args <- res$remaining

  qc_args <- .merge_arg_lists(qc_args, qc_overrides, name = "qc_args")
  qc_plot_args <- .merge_arg_lists(qc_plot_args, qc_plot_overrides, name = "qc_plot_args")
  annovar_args <- .merge_arg_lists(annovar_args, annovar_overrides, name = "annovar_args")
  basic_annotation_args <- .merge_arg_lists(basic_annotation_args, basic_annotation_overrides, name = "basic_annotation_args")
  vdj_args <- .merge_arg_lists(vdj_args, vdj_overrides, name = "vdj_args")
  protein_args <- .merge_arg_lists(protein_args, protein_overrides, name = "protein_args")
  cell_type_args <- .merge_arg_lists(cell_type_args, cell_type_overrides, name = "cell_type_args")
  gc_args <- .merge_arg_lists(gc_args, gc_overrides, name = "gc_args")
  cnv_args <- .merge_arg_lists(cnv_args, cnv_overrides, name = "cnv_args")
  somatic_args <- .merge_arg_lists(somatic_args, somatic_overrides, name = "somatic_args")
  clone_args <- .merge_arg_lists(clone_args, clone_overrides, name = "clone_args")
  .check_unused_dots(dot_args, character(0), "run_mm_pipeline")

  if (is.null(sce)) {
    if (is.null(h5_dir)) stop("Provide sce or h5_dir.", call. = FALSE)
    .validate_character_scalar(h5_dir, "h5_dir")
    sce <- create_sce_from_h5(h5_dir = h5_dir, run_qc = FALSE, verbose = verbose)
  }

  if (is.list(sce) && !inherits(sce, "SingleCellExperiment")) {
    if (length(sce) == 0) stop("sce list is empty.", call. = FALSE)
    if (is.null(names(sce)) || any(is.na(names(sce)) | !nzchar(names(sce)))) {
      stop("sce list must be named (one name per sample).", call. = FALSE)
    }
    bad <- !vapply(sce, function(x) inherits(x, "SingleCellExperiment"), logical(1))
    if (any(bad)) {
      stop("All elements of sce list must be SingleCellExperiment.", call. = FALSE)
    }
    results <- list()
    for (nm in names(sce)) {
      sub_out <- file.path(out_dir, .slugify(basename(nm)))
      results[[nm]] <- run_mm_pipeline(
        sce = sce[[nm]],
        out_dir = sub_out,
        run_qc = run_qc,
        run_basic_annotation = run_basic_annotation,
        run_annovar = run_annovar,
        run_vdj = run_vdj,
        run_protein = run_protein,
        run_cell_types = run_cell_types,
        run_cnv = run_cnv,
        run_somatic = run_somatic,
        run_clones = run_clones,
        chain_path = chain_path,
        chain_url = chain_url,
        genome_from = genome_from,
        genome_to = genome_to,
        annovar_db_path = annovar_db_path,
        annovar_protocols = annovar_protocols,
        annovar_operations = annovar_operations,
        annovar_multianno_path = annovar_multianno_path,
        qc_args = qc_args,
        qc_plot_args = qc_plot_args,
        annovar_args = annovar_args,
        basic_annotation_args = basic_annotation_args,
        vdj_args = vdj_args,
        protein_args = protein_args,
        cell_type_args = cell_type_args,
        gc_args = gc_args,
        cnv_args = cnv_args,
        somatic_args = somatic_args,
        clone_args = clone_args,
        run_cn_subclones = run_cn_subclones,
        cn_subclone_args = cn_subclone_args,
        verbose = verbose
      )
    }
    return(results)
  }
  if (!inherits(sce, "SingleCellExperiment")) {
    stop("sce must be a SingleCellExperiment or list of SingleCellExperiment objects.", call. = FALSE)
  }

  result <- list(paths = list())

  if (isTRUE(run_qc)) {
    .vmsg(verbose, "Running QC...")
    sce <- do.call(qc_compute, c(list(sce = sce, verbose = verbose), qc_args))
    qc_dir <- file.path(out_dir, "qc")
    result$paths$qc <- do.call(qc_plot, c(list(sce = sce, out_dir = qc_dir, verbose = verbose), qc_plot_args))
  }

  if (isTRUE(run_basic_annotation)) {
    .vmsg(verbose, "Annotating variants (R-native)...")
    if (!is.null(chain_path) || !is.null(chain_url)) {
      sce <- standardize_sce_variants_to_hg38(
        sce,
        chain_path = chain_path,
        chain_url = chain_url,
        genome_from = genome_from,
        genome_to = genome_to,
        verbose = verbose
      )
    }
    sce <- do.call(annotate_variants_basic, c(list(sce = sce, verbose = verbose), basic_annotation_args))
  }

  if (isTRUE(run_annovar)) {
    .vmsg(verbose, "Running ANNOVAR...")
    annovar_dir <- file.path(out_dir, "annovar")
    .ensure_out_dir(annovar_dir)
    if (!is.null(chain_path) || !is.null(chain_url)) {
      sce <- standardize_sce_variants_to_hg38(
        sce,
        chain_path = chain_path,
        chain_url = chain_url,
        genome_from = genome_from,
        genome_to = genome_to,
        verbose = verbose
      )
    } else {
      warning("No chain_path/chain_url provided; skipping liftover.", call. = FALSE)
    }

    ann_in <- file.path(annovar_dir, "annovar_input.txt")
    ann_in <- write_annovar_input(sce, out_path = ann_in, verbose = verbose)

    ann_cmd <- NULL
    if (!is.null(annovar_db_path) && !is.null(annovar_protocols) && !is.null(annovar_operations)) {
      ann_cmd <- annovar_command(
        input = ann_in,
        humandb = annovar_db_path,
        out_prefix = file.path(annovar_dir, "annovar"),
        protocols = annovar_protocols,
        operations = annovar_operations,
        verbose = verbose
      )
    }

    annovar_res <- list(input_path = ann_in, command = ann_cmd)

    if (!is.null(annovar_multianno_path) && file.exists(annovar_multianno_path)) {
      sce <- add_annovar_annotations(
        sce = sce,
        annovar_input_path = ann_in,
        annovar_multianno_path = annovar_multianno_path,
        verbose = verbose
      )
      annovar_res$multianno_path <- annovar_multianno_path
    }

    result$annovar <- annovar_res
  }

  if (isTRUE(run_vdj)) {
    .vmsg(verbose, "Adding VDJ data...")
    vdj_res <- do.call(add_vdj_to_coldata, c(list(sce = sce, verbose = verbose), vdj_args))
    sce <- vdj_res$sce
    result$vdj <- vdj_res
  }

  if (isTRUE(run_protein)) {
    .vmsg(verbose, "Processing protein...")
    if (!"low_quality" %in% colnames(SummarizedExperiment::colData(sce))) {
      stop("low_quality not found; run QC first or set run_protein=FALSE.", call. = FALSE)
    }
    if (is.null(protein_args$plot_out_dir)) {
      protein_args$plot_out_dir <- file.path(out_dir, "protein")
    }
    sce <- do.call(process_protein, c(list(sce = sce, verbose = verbose), protein_args))
  }

  if (isTRUE(run_cell_types)) {
    .vmsg(verbose, "Inferring cell types...")
    cell_out_dir <- file.path(out_dir, "cell_classification")
    cell_type_args$out_dir <- cell_type_args$out_dir %||% cell_out_dir
    cell_res <- do.call(infer_cell_types, c(list(sce = sce, verbose = verbose), cell_type_args))
    sce <- cell_res$sce
    result$cell_types <- cell_res
  }

  if (isTRUE(run_cnv)) {
    .vmsg(verbose, "Running CNV...")
    cnv_plot_cfg <- list(
      make_segmented_profile_plot = TRUE,
      segmented_profile_plot_cell_type_to_plot = "tumor",
      segmented_profile_plot_cell_type_col = "cell_classification",
      segmented_profile_plot_dirname = "segmented_profiles"
    )
    for (nm in names(cnv_plot_cfg)) {
      if (!is.null(cnv_args[[nm]])) {
        cnv_plot_cfg[[nm]] <- cnv_args[[nm]]
        cnv_args[[nm]] <- NULL
      }
    }
    sce <- do.call(add_gc_content_to_cnv, c(list(sce = sce, verbose = verbose), gc_args))
    sce <- do.call(calculate_SC_CN_PaperMethod_Centered, c(list(sce = sce, verbose = verbose), cnv_args))
    result$cnv <- list(status = "completed")
    if (isTRUE(cnv_plot_cfg$make_segmented_profile_plot)) {
      cnv_plot_dir <- file.path(out_dir, "CNV", cnv_plot_cfg$segmented_profile_plot_dirname)
      plot_res <- plot_sc_segmented_cnv_profile(
        sce = sce,
        out_dir = cnv_plot_dir,
        cnv_altExp_name = cnv_args$cnv_altExp_name %||% "CNV",
        cell_type_col = cnv_plot_cfg$segmented_profile_plot_cell_type_col,
        cell_type_to_plot = cnv_plot_cfg$segmented_profile_plot_cell_type_to_plot,
        verbose = verbose
      )
      if (!"CNV_processing" %in% names(S4Vectors::metadata(sce))) S4Vectors::metadata(sce)$CNV_processing <- list()
      S4Vectors::metadata(sce)$CNV_processing$segmented_profile_plots <- plot_res$paths
      result$paths$cnv_segmented_profiles <- plot_res$paths
    }
  }

  if (isTRUE(run_somatic)) {
    .vmsg(verbose, "Running somatic processing...")
    somatic_res <- do.call(classify_variants_and_collect, c(list(sce = sce, verbose = verbose), somatic_args))
    result$somatic <- somatic_res

    somatic_plot_path <- file.path(out_dir, "somatic")
    .ensure_out_dir(somatic_plot_path)
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      if (!is.null(somatic_res$plot.df) && nrow(somatic_res$plot.df)) {
        som_plot <- make_variant_enrichment_plot(somatic_res$plot.df, verbose = verbose)
        if (!is.null(som_plot$plot)) {
          plot_path <- file.path(somatic_plot_path, "somatic_enrichment.png")
          dims <- .cap_plot_dims(12, 8)
          ggplot2::ggsave(plot_path, som_plot$plot, width = dims$width, height = dims$height, dpi = 300)
          result$paths$somatic_plot <- plot_path
        } else {
          warning("Somatic plot object is NULL; no plot saved.", call. = FALSE)
        }
      } else {
        warning("Somatic plot data is empty; no plot saved.", call. = FALSE)
      }
    } else {
      warning("ggplot2 not available; somatic plot not saved.", call. = FALSE)
    }
  }

  if (isTRUE(run_clones)) {
    .vmsg(verbose, "Inferring clones...")
    if (is.null(clone_args$out_dir) && !is.null(out_dir)) {
      clone_args$out_dir <- file.path(out_dir, "clones")
    }
    clone_res <- do.call(infer_clones, c(list(sce = sce, verbose = verbose), clone_args))
    if (isTRUE(run_cn_subclones)) {
      clone_res <- .run_cn_subclone_step(clone_res, cn_subclone_args, verbose = verbose)
    }
    result$clones <- clone_res$clone_info
    sce <- clone_res$sce
  }

  result$sce <- sce
  .vmsg(verbose, "Pipeline complete.")
  result
}

#' @title Run a simplified patient report pipeline
#'
#' @description
#'
#' Convenience wrapper around `run_mm_pipeline()` for patient-level reporting.
#'
#' @details
#' `make_patient_report()` runs the same steps as `run_mm_pipeline()` (QC, basic
#' annotation, VDJ, protein normalization, and cell type inference by default)
#' and can optionally run ANNOVAR, CNV, somatic calls, and clone inference. It
#' writes outputs under `out_dir` and returns the pipeline result list (including
#' the updated SCE). It does not render the PDF report; use
#' `render_patient_report()` with the returned outputs.
#'
#' @param sce SingleCellExperiment or NULL; input object.
#' @param h5_dir character(1) or NULL; H5 path or directory if `sce` is NULL.
#' @param out_dir character(1) or NULL; output directory.
#' @param run_annovar logical(1); run ANNOVAR annotation.
#' @param run_cnv logical(1); run CNV processing.
#' @param run_somatic logical(1); run somatic classification.
#' @param run_clones logical(1); run clone inference.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... forwarded to `run_mm_pipeline()`.
#' @return list as returned by `run_mm_pipeline()`.
#' @examples
#' \donttest{
#' h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
#' res <- make_patient_report(h5_dir = h5, out_dir = tempfile(), run_cnv = FALSE,
#'                            run_basic_annotation = FALSE, verbose = FALSE)
#' names(res)
#' }
#' @export
make_patient_report <- function(
  sce = NULL,
  h5_dir = NULL,
  out_dir = NULL,
  run_annovar = FALSE,
  run_cnv = TRUE,
  run_somatic = TRUE,
  run_clones = FALSE,
  verbose = TRUE,
  ...
) {
  if (is.null(sce) && is.null(h5_dir)) {
    stop("Provide sce or h5_dir.", call. = FALSE)
  }
  run_mm_pipeline(
    sce = sce,
    h5_dir = h5_dir,
    out_dir = out_dir,
    run_annovar = run_annovar,
    run_cnv = run_cnv,
    run_somatic = run_somatic,
    run_clones = run_clones,
    verbose = verbose,
    ...
  )
}
