######################################################################
# QC
# Cell + Variant QC metrics and plots for Mission Bio SCE
######################################################################

#' @title Extract UMAP coordinates from a SingleCellExperiment
#'
#' @description
#'
#' Pull UMAP coordinates from `reducedDims(sce)` or from colData columns.
#'
#' @param sce SingleCellExperiment; object with `reducedDim("UMAP")` or colData
#'   columns `UMAP1/UMAP2`, `UMAP_1/UMAP_2`, or `umap*` variants.
#' @return data.frame with columns `UMAP_1` and `UMAP_2`, or NULL if not found.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 2, 2)))
#'   SingleCellExperiment::reducedDim(sce, "UMAP") <- matrix(c(0, 1, 1, 0), ncol = 2)
#'   .get_umap_coords(sce)
#' }
#' @export
.get_umap_coords <- function(sce) {
  .validate_sce(sce, ".get_umap_coords", allow_empty = TRUE)
  rd_names <- SingleCellExperiment::reducedDimNames(sce)
  if (length(rd_names) > 0) {
    idx <- which(tolower(rd_names) == "umap")
    if (length(idx) > 0) {
      coords <- SingleCellExperiment::reducedDim(sce, rd_names[idx[1]])
      if (!is.null(coords) && ncol(coords) >= 2) {
        return(data.frame(
          UMAP_1 = coords[, 1],
          UMAP_2 = coords[, 2],
          row.names = colnames(sce)
        ))
      }
    }
  }

  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  candidates <- list(
    c("UMAP1", "UMAP2"),
    c("UMAP_1", "UMAP_2"),
    c("umap_1", "umap_2"),
    c("umap1", "umap2")
  )
  for (pair in candidates) {
    if (all(pair %in% colnames(cd))) {
      out <- cd[, pair]
      colnames(out) <- c("UMAP_1", "UMAP_2")
      rownames(out) <- colnames(sce)
      return(out)
    }
  }

  NULL
}

#' @title Compute QC metrics for single-cell variants
#'
#' @description
#'
#' Calculate cell- and variant-level QC metrics and store them in `colData`
#' and `rowData`.
#'
#' @param sce SingleCellExperiment; must contain assays `VAF`, `DP`, and `GQ`
#'   (case-insensitive via `vaf_assay`, `dp_assay`, `gq_assay`). Optional assay
#'   `NGT` enables mutation-rate metrics. Optional altExp `Protein` (assay
#'   `Protein`) and altExp `CNV` (assay `read_counts`) are used for library size.
#' @param DP_THRESH numeric(1); depth threshold for callable sites.
#' @param GQ_THRESH numeric(1); genotype quality threshold for callable sites.
#' @param VAF_THRESH numeric(1); VAF threshold for callable sites. Accepts either
#'   fraction-scale (0-1) or percent-scale (0-100) values; automatically mapped
#'   to the detected VAF assay scale.
#' @param AF_CUTOFF numeric(1) or NULL; deprecated and ignored.
#' @param CELL_CALL_RATE_THRESH numeric(1); minimum callable fraction per cell.
#' @param cell_mutated_rate_hi_quantile numeric(1); quantile used to flag high
#'   mutation burden.
#' @param vaf_assay character vector; candidate assay names for VAF.
#' @param dp_assay character vector; candidate assay names for DP.
#' @param gq_assay character vector; candidate assay names for GQ.
#' @param ngt_assay character vector or NULL; candidate assay names for NGT.
#' @param verbose logical(1); whether to emit progress messages.
#' @return SingleCellExperiment with additional QC fields in rowData/colData.
#' @details Adds colData: `cell_call_rate`, `cell_median_DP`, `cell_median_GQ`,
#'   `cell_mutated_rate` (if NGT), `protein_libsize`, `cnv_libsize`, QC flags,
#'   and `low_quality` score. `low_quality_score` is the number of failed core
#'   QC criteria among `cell_call_rate`, `cell_median_DP`, `cell_median_GQ`, and
#'   `cell_median_VAF`; `low_quality` is `TRUE` when this score is greater than
#'   zero. Adds rowData: `variant_call_rate`,
#'   `variant_mutated_rate` (if NGT), `variant_AF_consistency_rate`, and
#'   `variant_qc_quadrant`. Metadata `qc_thresholds` is populated.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE)) {
#'   vaf <- matrix(50, nrow = 2, ncol = 3)
#'   dp <- matrix(20, nrow = 2, ncol = 3)
#'   gq <- matrix(40, nrow = 2, ncol = 3)
#'   ngt <- matrix(1, nrow = 2, ncol = 3)
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt)
#'   )
#'   sce <- qc_compute(sce)
#' }
#' @export
qc_compute <- function(
  sce,
  DP_THRESH = 10,
  GQ_THRESH = 20,
  VAF_THRESH = 5,
  AF_CUTOFF = NULL,
  CELL_CALL_RATE_THRESH = 0.05,
  cell_mutated_rate_hi_quantile = 0.99,
  vaf_assay = c("VAF", "vaf"),
  dp_assay  = c("DP", "dp"),
  gq_assay  = c("GQ", "gq"),
  ngt_assay = c("NGT", "ngt"),
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "S4Vectors", "matrixStats"), attach = TRUE)

  .validate_sce(sce, "qc_compute")
  .validate_numeric_scalar(DP_THRESH, "DP_THRESH", min = 0)
  .validate_numeric_scalar(GQ_THRESH, "GQ_THRESH", min = 0)
  .validate_numeric_scalar(VAF_THRESH, "VAF_THRESH", min = 0)
  if (!is.null(AF_CUTOFF)) .validate_numeric_scalar(AF_CUTOFF, "AF_CUTOFF", min = 0)
  .validate_numeric_scalar(CELL_CALL_RATE_THRESH, "CELL_CALL_RATE_THRESH", min = 0, max = 1)
  .validate_numeric_scalar(cell_mutated_rate_hi_quantile, "cell_mutated_rate_hi_quantile", min = 0, max = 1)
  .validate_character_vec(vaf_assay, "vaf_assay")
  .validate_character_vec(dp_assay, "dp_assay")
  .validate_character_vec(gq_assay, "gq_assay")
  .validate_character_vec(ngt_assay, "ngt_assay", allow_null = TRUE)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Computing QC metrics...")
  if (!is.null(AF_CUTOFF)) {
    warning("AF_CUTOFF is deprecated in QC and is ignored.", call. = FALSE)
  }

  vaf_name <- .resolve_assay_name(sce, vaf_assay)
  dp_name  <- .resolve_assay_name(sce, dp_assay)
  gq_name  <- .resolve_assay_name(sce, gq_assay)
  ngt_name <- .resolve_assay_name(sce, ngt_assay, error_if_missing = FALSE)

  VAF <- SummarizedExperiment::assay(sce, vaf_name)
  DP  <- SummarizedExperiment::assay(sce, dp_name)
  GQ  <- SummarizedExperiment::assay(sce, gq_name)
  NGT <- if (!is.null(ngt_name)) {
    SummarizedExperiment::assay(sce, ngt_name)
  } else {
    NULL
  }

  if (!all(dim(DP) == dim(GQ)) || !all(dim(DP) == dim(VAF))) {
    stop("VAF, DP, and GQ assays must have identical dimensions.")
  }
  if (!is.null(NGT) && !all(dim(NGT) == dim(DP))) {
    stop("NGT assay must have the same dimensions as DP/GQ.")
  }

  # Logical matrix indexing is not supported by all DelayedMatrix backends.
  # A bounded probe is enough to identify the 0-1 versus 0-100 AF convention.
  if (inherits(VAF, "DelayedMatrix")) {
    probe <- as.matrix(VAF[seq_len(min(1000L, nrow(VAF))),
                           seq_len(min(64L, ncol(VAF))), drop = FALSE])
    finite_vaf <- as.numeric(probe[is.finite(probe)])
  } else {
    finite_vaf <- as.numeric(VAF[is.finite(VAF)])
  }
  vaf_scale <- 100
  if (length(finite_vaf)) {
    vaf_q99 <- suppressWarnings(as.numeric(stats::quantile(finite_vaf, probs = 0.99, na.rm = TRUE, names = FALSE)))
    vaf_ref <- if (is.finite(vaf_q99)) vaf_q99 else suppressWarnings(max(finite_vaf, na.rm = TRUE))
    if (is.finite(vaf_ref) && vaf_ref <= 1.5) {
      vaf_scale <- 1
    }
  }
  vaf_thresh_frac <- as.numeric(VAF_THRESH)
  if (is.finite(vaf_thresh_frac) && vaf_thresh_frac > 1) {
    vaf_thresh_frac <- vaf_thresh_frac / 100
  }
  vaf_thresh_assay <- if (identical(vaf_scale, 100)) vaf_thresh_frac * 100 else vaf_thresh_frac
  .vmsg(
    verbose,
    "Detected VAF scale: ", if (identical(vaf_scale, 100)) "0-100" else "0-1",
    "; using VAF threshold ", signif(vaf_thresh_assay, 4), " (assay units)."
  )

  callable_m <- (DP >= DP_THRESH) & (GQ >= GQ_THRESH) & (VAF >= vaf_thresh_assay)
  if (!is.null(NGT)) {
    callable_m <- callable_m & (NGT != 3)
  }
  callable_m <- .na_false(callable_m)

  n_variants <- nrow(callable_m)
  n_cells <- ncol(callable_m)

  cell_call_rate <- .col_sums(callable_m) / n_variants
  cell_median_DP <- .col_medians(DP, na.rm = TRUE)
  cell_median_GQ <- .col_medians(GQ, na.rm = TRUE)
  # Median VAF among positive values per cell (fallback 0 if no positive VAF).
  cell_median_VAF <- vapply(seq_len(n_cells), function(j) {
    vals <- VAF[, j]
    vals <- vals[is.finite(vals) & vals > 0]
    if (length(vals) == 0L) {
      0
    } else {
      stats::median(vals)
    }
  }, numeric(1))

  cell_mutated_rate <- NULL
  mutated_callable <- NULL
  if (!is.null(NGT)) {
    mutated_m <- .na_false(NGT == 1 | NGT == 2)
    mutated_callable <- mutated_m & callable_m

    n_callable <- .col_sums(callable_m)
    cell_mutated_rate <- rep(NA_real_, n_cells)
    valid <- n_callable > 0
    if (any(valid)) {
      cell_mutated_rate[valid] <- .col_sums(mutated_callable[, valid, drop = FALSE]) / n_callable[valid]
    }
  }

  protein_libsize <- NULL
  if ("Protein" %in% SingleCellExperiment::altExpNames(sce)) {
    prot <- SingleCellExperiment::altExp(sce, "Protein")
    if ("Protein" %in% SummarizedExperiment::assayNames(prot)) {
      prot_counts <- SummarizedExperiment::assay(prot, "Protein")
      protein_libsize <- .col_sums(prot_counts, na.rm = TRUE)
      if (length(protein_libsize) == n_cells) {
        names(protein_libsize) <- colnames(sce)
      } else if (!is.null(colnames(prot_counts)) && !is.null(colnames(sce))) {
        aligned <- rep(NA_real_, n_cells)
        names(aligned) <- colnames(sce)
        common <- intersect(colnames(sce), colnames(prot_counts))
        if (length(common) > 0) {
          aligned[common] <- .col_sums(prot_counts[, common, drop = FALSE], na.rm = TRUE)
          protein_libsize <- aligned
        }
      }
    }
  }

  cnv_libsize <- NULL
  if ("CNV" %in% SingleCellExperiment::altExpNames(sce)) {
    cnv <- SingleCellExperiment::altExp(sce, "CNV")
    if ("read_counts" %in% SummarizedExperiment::assayNames(cnv)) {
      cnv_counts <- SummarizedExperiment::assay(cnv, "read_counts")
      cnv_libsize <- .col_sums(cnv_counts, na.rm = TRUE)
      if (length(cnv_libsize) == n_cells) {
        names(cnv_libsize) <- colnames(sce)
      } else if (!is.null(colnames(cnv_counts)) && !is.null(colnames(sce))) {
        aligned <- rep(NA_real_, n_cells)
        names(aligned) <- colnames(sce)
        common <- intersect(colnames(sce), colnames(cnv_counts))
        if (length(common) > 0) {
          aligned[common] <- .col_sums(cnv_counts[, common, drop = FALSE], na.rm = TRUE)
          cnv_libsize <- aligned
        }
      }
    }
  }

  SummarizedExperiment::colData(sce)$cell_call_rate <- cell_call_rate
  SummarizedExperiment::colData(sce)$cell_median_DP <- cell_median_DP
  SummarizedExperiment::colData(sce)$cell_median_GQ <- cell_median_GQ
  SummarizedExperiment::colData(sce)$cell_median_VAF <- cell_median_VAF
  if (!is.null(cell_mutated_rate)) SummarizedExperiment::colData(sce)$cell_mutated_rate <- cell_mutated_rate
  if (!is.null(protein_libsize)) SummarizedExperiment::colData(sce)$protein_libsize <- protein_libsize
  if (!is.null(cnv_libsize)) SummarizedExperiment::colData(sce)$cnv_libsize <- cnv_libsize

  SummarizedExperiment::rowData(sce)$variant_call_rate <- .row_sums(callable_m) / n_cells

  if (!is.null(NGT) && !is.null(mutated_callable)) {
    n_callable_var <- .row_sums(callable_m)
    variant_mutated_rate <- rep(NA_real_, n_variants)
    valid <- n_callable_var > 0
    if (any(valid)) {
      variant_mutated_rate[valid] <- .row_sums(mutated_callable[valid, , drop = FALSE]) / n_callable_var[valid]
    }
    SummarizedExperiment::rowData(sce)$variant_mutated_rate <- variant_mutated_rate

    af_low <- if (identical(vaf_scale, 100)) 25 else 0.25
    af_high <- if (identical(vaf_scale, 100)) 75 else 0.75
    # Genotype-consistent VAF, expressed as one elementwise combination rather
    # than dense linear-index assignment: the three NGT conditions are mutually
    # exclusive, so the OR reproduces the per-genotype masks exactly. NGT == 3
    # and NA fall through to FALSE as before. This form needs no dense
    # allocation and works on a DelayedMatrix, where which() and linear
    # indexing are unavailable.
    AF_mask <- .na_false(
      (NGT == 0 & VAF < af_low) |
        (NGT == 1 & VAF >= af_low & VAF <= af_high) |
        (NGT == 2 & VAF > af_high)
    )

    SummarizedExperiment::rowData(sce)$variant_AF_consistency_rate <- .row_means(AF_mask & callable_m)

    variant_call_rate <- SummarizedExperiment::rowData(sce)$variant_call_rate
    variant_qc_quadrant <- rep(NA_character_, n_variants)
    ok <- !is.na(variant_call_rate) & !is.na(variant_mutated_rate)
    if (any(ok)) {
    variant_qc_quadrant[ok & variant_call_rate < 0.20 & variant_mutated_rate >= 0.01] <- "Technical artifact\u2013prone"
    variant_qc_quadrant[ok & variant_call_rate >= 0.20 & variant_mutated_rate >= 0.50] <- "Clonal / germline-like"
    variant_qc_quadrant[ok & variant_call_rate >= 0.20 & variant_mutated_rate >= 0.01 & variant_mutated_rate < 0.50] <- "Rare somatic candidates"
    variant_qc_quadrant[ok & variant_mutated_rate < 0.01] <- "Reference / Low mutation"
    }
    SummarizedExperiment::rowData(sce)$variant_qc_quadrant <- factor(
      variant_qc_quadrant,
      levels = c(
        "Rare somatic candidates",
        "Clonal / germline-like",
        "Technical artifact\u2013prone",
        "Reference / Low mutation"
      )
    )
  }

  flag_low_callrate <- cell_call_rate < CELL_CALL_RATE_THRESH
  flag_low_medianDP <- cell_median_DP < DP_THRESH
  flag_low_medianGQ <- cell_median_GQ < GQ_THRESH
  flag_low_medianVAF <- cell_median_VAF < vaf_thresh_assay
  flag_low_callrate[is.na(flag_low_callrate)] <- FALSE
  flag_low_medianDP[is.na(flag_low_medianDP)] <- FALSE
  flag_low_medianGQ[is.na(flag_low_medianGQ)] <- FALSE
  flag_low_medianVAF[is.na(flag_low_medianVAF)] <- FALSE

  # Orthogonal flag for unusually high mutation burden (noise/multiplet-like)
  flag_high_mutated_rate <- rep(NA, n_cells)
  mutated_rate_hi_thresh <- NA_real_
  if (!is.null(cell_mutated_rate)) {
    mr <- as.numeric(cell_mutated_rate)
    mr <- mr[is.finite(mr)]
    if (length(mr) >= 10) {
      mutated_rate_hi_thresh <- as.numeric(stats::quantile(mr, cell_mutated_rate_hi_quantile, na.rm = TRUE))
      flag_high_mutated_rate <- cell_mutated_rate >= mutated_rate_hi_thresh
    }
  }

  # Composite QC gate: low quality if any core cell-level metric fails.
  low_quality_score <- as.integer(flag_low_callrate) +
    as.integer(flag_low_medianDP) +
    as.integer(flag_low_medianGQ) +
    as.integer(flag_low_medianVAF)
  low_quality <- low_quality_score > 0L

  SummarizedExperiment::colData(sce)$flag_low_callrate <- flag_low_callrate
  SummarizedExperiment::colData(sce)$flag_low_medianDP <- flag_low_medianDP
  SummarizedExperiment::colData(sce)$flag_low_medianGQ <- flag_low_medianGQ
  SummarizedExperiment::colData(sce)$flag_low_medianVAF <- flag_low_medianVAF
  SummarizedExperiment::colData(sce)$flag_low_protein <- NA
  SummarizedExperiment::colData(sce)$flag_low_cnv <- NA
  SummarizedExperiment::colData(sce)$flag_high_mutated_rate <- flag_high_mutated_rate
  SummarizedExperiment::colData(sce)$low_quality_score <- low_quality_score
  SummarizedExperiment::colData(sce)$low_quality <- low_quality
  .vmsg(verbose, "QC metrics complete.")

  S4Vectors::metadata(sce)$qc_thresholds <- list(
    DP_THRESH = DP_THRESH,
    GQ_THRESH = GQ_THRESH,
    VAF_THRESH = vaf_thresh_assay,
    VAF_THRESH_input = VAF_THRESH,
    VAF_THRESH_fraction = vaf_thresh_frac,
    vaf_scale = vaf_scale,
    AF_CUTOFF = NA_real_,
    AF_CUTOFF_input = AF_CUTOFF,
    CELL_CALL_RATE_THRESH = CELL_CALL_RATE_THRESH,
    cell_call_rate = CELL_CALL_RATE_THRESH,
    cell_median_DP = DP_THRESH,
    cell_median_GQ = GQ_THRESH,
    cell_median_VAF = vaf_thresh_assay,
    variant_call_rate = 0.20,
    variant_mutated_rate = 0.01,
    cell_mutated_rate_hi_quantile = cell_mutated_rate_hi_quantile,
    cell_mutated_rate_hi_threshold = mutated_rate_hi_thresh,
    protein_q05 = NA_real_,
    cnv_q05 = NA_real_
  )

  sce
}

#' @title Build QC plots
#'
#' @description
#'
#' Generate ggplot objects summarizing QC metrics; runs `qc_compute()` if needed.
#'
#' @param sce SingleCellExperiment; see `qc_compute()` for required assays.
#' @param DP_THRESH numeric(1); depth threshold for callable sites.
#' @param GQ_THRESH numeric(1); genotype quality threshold for callable sites.
#' @param VAF_THRESH numeric(1); VAF threshold for callable sites.
#' @param AF_CUTOFF numeric(1) or NULL; deprecated and ignored.
#' @param CELL_CALL_RATE_THRESH numeric(1); minimum callable fraction per cell.
#' @param verbose logical(1); whether to emit progress messages.
#' @return Named list of ggplot objects: `umap`, `cell_ecdf`, `cell_scatter`,
#'   `cell_dp_callrate_scatter`, `cell_gq_vaf_scatter`, `variant_scatter`,
#'   `variant_mutated_scatter`, `libsize`, and `summary`.
#' @details The `summary` plot uses patchwork if available; otherwise NULL.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE) &&
#'     requireNamespace("ggplot2", quietly = TRUE)) {
#'   vaf <- matrix(50, nrow = 2, ncol = 3)
#'   dp <- matrix(20, nrow = 2, ncol = 3)
#'   gq <- matrix(40, nrow = 2, ncol = 3)
#'   ngt <- matrix(c(1, 0, 1, 1, 0, 0), nrow = 2)
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt)
#'   )
#'   qc_plots(sce)
#' }
#' @export
qc_plots <- function(
  sce,
  DP_THRESH = 10,
  GQ_THRESH = 20,
  VAF_THRESH = 5,
  AF_CUTOFF = NULL,
  CELL_CALL_RATE_THRESH = 0.05,
  verbose = TRUE
) {
  .require_pkgs(c("ggplot2"), attach = TRUE)

  .validate_sce(sce, "qc_plots")
  .validate_numeric_scalar(DP_THRESH, "DP_THRESH", min = 0)
  .validate_numeric_scalar(GQ_THRESH, "GQ_THRESH", min = 0)
  .validate_numeric_scalar(VAF_THRESH, "VAF_THRESH", min = 0)
  if (!is.null(AF_CUTOFF)) .validate_numeric_scalar(AF_CUTOFF, "AF_CUTOFF", min = 0)
  .validate_numeric_scalar(CELL_CALL_RATE_THRESH, "CELL_CALL_RATE_THRESH", min = 0, max = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Generating QC plots...")
  if (!is.null(AF_CUTOFF)) {
    warning("AF_CUTOFF is deprecated in QC and is ignored.", call. = FALSE)
  }

  required_cd <- c("cell_call_rate", "cell_median_DP", "cell_median_GQ", "cell_median_VAF", "low_quality")
  if (!all(required_cd %in% colnames(SummarizedExperiment::colData(sce)))) {
    sce <- qc_compute(
      sce,
      DP_THRESH = DP_THRESH,
      GQ_THRESH = GQ_THRESH,
      VAF_THRESH = VAF_THRESH,
      CELL_CALL_RATE_THRESH = CELL_CALL_RATE_THRESH,
      verbose = verbose
    )
  }

  thresholds <- S4Vectors::metadata(sce)$qc_thresholds
  if (is.null(thresholds)) {
    thresholds <- list(
      cell_call_rate = CELL_CALL_RATE_THRESH,
      cell_median_DP = DP_THRESH,
      cell_median_GQ = GQ_THRESH,
      cell_median_VAF = VAF_THRESH,
      variant_call_rate = 0.50,
      variant_mutated_rate = 0.01,
      protein_q05 = NA_real_,
      cnv_q05 = NA_real_
    )
  }

  qc_panel_theme <- ggplot2::theme_classic(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 10, margin = ggplot2::margin(b = 6)),
      axis.title = ggplot2::element_text(size = 9),
      axis.text = ggplot2::element_text(size = 8),
      legend.title = ggplot2::element_text(size = 8),
      legend.text = ggplot2::element_text(size = 7),
      legend.key.height = grid::unit(0.35, "cm"),
      legend.key.width = grid::unit(0.45, "cm"),
      panel.spacing = grid::unit(0.8, "lines"),
      strip.background = ggplot2::element_rect(fill = "#f5f5f5", color = "#d9d9d9"),
      strip.text = ggplot2::element_text(face = "bold", size = 8, margin = ggplot2::margin(3, 3, 3, 3)),
      plot.margin = ggplot2::margin(t = 6, r = 8, b = 6, l = 6)
    )

  .format_qc_axis_label <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    out <- rep(NA_character_, length(x))
    keep <- is.finite(x)
    if (any(keep)) {
      out[keep] <- format(signif(x[keep], 3), trim = TRUE, scientific = FALSE)
    }
    out
  }

  .build_display_axis <- function(values,
                                  include = NULL,
                                  zero_base = FALSE,
                                  n_breaks = 4L,
                                  label_fn = .format_qc_axis_label) {
    vals <- suppressWarnings(as.numeric(values))
    vals <- vals[is.finite(vals)]
    inc <- suppressWarnings(as.numeric(include))
    inc <- inc[is.finite(inc)]
    all_vals <- c(vals, inc)

    if (length(all_vals) == 0L) {
      lower <- 0
      upper <- 1
    } else {
      lower <- if (isTRUE(zero_base)) 0 else min(all_vals)
      upper <- max(all_vals)
      if (!is.finite(lower)) lower <- 0
      if (!is.finite(upper)) upper <- if (isTRUE(zero_base)) 1 else lower + 1
      if (upper <= lower) {
        pad <- max(1, abs(upper) * if (isTRUE(zero_base)) 0.1 else 0.05)
        if (!isTRUE(zero_base)) {
          lower <- lower - pad / 2
        }
        upper <- upper + pad
      }
    }

    span <- upper - lower
    if (!is.finite(span) || span <= 0) span <- 1

    scale_fn <- function(x) {
      out <- suppressWarnings(as.numeric(x))
      (out - lower) / span
    }

    scale_width_fn <- function(w) {
      out <- suppressWarnings(as.numeric(w))
      out / span
    }

    break_vals <- pretty(c(lower, upper), n = n_breaks)
    break_vals <- break_vals[is.finite(break_vals) & break_vals >= lower & break_vals <= upper]
    if (length(break_vals) == 0L) {
      break_vals <- c(lower, upper)
    }
    if (length(unique(break_vals)) == 1L) {
      break_vals <- unique(c(lower, upper))
    }

    list(
      lower = lower,
      upper = upper,
      span = span,
      scale = scale_fn,
      scale_width = scale_width_fn,
      breaks = scale_fn(break_vals),
      labels = label_fn(break_vals)
    )
  }

  # Plot 1: UMAP overlay
  umap_coords <- .get_umap_coords(sce)
  p_umap <- NULL
  if (!is.null(umap_coords)) {
    df_umap <- data.frame(
      umap_coords,
      low_quality = SummarizedExperiment::colData(sce)$low_quality
    )
    df_umap <- df_umap[order(df_umap$low_quality), , drop = FALSE]

    p_umap <- ggplot2::ggplot(df_umap, ggplot2::aes(x = UMAP_1, y = UMAP_2, color = low_quality)) +
      ggplot2::geom_point(size = 0.5, alpha = 0.85) +
      ggplot2::scale_color_manual(values = c("FALSE" = "#2b6cb0", "TRUE" = "#4d4d4d"), na.value = "#4d4d4d") +
      ggplot2::coord_fixed() +
      qc_panel_theme +
      ggplot2::labs(title = "UMAP: low quality overlay", color = "low_quality")
  }

  # Plot 2: Faceted histogram for cell metrics (% cells per bin)
  n_cells <- ncol(sce)
  metrics <- list(
    cell_call_rate = SummarizedExperiment::colData(sce)$cell_call_rate,
    cell_median_DP = SummarizedExperiment::colData(sce)$cell_median_DP,
    cell_median_GQ = SummarizedExperiment::colData(sce)$cell_median_GQ,
    cell_median_VAF = SummarizedExperiment::colData(sce)$cell_median_VAF
  )
  df_ecdf <- data.frame(
    metric = rep(names(metrics), each = n_cells),
    value = unlist(metrics, use.names = FALSE),
    low_quality = rep(SummarizedExperiment::colData(sce)$low_quality, times = length(metrics))
  )
  df_ecdf$low_quality <- as.character(df_ecdf$low_quality)
  df_ecdf$low_quality[is.na(df_ecdf$low_quality)] <- "NA"
  df_ecdf <- df_ecdf[is.finite(df_ecdf$value), , drop = FALSE]

  # bin per metric for stacked % bars
  n_bins <- 20L
  df_bins_list <- split(df_ecdf, df_ecdf$metric)
  df_bins <- do.call(rbind, lapply(df_bins_list, function(d) {
    rng <- range(d$value, finite = TRUE)
    if (!all(is.finite(rng))) return(NULL)
    if (rng[1] == rng[2]) {
      breaks <- c(rng[1] - 0.5, rng[2] + 0.5)
    } else {
      breaks <- seq(rng[1], rng[2], length.out = n_bins + 1L)
    }
    d$bin <- cut(d$value, breaks = breaks, include.lowest = TRUE)
    centers <- (breaks[-1] + breaks[-length(breaks)]) / 2
    names(centers) <- levels(d$bin)
    tab <- as.data.frame(table(d$bin, d$low_quality), stringsAsFactors = FALSE)
    colnames(tab) <- c("bin", "low_quality", "count")
    tab$metric <- unique(d$metric)
    tab$bin_center <- centers[tab$bin]
    tab$bin_width <- if (length(breaks) > 1) (breaks[2] - breaks[1]) else 1
    tab$n_total <- nrow(d)
    tab$percent <- if (tab$n_total[1] > 0) (tab$count / tab$n_total[1] * 100) else 0
    tab
  }))
  if (!is.null(df_bins)) {
    df_bins$metric <- factor(df_bins$metric, levels = names(metrics))
    df_bins$low_quality <- factor(df_bins$low_quality, levels = c("FALSE", "TRUE", "NA"))
  }
  df_thresh <- data.frame(
    metric = names(metrics),
    threshold = c(
      thresholds$cell_call_rate,
      thresholds$cell_median_DP,
      thresholds$cell_median_GQ,
      thresholds$cell_median_VAF
    )
  )
  df_thresh <- df_thresh[is.finite(df_thresh$threshold), , drop = FALSE]
  metric_titles <- c(
    cell_call_rate = "Cell call rate",
    cell_median_DP = "Median DP",
    cell_median_GQ = "Median GQ",
    cell_median_VAF = "Median VAF"
  )
  p_ecdf <- NULL
  if (!is.null(df_bins) && nrow(df_bins) > 0) {
    metric_plots <- lapply(names(metrics), function(metric_name) {
      d_metric <- df_bins[df_bins$metric == metric_name, , drop = FALSE]
      t_metric <- df_thresh[df_thresh$metric == metric_name, , drop = FALSE]
      if (nrow(d_metric) == 0) {
        return(NULL)
      }

      x_axis <- .build_display_axis(
        d_metric$bin_center,
        include = t_metric$threshold,
        zero_base = FALSE,
        n_breaks = 4L,
        label_fn = .format_qc_axis_label
      )
      y_axis <- .build_display_axis(
        d_metric$percent,
        zero_base = TRUE,
        n_breaks = 4L,
        label_fn = function(x) paste0(round(x), "%")
      )
      d_metric$bin_center_scaled <- x_axis$scale(d_metric$bin_center)
      d_metric$bin_width_scaled <- x_axis$scale_width(d_metric$bin_width)
      d_metric$percent_scaled <- y_axis$scale(d_metric$percent)
      if (nrow(t_metric) > 0) {
        t_metric$threshold_scaled <- x_axis$scale(t_metric$threshold)
      }

      ggplot2::ggplot(d_metric, ggplot2::aes(x = bin_center_scaled, y = percent_scaled, fill = low_quality)) +
        ggplot2::geom_col(
          ggplot2::aes(width = bin_width_scaled),
          color = "white",
          alpha = 0.9
        ) +
        ggplot2::geom_vline(
          data = t_metric,
          ggplot2::aes(xintercept = threshold_scaled),
          linetype = "dashed",
          color = "#666666",
          linewidth = 0.6,
          inherit.aes = FALSE
        ) +
        ggplot2::scale_x_continuous(breaks = x_axis$breaks, labels = x_axis$labels, expand = ggplot2::expansion(mult = c(0.02, 0.02))) +
        ggplot2::scale_y_continuous(breaks = y_axis$breaks, labels = y_axis$labels, expand = ggplot2::expansion(mult = c(0, 0.04))) +
        ggplot2::scale_fill_manual(values = c("FALSE" = "#9ecae1", "TRUE" = "#4d4d4d", "NA" = "#4d4d4d"), na.value = "#4d4d4d") +
        ggplot2::coord_fixed() +
        qc_panel_theme +
        ggplot2::labs(
          title = metric_titles[[metric_name]] %||% metric_name,
          x = NULL,
          y = "% cells per bin",
          fill = "low_quality"
        )
    })
    metric_plots <- Filter(Negate(is.null), metric_plots)

    if (length(metric_plots) == 1L) {
      p_ecdf <- metric_plots[[1]]
    } else if (length(metric_plots) > 1L && requireNamespace("patchwork", quietly = TRUE)) {
      p_ecdf <- patchwork::wrap_plots(metric_plots, ncol = 2, byrow = TRUE) +
        patchwork::plot_annotation(title = "Cell QC metrics (% cells per bin)") +
        patchwork::plot_layout(guides = "collect") &
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_text(face = "bold", size = 10, margin = ggplot2::margin(b = 6))
        )
    } else if (length(metric_plots) > 1L) {
      p_ecdf <- metric_plots[[1]]
    }
  }

  # Plot 3: Cell scatter (mutated burden vs call rate)
  cell_mutated_rate <- if ("cell_mutated_rate" %in% colnames(SummarizedExperiment::colData(sce))) {
    SummarizedExperiment::colData(sce)$cell_mutated_rate
  } else {
    rep(NA_real_, ncol(sce))
  }
  df_cell <- data.frame(
    cell_call_rate = SummarizedExperiment::colData(sce)$cell_call_rate,
    cell_mutated_rate = cell_mutated_rate,
    low_quality = SummarizedExperiment::colData(sce)$low_quality
  )
  df_cell <- df_cell[order(df_cell$low_quality), , drop = FALSE]

  p_cell_scatter <- ggplot2::ggplot(df_cell, ggplot2::aes(x = cell_call_rate, y = cell_mutated_rate, color = low_quality)) +
    ggplot2::geom_point(size = 0.7, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = thresholds$cell_call_rate, linetype = "dashed", color = "#666666") +
    ggplot2::scale_color_manual(values = c("FALSE" = "#2b6cb0", "TRUE" = "#4d4d4d"), na.value = "#4d4d4d") +
    ggplot2::coord_fixed() +
    qc_panel_theme +
    ggplot2::labs(title = "Cell QC: mutated burden vs call rate", x = "cell_call_rate", y = "cell_mutated_rate", color = "low_quality")

  # Plot 3b: Cell scatter (median DP vs call rate)
  df_cell_dp <- data.frame(
    cell_median_DP = SummarizedExperiment::colData(sce)$cell_median_DP,
    cell_call_rate = SummarizedExperiment::colData(sce)$cell_call_rate,
    low_quality = SummarizedExperiment::colData(sce)$low_quality
  )
  df_cell_dp$cell_median_DP[df_cell_dp$cell_median_DP <= 0] <- NA_real_
  df_cell_dp <- df_cell_dp[order(df_cell_dp$low_quality), , drop = FALSE]

  p_cell_dp_callrate <- ggplot2::ggplot(df_cell_dp, ggplot2::aes(x = cell_median_DP, y = cell_call_rate, color = low_quality)) +
    ggplot2::geom_point(size = 0.7, alpha = 0.85) +
    ggplot2::scale_color_manual(values = c("FALSE" = "#2b6cb0", "TRUE" = "#4d4d4d"), na.value = "#4d4d4d") +
    ggplot2::scale_x_log10() +
    ggplot2::coord_fixed() +
    qc_panel_theme +
    ggplot2::labs(title = "Cell QC: median DP vs call rate", x = "cell_median_DP", y = "cell_call_rate", color = "low_quality")
  if (is.finite(thresholds$cell_median_DP)) {
    p_cell_dp_callrate <- p_cell_dp_callrate +
      ggplot2::geom_vline(xintercept = thresholds$cell_median_DP, linetype = "dashed", color = "#666666")
  }
  if (is.finite(thresholds$cell_call_rate)) {
    p_cell_dp_callrate <- p_cell_dp_callrate +
      ggplot2::geom_hline(yintercept = thresholds$cell_call_rate, linetype = "dashed", color = "#666666")
  }

  # Plot 3c: Cell scatter (median GQ vs median VAF)
  df_cell_gq_vaf <- data.frame(
    cell_median_GQ = SummarizedExperiment::colData(sce)$cell_median_GQ,
    cell_median_VAF = SummarizedExperiment::colData(sce)$cell_median_VAF,
    low_quality = SummarizedExperiment::colData(sce)$low_quality
  )
  df_cell_gq_vaf <- df_cell_gq_vaf[order(df_cell_gq_vaf$low_quality), , drop = FALSE]

  p_cell_gq_vaf <- ggplot2::ggplot(df_cell_gq_vaf, ggplot2::aes(x = cell_median_GQ, y = cell_median_VAF, color = low_quality)) +
    ggplot2::geom_point(size = 0.7, alpha = 0.85) +
    ggplot2::scale_color_manual(values = c("FALSE" = "#2b6cb0", "TRUE" = "#4d4d4d"), na.value = "#4d4d4d") +
    ggplot2::coord_fixed() +
    qc_panel_theme +
    ggplot2::labs(title = "Cell QC: median GQ vs median VAF", x = "cell_median_GQ", y = "cell_median_VAF", color = "low_quality")
  if (is.finite(thresholds$cell_median_GQ)) {
    p_cell_gq_vaf <- p_cell_gq_vaf +
      ggplot2::geom_vline(xintercept = thresholds$cell_median_GQ, linetype = "dashed", color = "#666666")
  }
  if (is.finite(thresholds$cell_median_VAF)) {
    p_cell_gq_vaf <- p_cell_gq_vaf +
      ggplot2::geom_hline(yintercept = thresholds$cell_median_VAF, linetype = "dashed", color = "#666666")
  }

  variant_colors <- c(
    "Rare somatic candidates" = "#2c7fb8",
    "Clonal / germline-like" = "#e34a33",
    "Technical artifact\u2013prone" = "#fdbb84",
    "Reference / Low mutation" = "#969696"
  )

  # Plot 4: Variant scatter (call rate vs AF consistency)
  p_variant <- NULL
  if ("variant_AF_consistency_rate" %in% colnames(SummarizedExperiment::rowData(sce))) {
    vafc <- SummarizedExperiment::rowData(sce)$variant_AF_consistency_rate
    if (!all(is.na(vafc))) {
      df_var <- data.frame(
        variant_call_rate = SummarizedExperiment::rowData(sce)$variant_call_rate,
        variant_AF_consistency_rate = vafc,
        variant_qc_quadrant = SummarizedExperiment::rowData(sce)$variant_qc_quadrant
      )
      p_variant <- ggplot2::ggplot(df_var, ggplot2::aes(x = variant_call_rate, y = variant_AF_consistency_rate, color = variant_qc_quadrant)) +
        ggplot2::geom_point(size = 0.5, alpha = 0.75) +
        ggplot2::geom_vline(xintercept = thresholds$variant_call_rate, linetype = "dashed", color = "#666666") +
        ggplot2::scale_color_manual(
          values = variant_colors,
          na.value = "#4d4d4d",
          drop = FALSE,
          na.translate = FALSE,
          guide = ggplot2::guide_legend(override.aes = list(size = 4, alpha = 1))
        ) +
        ggplot2::coord_fixed() +
        qc_panel_theme +
        ggplot2::labs(
          title = "Variant QC: call rate vs AF consistency",
          x = "variant_call_rate",
          y = "variant_AF_consistency_rate",
          color = "variant_qc_quadrant"
        )
    }
  }

  # Plot 4b: Variant scatter (call rate vs mutated rate)
  p_variant_mutated <- NULL
  if ("variant_mutated_rate" %in% colnames(SummarizedExperiment::rowData(sce))) {
    vmut <- SummarizedExperiment::rowData(sce)$variant_mutated_rate
    if (!all(is.na(vmut))) {
      df_var_mut <- data.frame(
        variant_call_rate = SummarizedExperiment::rowData(sce)$variant_call_rate,
        variant_mutated_rate = vmut,
        variant_qc_quadrant = SummarizedExperiment::rowData(sce)$variant_qc_quadrant
      )
      p_variant_mutated <- ggplot2::ggplot(df_var_mut, ggplot2::aes(x = variant_call_rate, y = variant_mutated_rate, color = variant_qc_quadrant)) +
        ggplot2::geom_point(size = 0.5, alpha = 0.75) +
        ggplot2::geom_vline(xintercept = thresholds$variant_call_rate, linetype = "dashed", color = "#666666") +
        ggplot2::scale_color_manual(
          values = variant_colors,
          na.value = "#4d4d4d",
          drop = FALSE,
          na.translate = FALSE,
          guide = ggplot2::guide_legend(override.aes = list(size = 4, alpha = 1))
        ) +
        ggplot2::coord_fixed() +
        qc_panel_theme +
        ggplot2::labs(
          title = "Variant QC: call rate vs mutated rate",
          x = "variant_call_rate",
          y = "variant_mutated_rate",
          color = "variant_qc_quadrant"
        )
      mut_rate_thresh <- if (!is.null(thresholds$variant_mutated_rate)) {
        suppressWarnings(as.numeric(thresholds$variant_mutated_rate)[1])
      } else {
        NA_real_
      }
      if (is.finite(mut_rate_thresh)) {
        p_variant_mutated <- p_variant_mutated +
          ggplot2::geom_hline(yintercept = mut_rate_thresh, linetype = "dashed", color = "#666666")
      }
    }
  }

  # Plot 5: Protein or CNV library size histogram
  p_lib <- NULL
  lib_metric <- NULL
  lib_q05 <- NA_real_
  if ("protein_libsize" %in% colnames(SummarizedExperiment::colData(sce))) {
    lib_metric <- "protein_libsize"
    lib_q05 <- thresholds$protein_q05
  } else if ("cnv_libsize" %in% colnames(SummarizedExperiment::colData(sce))) {
    lib_metric <- "cnv_libsize"
    lib_q05 <- thresholds$cnv_q05
  }

  if (!is.null(lib_metric)) {
    libsize <- SummarizedExperiment::colData(sce)[[lib_metric]]
    df_lib <- data.frame(
      libsize = libsize,
      low_quality = SummarizedExperiment::colData(sce)$low_quality
    )
    df_lib$libsize[df_lib$libsize <= 0] <- NA
    lib_ok <- is.finite(df_lib$libsize) & df_lib$libsize > 0
    if (any(lib_ok)) {
      df_lib <- df_lib[lib_ok, , drop = FALSE]
      df_lib$log_libsize <- log10(df_lib$libsize)
      rng_log <- range(df_lib$log_libsize, finite = TRUE)
      if (diff(rng_log) == 0) {
        breaks_log <- c(rng_log[1] - 0.5, rng_log[2] + 0.5)
      } else {
        breaks_log <- seq(rng_log[1], rng_log[2], length.out = 21L)
      }
      df_lib$bin <- cut(df_lib$log_libsize, breaks = breaks_log, include.lowest = TRUE)
      centers_log <- (breaks_log[-1] + breaks_log[-length(breaks_log)]) / 2
      names(centers_log) <- levels(df_lib$bin)
      lib_tab <- as.data.frame(table(df_lib$bin, df_lib$low_quality), stringsAsFactors = FALSE)
      colnames(lib_tab) <- c("bin", "low_quality", "count")
      lib_tab$bin_center <- centers_log[lib_tab$bin]
      lib_tab$bin_width <- if (length(breaks_log) > 1L) diff(breaks_log)[1] else 1

      x_axis_lib <- .build_display_axis(
        lib_tab$bin_center,
        include = if (is.finite(lib_q05) && !is.na(lib_q05) && lib_q05 > 0) log10(lib_q05) else NULL,
        zero_base = FALSE,
        n_breaks = 4L,
        label_fn = function(x) .format_qc_axis_label(10^x)
      )
      y_axis_lib <- .build_display_axis(
        lib_tab$count,
        zero_base = TRUE,
        n_breaks = 4L,
        label_fn = function(x) format(round(x), trim = TRUE, scientific = FALSE)
      )
      lib_tab$bin_center_scaled <- x_axis_lib$scale(lib_tab$bin_center)
      lib_tab$bin_width_scaled <- x_axis_lib$scale_width(lib_tab$bin_width)
      lib_tab$count_scaled <- y_axis_lib$scale(lib_tab$count)

      p_lib <- ggplot2::ggplot(lib_tab, ggplot2::aes(x = bin_center_scaled, y = count_scaled, fill = low_quality)) +
        ggplot2::geom_col(
          ggplot2::aes(width = bin_width_scaled),
          color = "white",
          alpha = 0.9
        ) +
        ggplot2::scale_fill_manual(values = c("FALSE" = "#9ecae1", "TRUE" = "#4d4d4d"), na.value = "#4d4d4d") +
        ggplot2::scale_x_continuous(breaks = x_axis_lib$breaks, labels = x_axis_lib$labels, expand = ggplot2::expansion(mult = c(0.02, 0.02))) +
        ggplot2::scale_y_continuous(breaks = y_axis_lib$breaks, labels = y_axis_lib$labels, expand = ggplot2::expansion(mult = c(0, 0.04))) +
        ggplot2::coord_fixed() +
        qc_panel_theme +
        ggplot2::labs(title = paste("Library size:", lib_metric), x = lib_metric, y = "count", fill = "low_quality")

      if (is.finite(lib_q05) && !is.na(lib_q05) && lib_q05 > 0) {
        p_lib <- p_lib +
          ggplot2::geom_vline(xintercept = x_axis_lib$scale(log10(lib_q05)), linetype = "dashed", color = "#666666")
      }
    }
  }

  summary <- NULL
  if (requireNamespace("patchwork", quietly = TRUE)) {
    p1 <- if (is.null(p_umap)) patchwork::plot_spacer() else p_umap
    p2 <- if (is.null(p_ecdf)) patchwork::plot_spacer() else p_ecdf
    p3 <- if (is.null(p_cell_scatter)) patchwork::plot_spacer() else p_cell_scatter
    p4 <- if (is.null(p_variant)) patchwork::plot_spacer() else p_variant
    p5 <- if (is.null(p_lib)) patchwork::plot_spacer() else p_lib
    p6 <- if (is.null(p_variant_mutated)) patchwork::plot_spacer() else p_variant_mutated
    p7 <- if (is.null(p_cell_dp_callrate)) patchwork::plot_spacer() else p_cell_dp_callrate
    p8 <- if (is.null(p_cell_gq_vaf)) patchwork::plot_spacer() else p_cell_gq_vaf

    row1 <- (p1 | p7 | p8 | p3) + patchwork::plot_layout(widths = c(1, 1, 1, 1))
    row2 <- p2
    row3 <- (p5 | p4 | p6) + patchwork::plot_layout(widths = c(1, 1, 1))

    summary <- row1 / row2 / row3 +
      patchwork::plot_layout(heights = c(1, 1.9, 1.1), guides = "collect") &
      ggplot2::theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.margin = ggplot2::margin(t = 0, unit = "pt"),
        legend.box.margin = ggplot2::margin(t = 0, unit = "pt"),
        plot.margin = ggplot2::margin(t = 2, r = 2, b = 2, l = 2)
      )
  }

  .vmsg(verbose, "QC plots complete.")
  list(
    umap = p_umap,
    cell_ecdf = p_ecdf,
    cell_scatter = p_cell_scatter,
    cell_dp_callrate_scatter = p_cell_dp_callrate,
    cell_gq_vaf_scatter = p_cell_gq_vaf,
    variant_scatter = p_variant,
    variant_mutated_scatter = p_variant_mutated,
    libsize = p_lib,
    summary = summary
  )
}

#' @title Save QC plots to disk
#'
#' @description
#'
#' Write QC plot files to `out_dir` using `ggsave()`.
#'
#' @param sce SingleCellExperiment; see `qc_compute()` for required assays.
#' @param out_dir character(1); output directory for plot files.
#' @param prefix character(1); filename prefix.
#' @param format character(1); file extension (e.g., "png", "pdf").
#' @param width numeric(1); plot width in inches.
#' @param height numeric(1); plot height in inches.
#' @param DP_THRESH numeric(1); depth threshold for callable sites.
#' @param GQ_THRESH numeric(1); genotype quality threshold for callable sites.
#' @param VAF_THRESH numeric(1); VAF threshold for callable sites.
#' @param AF_CUTOFF numeric(1) or NULL; deprecated and ignored.
#' @param CELL_CALL_RATE_THRESH numeric(1); minimum callable fraction per cell.
#' @param plot_mode character(1); `"all"` to save all panels, `"summary"` to save
#'   only the combined plot.
#' @param verbose logical(1); whether to emit progress messages.
#' @return Named list of plot file paths.
#' @details Writes files to disk in `out_dir`.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE) &&
#'     requireNamespace("ggplot2", quietly = TRUE)) {
#'   vaf <- matrix(50, nrow = 2, ncol = 3)
#'   dp <- matrix(20, nrow = 2, ncol = 3)
#'   gq <- matrix(40, nrow = 2, ncol = 3)
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = vaf, DP = dp, GQ = gq)
#'   )
#'   out <- tempfile()
#'   dir.create(out)
#'   qc_plot(sce, out_dir = out, plot_mode = "summary")
#' }
#' @export
qc_plot <- function(
  sce,
  out_dir,
  prefix = "qc",
  format = "png",
  width = 7,
  height = 5,
  DP_THRESH = 10,
  GQ_THRESH = 20,
  VAF_THRESH = 5,
  AF_CUTOFF = NULL,
  CELL_CALL_RATE_THRESH = 0.05,
  plot_mode = c("all", "summary"),
  verbose = TRUE
) {
  .require_pkgs(c("ggplot2"), attach = TRUE)
  .validate_sce(sce, "qc_plot")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(prefix, "prefix", allow_empty = TRUE)
  .validate_character_scalar(format, "format")
  .validate_numeric_scalar(width, "width", min = 0)
  .validate_numeric_scalar(height, "height", min = 0)
  .validate_numeric_scalar(DP_THRESH, "DP_THRESH", min = 0)
  .validate_numeric_scalar(GQ_THRESH, "GQ_THRESH", min = 0)
  .validate_numeric_scalar(VAF_THRESH, "VAF_THRESH", min = 0)
  if (!is.null(AF_CUTOFF)) .validate_numeric_scalar(AF_CUTOFF, "AF_CUTOFF", min = 0)
  .validate_numeric_scalar(CELL_CALL_RATE_THRESH, "CELL_CALL_RATE_THRESH", min = 0, max = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  if (!is.null(AF_CUTOFF)) {
    warning("AF_CUTOFF is deprecated in QC and is ignored.", call. = FALSE)
  }
  .ensure_out_dir(out_dir)

  plot_mode <- match.arg(plot_mode)
  .vmsg(verbose, "Saving QC plots...")
  plots <- qc_plots(
    sce,
    DP_THRESH = DP_THRESH,
    GQ_THRESH = GQ_THRESH,
    VAF_THRESH = VAF_THRESH,
    CELL_CALL_RATE_THRESH = CELL_CALL_RATE_THRESH,
    verbose = verbose
  )
  dims_base <- .cap_plot_dims(width, height)

  paths <- list()
  if (plot_mode == "all") {
    if (!is.null(plots$umap)) {
      paths$umap <- file.path(out_dir, paste0(prefix, "_umap.", format))
      ggplot2::ggsave(paths$umap, plots$umap, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
    if (!is.null(plots$cell_ecdf)) {
      paths$cell_ecdf <- file.path(out_dir, paste0(prefix, "_cell_ecdf.", format))
      ggplot2::ggsave(paths$cell_ecdf, plots$cell_ecdf, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
    if (!is.null(plots$cell_scatter)) {
      paths$cell_scatter <- file.path(out_dir, paste0(prefix, "_cell_scatter.", format))
      ggplot2::ggsave(paths$cell_scatter, plots$cell_scatter, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
    if (!is.null(plots$cell_dp_callrate_scatter)) {
      paths$cell_dp_callrate_scatter <- file.path(out_dir, paste0(prefix, "_cell_dp_callrate_scatter.", format))
      ggplot2::ggsave(paths$cell_dp_callrate_scatter, plots$cell_dp_callrate_scatter, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
    if (!is.null(plots$cell_gq_vaf_scatter)) {
      paths$cell_gq_vaf_scatter <- file.path(out_dir, paste0(prefix, "_cell_gq_vaf_scatter.", format))
      ggplot2::ggsave(paths$cell_gq_vaf_scatter, plots$cell_gq_vaf_scatter, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
    if (!is.null(plots$variant_scatter)) {
      paths$variant_scatter <- file.path(out_dir, paste0(prefix, "_variant_scatter.", format))
      ggplot2::ggsave(paths$variant_scatter, plots$variant_scatter, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
    if (!is.null(plots$variant_mutated_scatter)) {
      paths$variant_mutated_scatter <- file.path(out_dir, paste0(prefix, "_variant_mutated_scatter.", format))
      ggplot2::ggsave(paths$variant_mutated_scatter, plots$variant_mutated_scatter, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
    if (!is.null(plots$libsize)) {
      paths$libsize <- file.path(out_dir, paste0(prefix, "_libsize.", format))
      ggplot2::ggsave(paths$libsize, plots$libsize, width = dims_base$width, height = dims_base$height, dpi = 300)
    }
  }
  if (!is.null(plots$summary)) {
    paths$summary <- file.path(out_dir, paste0(prefix, "_summary.", format))
    dims_summary <- .cap_plot_dims(width * 4, height * 3, max_width = 18, max_height = 18)
    ggplot2::ggsave(paths$summary, plots$summary, width = dims_summary$width, height = dims_summary$height, dpi = 300)
  }

  .vmsg(verbose, "QC plot files saved.")
  paths
}

#' @title Run QC compute and plots
#'
#' @description
#'
#' Convenience wrapper that runs `qc_compute()` and optionally `qc_plot()`.
#'
#' @param sce SingleCellExperiment; see `qc_compute()` for required assays.
#' @param out_dir character(1) or NULL; output directory for plot files.
#' @param DP_THRESH numeric(1); depth threshold for callable sites.
#' @param GQ_THRESH numeric(1); genotype quality threshold for callable sites.
#' @param VAF_THRESH numeric(1); VAF threshold for callable sites.
#' @param AF_CUTOFF numeric(1) or NULL; deprecated and ignored.
#' @param CELL_CALL_RATE_THRESH numeric(1); minimum callable fraction per cell.
#' @param plot_mode character(1); `"all"` or `"summary"`.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with elements `sce` (updated SingleCellExperiment) and
#'   `plot_paths` (named list or NULL).
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE)) {
#'   vaf <- matrix(50, nrow = 2, ncol = 3)
#'   dp <- matrix(20, nrow = 2, ncol = 3)
#'   gq <- matrix(40, nrow = 2, ncol = 3)
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = vaf, DP = dp, GQ = gq)
#'   )
#'   qc_run(sce, out_dir = NULL)
#' }
#' @export
qc_run <- function(
  sce,
  out_dir = "qc_plots",
  DP_THRESH = 10,
  GQ_THRESH = 20,
  VAF_THRESH = 5,
  AF_CUTOFF = NULL,
  CELL_CALL_RATE_THRESH = 0.05,
  plot_mode = c("all", "summary"),
  verbose = TRUE
) {
  .validate_sce(sce, "qc_run")
  .validate_numeric_scalar(DP_THRESH, "DP_THRESH", min = 0)
  .validate_numeric_scalar(GQ_THRESH, "GQ_THRESH", min = 0)
  .validate_numeric_scalar(VAF_THRESH, "VAF_THRESH", min = 0)
  if (!is.null(AF_CUTOFF)) .validate_numeric_scalar(AF_CUTOFF, "AF_CUTOFF", min = 0)
  .validate_numeric_scalar(CELL_CALL_RATE_THRESH, "CELL_CALL_RATE_THRESH", min = 0, max = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  if (!is.null(AF_CUTOFF)) {
    warning("AF_CUTOFF is deprecated in QC and is ignored.", call. = FALSE)
  }
  .vmsg(verbose, "Running QC compute + plots...")
  sce <- qc_compute(
    sce,
    DP_THRESH = DP_THRESH,
    GQ_THRESH = GQ_THRESH,
    VAF_THRESH = VAF_THRESH,
    CELL_CALL_RATE_THRESH = CELL_CALL_RATE_THRESH,
    verbose = verbose
  )
  plot_paths <- NULL
  if (!is.null(out_dir)) {
    plot_paths <- qc_plot(
      sce,
      out_dir = out_dir,
      DP_THRESH = DP_THRESH,
      GQ_THRESH = GQ_THRESH,
      VAF_THRESH = VAF_THRESH,
      CELL_CALL_RATE_THRESH = CELL_CALL_RATE_THRESH,
      plot_mode = plot_mode,
      verbose = verbose
    )
  }
  .vmsg(verbose, "QC run complete.")
  list(sce = sce, plot_paths = plot_paths)
}
