# -------------------------
# SC segmented CNV profile plotting
# -------------------------

#' @title hg38 chromosome lengths
#'
#' @description
#' hg38 chromosome lengths
#'
#' @return data.frame with columns `chrom` and `length` for hg38 autosomes + chrX.
#' @examples
#' .hg38_chr_lengths()
#' @export
.hg38_chr_lengths <- function() {
  data.frame(
    chrom = c(
      "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
      "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16",
      "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX"
    ),
    length = c(
      248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
      159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
      114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
      58617616, 64444167, 46709983, 50818468, 156040895
    ),
    stringsAsFactors = FALSE
  )
}

#' @title Build hg38 chromosome layout table
#'
#' @description
#' Build hg38 chromosome layout table
#'
#' @param x_chr integer vector or character vector; chromosomes to include.
#' @param include_chrX logical(1); include chrX when TRUE.
#' @return data.frame with chromosome lengths and cumulative offsets.
#' @examples
#' .build_hg38_chrom_df()
#' @export
.build_hg38_chrom_df <- function(x_chr = 1:22, include_chrX = TRUE) {
  chrom_df <- .hg38_chr_lengths()
  if (is.numeric(x_chr)) {
    chr_order <- paste0("chr", as.integer(x_chr))
  } else {
    chr_order <- .normalize_chr_name(as.character(x_chr))
  }
  if (isTRUE(include_chrX)) {
    chr_order <- unique(c(chr_order, "chrX"))
  }
  chr_order <- chr_order[chr_order %in% chrom_df$chrom]
  if (!length(chr_order)) {
    stop("x_chr does not match any hg38 chromosomes.", call. = FALSE)
  }
  chrom_df <- chrom_df[match(chr_order, chrom_df$chrom), , drop = FALSE]
  chrom_df$offset_bp <- c(0, cumsum(chrom_df$length)[-nrow(chrom_df)])
  chrom_df$center_bp <- chrom_df$offset_bp + chrom_df$length / 2
  chrom_df
}

#' @title Convert chromosome labels to numeric codes
#'
#' @description
#' Convert chromosome labels to numeric codes
#'
#' @param chrom character vector (any length); chromosome labels like "chr1" or "X".
#' @return integer vector with X->23 and Y->24.
#' @examples
#' .chrom_to_num(c("chr1", "X", "Y"))
#' @export
.chrom_to_num <- function(chrom) {
  chrom <- as.character(chrom)
  chrom <- gsub("^chr", "", chrom, ignore.case = TRUE)
  chrom[chrom == "X"] <- "23"
  chrom[chrom == "Y"] <- "24"
  suppressWarnings(as.integer(chrom))
}

#' @title Convert numeric chromosome codes to labels
#'
#' @description
#' Convert numeric chromosome codes to labels
#'
#' @param chrom_num integer or character vector; numeric chromosome codes.
#' @return character vector like "chr1", "chrX", "chrY".
#' @examples
#' .chrom_num_to_chr(c(1, 23, 24))
#' @export
.chrom_num_to_chr <- function(chrom_num) {
  chrom_num <- as.character(chrom_num)
  chrom_num[chrom_num == "23"] <- "X"
  chrom_num[chrom_num == "24"] <- "Y"
  paste0("chr", chrom_num)
}

#' @title Plot segmented CNV profiles per sample
#'
#' @description
#'
#' Create a two-panel CNV plot per sample: pseudo-bulk log2ratio with segments,
#' and a state tile track (loss/neutral/gain) based on segment copy number.
#'
#' @param sce SingleCellExperiment; must contain a CNV altExp with assays
#'   `copy_number` and `log2ratio`. CNV rowData must include CHROM/START/END
#'   columns (case-insensitive). colData must include `sample_col` and
#'   `cell_type_col`.
#' @param out_dir character(1); output directory for PNGs.
#' @param cnv_altExp_name character(1); altExp name holding CNV assays.
#' @param sample_col character vector; candidate colData column names for sample IDs.
#' @param cell_type_col character(1); colData column with tumor/reference labels.
#' @param cell_type_to_plot character vector; cell types to plot (e.g., "tumor").
#' @param del_threshold numeric(1); copy number loss threshold.
#' @param dup_threshold numeric(1); copy number gain threshold.
#' @param use_dynamic_gain_threshold logical(1); adapt gain threshold by percentile.
#' @param segment_alpha numeric(1); DNAcopy segmentation alpha.
#' @param undo_splits character(1); DNAcopy undo.splits value.
#' @param undo_SD numeric(1); DNAcopy undo.SD value.
#' @param x_chr integer or character vector; chromosomes to include.
#' @param include_chrX logical(1); include chrX in plots.
#' @param write_plots logical(1); write PNG plots to `out_dir`.
#' @param store_calls logical(1); store segment-derived loss/neutral/gain calls
#'   in the CNV altExp.
#' @param calls_assay_name character(1); assay name used when storing calls.
#' @param verbose logical(1); whether to emit progress messages.
#' @return Invisible list with `paths` (named by sample), `skipped` reasons, and
#'   `sce`. When `store_calls` is TRUE, `sce` contains a bin-by-cell character
#'   assay named by `calls_assay_name` in `altExp(sce, cnv_altExp_name)`.
#' @details Writes PNG files to `out_dir`. Samples without matching cells or
#'   missing CNV data are skipped with a warning.
#' @examples
#' \dontrun{
#' # Requires a SingleCellExperiment with CNV altExp and DNAcopy installed.
#' plot_sc_segmented_cnv_profile(
#'   sce,
#'   out_dir = "outputs/CNV/segmented_profiles",
#'   cell_type_col = "cell_classification",
#'   cell_type_to_plot = "tumor"
#' )
#' }
#' @export
plot_sc_segmented_cnv_profile <- function(
  sce,
  out_dir,
  cnv_altExp_name = "CNV",
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  cell_type_col = "cell_classification",
  cell_type_to_plot = "tumor",
  del_threshold = 1.9,
  dup_threshold = 2.3,
  use_dynamic_gain_threshold = TRUE,
  segment_alpha = 0.05,
  undo_splits = "sdundo",
  undo_SD = 2.0,
  x_chr = 1:22,
  include_chrX = TRUE,
  write_plots = TRUE,
  store_calls = TRUE,
  calls_assay_name = "segmented_cnv_call",
  verbose = TRUE
) {
  .require_pkgs(c(
    "SingleCellExperiment", "ggplot2", "dplyr", "patchwork", "matrixStats", "GenomicRanges",
    "IRanges", "S4Vectors", "SummarizedExperiment", "scales", "DNAcopy"
  ), attach = FALSE)

  .validate_sce(sce, "plot_sc_segmented_cnv_profile", allow_empty = FALSE)
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(cnv_altExp_name, "cnv_altExp_name")
  .validate_character_vec(sample_col, "sample_col")
  .validate_character_scalar(cell_type_col, "cell_type_col")
  .validate_character_vec(as.character(cell_type_to_plot), "cell_type_to_plot", allow_empty = FALSE)
  .validate_numeric_scalar(del_threshold, "del_threshold")
  .validate_numeric_scalar(dup_threshold, "dup_threshold")
  .validate_logical_scalar(use_dynamic_gain_threshold, "use_dynamic_gain_threshold")
  .validate_numeric_scalar(segment_alpha, "segment_alpha", min = 0, max = 1)
  .validate_character_scalar(undo_splits, "undo_splits")
  .validate_numeric_scalar(undo_SD, "undo_SD")
  .validate_logical_scalar(include_chrX, "include_chrX")
  .validate_logical_scalar(write_plots, "write_plots")
  .validate_logical_scalar(store_calls, "store_calls")
  .validate_character_scalar(calls_assay_name, "calls_assay_name")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  out_dir <- .ensure_out_dir(out_dir)
  if (!dir.exists(out_dir)) stop("Output directory could not be created: ", out_dir, call. = FALSE)
  if (file.access(out_dir, 2) != 0) stop("Output directory not writable: ", out_dir, call. = FALSE)

  cnv_name <- .resolve_altExp_name(sce, cnv_altExp_name, error_if_missing = FALSE)
  if (is.null(cnv_name)) {
    warning("CNV altExp not found; skipping segmented CNV plot.", call. = FALSE)
    return(invisible(list(paths = list(), skipped = list(all = "CNV altExp missing"), sce = sce)))
  }

  cnv_sce <- SingleCellExperiment::altExp(sce, cnv_name)
  cn_assay_name <- .resolve_assay_name(cnv_sce, "copy_number", error_if_missing = FALSE)
  lr_assay_name <- .resolve_assay_name(cnv_sce, "log2ratio", error_if_missing = FALSE)
  if (is.null(cn_assay_name) || is.null(lr_assay_name)) {
    warning("CNV altExp missing copy_number/log2ratio assays; skipping segmented CNV plot.", call. = FALSE)
    return(invisible(list(paths = list(), skipped = list(all = "CNV assays missing"), sce = sce)))
  }

  rd <- as.data.frame(SummarizedExperiment::rowData(cnv_sce))
  chr_col <- .resolve_colname(rd, c("CHROM", "chr", "chrom"), error_if_missing = FALSE)
  start_col <- .resolve_colname(rd, c("START", "startPos", "start", "start_pos"), error_if_missing = FALSE)
  end_col <- .resolve_colname(rd, c("END", "endPos", "end", "end_pos"), error_if_missing = FALSE)
  if (is.null(chr_col) || is.null(start_col) || is.null(end_col)) {
    warning("CNV rowData missing CHROM/START/END columns; skipping segmented CNV plot.", call. = FALSE)
    return(invisible(list(paths = list(), skipped = list(all = "CNV rowData missing columns"), sce = sce)))
  }

  chrom_df <- .build_hg38_chrom_df(x_chr = x_chr, include_chrX = include_chrX)
  chrom_offsets <- setNames(chrom_df$offset_bp, chrom_df$chrom)

  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  sample_col <- .resolve_colname(cd, sample_col)
  if (!cell_type_col %in% colnames(cd)) {
    warning("cell_type_col not found in colData; skipping segmented CNV plot.", call. = FALSE)
    return(invisible(list(paths = list(), skipped = list(all = "cell_type_col missing"), sce = sce)))
  }

  samples <- unique(cd[[sample_col]])
  samples <- samples[!is.na(samples) & nzchar(as.character(samples))]
  if (!length(samples)) {
    warning("No samples found in colData; skipping segmented CNV plot.", call. = FALSE)
    return(invisible(list(paths = list(), skipped = list(all = "no samples"), sce = sce)))
  }

  cn_mat <- SummarizedExperiment::assay(cnv_sce, cn_assay_name)
  lr_mat <- SummarizedExperiment::assay(cnv_sce, lr_assay_name)
  cell_types_all <- tolower(as.character(cd[[cell_type_col]]))
  cell_types_target <- tolower(as.character(cell_type_to_plot))
  call_mat <- matrix(
    NA_character_,
    nrow = nrow(cnv_sce),
    ncol = ncol(cnv_sce),
    dimnames = dimnames(cn_mat)
  )

  paths <- list()
  skipped <- list()

  for (samp in samples) {
    cells_idx <- which(cd[[sample_col]] == samp & cell_types_all %in% cell_types_target)
    if (!length(cells_idx)) {
      msg <- sprintf("Sample '%s': no cells for %s.", samp, paste(cell_type_to_plot, collapse = ", "))
      warning(msg, call. = FALSE)
      skipped[[as.character(samp)]] <- "no matching cells"
      next
    }
    cells_use <- colnames(sce)[cells_idx]
    ref_idx <- which(cd[[sample_col]] == samp & cell_types_all == "reference")
    ref_cells <- if (length(ref_idx)) colnames(sce)[ref_idx] else character(0)

    if (!all(cells_use %in% colnames(cn_mat))) {
      msg <- sprintf("Sample '%s': CNV assays do not align to SCE columns; skipping.", samp)
      warning(msg, call. = FALSE)
      skipped[[as.character(samp)]] <- "CNV assay column mismatch"
      next
    }
    if (length(ref_cells) && !all(ref_cells %in% colnames(lr_mat))) {
      warning(sprintf("Sample '%s': reference cells missing in CNV assays; reference line skipped.", samp), call. = FALSE)
      ref_cells <- character(0)
    }

    cn_sub <- cn_mat[, cells_use, drop = FALSE]
    lr_sub <- lr_mat[, cells_use, drop = FALSE]

    # pb_cn uses the MEDIAN, not the mean. Per-cell copy_number is heavily right-tailed
    # and capped at cn_cap, so a mean across cells is dragged upward: on TAP-0012 the
    # mean profile centres at 2.96 while the median centres at 2.09 (diploid). With the
    # mean, almost nothing falls below the 1.9 loss threshold -- measured against bulk,
    # recall of bulk losses was 21% with the mean vs 73% with the median, and overall
    # recall 44.5% vs 61.8%. CNVconcordancePlots.R already used medians for both.
    # Changed 2026-08-13; previously rowMeans(cn_sub).
    pb_cn <- matrixStats::rowMedians(cn_sub, na.rm = TRUE)
    pb_lr <- matrixStats::rowMedians(lr_sub, na.rm = TRUE)
    pb_lr_ref <- if (length(ref_cells)) {
      matrixStats::rowMedians(lr_mat[, ref_cells, drop = FALSE], na.rm = TRUE)
    } else {
      rep(NA_real_, nrow(lr_mat))
    }

    chrom <- .normalize_chr_name(rd[[chr_col]])
    start <- as.numeric(gsub(",", "", as.character(rd[[start_col]])))
    end <- as.numeric(gsub(",", "", as.character(rd[[end_col]])))
    row_idx <- seq_len(nrow(cnv_sce))

    keep <- !is.na(chrom) & chrom %in% chrom_df$chrom & is.finite(start) & is.finite(end) & start <= end
    if (!any(keep)) {
      msg <- sprintf("Sample '%s': no valid CNV bins after filtering; skipping.", samp)
      warning(msg, call. = FALSE)
      skipped[[as.character(samp)]] <- "no valid CNV bins"
      next
    }

    chrom <- chrom[keep]
    start <- start[keep]
    end <- end[keep]
    pb_cn <- pb_cn[keep]
    pb_lr <- pb_lr[keep]
    pb_lr_ref <- pb_lr_ref[keep]
    row_idx <- row_idx[keep]

    chrom_num <- .chrom_to_num(chrom)
    ord <- order(chrom_num, start)
    chrom <- chrom[ord]
    start <- start[ord]
    end <- end[ord]
    pb_cn <- pb_cn[ord]
    pb_lr <- pb_lr[ord]
    pb_lr_ref <- pb_lr_ref[ord]
    chrom_num <- chrom_num[ord]
    row_idx <- row_idx[ord]

    valid_lr <- is.finite(pb_lr) & !is.na(chrom_num) & is.finite(start)
    if (sum(valid_lr) < 20) {
      msg <- sprintf("Sample '%s': <20 CNV bins with log2ratio; skipping.", samp)
      warning(msg, call. = FALSE)
      skipped[[as.character(samp)]] <- "insufficient bins"
      next
    }

    cna <- DNAcopy::CNA(
      genomdat = pb_lr[valid_lr],
      chrom = chrom_num[valid_lr],
      maploc = start[valid_lr],
      data.type = "logratio"
    )
    seg <- DNAcopy::segment(
      cna,
      alpha = segment_alpha,
      undo.splits = undo_splits,
      undo.SD = undo_SD,
      verbose = 0
    )
    seg_df <- DNAcopy::segments.summary(seg)
    if (is.null(seg_df) || !nrow(seg_df)) {
      msg <- sprintf("Sample '%s': segmentation produced no segments; skipping.", samp)
      warning(msg, call. = FALSE)
      skipped[[as.character(samp)]] <- "no segments"
      next
    }

    seg_df$chrom <- .chrom_num_to_chr(seg_df$chrom)
    seg_df <- seg_df[seg_df$chrom %in% chrom_df$chrom, , drop = FALSE]
    if (!nrow(seg_df)) {
      msg <- sprintf("Sample '%s': no segments in selected chromosomes; skipping.", samp)
      warning(msg, call. = FALSE)
      skipped[[as.character(samp)]] <- "segments outside selected chromosomes"
      next
    }

    seg_df$seg_start <- chrom_offsets[seg_df$chrom] + seg_df$loc.start
    seg_df$seg_end <- chrom_offsets[seg_df$chrom] + seg_df$loc.end

    bin_df <- data.frame(
      chrom = chrom,
      start = start,
      end = end,
      pb_cn = pb_cn,
      pb_lr = pb_lr,
      pb_lr_ref = pb_lr_ref,
      stringsAsFactors = FALSE
    )

    bin_gr <- GenomicRanges::GRanges(
      seqnames = bin_df$chrom,
      ranges = IRanges::IRanges(start = bin_df$start, end = bin_df$end)
    )
    seg_gr <- GenomicRanges::GRanges(
      seqnames = seg_df$chrom,
      ranges = IRanges::IRanges(start = seg_df$loc.start, end = seg_df$loc.end)
    )

    hits <- GenomicRanges::findOverlaps(seg_gr, bin_gr)
    median_cn <- rep(NA_real_, nrow(seg_df))
    if (length(hits)) {
      med <- tapply(bin_df$pb_cn[S4Vectors::subjectHits(hits)], S4Vectors::queryHits(hits),
                    stats::median, na.rm = TRUE)
      median_cn[as.integer(names(med))] <- med
    }
    seg_df$median_cn_agg <- median_cn
    ref_lr_median <- rep(NA_real_, nrow(seg_df))
    if (length(hits) && any(is.finite(bin_df$pb_lr_ref))) {
      med_ref <- tapply(bin_df$pb_lr_ref[S4Vectors::subjectHits(hits)], S4Vectors::queryHits(hits),
                        stats::median, na.rm = TRUE)
      ref_lr_median[as.integer(names(med_ref))] <- med_ref
    }
    seg_df$ref_lr_median <- ref_lr_median

    dup_thr <- dup_threshold
    if (isTRUE(use_dynamic_gain_threshold)) {
      q75 <- as.numeric(stats::quantile(seg_df$median_cn_agg, 0.75, na.rm = TRUE))
      if (is.finite(q75) && q75 > 2.2) dup_thr <- q75
    }

    seg_df$state <- "neutral"
    seg_df$state[is.finite(seg_df$median_cn_agg) & seg_df$median_cn_agg < del_threshold] <- "loss"
    seg_df$state[is.finite(seg_df$median_cn_agg) & seg_df$median_cn_agg > dup_thr] <- "gain"
    seg_df$state <- factor(seg_df$state, levels = c("loss", "neutral", "gain"))
    if (isTRUE(store_calls) && length(hits)) {
      call_rows <- row_idx[S4Vectors::subjectHits(hits)]
      call_values <- as.character(seg_df$state[S4Vectors::queryHits(hits)])
      call_mat[call_rows, cells_use] <- matrix(
        rep(call_values, length(cells_use)),
        nrow = length(call_values),
        ncol = length(cells_use),
        dimnames = list(NULL, cells_use)
      )
    }

    bin_df$genome_pos <- chrom_offsets[bin_df$chrom] + (bin_df$start + bin_df$end) / 2
    bin_df <- bin_df[is.finite(bin_df$pb_lr), , drop = FALSE]

    p1 <- ggplot2::ggplot(bin_df, ggplot2::aes(x = genome_pos, y = pb_lr)) +
      ggplot2::geom_point(size = 0.4, alpha = 0.5, color = "grey40") +
      ggplot2::geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
      ggplot2::geom_segment(
        data = seg_df,
        ggplot2::aes(x = seg_start, xend = seg_end, y = ref_lr_median, yend = ref_lr_median),
        inherit.aes = FALSE,
        color = "grey60",
        linewidth = 0.4,
        na.rm = TRUE,
        show.legend = FALSE
      ) +
      ggplot2::geom_segment(
        data = seg_df,
        ggplot2::aes(x = seg_start, xend = seg_end, y = seg.mean, yend = seg.mean, color = state),
        inherit.aes = FALSE,
        linewidth = 1.1,
        show.legend = FALSE
      ) +
      ggplot2::geom_vline(xintercept = chrom_df$offset_bp[-1], color = "grey85", linewidth = 0.3) +
      ggplot2::scale_x_continuous(
        breaks = chrom_df$center_bp,
        labels = gsub("^chr", "", chrom_df$chrom),
        expand = ggplot2::expansion(mult = c(0.01, 0.01))
      ) +
      ggplot2::scale_color_manual(values = c(loss = "#2166ac", neutral = "black", gain = "#b2182b"), drop = FALSE) +
      ggplot2::labs(
        title = paste0("SC segmented CNV profile: ", samp),
        subtitle = paste0("Cell type: ", paste(cell_type_to_plot, collapse = ", ")),
        x = "Chromosome",
        y = "Log2 ratio"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(size = 8)
      )

    p2 <- ggplot2::ggplot(seg_df) +
      ggplot2::geom_rect(
        ggplot2::aes(xmin = seg_start, xmax = seg_end, ymin = 0, ymax = 1, fill = state),
        color = NA
      ) +
      ggplot2::geom_vline(xintercept = chrom_df$offset_bp[-1], color = "grey85", linewidth = 0.3) +
      ggplot2::scale_x_continuous(
        breaks = chrom_df$center_bp,
        labels = gsub("^chr", "", chrom_df$chrom),
        expand = ggplot2::expansion(mult = c(0.01, 0.01))
      ) +
      ggplot2::scale_fill_manual(values = c(loss = "#2b6cb0", neutral = "#cbd5e0", gain = "#c53030")) +
      ggplot2::labs(x = NULL, y = NULL, fill = "State") +
      ggplot2::theme_void() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.margin = ggplot2::margin(t = 0, r = 5, b = 5, l = 5)
      )

    plot_out <- p1 / p2 + patchwork::plot_layout(heights = c(4, 1), guides = "collect")

    if (isTRUE(write_plots)) {
      cell_type_tag <- paste(cell_type_to_plot, collapse = "_")
      file_name <- paste0(samp, "_SC_Segmented_CNV_Profile_", cell_type_tag, ".png")
      out_path <- file.path(out_dir, file_name)
      dims <- .cap_plot_dims(12, 6)
      ggplot2::ggsave(out_path, plot_out, width = dims$width, height = dims$height, dpi = 300, bg = "white")
      paths[[as.character(samp)]] <- out_path
      .vmsg(verbose, "Saved segmented CNV profile: ", out_path)
    }
  }

  if (isTRUE(store_calls)) {
    SummarizedExperiment::assay(cnv_sce, calls_assay_name, withDimnames = FALSE) <- call_mat
    SingleCellExperiment::altExp(sce, cnv_name) <- cnv_sce
  }

  invisible(list(paths = paths, skipped = skipped, sce = sce))
}
