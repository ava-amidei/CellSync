######################################################################
# QC
# Cell + Variant QC metrics and plots for Mission Bio SCE
######################################################################

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(matrixStats)
  library(ggplot2)
})

.get_umap_coords <- function(sce) {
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

qc_compute <- function(
  sce,
  DP_THRESH = 10,
  GQ_THRESH = 30,
  AF_CUTOFF = 25
) {
  required <- c("VAF", "DP", "GQ")
  missing <- setdiff(required, SummarizedExperiment::assayNames(sce))
  if (length(missing) > 0) {
    stop("Missing required assays: ", paste(missing, collapse = ", "))
  }

  VAF <- SummarizedExperiment::assay(sce, "VAF")
  DP  <- SummarizedExperiment::assay(sce, "DP")
  GQ  <- SummarizedExperiment::assay(sce, "GQ")
  NGT <- if ("NGT" %in% SummarizedExperiment::assayNames(sce)) {
    SummarizedExperiment::assay(sce, "NGT")
  } else {
    NULL
  }

  if (!all(dim(DP) == dim(GQ)) || !all(dim(DP) == dim(VAF))) {
    stop("VAF, DP, and GQ assays must have identical dimensions.")
  }
  if (!is.null(NGT) && !all(dim(NGT) == dim(DP))) {
    stop("NGT assay must have the same dimensions as DP/GQ.")
  }

  callable_m <- (DP > DP_THRESH) & (GQ > GQ_THRESH)
  if (!is.null(NGT)) {
    callable_m <- callable_m & (NGT != 3)
  }
  callable_m[is.na(callable_m)] <- FALSE

  n_variants <- nrow(callable_m)
  n_cells <- ncol(callable_m)

  cell_call_rate <- colSums(callable_m) / n_variants
  cell_median_DP <- matrixStats::colMedians(DP, na.rm = TRUE)
  cell_median_GQ <- matrixStats::colMedians(GQ, na.rm = TRUE)

  cell_mutated_rate <- NULL
  mutated_callable <- NULL
  if (!is.null(NGT)) {
    mutated_m <- (NGT == 1 | NGT == 2)
    mutated_m[is.na(mutated_m)] <- FALSE
    mutated_callable <- mutated_m & callable_m

    n_callable <- colSums(callable_m)
    cell_mutated_rate <- rep(NA_real_, n_cells)
    valid <- n_callable > 0
    if (any(valid)) {
      cell_mutated_rate[valid] <- colSums(mutated_callable[, valid, drop = FALSE]) / n_callable[valid]
    }
  }

  protein_libsize <- NULL
  if ("Protein" %in% SingleCellExperiment::altExpNames(sce)) {
    prot <- SingleCellExperiment::altExp(sce, "Protein")
    if ("Protein" %in% SummarizedExperiment::assayNames(prot)) {
      prot_counts <- SummarizedExperiment::assay(prot, "Protein")
      protein_libsize <- colSums(prot_counts, na.rm = TRUE)
      if (length(protein_libsize) == n_cells) {
        names(protein_libsize) <- colnames(sce)
      } else if (!is.null(colnames(prot_counts)) && !is.null(colnames(sce))) {
        aligned <- rep(NA_real_, n_cells)
        names(aligned) <- colnames(sce)
        common <- intersect(colnames(sce), colnames(prot_counts))
        if (length(common) > 0) {
          aligned[common] <- colSums(prot_counts[, common, drop = FALSE], na.rm = TRUE)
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
      cnv_libsize <- colSums(cnv_counts, na.rm = TRUE)
      if (length(cnv_libsize) == n_cells) {
        names(cnv_libsize) <- colnames(sce)
      } else if (!is.null(colnames(cnv_counts)) && !is.null(colnames(sce))) {
        aligned <- rep(NA_real_, n_cells)
        names(aligned) <- colnames(sce)
        common <- intersect(colnames(sce), colnames(cnv_counts))
        if (length(common) > 0) {
          aligned[common] <- colSums(cnv_counts[, common, drop = FALSE], na.rm = TRUE)
          cnv_libsize <- aligned
        }
      }
    }
  }

  SummarizedExperiment::colData(sce)$cell_call_rate <- cell_call_rate
  SummarizedExperiment::colData(sce)$cell_median_DP <- cell_median_DP
  SummarizedExperiment::colData(sce)$cell_median_GQ <- cell_median_GQ
  if (!is.null(cell_mutated_rate)) SummarizedExperiment::colData(sce)$cell_mutated_rate <- cell_mutated_rate
  if (!is.null(protein_libsize)) SummarizedExperiment::colData(sce)$protein_libsize <- protein_libsize
  if (!is.null(cnv_libsize)) SummarizedExperiment::colData(sce)$cnv_libsize <- cnv_libsize

  SummarizedExperiment::rowData(sce)$variant_call_rate <- rowSums(callable_m) / n_cells

  if (!is.null(NGT) && !is.null(mutated_callable)) {
    n_callable_var <- rowSums(callable_m)
    variant_mutated_rate <- rep(NA_real_, n_variants)
    valid <- n_callable_var > 0
    if (any(valid)) {
      variant_mutated_rate[valid] <- rowSums(mutated_callable[valid, , drop = FALSE]) / n_callable_var[valid]
    }
    SummarizedExperiment::rowData(sce)$variant_mutated_rate <- variant_mutated_rate

    AF_mask <- matrix(FALSE, nrow = n_variants, ncol = n_cells)
    idx0 <- which(NGT == 0)
    idx1 <- which(NGT == 1)
    idx2 <- which(NGT == 2)
    if (length(idx0) > 0) AF_mask[idx0] <- VAF[idx0] < (50 - AF_CUTOFF)
    if (length(idx1) > 0) AF_mask[idx1] <- VAF[idx1] >= (50 - AF_CUTOFF) & VAF[idx1] <= (50 + AF_CUTOFF)
    if (length(idx2) > 0) AF_mask[idx2] <- VAF[idx2] > (50 + AF_CUTOFF)
    AF_mask[is.na(AF_mask)] <- FALSE

    SummarizedExperiment::rowData(sce)$variant_AF_consistency_rate <- rowMeans(AF_mask & callable_m)

    variant_call_rate <- SummarizedExperiment::rowData(sce)$variant_call_rate
    variant_qc_quadrant <- rep(NA_character_, n_variants)
    ok <- !is.na(variant_call_rate) & !is.na(variant_mutated_rate)
    if (any(ok)) {
      variant_qc_quadrant[ok & variant_call_rate < 0.20 & variant_mutated_rate >= 0.01] <- "Technical artifact–prone"
      variant_qc_quadrant[ok & variant_call_rate >= 0.20 & variant_mutated_rate >= 0.50] <- "Clonal / germline-like"
      variant_qc_quadrant[ok & variant_call_rate >= 0.20 & variant_mutated_rate < 0.50] <- "Rare somatic candidates"
      variant_qc_quadrant[ok & variant_call_rate < 0.20 & variant_mutated_rate < 0.01] <- "Low-quality / uninformative"
    }
    SummarizedExperiment::rowData(sce)$variant_qc_quadrant <- factor(
      variant_qc_quadrant,
      levels = c(
        "Rare somatic candidates",
        "Clonal / germline-like",
        "Technical artifact–prone",
        "Low-quality / uninformative"
      )
    )
  }

  flag_low_callrate <- cell_call_rate < 0.10
  flag_low_medianDP <- cell_median_DP < 5

  flag_low_protein <- rep(NA, n_cells)
  protein_q05 <- NA_real_
  if (!is.null(protein_libsize)) {
    protein_q05 <- as.numeric(stats::quantile(protein_libsize, 0.05, na.rm = TRUE))
    flag_low_protein <- protein_libsize <= protein_q05
  }

  flag_low_cnv <- rep(NA, n_cells)
  cnv_q05 <- NA_real_
  if (!is.null(cnv_libsize)) {
    cnv_q05 <- as.numeric(stats::quantile(cnv_libsize, 0.05, na.rm = TRUE))
    flag_low_cnv <- cnv_libsize <= cnv_q05
  }

  flag_df <- data.frame(
    flag_low_callrate = flag_low_callrate,
    flag_low_medianDP = flag_low_medianDP,
    flag_low_protein = flag_low_protein,
    flag_low_cnv = flag_low_cnv
  )

  likely_empty_score <- rowSums(flag_df, na.rm = TRUE)
  likely_empty <- likely_empty_score >= 2

  SummarizedExperiment::colData(sce)$flag_low_callrate <- flag_low_callrate
  SummarizedExperiment::colData(sce)$flag_low_medianDP <- flag_low_medianDP
  SummarizedExperiment::colData(sce)$flag_low_protein <- flag_low_protein
  SummarizedExperiment::colData(sce)$flag_low_cnv <- flag_low_cnv
  SummarizedExperiment::colData(sce)$likely_empty_score <- likely_empty_score
  SummarizedExperiment::colData(sce)$likely_empty <- likely_empty

  S4Vectors::metadata(sce)$qc_thresholds <- list(
    DP_THRESH = DP_THRESH,
    GQ_THRESH = GQ_THRESH,
    AF_CUTOFF = AF_CUTOFF,
    cell_call_rate = 0.10,
    cell_median_DP = 5,
    cell_median_GQ = 30,
    variant_call_rate = 0.20,
    variant_mutated_rate = 0.01,
    protein_q05 = protein_q05,
    cnv_q05 = cnv_q05
  )

  sce
}

qc_plots <- function(
  sce,
  DP_THRESH = 10,
  GQ_THRESH = 30,
  AF_CUTOFF = 25
) {
  required_cd <- c("cell_call_rate", "cell_median_DP", "cell_median_GQ", "likely_empty")
  if (!all(required_cd %in% colnames(SummarizedExperiment::colData(sce)))) {
    sce <- qc_compute(sce, DP_THRESH = DP_THRESH, GQ_THRESH = GQ_THRESH, AF_CUTOFF = AF_CUTOFF)
  }

  thresholds <- S4Vectors::metadata(sce)$qc_thresholds
  if (is.null(thresholds)) {
    thresholds <- list(
      cell_call_rate = 0.10,
      cell_median_DP = 5,
      cell_median_GQ = 30,
      variant_call_rate = 0.50,
      variant_mutated_rate = 0.01,
      protein_q05 = NA_real_,
      cnv_q05 = NA_real_
    )
  }

  # Plot 1: UMAP overlay
  umap_coords <- .get_umap_coords(sce)
  p_umap <- NULL
  if (!is.null(umap_coords)) {
    df_umap <- data.frame(
      umap_coords,
      likely_empty = SummarizedExperiment::colData(sce)$likely_empty
    )
    df_umap <- df_umap[order(df_umap$likely_empty), , drop = FALSE]

    p_umap <- ggplot2::ggplot(df_umap, ggplot2::aes(x = UMAP_1, y = UMAP_2, color = likely_empty)) +
      ggplot2::geom_point(size = 0.5, alpha = 0.85) +
      ggplot2::scale_color_manual(values = c("FALSE" = "#2b6cb0", "TRUE" = "#b3b3b3"), na.value = "#b3b3b3") +
      ggplot2::theme_classic() +
      ggplot2::labs(title = "UMAP: likely_empty overlay", color = "likely_empty")
  }

  # Plot 2: Faceted ECDF for cell metrics
  n_cells <- ncol(sce)
  metrics <- list(
    cell_call_rate = SummarizedExperiment::colData(sce)$cell_call_rate,
    cell_median_DP = SummarizedExperiment::colData(sce)$cell_median_DP,
    cell_median_GQ = SummarizedExperiment::colData(sce)$cell_median_GQ
  )
  df_ecdf <- data.frame(
    metric = rep(names(metrics), each = n_cells),
    value = unlist(metrics, use.names = FALSE)
  )
  df_thresh <- data.frame(
    metric = names(metrics),
    threshold = c(
      thresholds$cell_call_rate,
      thresholds$cell_median_DP,
      thresholds$cell_median_GQ
    )
  )

  p_ecdf <- ggplot2::ggplot(df_ecdf, ggplot2::aes(x = value)) +
    ggplot2::stat_ecdf(linewidth = 0.6, alpha = 0.9) +
    ggplot2::geom_vline(
      data = df_thresh,
      ggplot2::aes(xintercept = threshold),
      linetype = "dashed",
      color = "#666666",
      linewidth = 0.6,
      inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(~ metric, scales = "free_x", nrow = 1) +
    ggplot2::theme_classic() +
    ggplot2::labs(title = "Cell QC metrics (ECDF)", x = NULL, y = "ECDF")

  # Plot 3: Cell scatter (median DP vs call rate)
  df_cell <- data.frame(
    cell_median_DP = SummarizedExperiment::colData(sce)$cell_median_DP,
    cell_call_rate = SummarizedExperiment::colData(sce)$cell_call_rate,
    likely_empty = SummarizedExperiment::colData(sce)$likely_empty
  )
  df_cell$cell_median_DP[df_cell$cell_median_DP <= 0] <- NA
  df_cell <- df_cell[order(df_cell$likely_empty), , drop = FALSE]

  p_cell_scatter <- ggplot2::ggplot(df_cell, ggplot2::aes(x = cell_median_DP, y = cell_call_rate, color = likely_empty)) +
    ggplot2::geom_point(size = 0.7, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = thresholds$cell_median_DP, linetype = "dashed", color = "#666666") +
    ggplot2::geom_hline(yintercept = thresholds$cell_call_rate, linetype = "dashed", color = "#666666") +
    ggplot2::scale_color_manual(values = c("FALSE" = "#2b6cb0", "TRUE" = "#b3b3b3"), na.value = "#b3b3b3") +
    ggplot2::scale_x_log10() +
    ggplot2::theme_classic() +
    ggplot2::labs(title = "Cell QC: median DP vs call rate", x = "cell_median_DP", y = "cell_call_rate", color = "likely_empty")

  # Plot 4: Variant scatter (call rate vs mutated rate)
  p_variant <- NULL
  if ("variant_mutated_rate" %in% colnames(SummarizedExperiment::rowData(sce))) {
    vmut <- SummarizedExperiment::rowData(sce)$variant_mutated_rate
    if (!all(is.na(vmut))) {
      df_var <- data.frame(
        variant_call_rate = SummarizedExperiment::rowData(sce)$variant_call_rate,
        variant_mutated_rate = vmut,
        variant_qc_quadrant = SummarizedExperiment::rowData(sce)$variant_qc_quadrant
      )
      p_variant <- ggplot2::ggplot(df_var, ggplot2::aes(x = variant_call_rate, y = variant_mutated_rate, color = variant_qc_quadrant)) +
        ggplot2::geom_point(size = 0.5, alpha = 0.75) +
        ggplot2::geom_vline(xintercept = thresholds$variant_call_rate, linetype = "dashed", color = "#666666") +
        ggplot2::geom_hline(yintercept = thresholds$variant_mutated_rate, linetype = "dashed", color = "#666666") +
        ggplot2::scale_color_manual(
          values = c(
            "Rare somatic candidates" = "#2c7fb8",
            "Clonal / germline-like" = "#e34a33",
            "Technical artifact–prone" = "#fdbb84",
            "Low-quality / uninformative" = "#969696"
          ),
          na.value = "#bdbdbd",
          drop = FALSE
        ) +
        ggplot2::annotate("text", x = 0.75, y = 0.005, label = "Rare somatic", size = 3, color = "#4d4d4d", alpha = 0.6) +
        ggplot2::annotate("text", x = 0.75, y = 0.75, label = "Clonal/germline", size = 3, color = "#4d4d4d", alpha = 0.6) +
        ggplot2::annotate("text", x = 0.05, y = 0.75, label = "Likely artifact", size = 3, color = "#4d4d4d", alpha = 0.6, hjust = 0) +
        ggplot2::annotate("text", x = 0.05, y = 0.005, label = "Low quality", size = 3, color = "#4d4d4d", alpha = 0.6, hjust = 0) +
        ggplot2::theme_classic() +
        ggplot2::labs(
          title = "Variant QC: call rate vs mutated rate",
          x = "variant_call_rate",
          y = "variant_mutated_rate",
          color = "variant_qc_quadrant"
        )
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
      likely_empty = SummarizedExperiment::colData(sce)$likely_empty
    )
    df_lib$libsize[df_lib$libsize <= 0] <- NA

    p_lib <- ggplot2::ggplot(df_lib, ggplot2::aes(x = libsize)) +
      ggplot2::geom_histogram(bins = 40, fill = "#9ecae1", color = "white", alpha = 0.9) +
      ggplot2::geom_rug(ggplot2::aes(color = likely_empty), sides = "b", alpha = 0.4) +
      ggplot2::scale_color_manual(values = c("FALSE" = "#2b6cb0", "TRUE" = "#b3b3b3"), na.value = "#b3b3b3") +
      ggplot2::scale_x_log10() +
      ggplot2::theme_classic() +
      ggplot2::labs(title = paste("Library size:", lib_metric), x = lib_metric, y = "count", color = "likely_empty")

    if (is.finite(lib_q05) && !is.na(lib_q05) && lib_q05 > 0) {
      p_lib <- p_lib +
        ggplot2::geom_vline(xintercept = lib_q05, linetype = "dashed", color = "#666666")
    }
  }

  summary <- NULL
  if (requireNamespace("patchwork", quietly = TRUE)) {
    p1 <- if (is.null(p_umap)) patchwork::plot_spacer() else p_umap
    p2 <- if (is.null(p_ecdf)) patchwork::plot_spacer() else p_ecdf
    p3 <- if (is.null(p_cell_scatter)) patchwork::plot_spacer() else p_cell_scatter
    p4 <- if (is.null(p_variant)) patchwork::plot_spacer() else p_variant
    p5 <- if (is.null(p_lib)) patchwork::plot_spacer() else p_lib

    summary <- (p1 | p2) / (p3 | p4 | p5) +
      patchwork::plot_layout(heights = c(1, 1))
  }

  list(
    umap = p_umap,
    cell_ecdf = p_ecdf,
    cell_scatter = p_cell_scatter,
    variant_scatter = p_variant,
    libsize = p_lib,
    summary = summary
  )
}

qc_run <- function(
  sce,
  DP_THRESH = 10,
  GQ_THRESH = 30,
  AF_CUTOFF = 25
) {
  sce <- qc_compute(sce, DP_THRESH = DP_THRESH, GQ_THRESH = GQ_THRESH, AF_CUTOFF = AF_CUTOFF)
  plots <- qc_plots(sce, DP_THRESH = DP_THRESH, GQ_THRESH = GQ_THRESH, AF_CUTOFF = AF_CUTOFF)
  list(sce = sce, plots = plots)
}
