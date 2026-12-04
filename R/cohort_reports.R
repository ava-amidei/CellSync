# Cohort reporting helpers and aggregate cohort reports

#' @title Load cohort objects from a directory
#'
#' @description
#'
#' Read `.rds` files and return a list keyed by sample id, handling cases where
#' the saved object is an SCE or a list containing `sce`.
#'
#' @param dir character(1); directory path.
#' @param pattern character(1); regex for files to load.
#' @return named list; each entry has `sce`, `raw`, and `path`.
#' @keywords internal
.load_cohort_objects <- function(dir, pattern = "\\.rds$") {
  .validate_character_scalar(dir, "dir")
  .validate_character_scalar(pattern, "pattern")

  if (!dir.exists(dir)) {
    warning("Directory not found: ", dir, call. = FALSE)
    return(list())
  }

  paths <- list.files(dir, pattern = pattern, full.names = TRUE)
  out <- list()
  if (!length(paths)) return(out)

  for (p in paths) {
    sid <- .cohort_sample_id(p)
    obj <- tryCatch(readRDS(p), error = function(e) {
      warning("Failed to read RDS: ", p, " (", conditionMessage(e), ")", call. = FALSE)
      NULL
    })
    if (is.null(obj)) {
      out[[sid]] <- list(sce = NULL, raw = NULL, path = p)
    } else if (inherits(obj, c("SingleCellExperiment", "SummarizedExperiment"))) {
      out[[sid]] <- list(sce = obj, raw = obj, path = p)
    } else if (is.list(obj) && !is.null(obj$sce)) {
      out[[sid]] <- list(sce = obj$sce, raw = obj, path = p)
    } else {
      out[[sid]] <- list(sce = NULL, raw = obj, path = p)
    }
  }
  out
}

.cohort_report_read_sample_order <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  df <- tryCatch(
    utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(df) || !nrow(df)) return(NULL)
  col <- if ("sample_id" %in% colnames(df)) "sample_id" else colnames(df)[1]
  vec <- as.character(df[[col]])
  vec <- vec[!is.na(vec) & nzchar(vec)]
  if (!length(vec)) return(NULL)
  vec
}

.cohort_report_resolve_sample_order <- function(sample_order, out_dir, sample_ids) {
  sample_ids <- unique(as.character(sample_ids))
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  if (!length(sample_ids)) return(character(0))

  if (is.null(sample_order)) {
    sample_order <- .cohort_report_read_sample_order(file.path(out_dir, "sample_order.tsv"))
    if (is.null(sample_order)) {
      sample_order <- .cohort_report_read_sample_order(
        file.path(dirname(out_dir), "02_cnv", "sample_order.tsv")
      )
    }
  }
  if (is.null(sample_order) || !length(sample_order)) {
    sample_order <- sample_ids
  }
  sample_order <- as.character(sample_order)
  sample_order <- sample_order[!is.na(sample_order) & nzchar(sample_order)]
  sample_order <- unique(sample_order)
  sample_order <- c(sample_order, setdiff(sample_ids, sample_order))
  sample_order
}

.cohort_report_write_table <- function(df, path, overwrite = FALSE, verbose = TRUE) {
  if (is.null(path) || !nzchar(path)) return(path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(path) && !isTRUE(overwrite)) {
    .vmsg(verbose, "Skipping existing file: ", path)
    return(path)
  }
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
  path
}

.cohort_report_write_sample_order <- function(sample_order, path, overwrite = FALSE, verbose = TRUE) {
  if (is.null(sample_order) || !length(sample_order)) return(path)
  df <- data.frame(sample_id = as.character(sample_order), stringsAsFactors = FALSE)
  .cohort_report_write_table(df, path, overwrite = overwrite, verbose = verbose)
}

.cohort_report_save_plot <- function(plot, path, overwrite = FALSE, width = 7, height = 5, dpi = 300, verbose = TRUE) {
  if (is.null(plot) || is.null(path) || !nzchar(path)) return(path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(path) && !isTRUE(overwrite)) {
    .vmsg(verbose, "Skipping existing plot: ", path)
    return(path)
  }
  ggplot2::ggsave(path, plot, width = width, height = height, dpi = dpi)
  path
}

.cohort_report_filter_args <- function(fn, args) {
  if (is.null(args) || !length(args)) return(list())
  keep <- intersect(names(args), names(formals(fn)))
  if (!length(keep)) return(list())
  args[keep]
}

.cohort_report_get_coldata <- function(sce, candidates) {
  cd <- SummarizedExperiment::colData(sce)
  if (is.null(cd)) return(NULL)
  cand <- candidates[candidates %in% colnames(cd)]
  if (!length(cand)) return(NULL)
  as.vector(cd[[cand[1]]])
}

.cohort_report_median_dp <- function(sce) {
  cd <- SummarizedExperiment::colData(sce)
  if (!is.null(cd) && "cell_median_DP" %in% colnames(cd)) {
    v <- suppressWarnings(as.numeric(cd$cell_median_DP))
    v <- v[is.finite(v)]
    if (!length(v)) return(NA_real_)
    return(stats::median(v, na.rm = TRUE))
  }

  dp_assay <- .resolve_assay_name(sce, c("DP", "dp"), error_if_missing = FALSE)
  if (is.null(dp_assay)) return(NA_real_)
  mat <- SummarizedExperiment::assay(sce, dp_assay)
  if (is(mat, "Matrix")) mat <- as.matrix(mat)
  med <- matrixStats::colMedians(mat, na.rm = TRUE)
  med <- med[is.finite(med)]
  if (!length(med)) return(NA_real_)
  stats::median(med, na.rm = TRUE)
}

.cohort_report_percent_missing_ngt <- function(sce) {
  ngt_assay <- .resolve_assay_name(sce, c("NGT", "ngt"), error_if_missing = FALSE)
  if (is.null(ngt_assay)) return(NA_real_)
  mat <- SummarizedExperiment::assay(sce, ngt_assay)
  pct <- mean(mat == 3, na.rm = TRUE)
  if (!is.finite(pct)) return(NA_real_)
  pct * 100
}

.cohort_report_dsb_background <- function(sce) {
  md <- S4Vectors::metadata(sce)$dsb_stats
  if (is.null(md)) return(NULL)
  if (is.numeric(md) && length(md) == ncol(sce)) return(as.numeric(md))

  if (is.list(md)) {
    preferred <- c(
      "background_scores", "background_score", "cell_background",
      "background", "background_mean", "background_means",
      "protein_background", "ambient_background"
    )
    for (nm in preferred) {
      val <- md[[nm]]
      if (is.numeric(val) && length(val) == ncol(sce)) return(as.numeric(val))
    }
    for (nm in names(md)) {
      val <- md[[nm]]
      if (is.numeric(val) && length(val) == ncol(sce) &&
          grepl("background|ambient|noise", nm, ignore.case = TRUE)) {
        return(as.numeric(val))
      }
    }
  }
  NULL
}

.cohort_report_isotype_background <- function(protein_se, assay_name, isotype_marker = "mmIgG") {
  if (is.null(isotype_marker) || !nzchar(isotype_marker)) return(NULL)
  mat <- SummarizedExperiment::assay(protein_se, assay_name)
  rn <- rownames(mat)
  idx <- which(rn == isotype_marker)
  if (!length(idx) && "marker_canonical" %in% colnames(SummarizedExperiment::rowData(protein_se))) {
    idx <- which(SummarizedExperiment::rowData(protein_se)$marker_canonical == isotype_marker)
  }
  if (!length(idx)) return(NULL)
  as.numeric(mat[idx[1], ])
}

.cohort_report_background_bottomk <- function(mat, k = 5L) {
  if (is.null(mat)) return(NULL)
  k <- max(1L, as.integer(k))
  apply(mat, 2, function(v) {
    v <- suppressWarnings(as.numeric(v))
    v <- v[is.finite(v)]
    if (!length(v)) return(NA_real_)
    kk <- min(k, length(v))
    mean(sort(v, partial = kk)[1:kk])
  })
}

.cohort_report_protein_metrics <- function(
  sce,
  protein_assay = c("dsb", "clr", "logcounts", "counts"),
  isotype_marker = "mmIgG",
  background_k = 5L
) {
  out <- list(
    total_counts = NULL,
    background_score = NULL,
    counts_assay = NULL,
    norm_assay = NULL
  )
  alt_name <- .resolve_altExp_name(sce, c("Protein", "protein"), error_if_missing = FALSE)
  if (is.null(alt_name)) return(out)
  prot <- SingleCellExperiment::altExp(sce, alt_name)
  if (is.null(prot)) return(out)

  counts_assay <- .resolve_assay_name(prot, c("counts", "logcounts"), error_if_missing = FALSE)
  if (is.null(counts_assay)) {
    counts_assay <- .resolve_assay_name(prot, protein_assay, error_if_missing = FALSE)
  }
  out$counts_assay <- counts_assay

  if ("protein_libsize" %in% colnames(SummarizedExperiment::colData(sce))) {
    total <- suppressWarnings(as.numeric(SummarizedExperiment::colData(sce)$protein_libsize))
    total[!is.finite(total)] <- NA_real_
    out$total_counts <- total
  } else if (!is.null(counts_assay)) {
    mat_counts <- SummarizedExperiment::assay(prot, counts_assay)
    if (is(mat_counts, "Matrix")) {
      total <- Matrix::colSums(mat_counts)
    } else {
      total <- colSums(mat_counts)
    }
    total <- suppressWarnings(as.numeric(total))
    total[!is.finite(total)] <- NA_real_
    out$total_counts <- total
  }

  bg <- .cohort_report_dsb_background(sce)
  norm_assay <- .resolve_assay_name(prot, protein_assay, error_if_missing = FALSE)
  if (is.null(norm_assay) && !is.null(counts_assay)) norm_assay <- counts_assay
  out$norm_assay <- norm_assay

  if (is.null(bg) && !is.null(norm_assay)) {
    norm_mat <- SummarizedExperiment::assay(prot, norm_assay)
    bg <- .cohort_report_isotype_background(prot, norm_assay, isotype_marker)
    if (is.null(bg)) bg <- .cohort_report_background_bottomk(norm_mat, background_k)
  }

  if (!is.null(bg)) {
    bg <- suppressWarnings(as.numeric(bg))
    bg[!is.finite(bg)] <- NA_real_
  }
  out$background_score <- bg
  out
}

.cohort_report_tile_heatmap <- function(mat, row_order = NULL, col_order = NULL, fill_label = NULL) {
  if (is.null(row_order)) row_order <- rownames(mat)
  if (is.null(col_order)) col_order <- colnames(mat)
  df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  colnames(df) <- c("row", "col", "value")
  df$row <- factor(df$row, levels = row_order)
  df$col <- factor(df$col, levels = col_order)
  ggplot2::ggplot(df, ggplot2::aes(x = col, y = row, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank()
    ) +
    ggplot2::labs(fill = fill_label)
}

.cohort_report_hclust_order <- function(dist_mat) {
  if (is.null(dist_mat)) return(NULL)
  hc <- tryCatch(stats::hclust(stats::as.dist(dist_mat)), error = function(e) NULL)
  if (is.null(hc)) return(NULL)
  hc$order
}

.cohort_report_bray_curtis <- function(mat) {
  if (is.null(mat)) return(NULL)
  samples <- colnames(mat)
  n <- length(samples)
  if (n < 1) return(NULL)
  out <- matrix(0, nrow = n, ncol = n, dimnames = list(samples, samples))
  for (i in seq_len(n)) {
    xi <- mat[, i]
    for (j in i:n) {
      yj <- mat[, j]
      denom <- sum(xi + yj, na.rm = TRUE)
      num <- sum(abs(xi - yj), na.rm = TRUE)
      d <- if (!is.finite(denom) || denom == 0) NA_real_ else num / denom
      out[i, j] <- d
      out[j, i] <- d
    }
  }
  out
}

.cohort_report_variant_event_label <- function(df) {
  if (is.null(df) || !is.data.frame(df)) return(rep(NA_character_, 0))
  if ("mutation_label" %in% colnames(df)) {
    lbl <- as.character(df$mutation_label)
    lbl[lbl == ""] <- NA_character_
  } else {
    lbl <- rep(NA_character_, nrow(df))
  }
  if (all(is.na(lbl))) {
    gene <- NULL
    aa <- NULL
    if ("Gene.refGene" %in% colnames(df)) gene <- df$Gene.refGene
    if (is.null(gene) && "gene_name" %in% colnames(df)) gene <- df$gene_name
    if ("aa_short" %in% colnames(df)) aa <- df$aa_short
    if (is.null(aa) && "AAChange.refGene" %in% colnames(df)) aa <- df$AAChange.refGene
    if (is.null(aa) && "aa_change" %in% colnames(df)) aa <- df$aa_change
    if (!is.null(gene) && !is.null(aa)) {
      lbl <- paste0(gene, ":", aa)
    }
  }
  if (all(is.na(lbl)) && "ID.hg38" %in% colnames(df)) {
    lbl <- as.character(df$ID.hg38)
  }
  if (all(is.na(lbl)) && !is.null(rownames(df))) {
    lbl <- rownames(df)
  }
  lbl
}

.cohort_report_combine_fisher <- function(pvals) {
  pvals <- pvals[is.finite(pvals) & !is.na(pvals)]
  if (!length(pvals)) return(NA_real_)
  pvals[pvals <= 0] <- .Machine$double.xmin
  stat <- -2 * sum(log(pvals))
  stats::pchisq(stat, df = 2 * length(pvals), lower.tail = FALSE)
}

## ===========================
## Cohort QC report
## ===========================
#' @title Cohort QC report
#'
#' @description
#'
#' Summarize QC metrics, protein metrics, and tumor/reference composition for a cohort.
#'
#' @param import_dir character(1); directory with raw SCE `.rds` files.
#' @param qc_dir character(1); directory with QC-filtered SCE `.rds` files.
#' @param celltypes_dir character(1); directory with cell type SCE `.rds` files
#'   (as written by `cohort_assign_cell_types()`).
#' @param out_dir character(1); output directory.
#' @param plot_dir character(1) or NULL; directory for plots.
#' @param sample_order character vector or NULL; if NULL, load from `sample_order.tsv` in `out_dir`.
#' @param isotype_marker character(1); marker name to use for protein background.
#' @param background_k integer(1); bottom-k size for background fallback.
#' @param overwrite logical(1); whether to overwrite outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with output paths and summary table.
#' @examples
#' res_dir <- tempfile("results_")
#' for (d in c("01_import", "02_qc", "02_cell_types")) {
#'     dir.create(file.path(res_dir, d), recursive = TRUE, showWarnings = FALSE)
#'     invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'               file.path(res_dir, d, "TAP-0000.rds")))
#' }
#' rep <- cohort_qc_report(import_dir = file.path(res_dir, "01_import"),
#'                         qc_dir = file.path(res_dir, "02_qc"),
#'                         celltypes_dir = file.path(res_dir, "02_cell_types"),
#'                         out_dir = file.path(res_dir, "cohort_report", "01_qc"),
#'                         verbose = FALSE)
#' names(rep)
#' @export
cohort_qc_report <- function(
  import_dir = file.path(.default_results_dir(), "01_import"),
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  celltypes_dir = file.path(.default_results_dir(), "02_cell_types"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "01_qc"),
  plot_dir = file.path(out_dir, "qc"),
  sample_order = NULL,
  isotype_marker = "mmIgG",
  background_k = 5L,
  overwrite = FALSE,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "matrixStats", "ggplot2", "dplyr", "tidyr"))
  .validate_character_scalar(import_dir, "import_dir")
  .validate_character_scalar(qc_dir, "qc_dir")
  .validate_character_scalar(celltypes_dir, "celltypes_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(plot_dir, "plot_dir")
  .validate_character_vec(sample_order, "sample_order", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  out_dir <- .ensure_out_dir(out_dir)
  if (!is.null(plot_dir)) plot_dir <- .ensure_out_dir(plot_dir)

  import_objs <- .load_cohort_objects(import_dir)
  qc_objs <- .load_cohort_objects(qc_dir)
  celltype_objs <- .load_cohort_objects(celltypes_dir)

  sample_ids <- unique(c(names(import_objs), names(qc_objs), names(celltype_objs)))
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  sample_order <- .cohort_report_resolve_sample_order(sample_order, out_dir, sample_ids)

  summary_rows <- list()
  protein_cells <- list()
  tumor_ref_rows <- list()

  for (sid in sample_ids) {
    raw_obj <- import_objs[[sid]]$sce %||% NULL
    qc_obj <- qc_objs[[sid]]$sce %||% NULL
    ct_obj <- celltype_objs[[sid]]$sce %||% NULL

    n_raw <- if (!is.null(raw_obj)) ncol(raw_obj) else NA_integer_
    n_post <- if (!is.null(qc_obj)) ncol(qc_obj) else NA_integer_
    pct_pass <- if (is.finite(n_raw) && is.finite(n_post) && n_raw > 0) {
      100 * n_post / n_raw
    } else {
      NA_real_
    }

    median_dp <- if (!is.null(qc_obj)) .cohort_report_median_dp(qc_obj) else NA_real_
    pct_missing <- if (!is.null(qc_obj)) .cohort_report_percent_missing_ngt(qc_obj) else NA_real_

    prot_sce <- ct_obj %||% qc_obj
    prot_metrics <- if (!is.null(prot_sce)) {
      .cohort_report_protein_metrics(prot_sce, isotype_marker = isotype_marker, background_k = background_k)
    } else {
      list(total_counts = NULL, background_score = NULL)
    }
    total_counts <- prot_metrics$total_counts
    bg_scores <- prot_metrics$background_score

    median_prot_counts <- if (!is.null(total_counts)) stats::median(total_counts, na.rm = TRUE) else NA_real_
    median_bg <- if (!is.null(bg_scores)) stats::median(bg_scores, na.rm = TRUE) else NA_real_

    if (!is.null(total_counts) && !is.null(bg_scores)) {
      df_cells <- data.frame(
        sample_id = sid,
        protein_total_counts = as.numeric(total_counts),
        protein_background_score = as.numeric(bg_scores),
        stringsAsFactors = FALSE
      )
      protein_cells[[sid]] <- df_cells
    }

    n_tumor <- n_reference <- n_ambiguous <- NA_integer_
    seed_method <- NA_character_
    if (!is.null(ct_obj)) {
      lbl <- SummarizedExperiment::colData(ct_obj)$cell_classification
      if (!is.null(lbl)) {
        lbl <- as.character(lbl)
        n_tumor <- sum(lbl == "tumor", na.rm = TRUE)
        n_reference <- sum(lbl == "reference", na.rm = TRUE)
        n_ambiguous <- sum(lbl == "ambiguous", na.rm = TRUE)
        tumor_ref_rows[[sid]] <- data.frame(
          sample_id = sid,
          cell_classification = factor(c("tumor", "reference", "ambiguous"),
                                       levels = c("tumor", "reference", "ambiguous")),
          n_cells = c(n_tumor, n_reference, n_ambiguous),
          stringsAsFactors = FALSE
        )
      }
      seed_method <- S4Vectors::metadata(ct_obj)$cell_classification_seed_method %||% NA_character_
    }

    summary_rows[[sid]] <- data.frame(
      sample_id = sid,
      n_raw = n_raw,
      n_post_qc = n_post,
      pct_pass = pct_pass,
      median_dp = median_dp,
      pct_missing = pct_missing,
      median_protein_counts = median_prot_counts,
      median_background_score = median_bg,
      n_tumor = n_tumor,
      n_reference = n_reference,
      n_ambiguous = n_ambiguous,
      seed_method = seed_method,
      stringsAsFactors = FALSE
    )
  }

  summary_df <- if (length(summary_rows)) do.call(rbind, summary_rows) else {
    data.frame(
      sample_id = character(0),
      n_raw = integer(0),
      n_post_qc = integer(0),
      pct_pass = numeric(0),
      median_dp = numeric(0),
      pct_missing = numeric(0),
      median_protein_counts = numeric(0),
      median_background_score = numeric(0),
      n_tumor = integer(0),
      n_reference = integer(0),
      n_ambiguous = integer(0),
      seed_method = character(0),
      stringsAsFactors = FALSE
    )
  }

  summary_path <- file.path(out_dir, "qc_sample_summary.tsv")
  .cohort_report_write_table(summary_df, summary_path, overwrite = overwrite, verbose = verbose)

  summary_long <- data.frame()
  if (nrow(summary_df)) {
    summary_long <- data.frame(
      sample_id = rep(summary_df$sample_id, times = 5),
      metric = factor(rep(c("pct_pass", "median_dp", "pct_missing", "median_protein_counts", "median_background_score"),
                          each = nrow(summary_df))),
      value = c(summary_df$pct_pass, summary_df$median_dp, summary_df$pct_missing,
                summary_df$median_protein_counts, summary_df$median_background_score),
      stringsAsFactors = FALSE
    )
  }

  qc_summary_plot <- NULL
  if (nrow(summary_long)) {
    summary_long$sample_id <- factor(summary_long$sample_id, levels = sample_order)
    qc_summary_plot <- ggplot2::ggplot(summary_long, ggplot2::aes(x = sample_id, y = value)) +
      ggplot2::geom_point(size = 2, alpha = 0.8) +
      ggplot2::facet_wrap(~ metric, scales = "free_y") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid = ggplot2::element_blank()
      ) +
      ggplot2::labs(x = "Sample", y = NULL)
  }
  qc_summary_plot_path <- file.path(plot_dir, "qc_summary_facets.png")
  .cohort_report_save_plot(qc_summary_plot, qc_summary_plot_path, overwrite = overwrite, width = 10, height = 6, verbose = verbose)

  protein_hex_plot <- NULL
  if (!length(protein_cells)) {
    warning("Protein metrics missing; skipping protein_hexbin.png.", call. = FALSE)
  } else if (!requireNamespace("hexbin", quietly = TRUE)) {
    warning("hexbin not installed; skipping protein_hexbin.png.", call. = FALSE)
  } else if (length(protein_cells)) {
    prot_df <- do.call(rbind, protein_cells)
    if (nrow(prot_df)) {
      prot_df$sample_id <- factor(prot_df$sample_id, levels = sample_order)
      protein_hex_plot <- ggplot2::ggplot(
        prot_df,
        ggplot2::aes(x = protein_total_counts, y = protein_background_score)
      ) +
        ggplot2::geom_hex() +
        ggplot2::facet_wrap(~ sample_id, scales = "free") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(panel.grid = ggplot2::element_blank()) +
        ggplot2::labs(x = "Protein total counts", y = "Protein background score")
    }
  }
  protein_hex_path <- file.path(plot_dir, "protein_hexbin.png")
  .cohort_report_save_plot(protein_hex_plot, protein_hex_path, overwrite = overwrite, width = 10, height = 7, verbose = verbose)

  tumor_ref_plot <- NULL
  if (length(tumor_ref_rows)) {
    tumor_df <- do.call(rbind, tumor_ref_rows)
    if (nrow(tumor_df)) {
      tumor_df$sample_id <- factor(tumor_df$sample_id, levels = sample_order)
      tumor_ref_plot <- ggplot2::ggplot(
        tumor_df,
        ggplot2::aes(x = sample_id, y = n_cells, fill = cell_classification)
      ) +
        ggplot2::geom_col() +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                       panel.grid = ggplot2::element_blank()) +
        ggplot2::labs(x = "Sample", y = "Cells", fill = "Cell type")

      seed_df <- summary_df[, c("sample_id", "seed_method"), drop = FALSE]
      totals <- aggregate(n_cells ~ sample_id, data = tumor_df, FUN = sum)
      seed_df <- merge(seed_df, totals, by = "sample_id", all.x = TRUE)
      seed_df$sample_id <- factor(seed_df$sample_id, levels = sample_order)
      seed_df$label <- seed_df$seed_method
      tumor_ref_plot <- tumor_ref_plot +
        ggplot2::geom_text(
          data = seed_df,
          ggplot2::aes(x = sample_id, y = n_cells, label = label),
          inherit.aes = FALSE,
          vjust = -0.3,
          size = 3
        )
    }
  }
  tumor_ref_path <- file.path(plot_dir, "tumor_reference_stacked.png")
  .cohort_report_save_plot(tumor_ref_plot, tumor_ref_path, overwrite = overwrite, width = 9, height = 5, verbose = verbose)

  list(
    qc_sample_summary = summary_df,
    qc_sample_summary_path = summary_path,
    qc_summary_plot = qc_summary_plot_path,
    protein_hexbin_plot = protein_hex_path,
    tumor_reference_plot = tumor_ref_path
  )
}

## ===========================
## CNV report
## ===========================
#' @title Cohort CNV report
#'
#' @description
#'
#' Summarize CNV burden and CNV similarity across samples.
#'
#' @param cnv_dir character(1); directory with CNV `.rds` files (as written by
#'   `cohort_cnv()`).
#' @param out_dir character(1); output directory.
#' @param sample_order character vector or NULL; if NULL, use CNV clustering order.
#' @param overwrite logical(1); whether to overwrite outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with tables, plots, and sample order.
#' @examples
#' base <- tempfile("cellsync_")
#' cnv_dir <- file.path(base, "03_cnv")
#' dir.create(cnv_dir, recursive = TRUE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(cnv_dir, "TAP-0000.cnv.rds")))
#' rep <- cohort_cnv_report(cnv_dir = cnv_dir,
#'                          out_dir = file.path(base, "cohort_report", "02_cnv"),
#'                          verbose = FALSE)
#' names(rep)
#' @export
cohort_cnv_report <- function(
  cnv_dir = file.path(.default_results_dir(), "03_cnv"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "02_cnv"),
  sample_order = NULL,
  overwrite = FALSE,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "matrixStats", "ggplot2"))
  .validate_character_scalar(cnv_dir, "cnv_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_vec(sample_order, "sample_order", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  out_dir <- .ensure_out_dir(out_dir)

  burden_rows <- list()
  arm_vectors <- list()

  paths <- list.files(cnv_dir, pattern = "\\.rds$", full.names = TRUE)
  sample_ids <- character(0)

  for (p in paths) {
    sid <- .cohort_sample_id(p)
    if (is.null(sid) || !nzchar(sid)) sid <- basename(p)
    sample_ids <- c(sample_ids, sid)

    obj <- tryCatch(readRDS(p), error = function(e) {
      warning("Failed to read RDS: ", p, " (", conditionMessage(e), ")", call. = FALSE)
      NULL
    })
    sce <- NULL
    if (inherits(obj, c("SingleCellExperiment", "SummarizedExperiment"))) {
      sce <- obj
    } else if (is.list(obj) && !is.null(obj$sce)) {
      sce <- obj$sce
    }
    if (is.null(sce)) {
      burden_rows[[sid]] <- data.frame(
        sample_id = sid,
        median_burden_tumor = NA_real_,
        n_tumor_cells_used = NA_integer_,
        stringsAsFactors = FALSE
      )
      next
    }

    cnv_alt_name <- .resolve_altExp_name(sce, c("CNV", "cnv"), error_if_missing = FALSE)
    cnv_alt <- if (!is.null(cnv_alt_name)) SingleCellExperiment::altExp(sce, cnv_alt_name) else NULL
    if (is.null(cnv_alt)) {
      warning("CNV altExp missing for sample ", sid, "; skipping burden.", call. = FALSE)
    }

    tumor_idx <- SummarizedExperiment::colData(sce)$cell_classification == "tumor"
    if (is.null(tumor_idx) || !any(tumor_idx, na.rm = TRUE)) {
      warning("No tumor cells for sample ", sid, "; skipping CNV burden.", call. = FALSE)
      tumor_idx <- rep(FALSE, ncol(sce))
    }

    median_burden <- NA_real_
    n_tumor <- sum(tumor_idx, na.rm = TRUE)
    if (!is.null(cnv_alt) && n_tumor > 0) {
      lr_assay <- .resolve_assay_name(cnv_alt, "log2ratio", error_if_missing = FALSE)
      if (!is.null(lr_assay)) {
        mat <- SummarizedExperiment::assay(cnv_alt, lr_assay)
      } else {
        cn_assay <- .resolve_assay_name(cnv_alt, "copy_number", error_if_missing = FALSE)
        if (!is.null(cn_assay)) {
          mat <- SummarizedExperiment::assay(cnv_alt, cn_assay)
          mat <- log2(pmax(mat, 1e-3) / 2)
        } else {
          mat <- NULL
        }
      }
      if (!is.null(mat)) {
        mat <- mat[, tumor_idx, drop = FALSE]
        if (is(mat, "Matrix")) {
          burdens <- Matrix::colMeans(abs(mat) > 0.2, na.rm = TRUE)
        } else {
          burdens <- colMeans(abs(mat) > 0.2, na.rm = TRUE)
        }
        median_burden <- stats::median(burdens, na.rm = TRUE)
      }
    }

    burden_rows[[sid]] <- data.frame(
      sample_id = sid,
      median_burden_tumor = median_burden,
      n_tumor_cells_used = n_tumor,
      stringsAsFactors = FALSE
    )

    cnv_arm_name <- .resolve_altExp_name(sce, c("CNV_arm", "cnv_arm"), error_if_missing = FALSE)
    if (!is.null(cnv_arm_name)) {
      cnv_arm <- SingleCellExperiment::altExp(sce, cnv_arm_name)
      cn_assay <- .resolve_assay_name(cnv_arm, "copy_number", error_if_missing = FALSE)
      if (is.null(cn_assay)) cn_assay <- SummarizedExperiment::assayNames(cnv_arm)[1]
      if (!is.null(cn_assay)) {
        mat_arm <- SummarizedExperiment::assay(cnv_arm, cn_assay)
        vec <- rowMeans(mat_arm[, tumor_idx, drop = FALSE], na.rm = TRUE)
        names(vec) <- rownames(mat_arm)
        arm_vectors[[sid]] <- vec
      }
    }

    if (is.null(arm_vectors[[sid]]) && !is.null(cnv_alt)) {
      cn_assay <- .resolve_assay_name(cnv_alt, "copy_number", error_if_missing = FALSE)
      if (is.null(cn_assay)) cn_assay <- SummarizedExperiment::assayNames(cnv_alt)[1]
      if (!is.null(cn_assay)) {
        mat_alt <- SummarizedExperiment::assay(cnv_alt, cn_assay)
        vec <- rowMeans(mat_alt[, tumor_idx, drop = FALSE], na.rm = TRUE)
        names(vec) <- rownames(mat_alt)
        arm_vectors[[sid]] <- vec
      }
    }

    rm_names <- c("obj", "sce", "cnv_alt", "cnv_arm", "mat", "mat_arm", "mat_alt", "vec")
    rm_list <- intersect(rm_names, ls(envir = environment(), all.names = TRUE))
    if (length(rm_list)) rm(list = rm_list, envir = environment())
    gc(verbose = FALSE)
  }

  sample_ids <- unique(sample_ids)

  burden_df <- if (length(burden_rows)) do.call(rbind, burden_rows) else {
    data.frame(sample_id = character(0), median_burden_tumor = numeric(0), n_tumor_cells_used = integer(0))
  }
  burden_path <- file.path(out_dir, "cnv_burden.tsv")
  .cohort_report_write_table(burden_df, burden_path, overwrite = overwrite, verbose = verbose)

  sample_ids <- burden_df$sample_id

  similarity_mat <- matrix(NA_real_, nrow = length(sample_ids), ncol = length(sample_ids),
                            dimnames = list(sample_ids, sample_ids))
  if (length(arm_vectors)) {
    arms <- unique(unlist(lapply(arm_vectors, names)))
    arm_mat <- matrix(NA_real_, nrow = length(arms), ncol = length(sample_ids),
                      dimnames = list(arms, sample_ids))
    for (sid in names(arm_vectors)) {
      vec <- arm_vectors[[sid]]
      arm_mat[names(vec), sid] <- vec
    }
    cor_mat <- stats::cor(arm_mat, use = "pairwise.complete.obs")
    cor_mat[is.na(cor_mat)] <- 0
    diag(cor_mat) <- 1
    similarity_mat <- cor_mat
  }

  sample_order_auto <- sample_ids
  if (length(sample_ids) > 1) {
    dist_mat <- 1 - similarity_mat
    dist_mat[is.na(dist_mat)] <- 1
    hc_order <- .cohort_report_hclust_order(dist_mat)
    if (!is.null(hc_order) && length(hc_order) == length(sample_ids)) {
      sample_order_auto <- sample_ids[hc_order]
    }
  }

  if (is.null(sample_order) || !length(sample_order)) {
    sample_order <- sample_order_auto
  } else {
    sample_order <- .cohort_report_resolve_sample_order(sample_order, out_dir, sample_ids)
  }

  sample_order_path <- file.path(out_dir, "sample_order.tsv")
  .cohort_report_write_sample_order(sample_order, sample_order_path, overwrite = overwrite, verbose = verbose)

  similarity_path <- file.path(out_dir, "cnv_similarity_matrix.tsv")
  sim_df <- data.frame(sample_id = rownames(similarity_mat), similarity_mat, check.names = FALSE)
  .cohort_report_write_table(sim_df, similarity_path, overwrite = overwrite, verbose = verbose)

  burden_plot <- NULL
  if (nrow(burden_df)) {
    burden_df$sample_id <- factor(burden_df$sample_id, levels = sample_order)
    burden_plot <- ggplot2::ggplot(burden_df, ggplot2::aes(x = sample_id, y = median_burden_tumor)) +
      ggplot2::geom_point(size = 2) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     panel.grid = ggplot2::element_blank()) +
      ggplot2::labs(x = "Sample", y = "Median CNV burden (tumor)")
  }
  burden_plot_path <- file.path(out_dir, "cnv_burden_dot.png")
  .cohort_report_save_plot(burden_plot, burden_plot_path, overwrite = overwrite, width = 8, height = 4, verbose = verbose)

  sim_plot <- NULL
  if (length(similarity_mat)) {
    sim_plot <- .cohort_report_tile_heatmap(similarity_mat, row_order = sample_order, col_order = sample_order,
                                            fill_label = "Correlation") +
      ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0)
  }
  sim_plot_path <- file.path(out_dir, "cnv_similarity_heatmap.png")
  .cohort_report_save_plot(sim_plot, sim_plot_path, overwrite = overwrite, width = 7, height = 6, verbose = verbose)

  list(
    cnv_burden = burden_df,
    cnv_burden_path = burden_path,
    cnv_similarity_matrix = similarity_mat,
    cnv_similarity_path = similarity_path,
    sample_order = sample_order,
    sample_order_path = sample_order_path,
    cnv_burden_plot = burden_plot_path,
    cnv_similarity_plot = sim_plot_path
  )
}

## ===========================
## Genotype-protein association report
## ===========================
#' @title Cohort genotype-protein association report
#'
#' @description
#'
#' Compute variant/clone associations with protein markers across a cohort.
#'
#' @param somatic_dir character(1); directory with somatic `.rds` files (list with
#'   `sce` and `plot.df`, as written by `cohort_somatic()`).
#' @param clones_dir character(1) or NULL; directory with clone `.rds` files.
#' @param out_dir character(1); output directory.
#' @param protein_assay character(1); protein assay to use (default "dsb").
#' @param event_mode character(1); "variant", "clone", or "both".
#' @param top_n_per_sample integer(1); top variants per sample to seed events.
#' @param top_k_events integer(1); max events to keep across cohort.
#' @param n_min_per_group integer(1); minimum cells per group.
#' @param sample_order character vector or NULL; if NULL, load from `sample_order.tsv` in `out_dir`.
#' @param overwrite logical(1); whether to overwrite outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with association table and plot paths.
#' @examples
#' res_dir <- tempfile("results_")
#' dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
#' cohort_somatic(cnv_dir = file.path(res_dir, "03_cnv"),
#'                out_dir = file.path(res_dir, "04_somatic"), verbose = FALSE)
#' rep <- cohort_genotype_protein_report(
#'     somatic_dir = file.path(res_dir, "04_somatic"),
#'     out_dir = file.path(res_dir, "cohort_report", "03_geno_protein"),
#'     verbose = FALSE)
#' names(rep)
#' @export
cohort_genotype_protein_report <- function(
  somatic_dir = file.path(.default_results_dir(), "04_somatic"),
  clones_dir = NULL,
  out_dir = file.path(.default_results_dir(), "cohort_report", "03_geno_protein"),
  protein_assay = "dsb",
  event_mode = NULL,
  top_n_per_sample = 10L,
  top_k_events = 20L,
  n_min_per_group = 10L,
  sample_order = NULL,
  overwrite = FALSE,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "matrixStats", "ggplot2", "dplyr", "tidyr"))
  .validate_character_scalar(somatic_dir, "somatic_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_vec(sample_order, "sample_order", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  out_dir <- .ensure_out_dir(out_dir)

  somatic_objs <- .load_cohort_objects(somatic_dir)
  clones_objs <- if (!is.null(clones_dir)) .load_cohort_objects(clones_dir) else list()

  sample_ids <- unique(c(names(somatic_objs), names(clones_objs)))
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  sample_order <- .cohort_report_resolve_sample_order(sample_order, out_dir, sample_ids)

  if (is.null(event_mode) || !length(event_mode)) {
    event_mode <- if (length(clones_objs)) "both" else "variant"
  }
  event_mode <- match.arg(event_mode, c("variant", "clone", "both"))

  event_definitions <- list()

  if (event_mode %in% c("variant", "both")) {
    variant_events <- list()
    for (sid in names(somatic_objs)) {
      raw <- somatic_objs[[sid]]$raw
      plot_df <- NULL
      if (is.list(raw) && !is.data.frame(raw) && !is.null(raw$plot.df)) plot_df <- raw$plot.df
      if (is.null(plot_df) && is.list(raw) && !is.null(raw$plot_df)) plot_df <- raw$plot_df
      if (is.null(plot_df) && is.data.frame(raw)) plot_df <- raw
      if (!is.data.frame(plot_df) || !nrow(plot_df)) next

      df <- as.data.frame(plot_df)
      som_flag <- rep(TRUE, nrow(df))
      if ("SomaticCall" %in% colnames(df)) som_flag <- df$SomaticCall
      if ("Type" %in% colnames(df)) som_flag <- som_flag & tolower(as.character(df$Type)) == "somatic"
      df <- df[som_flag %in% TRUE, , drop = FALSE]
      if (!nrow(df)) next

      if ("Sample" %in% colnames(df)) {
        df <- df[df$Sample == sid, , drop = FALSE]
      }

      scores <- NULL
      if ("malignant_proportion" %in% colnames(df)) scores <- df$malignant_proportion
      if (is.null(scores) && "LFC" %in% colnames(df)) scores <- df$LFC
      if (is.null(scores) && "prop_ratio" %in% colnames(df)) scores <- df$prop_ratio
      if (is.null(scores)) scores <- seq_len(nrow(df))
      ord <- order(scores, decreasing = TRUE, na.last = NA)
      if (!length(ord)) next
      df <- df[ord, , drop = FALSE]
      if (nrow(df) > top_n_per_sample) df <- df[seq_len(top_n_per_sample), , drop = FALSE]

      event_label <- .cohort_report_variant_event_label(df)
      if (length(event_label) != nrow(df)) next
      df$event_label <- event_label
      df$sample_id <- sid
      df$variant_row <- rownames(df)
      df <- df[!is.na(df$event_label) & nzchar(df$event_label), , drop = FALSE]
      if (!nrow(df)) next
      variant_events[[sid]] <- df
    }

    if (length(variant_events)) {
      all_events <- do.call(rbind, lapply(variant_events, function(x) {
        data.frame(sample_id = x$sample_id,
                   event = x$event_label,
                   variant_row = x$variant_row,
                   stringsAsFactors = FALSE)
      }))
      freq <- sort(table(all_events$event), decreasing = TRUE)
      if (length(freq) > top_k_events) {
        keep_events <- names(freq)[seq_len(top_k_events)]
        all_events <- all_events[all_events$event %in% keep_events, , drop = FALSE]
      }
      event_definitions$variant <- all_events
    }
  }

  if (event_mode %in% c("clone", "both") && length(clones_objs)) {
    clone_events <- list()
    for (sid in names(clones_objs)) {
      sce <- clones_objs[[sid]]$sce %||% NULL
      if (is.null(sce)) next
      clone_vec <- .cohort_report_get_coldata(sce, c("clone_id", "clone", "CloneID", "cloneID"))
      if (is.null(clone_vec)) next
      clone_vec <- as.character(clone_vec)
      clone_vec[clone_vec == ""] <- NA_character_
      tumor_idx <- SummarizedExperiment::colData(sce)$cell_classification == "tumor"
      if (is.null(tumor_idx) || !any(tumor_idx, na.rm = TRUE)) {
        tumor_idx <- rep(TRUE, length(clone_vec))
      }
      clone_vec <- clone_vec[tumor_idx]
      clone_vec <- clone_vec[!is.na(clone_vec)]
      if (!length(clone_vec)) next
      tbl <- sort(table(clone_vec), decreasing = TRUE)
      if (length(tbl) > top_n_per_sample) {
        tbl <- tbl[seq_len(top_n_per_sample)]
      }
      df <- data.frame(
        sample_id = sid,
        event = names(tbl),
        stringsAsFactors = FALSE
      )
      clone_events[[sid]] <- df
    }

    if (length(clone_events)) {
      all_clones <- do.call(rbind, clone_events)
      freq <- sort(table(all_clones$event), decreasing = TRUE)
      if (length(freq) > top_k_events) {
        keep_events <- names(freq)[seq_len(top_k_events)]
        all_clones <- all_clones[all_clones$event %in% keep_events, , drop = FALSE]
      }
      event_definitions$clone <- all_clones
    }
  }

  assoc_rows <- list()
  violin_rows <- list()
  for (event_type in names(event_definitions)) {
    events_df <- event_definitions[[event_type]]
    if (is.null(events_df) || !nrow(events_df)) next
    events <- unique(as.character(events_df$event))

    for (sid in sample_ids) {
      sce <- NULL
      if (event_type == "variant") {
        sce <- somatic_objs[[sid]]$sce %||% NULL
        map_df <- events_df[events_df$sample_id == sid, , drop = FALSE]
      } else {
        sce <- clones_objs[[sid]]$sce %||% NULL
        map_df <- events_df[events_df$sample_id == sid, , drop = FALSE]
      }
      if (is.null(sce) || !nrow(map_df)) next

      tumor_idx <- SummarizedExperiment::colData(sce)$cell_classification == "tumor"
      if (is.null(tumor_idx) || !any(tumor_idx, na.rm = TRUE)) {
        tumor_idx <- rep(TRUE, ncol(sce))
      }

      alt_name <- .resolve_altExp_name(sce, c("Protein", "protein"), error_if_missing = FALSE)
      if (is.null(alt_name)) next
      prot <- SingleCellExperiment::altExp(sce, alt_name)
      assay_name <- .resolve_assay_name(prot, protein_assay, error_if_missing = FALSE)
      if (is.null(assay_name)) assay_name <- SummarizedExperiment::assayNames(prot)[1]
      if (is.null(assay_name)) next
      expr <- SummarizedExperiment::assay(prot, assay_name)
      if (is.null(expr)) next

      if (is(expr, "Matrix")) expr <- as.matrix(expr)
      marker_names <- rownames(expr)

      for (ev in unique(map_df$event)) {
        if (event_type == "variant") {
          row_id <- map_df$variant_row[map_df$event == ev]
          row_id <- row_id[!is.na(row_id) & nzchar(row_id)]
          if (!length(row_id)) next
          ngt_assay <- .resolve_assay_name(sce, c("NGT", "ngt"), error_if_missing = FALSE)
          if (is.null(ngt_assay)) next
          ngt <- SummarizedExperiment::assay(sce, ngt_assay)
          idx_row <- match(row_id[1], rownames(ngt))
          if (is.na(idx_row)) next
          v <- ngt[idx_row, ]
          mut <- v > 0 & v != 3
          missing <- is.na(v) | v == 3
          mut[missing] <- NA
        } else {
          clone_vec <- .cohort_report_get_coldata(sce, c("clone_id", "clone", "CloneID", "cloneID"))
          if (is.null(clone_vec)) next
          clone_vec <- as.character(clone_vec)
          mut <- clone_vec == ev
        }

        group1 <- which(mut %in% TRUE & tumor_idx)
        group0 <- which(mut %in% FALSE & tumor_idx)
        if (length(group1) < n_min_per_group || length(group0) < n_min_per_group) next

        med1 <- matrixStats::rowMedians(expr[, group1, drop = FALSE], na.rm = TRUE)
        med0 <- matrixStats::rowMedians(expr[, group0, drop = FALSE], na.rm = TRUE)
        effect <- med1 - med0
        pvals <- apply(expr, 1, function(x) {
          tryCatch(stats::wilcox.test(x[group1], x[group0])$p.value, error = function(e) NA_real_)
        })

        assoc_rows[[paste(sid, event_type, ev, sep = "_")]] <- data.frame(
          sample_id = sid,
          event_type = event_type,
          event = ev,
          marker = marker_names,
          effect = effect,
          p = pvals,
          n_group1 = length(group1),
          n_group0 = length(group0),
          stringsAsFactors = FALSE
        )

        violin_rows[[paste(sid, event_type, ev, sep = "_")]] <- list(
          sample_id = sid,
          event_type = event_type,
          event = ev,
          marker_names = marker_names,
          expr = expr,
          group1 = group1,
          group0 = group0
        )
      }
    }
  }

  assoc_df <- if (length(assoc_rows)) do.call(rbind, assoc_rows) else {
    data.frame(
      sample_id = character(0), event_type = character(0), event = character(0),
      marker = character(0), effect = numeric(0), p = numeric(0),
      n_group1 = integer(0), n_group0 = integer(0),
      stringsAsFactors = FALSE
    )
  }

  combined <- list()
  if (nrow(assoc_df)) {
    for (event_type in unique(assoc_df$event_type)) {
      df_type <- assoc_df[assoc_df$event_type == event_type, , drop = FALSE]
      for (ev in unique(df_type$event)) {
        df_ev <- df_type[df_type$event == ev, , drop = FALSE]
        for (marker in unique(df_ev$marker)) {
          df_m <- df_ev[df_ev$marker == marker, , drop = FALSE]
          p_comb <- .cohort_report_combine_fisher(df_m$p)
          weights <- df_m$n_group1
          weights[!is.finite(weights)] <- 0
          eff <- if (sum(weights) > 0) {
            sum(df_m$effect * weights, na.rm = TRUE) / sum(weights)
          } else {
            NA_real_
          }
          combined[[paste(event_type, ev, marker, sep = "_")]] <- data.frame(
            event_type = event_type,
            event = ev,
            marker = marker,
            effect = eff,
            p = p_comb,
            n_samples_supporting = length(unique(df_m$sample_id)),
            n_cells_total = sum(df_m$n_group1 + df_m$n_group0, na.rm = TRUE),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  combined_df <- if (length(combined)) do.call(rbind, combined) else {
    data.frame(
      event_type = character(0), event = character(0), marker = character(0),
      effect = numeric(0), p = numeric(0), n_samples_supporting = integer(0),
      n_cells_total = integer(0),
      stringsAsFactors = FALSE
    )
  }

  if (nrow(combined_df)) {
    combined_df$q <- NA_real_
    for (ev in unique(combined_df$event)) {
      idx <- combined_df$event == ev
      combined_df$q[idx] <- stats::p.adjust(combined_df$p[idx], method = "BH")
    }
  } else {
    combined_df$q <- numeric(0)
  }

  assoc_path <- file.path(out_dir, "geno_protein_associations.tsv")
  .cohort_report_write_table(combined_df, assoc_path, overwrite = overwrite, verbose = verbose)

  bubble_plot <- NULL
  bubble_path <- file.path(out_dir, "geno_protein_bubble.png")
  if (nrow(combined_df)) {
    combined_df$event <- as.character(combined_df$event)
    combined_df$marker <- as.character(combined_df$marker)
    event_rank <- aggregate(q ~ event, data = combined_df, FUN = function(x) min(x, na.rm = TRUE))
    event_rank <- event_rank[order(event_rank$q, decreasing = FALSE), , drop = FALSE]
    if (nrow(event_rank) > top_k_events) {
      event_rank <- event_rank[seq_len(top_k_events), , drop = FALSE]
    }
    top_events <- event_rank$event
    marker_rank <- aggregate(q ~ marker, data = combined_df[combined_df$event %in% top_events, , drop = FALSE],
                             FUN = function(x) min(x, na.rm = TRUE))
    marker_rank <- marker_rank[order(marker_rank$q, decreasing = FALSE), , drop = FALSE]
    if (nrow(marker_rank) > 20) marker_rank <- marker_rank[seq_len(20), , drop = FALSE]
    top_markers <- marker_rank$marker

    plot_df <- combined_df[combined_df$event %in% top_events & combined_df$marker %in% top_markers, , drop = FALSE]
    plot_df$event <- factor(plot_df$event, levels = rev(top_events))
    plot_df$marker <- factor(plot_df$marker, levels = top_markers)
    plot_df$sig <- plot_df$q < 0.05

    bubble_plot <- ggplot2::ggplot(plot_df, ggplot2::aes(x = marker, y = event, size = abs(effect), color = effect, alpha = sig)) +
      ggplot2::geom_point() +
      ggplot2::scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.4)) +
      ggplot2::scale_color_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     panel.grid = ggplot2::element_blank()) +
      ggplot2::labs(x = "Marker", y = "Event", size = "|Effect|", color = "Effect", alpha = "q < 0.05")
  }
  .cohort_report_save_plot(bubble_plot, bubble_path, overwrite = overwrite, width = 10, height = 7, verbose = verbose)

  violin_path <- file.path(out_dir, "geno_protein_top_violins.png")
  violin_plot <- NULL
  if (nrow(combined_df)) {
    top_pairs <- combined_df[order(combined_df$q, -abs(combined_df$effect)), , drop = FALSE]
    if (nrow(top_pairs) > 6) top_pairs <- top_pairs[seq_len(6), , drop = FALSE]

    violin_df <- data.frame()
    for (i in seq_len(nrow(top_pairs))) {
      ev <- top_pairs$event[i]
      marker <- top_pairs$marker[i]
      for (entry in violin_rows) {
        if (is.null(entry$event) || entry$event != ev) next
        idx_marker <- which(entry$marker_names == marker)
        if (!length(idx_marker)) next
        expr_vec <- entry$expr[idx_marker[1], ]
        if (!length(expr_vec)) next
        df1 <- data.frame(
          event = ev,
          marker = marker,
          group = "event",
          expr = as.numeric(expr_vec[entry$group1]),
          stringsAsFactors = FALSE
        )
        df0 <- data.frame(
          event = ev,
          marker = marker,
          group = "other",
          expr = as.numeric(expr_vec[entry$group0]),
          stringsAsFactors = FALSE
        )
        violin_df <- rbind(violin_df, df1, df0)
      }
    }
    if (nrow(violin_df)) {
      violin_df$pair <- paste(violin_df$event, violin_df$marker, sep = " | ")
      violin_plot <- ggplot2::ggplot(violin_df, ggplot2::aes(x = group, y = expr, fill = group)) +
        ggplot2::geom_violin(trim = TRUE) +
        ggplot2::geom_boxplot(width = 0.2, outlier.size = 0.3) +
        ggplot2::facet_wrap(~ pair, scales = "free_y") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
                       panel.grid = ggplot2::element_blank()) +
        ggplot2::labs(x = NULL, y = "Expression")
    }
  }
  .cohort_report_save_plot(violin_plot, violin_path, overwrite = overwrite, width = 10, height = 6, verbose = verbose)

  list(
    associations = combined_df,
    associations_path = assoc_path,
    bubble_plot = bubble_path,
    violin_plot = if (!is.null(violin_plot)) violin_path else NA_character_
  )
}

## ===========================
## Clone report
## ===========================
#' @title Cohort clone composition report
#'
#' @description
#'
#' Summarize clone composition and diversity across samples.
#'
#' @param clones_dir character(1); directory with clone `.rds` files (as written by
#'   `cohort_clones()`).
#' @param out_dir character(1); output directory.
#' @param sample_order character vector or NULL; if NULL, load from `sample_order.tsv` in `out_dir`.
#' @param min_clone_frac numeric(1); mean fraction cutoff for collapsing clones into "Other".
#' @param overwrite logical(1); whether to overwrite outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with tables and plots.
#' @examples
#' res_dir <- tempfile("results_")
#' dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
#' cohort_somatic(cnv_dir = file.path(res_dir, "03_cnv"),
#'                out_dir = file.path(res_dir, "04_somatic"), verbose = FALSE)
#' cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
#'               out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
#' rep <- cohort_clone_report(clones_dir = file.path(res_dir, "05_clones"),
#'                            out_dir = file.path(res_dir, "cohort_report", "04_clones"),
#'                            verbose = FALSE)
#' names(rep)
#' @export
cohort_clone_report <- function(
  clones_dir = file.path(.default_results_dir(), "05_clones"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "04_clones"),
  sample_order = NULL,
  min_clone_frac = 0.01,
  overwrite = FALSE,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "ggplot2"))
  .validate_character_scalar(clones_dir, "clones_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_vec(sample_order, "sample_order", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  out_dir <- .ensure_out_dir(out_dir)

  clone_objs <- .load_cohort_objects(clones_dir)
  sample_ids <- names(clone_objs)
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  sample_order <- .cohort_report_resolve_sample_order(sample_order, out_dir, sample_ids)

  fraction_rows <- list()
  diversity_rows <- list()

  for (sid in sample_ids) {
    sce <- clone_objs[[sid]]$sce %||% NULL
    if (is.null(sce)) next
    clone_vec <- .cohort_report_get_coldata(sce, c("clone_id", "clone", "CloneID", "cloneID"))
    if (is.null(clone_vec)) next
    clone_vec <- as.character(clone_vec)
    clone_vec[clone_vec == ""] <- NA_character_

    tumor_idx <- SummarizedExperiment::colData(sce)$cell_classification == "tumor"
    if (is.null(tumor_idx) || !any(tumor_idx, na.rm = TRUE)) {
      tumor_idx <- rep(TRUE, length(clone_vec))
    }
    clone_vec <- clone_vec[tumor_idx]
    clone_vec <- clone_vec[!is.na(clone_vec)]
    if (!length(clone_vec)) next

    tbl <- table(clone_vec)
    frac <- as.numeric(tbl) / sum(tbl)
    names(frac) <- names(tbl)

    fraction_rows[[sid]] <- data.frame(
      sample_id = sid,
      clone = names(frac),
      frac = as.numeric(frac),
      stringsAsFactors = FALSE
    )

    p <- frac[frac > 0]
    shannon <- -sum(p * log(p))
    diversity_rows[[sid]] <- data.frame(
      sample_id = sid,
      shannon = shannon,
      dominant_clone_frac = max(p),
      n_clones = length(p),
      stringsAsFactors = FALSE
    )
  }

  frac_df <- if (length(fraction_rows)) do.call(rbind, fraction_rows) else {
    data.frame(sample_id = character(0), clone = character(0), frac = numeric(0))
  }
  diversity_df <- if (length(diversity_rows)) do.call(rbind, diversity_rows) else {
    data.frame(sample_id = character(0), shannon = numeric(0), dominant_clone_frac = numeric(0), n_clones = integer(0))
  }

  if (!nrow(frac_df)) {
    warning("clone_id missing or empty across samples; clone plots will be skipped.", call. = FALSE)
  }

  frac_path <- file.path(out_dir, "clone_fractions.tsv")
  .cohort_report_write_table(frac_df, frac_path, overwrite = overwrite, verbose = verbose)
  diversity_path <- file.path(out_dir, "clone_diversity.tsv")
  .cohort_report_write_table(diversity_df, diversity_path, overwrite = overwrite, verbose = verbose)

  clone_mat <- NULL
  clone_similarity <- NULL
  if (nrow(frac_df)) {
    clones <- unique(frac_df$clone)
    clone_mat <- matrix(0, nrow = length(clones), ncol = length(sample_ids),
                        dimnames = list(clones, sample_ids))
    for (i in seq_len(nrow(frac_df))) {
      clone_mat[frac_df$clone[i], frac_df$sample_id[i]] <- frac_df$frac[i]
    }
    clone_similarity <- .cohort_report_bray_curtis(clone_mat)
  } else {
    clone_similarity <- matrix(NA_real_, nrow = length(sample_ids), ncol = length(sample_ids),
                               dimnames = list(sample_ids, sample_ids))
  }

  clone_similarity_path <- file.path(out_dir, "clone_similarity_matrix.tsv")
  clone_sim_df <- data.frame(sample_id = rownames(clone_similarity), clone_similarity, check.names = FALSE)
  .cohort_report_write_table(clone_sim_df, clone_similarity_path, overwrite = overwrite, verbose = verbose)

  clone_frac_plot <- NULL
  if (nrow(frac_df)) {
    mean_frac <- aggregate(frac ~ clone, data = frac_df, FUN = mean)
    small <- mean_frac$clone[mean_frac$frac < min_clone_frac]
    plot_df <- frac_df
    plot_df$clone_collapsed <- ifelse(plot_df$clone %in% small, "Other", plot_df$clone)
    plot_df <- aggregate(frac ~ sample_id + clone_collapsed, data = plot_df, FUN = sum)
    plot_df$sample_id <- factor(plot_df$sample_id, levels = sample_order)
    clone_frac_plot <- ggplot2::ggplot(plot_df, ggplot2::aes(x = sample_id, y = frac, fill = clone_collapsed)) +
      ggplot2::geom_col() +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     panel.grid = ggplot2::element_blank()) +
      ggplot2::labs(x = "Sample", y = "Clone fraction", fill = "Clone")
  }
  clone_frac_plot_path <- file.path(out_dir, "clone_stacked_bars.png")
  .cohort_report_save_plot(clone_frac_plot, clone_frac_plot_path, overwrite = overwrite, width = 9, height = 5, verbose = verbose)

  clone_heatmap <- NULL
  if (!is.null(clone_mat)) {
    clone_order <- names(sort(rowMeans(clone_mat), decreasing = TRUE))
    clone_heatmap <- .cohort_report_tile_heatmap(clone_mat, row_order = clone_order, col_order = sample_order,
                                                 fill_label = "Fraction") +
      ggplot2::scale_fill_gradient(low = "white", high = "#2c7fb8")
  }
  clone_heatmap_path <- file.path(out_dir, "clone_abundance_heatmap.png")
  .cohort_report_save_plot(clone_heatmap, clone_heatmap_path, overwrite = overwrite, width = 7, height = 6, verbose = verbose)

  shannon_plot <- NULL
  if (nrow(diversity_df)) {
    diversity_df$sample_id <- factor(diversity_df$sample_id, levels = sample_order)
    shannon_plot <- ggplot2::ggplot(diversity_df, ggplot2::aes(x = sample_id, y = shannon)) +
      ggplot2::geom_point(size = 2) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     panel.grid = ggplot2::element_blank()) +
      ggplot2::labs(x = "Sample", y = "Shannon diversity")
  }
  shannon_plot_path <- file.path(out_dir, "clone_shannon_dot.png")
  .cohort_report_save_plot(shannon_plot, shannon_plot_path, overwrite = overwrite, width = 7, height = 4, verbose = verbose)

  clone_sim_plot <- NULL
  if (!is.null(clone_similarity) && length(clone_similarity)) {
    clone_sim_plot <- .cohort_report_tile_heatmap(clone_similarity, row_order = sample_order, col_order = sample_order,
                                                  fill_label = "Bray-Curtis") +
      ggplot2::scale_fill_gradient(low = "white", high = "#d95f0e", na.value = "#f0f0f0")
  }
  clone_sim_plot_path <- file.path(out_dir, "clone_similarity_heatmap.png")
  .cohort_report_save_plot(clone_sim_plot, clone_sim_plot_path, overwrite = overwrite, width = 7, height = 6, verbose = verbose)

  list(
    clone_fractions = frac_df,
    clone_fractions_path = frac_path,
    clone_diversity = diversity_df,
    clone_diversity_path = diversity_path,
    clone_similarity_matrix = clone_similarity,
    clone_similarity_path = clone_similarity_path,
    clone_stacked_bars = clone_frac_plot_path,
    clone_abundance_heatmap = clone_heatmap_path,
    clone_shannon_dot = shannon_plot_path,
    clone_similarity_heatmap = clone_sim_plot_path
  )
}

# Internal: folder for a cohort step under `results_dir`. Returns the numbered
# folder the cohort_*() steps write (e.g. "03_cnv"), falling back to an older
# unnumbered name (e.g. "cnv") only when that exists and the numbered one does not.
.cohort_step_dir <- function(results_dir, numbered, legacy = NULL) {
  path <- file.path(results_dir, numbered)
  if (!dir.exists(path) && !is.null(legacy)) {
    old <- file.path(results_dir, legacy)
    if (dir.exists(old)) return(old)
  }
  path
}

## ===========================
## Convenience wrapper
## ===========================
#' @title Run all cohort reports
#'
#' @description
#'
#' Convenience wrapper that runs the QC, CNV, genotype-protein, and clone reports.
#'
#' @param results_dir character(1); base results directory, laid out as the
#'   `cohort_*()` steps write it: `01_import/`, `02_qc/`, `02_cell_types/`,
#'   `03_cnv/`, `04_somatic/`, `05_clones/`. Older layouts that used unnumbered
#'   folders (`cell_types/`, `cnv/`, `somatic/`, `clones/`) are still found when
#'   the numbered folder is absent.
#' @param out_dir character(1); output report directory.
#' @param overwrite logical(1); whether to overwrite outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... additional arguments passed to the report functions, including
#'   any of `import_dir`, `qc_dir`, `celltypes_dir`, `cnv_dir`, `somatic_dir`,
#'   or `clones_dir` to point a report at a different folder. You may also
#'   supply `oncoplot_fun` (a function) and `oncoplot_args` (a list) to run
#'   a custom oncoplot step.
#' @return list with report outputs.
#' @examples
#' res_dir <- tempfile("results_")
#' dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
#' cohort_somatic(cnv_dir = file.path(res_dir, "03_cnv"),
#'                out_dir = file.path(res_dir, "04_somatic"), verbose = FALSE)
#' cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
#'               out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
#' rep <- cohort_report_all(results_dir = res_dir, verbose = FALSE)
#' names(rep)
#' @export
cohort_report_all <- function(
  results_dir = .default_results_dir(),
  out_dir = file.path(results_dir, "cohort_report"),
  overwrite = FALSE,
  verbose = TRUE,
  ...
) {
  .validate_character_scalar(results_dir, "results_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  out_dir <- .ensure_out_dir(out_dir)

  dot_args <- list(...)
  oncoplot_fun <- dot_args$oncoplot_fun %||% NULL
  oncoplot_args <- dot_args$oncoplot_args %||% list()
  dot_args$oncoplot_fun <- NULL
  dot_args$oncoplot_args <- NULL

  # Defaults follow the folders the cohort_*() steps write; anything the caller
  # passes in `...` (including a folder) overrides them.
  step_dir <- function(numbered, legacy) .cohort_step_dir(results_dir, numbered, legacy)
  run_report <- function(fn, defaults) {
    do.call(fn, utils::modifyList(defaults, .cohort_report_filter_args(fn, dot_args)))
  }

  qc_rep <- run_report(cohort_qc_report, list(
    import_dir = step_dir("01_import", "import"),
    qc_dir = step_dir("02_qc", "qc"),
    celltypes_dir = step_dir("02_cell_types", "cell_types"),
    out_dir = file.path(out_dir, "01_qc"),
    overwrite = overwrite,
    verbose = verbose
  ))

  cnv_rep <- run_report(cohort_cnv_report, list(
    cnv_dir = step_dir("03_cnv", "cnv"),
    out_dir = file.path(out_dir, "02_cnv"),
    overwrite = overwrite,
    verbose = verbose
  ))

  sample_order <- cnv_rep$sample_order %||% NULL

  gp_rep <- run_report(cohort_genotype_protein_report, list(
    somatic_dir = step_dir("04_somatic", "somatic"),
    clones_dir = step_dir("05_clones", "clones"),
    out_dir = file.path(out_dir, "03_geno_protein"),
    sample_order = sample_order,
    overwrite = overwrite,
    verbose = verbose
  ))

  clone_rep <- run_report(cohort_clone_report, list(
    clones_dir = step_dir("05_clones", "clones"),
    out_dir = file.path(out_dir, "04_clones"),
    sample_order = sample_order,
    overwrite = overwrite,
    verbose = verbose
  ))

  oncoplot_res <- NULL
  if (!is.null(oncoplot_fun)) {
    if (is.function(oncoplot_fun)) {
      oncoplot_res <- tryCatch(
        do.call(oncoplot_fun, oncoplot_args),
        error = function(e) {
          warning("Oncoplot step failed: ", conditionMessage(e), call. = FALSE)
          NULL
        }
      )
    } else {
      warning("oncoplot_fun is not a function; skipping oncoplot.", call. = FALSE)
    }
  } else {
    .vmsg(verbose, "oncoplot_fun not provided; skipping oncoplot step.")
  }

  list(
    qc = qc_rep,
    cnv = cnv_rep,
    genotype_protein = gp_rep,
    clones = clone_rep,
    oncoplot = oncoplot_res
  )
}

#' @title Run all cohort reports (legacy name)
#'
#' @description
#'
#' Legacy wrapper for `cohort_report_all()`.
#'
#' @inheritParams cohort_report_all
#' @return list with report outputs (see \code{cohort_report_all()}).
#' @examples
#' res_dir <- tempfile("results_")
#' dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
#' rep <- cohort_cohort_report_all(results_dir = res_dir, verbose = FALSE)
#' names(rep)
#' @export
cohort_cohort_report_all <- function(
  results_dir = .default_results_dir(),
  out_dir = file.path(results_dir, "cohort_report"),
  overwrite = FALSE,
  verbose = TRUE,
  ...
) {
  cohort_report_all(
    results_dir = results_dir,
    out_dir = out_dir,
    overwrite = overwrite,
    verbose = verbose,
    ...
  )
}
