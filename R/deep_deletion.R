# -------------------------
# Biallelic (deep) deletion detection from zero coverage
# -------------------------

#' @title Call biallelic deletions from zero-coverage amplicons
#'
#' @description
#' Identifies loci where tumour cells have NO reads while reference cells in the same
#' sample amplify normally, which indicates loss of both copies rather than a technical
#' failure.
#'
#' @details
#' A biallelic deletion produces exactly zero reads, which is indistinguishable from
#' amplicon dropout in any single cell. The copy-number pipeline cannot represent it:
#' `calculate_SC_CN_PaperMethod_Centered()` computes `rel_ploidy = 0`, then
#' `log2(0) = -Inf`, which is set to `NA`, so the bin is dropped by every downstream
#' `na.rm = TRUE` aggregation. Such loci are therefore ABSENT from the segmented
#' gain/loss calls entirely, not called as deletions.
#'
#' This function recovers them using the reference cells as an internal amplicon
#' control. Reference and tumour cells share the well, the panel and the run, so:
#' \itemize{
#'   \item reads in reference cells but none in tumour cells -> the amplicon works and
#'         the tumour has lost both copies (a deletion)
#'   \item no reads in either population -> the amplicon itself failed (not a deletion)
#' }
#'
#' \strong{At least \code{min_amplicons} amplicons are required per gene.} A single
#' amplicon absent in some tumour cells, with reference cells also partly dropping out,
#' is not separable from noise; independent adjacent amplicons agreeing is what makes the
#' call safe. Single-amplicon candidates are returned only when
#' \code{include_single_amplicon = TRUE}, and are then marked \code{evidence = "weak"} --
#' they are excluded from \code{evidence = "strong"} calls by design.
#'
#' Note that a clonal (truncal) deletion is carried by every clone, so its cells are
#' spread across clones in proportion to clone size. Proportional spread is therefore
#' NOT evidence against a deletion; concentration in one clone indicates a subclonal one.
#'
#' @param sce SingleCellExperiment with a CNV altExp containing a `read_counts` assay
#'   and CHROM/START/END rowData.
#' @param cnv_altExp_name character(1); altExp holding the CNV data.
#' @param cell_type_col character(1); colData column with tumour/reference labels.
#' @param tumor_value,reference_value character(1); labels marking each population.
#' @param absent_threshold numeric(1); fraction of TUMOUR cells that must have zero
#'   reads for a locus to count as absent.
#' @param reference_max_dropout numeric(1); maximum fraction of REFERENCE cells allowed
#'   to have zero reads; above this the amplicon is not trusted as a control.
#' @param min_amplicons integer(1); amplicons required per gene for a strong call.
#' @param include_single_amplicon logical(1); also return single-amplicon candidates,
#'   marked as weak evidence.
#' @param gene_col character(1); rowData column naming the gene, when present.
#' @param merge_window numeric(1); adjacent candidate amplicons on the same chromosome
#'   within this many bp are merged into one lesion. Grouping is by contiguity because
#'   the CNV rowData typically has no gene annotation.
#' @param min_tumor_cells,min_reference_cells integer(1); minimum cells per population.
#' @param verbose logical(1); emit progress messages.
#' @return data.frame with one row per gene-level call: sample, gene, chrom, start, end,
#'   n_amplicons, absent_frac, reference_dropout, n_zero_cells, n_tumor_cells, evidence,
#'   and (when clone assignments are present in colData) clone concentration statistics.
#'   Returns an empty data.frame when nothing qualifies.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' del <- call_deep_deletions(sce, verbose = FALSE)
#' nrow(del)
#' @export
call_deep_deletions <- function(sce,
                                cnv_altExp_name = "CNV",
                                cell_type_col = "cell_classification",
                                tumor_value = "tumor",
                                reference_value = "reference",
                                absent_threshold = 0.50,
                                reference_max_dropout = 0.25,
                                min_amplicons = 2L,
                                include_single_amplicon = FALSE,
                                gene_col = "gene",
                                merge_window = 1e5,
                                min_tumor_cells = 20L,
                                min_reference_cells = 10L,
                                verbose = TRUE) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment"))
  .validate_sce(sce, "call_deep_deletions")
  .validate_numeric_scalar(absent_threshold, "absent_threshold", min = 0, max = 1)
  .validate_numeric_scalar(reference_max_dropout, "reference_max_dropout", min = 0, max = 1)
  .validate_integer_scalar(min_amplicons, "min_amplicons", min = 1)
  .validate_numeric_scalar(merge_window, "merge_window", min = 0)
  .validate_logical_scalar(include_single_amplicon, "include_single_amplicon")
  verbose <- .get_verbose(verbose)

  empty <- data.frame(sample = character(0), gene = character(0), chrom = character(0),
                      start = numeric(0), end = numeric(0), n_amplicons = integer(0),
                      absent_frac = numeric(0), reference_dropout = numeric(0),
                      n_zero_cells = integer(0), n_tumor_cells = integer(0),
                      evidence = character(0), stringsAsFactors = FALSE)

  nm <- .resolve_altExp_name(sce, cnv_altExp_name, error_if_missing = FALSE)
  if (is.null(nm)) { warning("CNV altExp not found; no deletion calls.", call. = FALSE); return(empty) }
  cnv <- SingleCellExperiment::altExp(sce, nm)
  cnts <- .resolve_assay_name(cnv, c("read_counts", "counts"), error_if_missing = FALSE)
  if (is.null(cnts)) { warning("No read_counts assay; no deletion calls.", call. = FALSE); return(empty) }

  cd <- SummarizedExperiment::colData(sce)
  if (!cell_type_col %in% colnames(cd)) {
    warning("cell_type_col '", cell_type_col, "' not found; no deletion calls.", call. = FALSE); return(empty)
  }
  lab <- tolower(as.character(cd[[cell_type_col]]))
  ti <- which(lab == tolower(tumor_value)); ri <- which(lab == tolower(reference_value))
  if (length(ti) < min_tumor_cells || length(ri) < min_reference_cells) {
    .vmsg(verbose, sprintf("Too few cells (tumour %d, reference %d); no deletion calls.",
                           length(ti), length(ri)))
    return(empty)
  }

  M <- SummarizedExperiment::assay(cnv, cnts)
  M <- as.matrix(M)
  zt <- rowMeans(M[, ti, drop = FALSE] == 0, na.rm = TRUE)
  zr <- rowMeans(M[, ri, drop = FALSE] == 0, na.rm = TRUE)

  rd <- as.data.frame(SummarizedExperiment::rowData(cnv))
  ccol <- .resolve_colname(rd, c("CHROM", "chr", "chrom"), error_if_missing = FALSE)
  scol <- .resolve_colname(rd, c("START", "start", "startPos"), error_if_missing = FALSE)
  ecol <- .resolve_colname(rd, c("END", "end", "endPos"), error_if_missing = FALSE)
  if (is.null(ccol) || is.null(scol)) {
    warning("CNV rowData lacks CHROM/START; no deletion calls.", call. = FALSE); return(empty)
  }
  flat1 <- function(v) vapply(v, function(x) paste(unique(unlist(x)), collapse = ";"), character(1))
  gene <- if (!is.null(gene_col) && gene_col %in% names(rd)) flat1(rd[[gene_col]]) else rep(NA_character_, nrow(rd))

  hit <- which(zt >= absent_threshold & zr <= reference_max_dropout)
  if (!length(hit)) { .vmsg(verbose, "No zero-coverage candidates."); return(empty) }

  samp <- if ("Sample" %in% colnames(cd)) as.character(cd[["Sample"]][1]) else NA_character_
  # Group candidates into LESIONS by genomic contiguity, not by gene name: the CNV
  # rowData usually carries no gene column, and grouping per amplicon would make every
  # candidate single-amplicon and therefore always "weak". Adjacent amplicons on the
  # same chromosome within `merge_window` bp are one deletion -- which is the actual
  # evidence, since independent neighbouring amplicons agreeing is what distinguishes a
  # real deletion from sporadic dropout. Gene names, when present, are carried along.
  ord <- hit[order(as.character(rd[[ccol]][hit]), as.numeric(rd[[scol]][hit]))]
  ch <- as.character(rd[[ccol]][ord]); st <- as.numeric(rd[[scol]][ord])
  grp <- cumsum(c(TRUE, ch[-1] != ch[-length(ch)] | diff(st) > merge_window))
  key <- as.character(grp)
  hit <- ord

  clone <- NULL
  for (cl in c("clone_id_final", "clone_id", "Clone_number")) {
    if (cl %in% colnames(cd)) { clone <- as.character(cd[[cl]])[ti]; break }
  }

  out <- do.call(rbind, lapply(split(hit, key), function(idx) {
    zc <- if (!is.null(clone)) {
      cells <- rowSums(M[idx, ti, drop = FALSE] == 0, na.rm = TRUE) > 0
      NULL
    } else NULL
    top_share <- NA_real_; expected <- NA_real_
    if (!is.null(clone)) {
      zero_cells <- which(colSums(M[idx, ti, drop = FALSE] == 0, na.rm = TRUE) == length(idx))
      zcl <- clone[zero_cells]; zcl <- zcl[!is.na(zcl)]
      ctab <- table(clone[!is.na(clone)])
      if (length(zcl) >= 5 && length(ctab) >= 2) {
        tt <- table(zcl); top <- names(tt)[which.max(tt)]
        top_share <- max(tt) / length(zcl)
        expected <- as.numeric(ctab[top]) / sum(ctab)
      }
    }
    data.frame(
      sample = samp,
      gene = { g <- unique(gene[idx]); g <- g[!is.na(g) & g != ""]
               if (length(g)) paste(g, collapse = ";") else NA_character_ },
      chrom = as.character(rd[[ccol]][idx][1]),
      start = min(as.numeric(rd[[scol]][idx])),
      end = if (!is.null(ecol)) max(as.numeric(rd[[ecol]][idx])) else max(as.numeric(rd[[scol]][idx])),
      n_amplicons = length(idx),
      absent_frac = stats::median(zt[idx]),
      reference_dropout = stats::median(zr[idx]),
      n_zero_cells = round(stats::median(colSums(M[idx, ti, drop = FALSE] == 0, na.rm = TRUE))),
      n_tumor_cells = length(ti),
      top_clone_share = top_share,
      expected_clone_share = expected,
      clone_enrichment = if (is.na(top_share) || is.na(expected) || expected == 0) NA_real_ else top_share / expected,
      evidence = if (length(idx) >= min_amplicons) "strong" else "weak",
      stringsAsFactors = FALSE)
  }))
  if (is.null(out) || !nrow(out)) return(empty)
  rownames(out) <- NULL

  n_weak <- sum(out$evidence == "weak")
  if (!include_single_amplicon) out <- out[out$evidence == "strong", , drop = FALSE]
  .vmsg(verbose, sprintf("Deep deletions: %d strong call(s) with >= %d amplicons%s.",
                         sum(out$evidence == "strong"), min_amplicons,
                         if (n_weak) sprintf("; %d single-amplicon candidate(s) %s", n_weak,
                           if (include_single_amplicon) "included as weak" else "excluded") else ""))
  out[order(-out$n_amplicons, out$chrom, out$start), , drop = FALSE]
}
