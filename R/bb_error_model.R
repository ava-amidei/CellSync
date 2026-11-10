# bb_error_model.R
#
# Builds the per-variant background-error table that classify_variants_and_collect()
# already knows how to consume via its `bb_error_df` argument.
#
# The gate itself has been in the package all along: it pools alt reads across tumour
# cells and asks whether that is more alt signal than sequencing error alone would give,
# using a beta-binomial upper tail. What was missing is the table of error parameters, so
# `bb_error_df` defaulted to NULL, `use_bb_filter` was FALSE and `bb_pass` was
# unconditionally TRUE. The gate has never fired in any run.
#
# WHERE THE ERROR RATE COMES FROM
#   Reference cells that are homozygous reference at a site (NGT == 0) have no alt allele
#   to contribute, so every alt read they carry there is error. Summing alt reads and
#   depth over those cells gives a direct, per-variant, per-sample error rate that needs
#   no external truth set.
#
#   Reference cells only -- never tumour cells. If tumour cells fed the error estimate,
#   a real somatic variant whose carriers were misread as homozygous reference through
#   allele dropout would inflate its own background and suppress itself.
#
# WHY THE ESTIMATE IS SHRUNK
#   Per-variant read counts from a few dozen reference cells are noisy, and an unlucky
#   variant with zero observed error reads would get an error rate of exactly zero and
#   call anything. So a global beta prior is fitted across all variants and each variant's
#   parameters are the conjugate posterior:
#
#       a_i = a0 + alt_i,   b_i = b0 + (depth_i - alt_i)
#
#   Well-covered variants are driven by their own data; thin ones fall back to the global
#   rate. The prior's concentration a0 + b0 is estimated from the between-variant
#   overdispersion rather than assumed, so it reflects how much error rates genuinely
#   vary across this panel.

#' @title Estimate a per-variant background-error model
#'
#' @description
#'
#' Estimate the per-variant sequencing background-error rate from homozygous-reference
#' reference cells and return it in the form `classify_variants_and_collect()` expects
#' for its `bb_error_df` argument.
#'
#' @param sce SingleCellExperiment; must contain VAF, DP and NGT assays and a colData
#'   column giving cell classification.
#' @param class_col character vector; candidate colData column names for cell class.
#' @param vaf_assay character vector; candidate assay names for VAF.
#' @param dp_assay character vector; candidate assay names for depth.
#' @param ngt_assay character vector; candidate assay names for genotype.
#' @param reference_label character(1); colData value marking reference cells.
#' @param min_dp numeric(1); per-cell depth below which a cell contributes nothing.
#' @param min_cells integer(1); minimum contributing cells for a variant to use its own
#'   data; below this the variant is left to the global prior.
#' @param prior_strength numeric(1) or NULL; concentration `a0 + b0` of the global prior.
#'   `NULL` estimates it from the between-variant overdispersion.
#' @param verbose logical(1); whether to emit progress messages.
#' @return data.frame with `variant_key`, `beta-binomial_a`, `beta-binomial_b`,
#'   `Mean error`, and the diagnostic columns `n_cells_used`, `alt_reads`, `total_reads`,
#'   `raw_error_rate` and `shrunk`.
#' @details
#'   Pass the result straight through:
#'   `classify_variants_and_collect(sce, bb_error_df = estimate_bb_error_model(sce), ...)`.
#'
#'   The returned `Mean error` is the posterior mean `a_i / (a_i + b_i)`, so it is already
#'   shrunk; `raw_error_rate` is the unshrunk observation, kept for inspection.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   ngt <- matrix(c(0L, 0L, 0L, 1L), nrow = 2)
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = matrix(0, 2, 2), DP = matrix(50, 2, 2), NGT = ngt)
#'   )
#'   SummarizedExperiment::colData(sce)$cell_classification <- c("reference", "reference")
#'   estimate_bb_error_model(sce, verbose = FALSE)
#' }
#' @export
estimate_bb_error_model <- function(
  sce,
  class_col       = c("cell_classification", "final_label", "cell_classification2", "tumor_call"),
  vaf_assay       = c("VAF", "vaf"),
  dp_assay        = c("DP", "dp"),
  ngt_assay       = c("NGT", "ngt"),
  reference_label = "reference",
  min_dp          = 10,
  min_cells       = 5L,
  prior_strength  = NULL,
  verbose         = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "S4Vectors"), attach = TRUE)
  .validate_sce(sce, "estimate_bb_error_model")
  .validate_character_vec(class_col, "class_col")
  .validate_character_scalar(reference_label, "reference_label")
  .validate_numeric_scalar(min_dp, "min_dp", min = 0)
  .validate_integer_scalar(min_cells, "min_cells", min = 1)
  if (!is.null(prior_strength)) .validate_numeric_scalar(prior_strength, "prior_strength", min = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  class_col <- .resolve_colname(SummarizedExperiment::colData(sce), class_col)
  vaf_assay <- .resolve_assay_name(sce, vaf_assay)
  dp_assay  <- .resolve_assay_name(sce, dp_assay)
  ngt_assay <- .resolve_assay_name(sce, ngt_assay)

  cls <- tolower(as.character(SummarizedExperiment::colData(sce)[[class_col]]))
  ref_cells <- which(cls == tolower(reference_label))
  if (!length(ref_cells)) {
    stop("No cells labelled '", reference_label, "' in colData column '", class_col,
         "'; cannot estimate a background-error model.", call. = FALSE)
  }
  .vmsg(verbose, sprintf("Background-error model: %d reference cells, %d variants.",
                         length(ref_cells), nrow(sce)))

  VAF <- as.matrix(SummarizedExperiment::assay(sce, vaf_assay)[, ref_cells, drop = FALSE])
  DP  <- as.matrix(SummarizedExperiment::assay(sce, dp_assay)[,  ref_cells, drop = FALSE])
  NGT <- as.matrix(SummarizedExperiment::assay(sce, ngt_assay)[, ref_cells, drop = FALSE])

  # match the VAF scaling convention used inside classify_variants_and_collect()
  vaf_max <- suppressWarnings(max(VAF, na.rm = TRUE))
  vaf_scale <- if (is.finite(vaf_max) && vaf_max <= 1) 1 else 100
  .vmsg(verbose, sprintf("  VAF scale detected: %s", if (vaf_scale == 1) "0-1" else "0-100"))

  # Only homozygous-reference cells with usable depth contribute. NGT 3 is "no call".
  usable <- !is.na(NGT) & NGT == 0 & !is.na(DP) & DP >= min_dp
  dp_use  <- DP; dp_use[!usable] <- 0
  alt_use <- round((VAF / vaf_scale) * DP)
  alt_use[!usable | is.na(alt_use)] <- 0

  n_cells_used <- rowSums(usable)
  total_reads  <- rowSums(dp_use)
  alt_reads    <- rowSums(alt_use)
  raw_rate     <- ifelse(total_reads > 0, alt_reads / total_reads, NA_real_)

  ## ---- global prior -------------------------------------------------------
  ok <- n_cells_used >= min_cells & total_reads > 0
  if (!any(ok)) {
    warning("No variant had enough homozygous-reference coverage to fit an error model; ",
            "falling back to a flat 1e-4 prior.", call. = FALSE)
    m0 <- 1e-4; s0 <- 1000
  } else {
    m0 <- sum(alt_reads[ok]) / sum(total_reads[ok])          # pooled error rate
    if (!is.finite(m0) || m0 <= 0) m0 <- .Machine$double.eps
    if (m0 >= 1) m0 <- 1 - 1e-9
    if (is.null(prior_strength)) {
      # Concentration from overdispersion: for a beta-binomial the Pearson dispersion
      # phi satisfies phi ~= 1 + (nbar - 1) * rho with rho = 1 / (s + 1).
      k <- alt_reads[ok]; n <- total_reads[ok]
      chi2 <- sum((k - n * m0)^2 / (n * m0 * (1 - m0)))
      phi  <- chi2 / max(1, length(k) - 1)
      nbar <- mean(n)
      rho  <- (phi - 1) / max(nbar - 1, 1)
      rho  <- min(max(rho, 1e-6), 0.5)                        # keep the prior sane
      s0   <- 1 / rho - 1
      s0   <- min(max(s0, 10), 1e6)
    } else {
      s0 <- prior_strength
    }
    .vmsg(verbose, sprintf("  pooled error rate %.3e over %s reference reads; prior concentration %.0f",
                           m0, format(sum(total_reads[ok]), big.mark = ","), s0))
  }
  a0 <- m0 * s0
  b0 <- (1 - m0) * s0

  ## ---- per-variant conjugate posterior ------------------------------------
  use_own <- n_cells_used >= min_cells & total_reads > 0
  a_i <- rep(a0, nrow(sce)); b_i <- rep(b0, nrow(sce))
  a_i[use_own] <- a0 + alt_reads[use_own]
  b_i[use_own] <- b0 + (total_reads[use_own] - alt_reads[use_own])

  out <- data.frame(
    variant_key    = .variant_key_from_rowdata(sce),
    `beta-binomial_a` = a_i,
    `beta-binomial_b` = b_i,
    `Mean error`      = a_i / (a_i + b_i),
    n_cells_used   = n_cells_used,
    alt_reads      = alt_reads,
    total_reads    = total_reads,
    raw_error_rate = raw_rate,
    shrunk         = !use_own,
    stringsAsFactors = FALSE,
    check.names    = FALSE
  )
  .vmsg(verbose, sprintf("  %d variants fitted from their own reference reads, %d shrunk to the prior.",
                         sum(use_own), sum(!use_own)))
  out
}
