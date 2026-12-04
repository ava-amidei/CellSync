#' @title Copy-number subclones (losses and LOH) within SNV clones
#'
#' @description
#'
#' Splits existing SNV clones where part of the clone carries a one-copy loss or a copy-neutral
#' LOH that the rest does not. CN never moves a cell between SNV clones; it can only divide one clone
#' into two (and, with `max_depth > 1`, divide those again). Gains are not tested: a benchmark against
#' bulk-confirmed clonal events (2026-11-18) showed no per-cell method separates a one-copy gain in
#' this panel, whereas losses and LOH become separable in some regions once allele imbalance at
#' germline heterozygous SNPs is combined with read depth.
#'
#' Per-cell evidence for a region, both scaled to the sample's reference cells:
#' \itemize{
#'   \item depth: from raw read counts, amplicons with a reference median below `min_ref_reads`
#'     dropped, median-ratio size factors, log2 ratio to the reference median, per-cell median over
#'     the region (the stored `log2ratio` assay is used only when read counts are absent);
#'   \item allele imbalance: mean |VAF - 0.5| over germline SNPs that are heterozygous in the
#'     reference cells and lie on the region's amplicons, minus the same cell's mean at het SNPs elsewhere
#'     (cell-level allele dropout raises imbalance genome-wide; LOH raises it only in the region).
#' }
#' A loss score is (z_depth + z_imbalance) / sqrt(2) (depth alone where a cell has no SNP data);
#' an LOH score is z_imbalance alone.
#'
#' For each clone the pseudo-bulk depth is segmented (CBS). Segments with at least `min_amplicons`
#' amplicons are candidates for a subclonal loss when the clone's copy number lies in `loss_cn_range`,
#' and for a subclonal copy-neutral LOH when the copy number is near two and the clone's allele
#' imbalance is part-way between the reference level and full LOH (`loh_frac_range`). For each
#' candidate a one- vs two-group Gaussian mixture is fitted to the score. A split is accepted only if:
#' \itemize{
#'   \item the two-group model wins by at least `min_delta_bic`;
#'   \item the groups are separated well enough to assign cells (Ashman's D >= `min_separation_D`);
#'   \item loss: the groups differ by about one copy (`delta_cn_range`); LOH: by at most
#'     `loh_max_delta_cn` copies, with an imbalance shift of at least `min_baf_shift`;
#'   \item each group has at least `min_group_cells` cells and `min_group_frac` of the clone;
#'   \item assignments from two independent halves of the data agree (odd/even amplicons for depth,
#'     alternate SNPs for allele imbalance; kappa >= `min_split_half_kappa`);
#'   \item the separation beats the strongest the same test finds in reference cells subsampled to the
#'     clone's size.
#' }
#' An accepted loss is `"supported"` when both depth and allele imbalance shift in the expected
#' direction (one-sided Wilcoxon p < `snp_p_max` each), and `"candidate"` otherwise. An accepted LOH is
#' supported by construction (allele imbalance is its only evidence). Samples whose reference depth is
#' too noisy (`ref_max_noise_log2`) or that have too few reference cells are skipped, with the reason.
#' No "MIXED" labels are produced.
#'
#' @param sce SingleCellExperiment with a CNV altExp.
#' @param cell2clone named character vector: cell barcode -> SNV clone id.
#' @param snps optional list with `vaf` and `dp` (SNP x cell matrices, columns named by barcode, VAF on a
#'   0-1 or 0-100 scale) and `amplicon` (CNV amplicon id per SNP row), e.g. from
#'   [read_h5_germline_snps()]. If NULL, rows of `sce` with an amplicon id in rowData
#'   (`snp_amplicon_col`) are used. Only SNPs heterozygous in the reference cells are kept.
#' @param sample_col,class_col,reference_label colData columns / value for sample and reference cells.
#' @param cnv_altExp,count_assay,lr_assay CNV altExp and its read-count and log2-ratio assays.
#' @param snp_amplicon_col,vaf_assay,dp_assay where to find SNP data in `sce` when `snps` is NULL.
#' @param unassigned_labels clone labels that mean "not in a clone".
#' @param chromosomes chromosomes to use (default autosomes).
#' @param min_ref_reads amplicons with a lower reference median read count are dropped.
#' @param min_amplicons minimum amplicons per tested segment.
#' @param loss_cn_range clone copy number range for a subclonal-loss candidate.
#' @param test_loh logical; also test subclonal copy-neutral LOH.
#' @param loh_cn_range clone copy number range for an LOH candidate.
#' @param loh_frac_range clone LOH fraction range for an LOH candidate.
#' @param loh_full_imbalance mean |VAF - 0.5| expected in a cell with full LOH.
#' @param segment_alpha CBS significance level.
#' @param min_cell_amplicon_frac a cell needs depth on this fraction of a region's amplicons.
#' @param delta_cn_range accepted copy-number difference between groups for a loss.
#' @param loh_max_delta_cn maximum copy-number difference between groups for an LOH split.
#' @param min_baf_shift minimum difference in mean |VAF - 0.5| between groups for an LOH split.
#' @param min_group_cells,min_group_frac minimum size of each group.
#' @param min_split_half_kappa minimum Cohen's kappa between odd- and even-amplicon assignments.
#' @param min_delta_bic minimum BIC improvement of two groups over one.
#' @param min_separation_D minimum separation of the two groups (2.6 ~ 90\% correct assignment).
#' @param calibrate_on_reference require separation above the reference maximum.
#' @param ref_subsamples reference subsamples per clone size for calibration.
#' @param min_ref_cells fewer reference cells than this skips the sample.
#' @param ref_max_noise_log2 skip the sample if the median robust SD (log2) of reference per-cell depth
#'   over blocks of `min_amplicons` amplicons exceeds this (1 = a one-copy loss is then less than one SD).
#' @param snp_min_depth,snp_het_range,snp_min_ref_cells SNP call depth, reference median VAF (0-1) for a
#'   het SNP, and reference cells needed to call it het.
#' @param snp_min_cells,snp_p_max informative cells per group and p-value for the support labels.
#' @param imbalance_background logical; score allele imbalance relative to each cell's own imbalance at het
#'   SNPs outside the region, so cell-level allele dropout is not mistaken for LOH.
#' @param imbalance_background_min_snps minimum het SNP calls outside the region for that background.
#' @param loh_min_snps minimum germline het SNPs in a region for it to be tested as an LOH (so each half of
#'   the split-half check has at least `loh_min_snps / 2` SNPs).
#' @param max_depth maximum rounds of splitting per SNV clone.
#' @param seed seed for CBS permutations and reference subsampling (scoped).
#' @param verbose logical.
#' @return A list: `assignments` (one row per cell; `cn_clone` is the final clone, equal to `snv_clone`
#'   when not split; groups are `<clone>_cna` = carries the loss/LOH, `<clone>_cnb` = does not;
#'   `"unassigned_cn_missing"` when a split region had no data for the cell), `evidence` (every segment
#'   examined, with all statistics and pass/fail flags), `reference_calibration`, `sample_status`
#'   (whether splitting ran, why not, noise, het SNP count, clone counts before/after) and `parameters`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#' fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
#' cn <- infer_cn_subclones(som$sce, fit$clone_info$cell2clone, verbose = FALSE)
#' cn$sample_status
#' @export
infer_cn_subclones <- function(
  sce,
  cell2clone,
  snps = NULL,
  sample_col = "Sample",
  class_col = "cell_classification",
  reference_label = "reference",
  cnv_altExp = "CNV",
  count_assay = "read_counts",
  lr_assay = "log2ratio",
  snp_amplicon_col = "amplicon_id",
  vaf_assay = "VAF",
  dp_assay = "DP",
  unassigned_labels = c("Unassigned", "unassigned", "unassigned_low_quality"),
  chromosomes = paste0("chr", 1:22),
  min_ref_reads = 5,
  min_amplicons = 16L,
  loss_cn_range = c(1.2, 1.8),
  test_loh = TRUE,
  loh_cn_range = c(1.8, 2.3),
  loh_frac_range = c(0.2, 0.8),
  loh_full_imbalance = 0.45,
  segment_alpha = 0.01,
  min_cell_amplicon_frac = 0.5,
  delta_cn_range = c(0.6, 1.4),
  loh_max_delta_cn = 0.4,
  min_baf_shift = 0.1,
  min_group_cells = 20L,
  min_group_frac = 0.05,
  min_split_half_kappa = 0.6,
  min_delta_bic = 10,
  min_separation_D = 2.6,
  calibrate_on_reference = TRUE,
  ref_subsamples = 20L,
  min_ref_cells = 50L,
  ref_max_noise_log2 = 1.0,
  snp_min_depth = 10L,
  snp_het_range = c(0.3, 0.7),
  snp_min_ref_cells = 10L,
  snp_min_cells = 10L,
  snp_p_max = 0.01,
  imbalance_background = TRUE,
  imbalance_background_min_snps = 10L,
  loh_min_snps = 4L,
  max_depth = 2L,
  seed = 1L,
  verbose = TRUE
) {
  stopifnot(methods::is(sce, "SingleCellExperiment"), !is.null(names(cell2clone)),
            length(loss_cn_range) == 2L, length(loh_cn_range) == 2L, length(loh_frac_range) == 2L,
            length(delta_cn_range) == 2L, delta_cn_range[1] < delta_cn_range[2],
            length(snp_het_range) == 2L, min_amplicons >= 4, max_depth >= 1)
  if (!requireNamespace("DNAcopy", quietly = TRUE)) stop("DNAcopy is required.", call. = FALSE)
  params <- as.list(environment())[setdiff(names(formals()), c("sce", "cell2clone", "snps"))]
  say <- function(...) if (isTRUE(verbose)) message(...)

  cells <- colnames(sce)
  cd <- SummarizedExperiment::colData(sce)
  sample_vec <- if (sample_col %in% colnames(cd)) as.character(cd[[sample_col]]) else rep("sample", length(cells))
  is_ref <- as.character(cd[[class_col]]) %in% reference_label
  clone_vec <- unname(as.character(cell2clone[cells]))
  clone_vec[clone_vec %in% unassigned_labels] <- NA_character_

  # --- CNV amplicons (autosomes, genome order) ---
  cnv <- SingleCellExperiment::altExp(sce, cnv_altExp)
  rd <- as.data.frame(SummarizedExperiment::rowData(cnv))
  chr_col <- intersect(c("CHROM", "chr", "chrom"), colnames(rd))[1]
  start_col <- intersect(c("START", "start", "startPos"), colnames(rd))[1]
  end_col <- intersect(c("END", "end", "endPos"), colnames(rd))[1]
  amp_ids <- rownames(cnv)
  if (is.null(amp_ids)) amp_ids <- paste0("amplicon_", seq_len(nrow(cnv)))
  amp <- data.frame(id = amp_ids, chrom = as.character(rd[[chr_col]]),
                    start = as.numeric(rd[[start_col]]), end = as.numeric(rd[[end_col]]))
  keep_amp <- amp$chrom %in% chromosomes & is.finite(amp$start)
  ord <- which(keep_amp)[order(match(amp$chrom[keep_amp], chromosomes), amp$start[keep_amp])]
  amp <- amp[ord, , drop = FALSE]
  anames <- SummarizedExperiment::assayNames(cnv)
  depth_source <- if (count_assay %in% anames) "read_counts" else "log2ratio"
  depth_all <- as.matrix(SummarizedExperiment::assay(cnv, if (depth_source == "read_counts") count_assay else lr_assay))[ord, , drop = FALSE]
  depth_all[!is.finite(depth_all)] <- NA_real_

  # --- SNP data ---
  snp_all <- NULL
  if (!is.null(snps)) {
    stopifnot(all(c("vaf", "dp", "amplicon") %in% names(snps)))
    v <- as.matrix(snps$vaf); d <- as.matrix(snps$dp)
    j <- match(cells, colnames(v))
    V <- matrix(NA_real_, nrow(v), length(cells)); Dm <- V
    V[, !is.na(j)] <- v[, j[!is.na(j)]]; Dm[, !is.na(j)] <- d[, j[!is.na(j)]]
    snp_all <- list(vaf = V, dp = Dm, amplicon = as.character(snps$amplicon))
  } else {
    srd <- as.data.frame(SummarizedExperiment::rowData(sce))
    an <- SummarizedExperiment::assayNames(sce)
    if (snp_amplicon_col %in% colnames(srd) && vaf_assay %in% an && dp_assay %in% an) {
      snp_all <- list(vaf = as.matrix(SummarizedExperiment::assay(sce, vaf_assay)),
                      dp = as.matrix(SummarizedExperiment::assay(sce, dp_assay)),
                      amplicon = as.character(srd[[snp_amplicon_col]]))
    }
  }
  if (!is.null(snp_all) && max(snp_all$vaf, na.rm = TRUE) > 1.5) snp_all$vaf <- snp_all$vaf / 100

  out_assign <- list(); out_ev <- list(); out_ref <- list(); out_status <- list()
  for (smp in unique(sample_vec)) {
    sidx <- which(sample_vec == smp)
    ref_cols <- which(is_ref[sidx])
    say("CN subclones: ", smp, " (", length(ref_cols), " reference cells)")

    # Depth (log2, reference-centred) and the amplicons kept.
    X <- depth_all[, sidx, drop = FALSE]
    if (depth_source == "read_counts") {
      refmed <- matrixStats::rowMedians(X[, ref_cols, drop = FALSE], na.rm = TRUE)
      ok_amp <- is.finite(refmed) & refmed >= min_ref_reads
      X <- X[ok_amp, , drop = FALSE]; refmed <- refmed[ok_amp]
      sf <- matrixStats::colMedians(X / refmed, na.rm = TRUE); sf[!is.finite(sf) | sf <= 0] <- NA_real_
      L <- log2((X + 0.5) / (outer(refmed, sf) + 0.5))
    } else {
      ok_amp <- rowSums(is.finite(X[, ref_cols, drop = FALSE])) >= min(10L, length(ref_cols))
      L <- X[ok_amp, , drop = FALSE]
    }
    if (length(ref_cols)) L <- L - matrixStats::rowMedians(L[, ref_cols, drop = FALSE], na.rm = TRUE)
    L[!is.finite(L)] <- NA_real_
    amp_s <- amp[ok_amp, , drop = FALSE]
    colnames(L) <- cells[sidx]
    # Pseudo-bulk copy number per amplicon: 2 * clone mean / reference mean of 2^log2 (skew cancels).
    P <- 2^L
    ref_mean <- if (length(ref_cols)) rowMeans(P[, ref_cols, drop = FALSE], na.rm = TRUE) else rep(1, nrow(P))
    ref_mean[!is.finite(ref_mean) | ref_mean <= 0] <- NA_real_

    # Germline het SNPs (het in this sample's reference cells), mapped to kept amplicons.
    imb <- NULL; snp_row_amp <- integer(0)
    if (!is.null(snp_all) && length(ref_cols)) {
      vv <- snp_all$vaf[, sidx, drop = FALSE]; dd <- snp_all$dp[, sidx, drop = FALSE]
      vv[!(is.finite(dd) & dd >= snp_min_depth)] <- NA
      nref <- rowSums(is.finite(vv[, ref_cols, drop = FALSE]))
      mref <- matrixStats::rowMedians(vv[, ref_cols, drop = FALSE], na.rm = TRUE)
      a_idx <- match(snp_all$amplicon, amp_s$id)
      het <- which(nref >= snp_min_ref_cells & is.finite(mref) & mref >= snp_het_range[1] &
                     mref <= snp_het_range[2] & !is.na(a_idx))
      if (length(het)) { imb <- abs(vv[het, , drop = FALSE] - 0.5); snp_row_amp <- a_idx[het] }
    }
    n_het <- length(snp_row_amp)

    # Region scores. rows = amplicon row indices (into L); cols = cells (into sample columns).
    depth_score <- function(rows, cols) .cns_cell_medians(L[rows, cols, drop = FALSE], min_cell_amplicon_frac)
    # half = 1 or 2 keeps alternate SNPs along the region (split-half check), independent of amplicon parity.
    # adjust = TRUE subtracts the cell's own imbalance at het SNPs outside the region (cell-level allele
    # dropout raises imbalance everywhere; LOH raises it only in the region).
    if (!is.null(imb)) {
      imb_fin <- is.finite(imb); imb0 <- imb; imb0[!imb_fin] <- 0
      tot_sum <- colSums(imb0); tot_n <- colSums(imb_fin)
    }
    imb_score <- function(rows, cols, half = NULL, adjust = imbalance_background) {
      h_all <- which(snp_row_amp %in% rows); h <- h_all
      if (length(h) && !is.null(half)) h <- h[order(snp_row_amp[h])][seq_along(h) %% 2L == half %% 2L]
      if (!length(h)) return(rep(NA_real_, length(cols)))
      x <- colMeans(imb[h, cols, drop = FALSE], na.rm = TRUE); x[!is.finite(x)] <- NA_real_
      if (isTRUE(adjust)) {
        rs <- colSums(imb0[h_all, cols, drop = FALSE]); rn <- colSums(imb_fin[h_all, cols, drop = FALSE])
        bn <- tot_n[cols] - rn
        bg <- (tot_sum[cols] - rs) / bn
        bg[bn < imbalance_background_min_snps] <- NA_real_
        x <- x - bg
      }
      x
    }
    region_scores <- function(rows, cols, snp_rows = rows, half = NULL) {
      d <- depth_score(rows, cols); b <- imb_score(snp_rows, cols, half)
      dr <- depth_score(rows, ref_cols); br <- imb_score(snp_rows, ref_cols, half)
      zd <- -(d - stats::median(dr, na.rm = TRUE)) / .cns_scale(dr)
      zb <- (b - stats::median(br, na.rm = TRUE)) / .cns_scale(br)
      list(depth = d, imb = b, loss = ifelse(is.finite(zb), (zd + zb) / sqrt(2), zd), loh = zb)
    }

    # --- reference noise and skip decision ---
    blocks <- .cns_blocks(amp_s, min_amplicons)
    ref_noise <- NA_real_
    if (length(ref_cols) && length(blocks)) {
      ref_noise <- stats::median(vapply(blocks, function(b) {
        x <- depth_score(b, ref_cols); if (sum(is.finite(x)) < 10L) NA_real_ else stats::mad(x, na.rm = TRUE)
      }, numeric(1)), na.rm = TRUE)
    }
    skip_reason <- NA_character_
    if (length(ref_cols) < min_ref_cells) {
      skip_reason <- sprintf("too few reference cells (%d < %d)", length(ref_cols), min_ref_cells)
    } else if (!is.finite(ref_noise) || ref_noise > ref_max_noise_log2) {
      skip_reason <- sprintf("reference depth too noisy: robust SD of %d-amplicon log2 depth = %.2f (limit %.2f)",
                             min_amplicons, ref_noise, ref_max_noise_log2)
    }

    # --- reference calibration (same tests on reference cells, size-matched) ---
    ref_cache <- new.env()
    ref_threshold <- function(n, regions) {
      if (!isTRUE(calibrate_on_reference)) return(list(D_loss = 0, D_loh = 0, rows = NULL))
      m <- min(n, length(ref_cols)); key <- as.character(m)
      if (!is.null(ref_cache[[key]])) return(ref_cache[[key]])
      reg_all <- unique(c(blocks, regions))
      rows <- withr::with_seed(seed, lapply(reg_all, function(b) {
        sc <- region_scores(b, ref_cols)
        reps <- if (m < length(ref_cols)) ref_subsamples else 1L
        do.call(rbind, lapply(seq_len(reps), function(r) {
          pick <- if (m < length(ref_cols)) sample.int(length(ref_cols), m) else seq_len(m)
          one <- function(x) {
            x <- x[pick]; x <- x[is.finite(x)]
            f <- if (length(x) >= 2L * min_group_cells) .cns_gmm(x) else NULL
            if (is.null(f)) return(c(NA_real_, NA_real_))
            sz <- min(sum(f$high), sum(!f$high))
            c(f$delta_bic, if (sz >= min_group_cells && sz / m >= min_group_frac && f$delta_bic > 0) f$D else 0)
          }
          a <- one(sc$loss); h <- if (isTRUE(test_loh)) one(sc$loh) else c(NA_real_, NA_real_)
          data.frame(sample = smp, n_cells_matched = m, chrom = amp_s$chrom[b[1]], start = min(amp_s$start[b]),
                     end = max(amp_s$end[b]), n_amplicons = length(b), replicate = r,
                     loss_delta_bic = a[1], loss_D_eligible = a[2], loh_delta_bic = h[1], loh_D_eligible = h[2])
        }))
      }))
      rows <- do.call(rbind, rows)
      mx <- function(x) if (any(is.finite(x))) max(x, na.rm = TRUE) else 0
      res <- list(D_loss = mx(rows$loss_D_eligible), D_loh = mx(rows$loh_D_eligible), rows = rows)
      assign(key, res, envir = ref_cache)
      res
    }

    clones_s <- clone_vec[sidx]
    snv_ids <- sort(unique(stats::na.omit(clones_s)))
    final <- clones_s
    split_region <- rep(NA_character_, length(sidx)); split_event <- split_region
    post <- rep(NA_real_, length(sidx))
    split_status <- ifelse(is.na(clones_s), NA_character_, "no_split")
    n_sup <- 0L; n_cand <- 0L

    if (is.na(skip_reason)) {
      ctx <- list(L = L, P = P, ref_mean = ref_mean, amp = amp_s, smp = smp, imb_score = imb_score,
                  depth_score = depth_score, region_scores = region_scores, ref_cols = ref_cols,
                  ref_threshold = ref_threshold, has_snps = n_het > 0,
                  snp_count = function(rows) sum(snp_row_amp %in% rows))
      queue <- lapply(snv_ids, function(id) list(id = id, root = id, cols = which(clones_s == id), depth = 1L))
      while (length(queue)) {
        node <- queue[[1]]; queue <- queue[-1]
        res <- .cns_test_clone(node, ctx, params)
        if (!is.null(res$evidence)) out_ev[[length(out_ev) + 1L]] <- res$evidence
        if (is.null(res$split)) next
        sp <- res$split
        if (identical(sp$status, "supported")) n_sup <- n_sup + 1L else n_cand <- n_cand + 1L
        lab_a <- paste0(node$id, "_cna"); lab_b <- paste0(node$id, "_cnb")
        final[sp$cols_event] <- lab_a; final[sp$cols_base] <- lab_b
        final[sp$cols_na] <- "unassigned_cn_missing"
        touched <- c(sp$cols_event, sp$cols_base, sp$cols_na)
        split_region[touched] <- sp$region; split_event[touched] <- sp$event
        post[sp$cols_event] <- sp$post_event; post[sp$cols_base] <- 1 - sp$post_base
        split_status[touched] <- sp$status
        if (node$depth < max_depth) {
          queue[[length(queue) + 1L]] <- list(id = lab_a, root = node$root, cols = sp$cols_event, depth = node$depth + 1L)
          queue[[length(queue) + 1L]] <- list(id = lab_b, root = node$root, cols = sp$cols_base, depth = node$depth + 1L)
        }
      }
      for (key in ls(ref_cache)) out_ref[[length(out_ref) + 1L]] <- ref_cache[[key]]$rows
    } else {
      say("  skipped: ", skip_reason)
    }

    out_assign[[smp]] <- data.frame(cell_id = cells[sidx], sample = smp, is_reference = is_ref[sidx],
      snv_clone = clones_s, cn_clone = final, cn_split_region = split_region, cn_split_event = split_event,
      cn_posterior = post, cn_split_status = split_status)
    after <- setdiff(unique(stats::na.omit(final)), "unassigned_cn_missing")
    out_status[[smp]] <- data.frame(sample = smp, depth_source = depth_source, n_reference_cells = length(ref_cols),
      n_amplicons_used = nrow(L), n_het_snps = n_het, reference_noise_sd_log2 = ref_noise,
      cn_splitting = if (is.na(skip_reason)) "ran" else "skipped", skip_reason = skip_reason,
      n_snv_clones = length(snv_ids), n_clones_after = length(after),
      n_splits_supported = n_sup, n_splits_candidate = n_cand,
      n_cells_unassigned_cn_missing = sum(final %in% "unassigned_cn_missing"))
  }
  bind <- function(x) if (length(x)) do.call(rbind, x) else data.frame()
  list(assignments = bind(unname(out_assign)), evidence = bind(out_ev),
       reference_calibration = bind(out_ref), sample_status = bind(unname(out_status)), parameters = params)
}

#' @title Read germline SNP calls from a Tapestri h5 file
#'
#' @description
#'
#' Reads per-cell VAF and depth for pass-filter single-nucleotide variants on the given amplicons whose
#' pseudo-bulk VAF is between 5\% and 95\% (candidate germline heterozygous SNPs, including ones in LOH
#' regions). Heterozygosity is decided later, in reference cells, by [infer_cn_subclones()].
#'
#' @param h5_path path to the Tapestri `.h5` file.
#' @param barcodes cell barcodes to return (columns), e.g. `colnames(sce)`.
#' @param amplicons CNV amplicon ids to keep, e.g. `rownames(altExp(sce, "CNV"))`.
#' @param bulk_af_range numeric(2); pseudo-bulk VAF (0-1) range for candidates.
#' @return list(vaf, dp, amplicon, id); `vaf`/`dp` are SNP x cell matrices (VAF 0-1).
#' @examples
#' h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
#' amplicons <- as.character(rhdf5::h5read(h5, "/assays/dna_read_counts/ca/id"))
#' barcodes <- as.character(rhdf5::h5read(h5, "/assays/dna_variants/ra/barcode"))
#' snps <- read_h5_germline_snps(h5, barcodes, amplicons, bulk_af_range = c(0, 1))
#' str(snps, max.level = 1)
#' @export
read_h5_germline_snps <- function(h5_path, barcodes, amplicons, bulk_af_range = c(0.05, 0.95)) {
  if (!requireNamespace("rhdf5", quietly = TRUE)) stop("rhdf5 is required.", call. = FALSE)
  ca <- function(n) rhdf5::h5read(h5_path, paste0("/assays/dna_variants/ca/", n))
  amp <- as.character(ca("amplicon")); filt <- as.integer(ca("filtered")); baf <- as.numeric(ca("Bulk_AF"))
  ref <- as.character(ca("REF")); alt <- as.character(ca("ALT")); ids <- as.character(ca("id"))
  if (max(baf, na.rm = TRUE) > 1.5) baf <- baf / 100
  keep <- which(filt == 0L & amp %in% amplicons & nchar(ref) == 1L & nchar(alt) == 1L & is.finite(baf) &
                  baf >= bulk_af_range[1] & baf <= bulk_af_range[2])
  empty <- list(vaf = matrix(NA_real_, 0, length(barcodes), dimnames = list(NULL, barcodes)),
                dp = matrix(NA_real_, 0, length(barcodes), dimnames = list(NULL, barcodes)),
                amplicon = character(0), id = character(0))
  if (!length(keep)) return(empty)
  b <- as.character(rhdf5::h5read(h5_path, "/assays/dna_variants/ra/barcode"))
  j <- match(barcodes, b)
  af <- rhdf5::h5read(h5_path, "/assays/dna_variants/layers/AF", index = list(keep, NULL))
  dp <- rhdf5::h5read(h5_path, "/assays/dna_variants/layers/DP", index = list(keep, NULL))
  if (ncol(af) != length(b)) { af <- t(af); dp <- t(dp) }
  A <- matrix(NA_real_, length(keep), length(barcodes), dimnames = list(ids[keep], barcodes)); D <- A
  A[, !is.na(j)] <- af[, j[!is.na(j)]]; D[, !is.na(j)] <- dp[, j[!is.na(j)]]
  if (max(A, na.rm = TRUE) > 1.5) A <- A / 100
  rhdf5::h5closeAll()
  list(vaf = A, dp = D, amplicon = amp[keep], id = ids[keep])
}

#' @title Add copy-number subclones to an `infer_clones()` result
#'
#' @description
#'
#' Runs [infer_cn_subclones()] on the SNV clones from [infer_clones()] and writes the accepted splits
#' back into the clone result, so downstream steps (clone reports, clone tables, patient reports) see
#' the CN subclones. A split SNV clone `C0009` is replaced by `C0009_cna` (carries the loss/LOH) and
#' `C0009_cnb` (does not); unsplit clones keep their label. Cells in a split clone that had no data in
#' the split region become `"Unassigned"`, like other unassignable cells. Cells never move between SNV
#' clones.
#'
#' Germline SNPs for the allele-imbalance evidence are read from the sample's Tapestri h5:
#' `h5_path` if given, otherwise `metadata(sce)$file_path` (set by [create_sce_from_h5()]). If no h5 is
#' available, SNP rows already in `sce` are used when they carry an amplicon id; otherwise only depth
#' evidence is available, so LOH cannot be tested.
#'
#' @param clone_res list returned by [infer_clones()] (with `sce` and `clone_info`).
#' @param h5_path character(1) or NULL; Tapestri h5 for germline SNPs (see Description).
#' @param snps optional pre-read SNP list (as from [read_h5_germline_snps()]); overrides `h5_path`.
#' @param cnv_altExp character(1); CNV altExp name.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... further arguments passed to [infer_cn_subclones()] (all thresholds).
#' @return `clone_res` with, in `clone_info`: `cell2clone` (final clones, including CN subclones),
#'   `cell2clone_snv` (the SNV clones before CN), updated `clone_summary` (split rows replaced by their
#'   CN subclones, with `snv_clone_id`, `cn_split_region`, `cn_split_event` and `cn_split_status`),
#'   `clone_fractions` and `clone_genotypes` (CN subclones inherit their SNV clone's genotype), and
#'   `cn_subclones` (the full [infer_cn_subclones()] result: assignments, evidence, reference
#'   calibration, per-sample status). `colData(sce)$clone_id` holds the final clones and
#'   `colData(sce)$snv_clone_id` the SNV clones. `clone_info$by_sample` keeps the SNV-level detail.
#'   If the CNV altExp is missing, the result is returned with `cell2clone_snv` added and
#'   `cn_subclones$sample_status$cn_splitting = "not run"`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#' fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
#' fit <- add_cn_subclones(fit, verbose = FALSE)
#' fit$clone_info$cn_subclones$sample_status
#' @export
add_cn_subclones <- function(clone_res, h5_path = NULL, snps = NULL, cnv_altExp = "CNV", verbose = TRUE, ...) {
  if (!is.list(clone_res) || is.null(clone_res$sce) || is.null(clone_res$clone_info$cell2clone)) {
    stop("clone_res must be an infer_clones() result with sce and clone_info$cell2clone.", call. = FALSE)
  }
  sce <- clone_res$sce; ci <- clone_res$clone_info
  cells <- colnames(sce)
  old <- setNames(as.character(ci$cell2clone[cells]), cells)
  old[is.na(old)] <- "Unassigned"
  ci$cell2clone_snv <- old
  SummarizedExperiment::colData(sce)$snv_clone_id <- unname(old)

  if (!cnv_altExp %in% SingleCellExperiment::altExpNames(sce)) {
    if (isTRUE(verbose)) message("CN subclones not run: no '", cnv_altExp, "' altExp.")
    ci$cn_subclones <- list(sample_status = data.frame(cn_splitting = "not run",
                                                       skip_reason = paste0("no '", cnv_altExp, "' altExp")))
    clone_res$sce <- sce; clone_res$clone_info <- ci
    return(clone_res)
  }

  if (is.null(snps)) {
    if (is.null(h5_path)) h5_path <- S4Vectors::metadata(sce)$file_path
    if (length(h5_path) == 1L && !is.na(h5_path) && file.exists(h5_path)) {
      if (isTRUE(verbose)) message("CN subclones: reading germline SNPs from ", h5_path)
      snps <- tryCatch(
        read_h5_germline_snps(h5_path, cells, rownames(SingleCellExperiment::altExp(sce, cnv_altExp))),
        error = function(e) {
          warning("Germline SNP read failed (", conditionMessage(e), "); depth evidence only.", call. = FALSE)
          NULL
        })
    } else if (isTRUE(verbose)) {
      message("CN subclones: no h5 file found for germline SNPs; using SNP rows in sce if annotated.")
    }
  }

  cn <- infer_cn_subclones(sce, old, snps = snps, cnv_altExp = cnv_altExp, verbose = verbose, ...)
  a <- cn$assignments
  m <- match(cells, a$cell_id)
  new_lab <- a$cn_clone[m]; snv_lab <- a$snv_clone[m]
  changed <- !is.na(new_lab) & !is.na(snv_lab) & new_lab != snv_lab
  new <- old
  new[changed] <- ifelse(new_lab[changed] == "unassigned_cn_missing", "Unassigned", new_lab[changed])
  cell_sample <- setNames(as.character(a$sample[m]), cells)

  cd <- SummarizedExperiment::colData(sce)
  cd$clone_id <- unname(new)
  cd$cn_split_region <- a$cn_split_region[m]
  cd$cn_split_event <- a$cn_split_event[m]
  cd$cn_split_status <- a$cn_split_status[m]
  SummarizedExperiment::colData(sce) <- cd
  ci$cell2clone <- new
  ci$cn_subclones <- cn

  split_parents <- unique(old[changed])
  if (length(split_parents)) {
    root_of <- function(x) sub("(_cn[ab])+$", "", x)
    children <- setdiff(unique(new[changed]), "Unassigned")
    info_for <- function(lab, smp) {
      i <- which(new == lab & cell_sample == smp)[1]
      if (is.na(i)) i <- which(new == lab)[1]
      list(region = cd$cn_split_region[i], event = cd$cn_split_event[i], status = cd$cn_split_status[i])
    }

    # clone_summary: replace each split SNV clone's row by its CN subclones (per sample).
    cs <- ci$clone_summary
    if (is.data.frame(cs) && nrow(cs) && "clone_id_final" %in% colnames(cs)) {
      cs$snv_clone_id <- cs$clone_id_final
      cs$cn_split_region <- NA_character_; cs$cn_split_event <- NA_character_
      cs$cn_split_status <- "no_split"
      smp_samples <- unique(stats::na.omit(cell_sample))
      rows <- list()
      for (r in seq_len(nrow(cs))) {
        row <- cs[r, , drop = FALSE]
        smp <- if ("sample" %in% colnames(cs) && row$sample %in% smp_samples) row$sample else NA_character_
        in_smp <- if (is.na(smp)) rep(TRUE, length(cells)) else cell_sample %in% smp
        kids <- if (row$clone_id_final %in% split_parents) {
          sort(unique(new[in_smp & old == row$clone_id_final & new != "Unassigned" & changed]))
        } else character(0)
        if (!length(kids)) { rows[[length(rows) + 1L]] <- row; next }
        for (k in kids) {
          kr <- row; inf <- info_for(k, smp)
          kr$clone_id_final <- k
          kr$n_cells <- sum(in_smp & new == k)
          kr$cn_split_region <- inf$region; kr$cn_split_event <- inf$event; kr$cn_split_status <- inf$status
          if ("inference_source" %in% colnames(kr)) kr$inference_source <- paste0(kr$inference_source, "+cn_split")
          rows[[length(rows) + 1L]] <- kr
        }
      }
      ci$clone_summary <- do.call(rbind, rows)
      rownames(ci$clone_summary) <- NULL
    }

    # clone_fractions: split each parent's fraction by its subclones' cell counts.
    fr <- ci$clone_fractions
    if (is.matrix(fr) && nrow(fr)) {
      add <- matrix(0, length(children), ncol(fr), dimnames = list(children, colnames(fr)))
      for (k in children) for (st in colnames(fr)) {
        p <- root_of(k)
        if (!p %in% rownames(fr)) next
        in_st <- if (st %in% cell_sample) cell_sample %in% st else rep(TRUE, length(cells))
        n_p <- sum(in_st & old == p)
        if (n_p > 0) add[k, st] <- fr[p, st] * sum(in_st & new == k) / n_p
      }
      fr <- rbind(fr, add)
      ci$clone_fractions <- fr[!(rownames(fr) %in% split_parents & !rownames(fr) %in% new), , drop = FALSE]
    }

    # clone_genotypes: CN subclones inherit their SNV clone's genotype column.
    g <- ci$clone_genotypes
    if (is.matrix(g) && ncol(g)) {
      add <- matrix(NA, nrow(g), length(children), dimnames = list(rownames(g), children))
      storage.mode(add) <- storage.mode(g)
      for (k in children) {
        j <- which(colnames(g) == root_of(k))
        if (length(j) == 1L || (length(j) > 1L && all(apply(g[, j, drop = FALSE], 1, function(x) length(unique(x)) == 1L)))) {
          add[, k] <- g[, j[1]]
        }
      }
      g <- cbind(g, add)
      ci$clone_genotypes <- g[, !(colnames(g) %in% split_parents & !colnames(g) %in% new), drop = FALSE]
    }
  }

  st <- cn$sample_status
  if (is.data.frame(ci$resolution_summary) && nrow(ci$resolution_summary) && is.data.frame(st) && nrow(st)) {
    k <- match(ci$resolution_summary$sample, st$sample)
    if (all(is.na(k)) && nrow(st) == 1L) k <- rep(1L, nrow(ci$resolution_summary))
    ci$resolution_summary$cn_splitting <- st$cn_splitting[k]
    ci$resolution_summary$n_clones_after_cn <- st$n_clones_after[k]
  }

  clone_res$sce <- sce; clone_res$clone_info <- ci
  clone_res
}

# Pipeline hook: run add_cn_subclones() without letting a CN failure lose the SNV clone result.
.run_cn_subclone_step <- function(clone_res, cn_subclone_args = list(), verbose = TRUE) {
  out <- tryCatch(
    do.call(add_cn_subclones, c(list(clone_res = clone_res, verbose = verbose), cn_subclone_args)),
    error = function(e) {
      warning("CN subclone step failed; keeping SNV clones: ", conditionMessage(e), call. = FALSE)
      clone_res$clone_info$cn_subclones <- list(sample_status = data.frame(cn_splitting = "error",
                                                                           skip_reason = conditionMessage(e)))
      clone_res
    })
  st <- out$clone_info$cn_subclones$sample_status
  if (isTRUE(verbose) && is.data.frame(st) && nrow(st) && "n_snv_clones" %in% colnames(st)) {
    for (i in seq_len(nrow(st))) {
      message("CN subclones ", st$sample[i], ": ", st$n_snv_clones[i], " -> ", st$n_clones_after[i],
              " clones (", st$cn_splitting[i], if (!is.na(st$skip_reason[i])) paste0(": ", st$skip_reason[i]), ")")
    }
  }
  out
}

# ---- internal helpers ---------------------------------------------------------------

.cns_blocks <- function(amp, size) {
  out <- list()
  for (ch in unique(amp$chrom)) {
    idx <- which(amp$chrom == ch)
    nb <- length(idx) %/% size
    if (nb) for (k in seq_len(nb)) out[[length(out) + 1L]] <- idx[((k - 1L) * size + 1L):(k * size)]
  }
  out
}

.cns_cell_medians <- function(m, min_frac) {
  if (!nrow(m)) return(rep(NA_real_, ncol(m)))
  n_ok <- colSums(is.finite(m))
  x <- matrixStats::colMedians(m, na.rm = TRUE)
  x[n_ok < max(1L, ceiling(min_frac * nrow(m)))] <- NA_real_
  x
}

# Robust scale with fallbacks (discrete allele-imbalance values can give MAD = 0).
.cns_scale <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3L) return(NA_real_)
  s <- stats::mad(x)
  if (!is.finite(s) || s <= 0) s <- stats::IQR(x) / 1.349
  if (!is.finite(s) || s <= 0) s <- stats::sd(x)
  if (!is.finite(s) || s <= 0) NA_real_ else s
}

.cns_gmm <- function(x, max_iter = 200L, tol = 1e-6) {
  n <- length(x)
  if (n < 6L || stats::sd(x) == 0) return(NULL)
  mu1 <- mean(x); s1 <- sqrt(mean((x - mu1)^2))
  ll1 <- sum(stats::dnorm(x, mu1, s1, log = TRUE))
  best <- NULL
  for (q in c(0.15, 0.5, 0.85)) {
    thr <- stats::quantile(x, q, names = FALSE)
    lo <- x[x <= thr]; hi <- x[x > thr]
    if (length(lo) < 2L || length(hi) < 2L) next
    m <- c(mean(lo), mean(hi)); p <- length(hi) / n
    s <- sqrt((sum((lo - m[1])^2) + sum((hi - m[2])^2)) / n)
    ll_old <- -Inf
    for (it in seq_len(max_iter)) {
      s <- max(s, 0.01 * s1)
      a <- log(1 - p) + stats::dnorm(x, m[1], s, log = TRUE)
      b <- log(p) + stats::dnorm(x, m[2], s, log = TRUE)
      mx <- pmax(a, b); lse <- mx + log(exp(a - mx) + exp(b - mx))
      ll <- sum(lse)
      r <- exp(b - lse)
      p <- min(max(mean(r), 1e-6), 1 - 1e-6)
      m <- c(sum((1 - r) * x) / sum(1 - r), sum(r * x) / sum(r))
      s <- sqrt(sum((1 - r) * (x - m[1])^2 + r * (x - m[2])^2) / n)
      if (abs(ll - ll_old) < tol * n) break
      ll_old <- ll
    }
    if (is.null(best) || ll > best$ll) best <- list(ll = ll, m = m, s = max(s, 0.01 * s1), p = p, r = r)
  }
  if (is.null(best)) return(NULL)
  if (best$m[1] > best$m[2]) { best$m <- rev(best$m); best$p <- 1 - best$p; best$r <- 1 - best$r }
  bic1 <- -2 * ll1 + 2 * log(n); bic2 <- -2 * best$ll + 4 * log(n)
  list(delta_bic = bic1 - bic2, mu = best$m, sigma = best$s, p_high = best$p,
       post_high = best$r, high = best$r >= 0.5, D = abs(diff(best$m)) / best$s)
}

.cns_kappa <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]
  if (length(a) < 2L) return(NA_real_)
  po <- mean(a == b); pa <- mean(a); pb <- mean(b)
  pe <- pa * pb + (1 - pa) * (1 - pb)
  if (pe >= 1) return(NA_real_)
  (po - pe) / (1 - pe)
}

.cns_segments <- function(cn_mean, amp, alpha, seed) {
  y <- log2(pmax(cn_mean, 0.05) / 2)
  ok <- is.finite(y)
  if (sum(ok) < 2L) return(data.frame())
  obj <- DNAcopy::CNA(y[ok], chrom = amp$chrom[ok], maploc = amp$start[ok],
                      data.type = "logratio", sampleid = "clone", presorted = TRUE)
  seg <- withr::with_seed(seed, suppressMessages(DNAcopy::segment(obj, alpha = alpha, verbose = 0)))
  out <- seg$output
  rows <- which(ok); pos <- 0L
  idx <- lapply(seq_len(nrow(out)), function(i) { r <- rows[pos + seq_len(out$num.mark[i])]; pos <<- pos + out$num.mark[i]; r })
  res <- data.frame(chrom = as.character(out$chrom), start = out$loc.start, n_amplicons = out$num.mark)
  res$rows <- idx
  res
}

.cns_wilcox <- function(a, b, alternative) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (length(a) < 3L || length(b) < 3L) return(NA_real_)
  suppressWarnings(stats::wilcox.test(a, b, alternative = alternative)$p.value)
}

.cns_test_clone <- function(node, ctx, p) {
  cols <- node$cols; n_clone <- length(cols)
  if (n_clone < 2L * p$min_group_cells) return(list(evidence = NULL, split = NULL))
  amp <- ctx$amp
  cn_mean <- 2 * rowMeans(ctx$P[, cols, drop = FALSE], na.rm = TRUE) / ctx$ref_mean
  segs <- .cns_segments(cn_mean, amp, p$segment_alpha, p$seed)
  if (!nrow(segs)) return(list(evidence = NULL, split = NULL))
  segs <- segs[segs$n_amplicons >= p$min_amplicons, , drop = FALSE]
  if (!nrow(segs)) return(list(evidence = NULL, split = NULL))
  clone_cn <- vapply(segs$rows, function(r) stats::median(cn_mean[r], na.rm = TRUE), numeric(1))
  # Clone-level LOH fraction from allele imbalance.
  loh_frac <- vapply(segs$rows, function(r) {
    bc <- ctx$imb_score(r, cols, adjust = FALSE); br <- ctx$imb_score(r, ctx$ref_cols, adjust = FALSE)
    if (sum(is.finite(bc)) < p$snp_min_cells || sum(is.finite(br)) < p$snp_min_cells) return(NA_real_)
    (mean(bc, na.rm = TRUE) - mean(br, na.rm = TRUE)) / (p$loh_full_imbalance - mean(br, na.rm = TRUE))
  }, numeric(1))
  inr <- function(x, r) is.finite(x) & x >= r[1] & x <= r[2]
  n_snp_seg <- vapply(segs$rows, ctx$snp_count, numeric(1))
  event <- ifelse(inr(clone_cn, p$loss_cn_range), "loss",
                  ifelse(isTRUE(p$test_loh) & inr(clone_cn, p$loh_cn_range) & inr(loh_frac, p$loh_frac_range) &
                           n_snp_seg >= p$loh_min_snps, "loh", NA))
  cal <- ctx$ref_threshold(n_clone, segs$rows[!is.na(event)])
  ev <- vector("list", nrow(segs)); tests <- vector("list", nrow(segs))
  for (i in seq_len(nrow(segs))) {
    r <- segs$rows[[i]]
    base <- data.frame(sample = ctx$smp, snv_clone = node$root, tested_clone = node$id, depth = node$depth,
      chrom = segs$chrom[i], start = min(amp$start[r]), end = max(amp$end[r]), n_amplicons = length(r),
      n_het_snps = ctx$snp_count(r),
      clone_cells = n_clone, clone_cn = clone_cn[i], clone_loh_frac = loh_frac[i],
      candidate = !is.na(event[i]), event = event[i])
    s <- data.frame(n_scored = NA_integer_, delta_bic = NA_real_, separation_D = NA_real_, ref_max_D = NA_real_,
      cn_event = NA_real_, cn_base = NA_real_, delta_cn = NA_real_, imb_event = NA_real_, imb_base = NA_real_,
      n_event = NA_integer_, n_base = NA_integer_, split_half_kappa = NA_real_,
      pass_bic = NA, pass_separation = NA, pass_cn = NA, pass_size = NA, pass_split_half = NA, pass_reference = NA,
      p_depth = NA_real_, p_imbalance = NA_real_, snp_cells_event = NA_integer_, snp_cells_base = NA_integer_,
      accepted = FALSE, status = if (is.na(event[i])) "not_candidate" else "rejected", note = "")
    if (!is.na(event[i])) {
      sc <- ctx$region_scores(r, cols)
      x <- if (event[i] == "loss") sc$loss else sc$loh
      ok <- is.finite(x)
      fit <- if (sum(ok) >= 2L * p$min_group_cells) .cns_gmm(x[ok]) else NULL
      if (is.null(fit)) {
        s$note <- if (event[i] == "loh" && !ctx$has_snps) "no het SNPs" else "too few cells with data"
      } else {
        okc <- cols[ok]; c_ev <- okc[fit$high]; c_bs <- okc[!fit$high]   # high score = carries loss/LOH
        d_ev <- ctx$depth_score(r, c_ev); d_bs <- ctx$depth_score(r, c_bs)
        b_ev <- ctx$imb_score(r, c_ev); b_bs <- ctx$imb_score(r, c_bs)
        s$n_scored <- sum(ok); s$delta_bic <- fit$delta_bic; s$separation_D <- fit$D
        s$ref_max_D <- if (event[i] == "loss") cal$D_loss else cal$D_loh
        s$cn_event <- 2 * 2^stats::median(d_ev, na.rm = TRUE); s$cn_base <- 2 * 2^stats::median(d_bs, na.rm = TRUE)
        s$delta_cn <- s$cn_base - s$cn_event
        s$imb_event <- mean(b_ev, na.rm = TRUE); s$imb_base <- mean(b_bs, na.rm = TRUE)
        s$n_event <- length(c_ev); s$n_base <- length(c_bs)
        s$snp_cells_event <- sum(is.finite(b_ev)); s$snp_cells_base <- sum(is.finite(b_bs))
        # Split-half: odd vs even amplicons for depth, alternate SNPs for allele imbalance.
        so <- ctx$region_scores(r[c(TRUE, FALSE)], okc, r, 1L); se <- ctx$region_scores(r[c(FALSE, TRUE)], okc, r, 2L)
        xo <- if (event[i] == "loss") so$loss else so$loh; xe <- if (event[i] == "loss") se$loss else se$loh
        both <- is.finite(xo) & is.finite(xe)
        if (sum(both) >= 2L * p$min_group_cells) {
          fo <- .cns_gmm(xo[both]); fe <- .cns_gmm(xe[both])
          if (!is.null(fo) && !is.null(fe)) s$split_half_kappa <- .cns_kappa(fo$high, fe$high)
        }
        sz <- min(s$n_event, s$n_base)
        s$pass_bic <- isTRUE(fit$delta_bic >= p$min_delta_bic)
        s$pass_separation <- isTRUE(fit$D >= p$min_separation_D)
        s$pass_cn <- if (event[i] == "loss") isTRUE(s$delta_cn >= p$delta_cn_range[1] && s$delta_cn <= p$delta_cn_range[2]) else
          isTRUE(abs(s$delta_cn) <= p$loh_max_delta_cn && (s$imb_event - s$imb_base) >= p$min_baf_shift)
        s$pass_size <- sz >= p$min_group_cells && sz / n_clone >= p$min_group_frac
        s$pass_split_half <- isTRUE(s$split_half_kappa >= p$min_split_half_kappa)
        s$pass_reference <- isTRUE(fit$D > s$ref_max_D)
        s$p_depth <- .cns_wilcox(d_ev, d_bs, "less"); s$p_imbalance <- .cns_wilcox(b_ev, b_bs, "greater")
        s$accepted <- s$pass_bic && s$pass_separation && s$pass_cn && s$pass_size && s$pass_split_half && s$pass_reference
        if (s$accepted) {
          imb_ok <- isTRUE(s$p_imbalance < p$snp_p_max) && min(s$snp_cells_event, s$snp_cells_base) >= p$snp_min_cells
          s$status <- if (event[i] == "loh") "supported" else if (imb_ok && isTRUE(s$p_depth < p$snp_p_max)) "supported" else "candidate"
          s$note <- if (s$status == "supported") "depth and allele imbalance agree" else "allele imbalance missing or not significant"
          if (event[i] == "loh") s$note <- "allele imbalance shift; copy change not resolved (gains are not detectable by depth)"
          tests[[i]] <- list(cols_event = c_ev, cols_base = c_bs, cols_na = cols[!ok],
                             post_event = fit$post_high[fit$high], post_base = fit$post_high[!fit$high],
                             status = s$status, event = event[i], score = fit$delta_bic / sum(ok),
                             supported = s$status == "supported")
        } else {
          fl <- c(bic = s$pass_bic, separation = s$pass_separation, copy_or_imbalance = s$pass_cn, size = s$pass_size,
                  split_half = s$pass_split_half, reference = s$pass_reference)
          s$note <- paste("failed:", paste(names(fl)[!fl], collapse = ","))
        }
      }
    }
    ev[[i]] <- cbind(base, s)
  }
  ev <- do.call(rbind, ev); ev$applied <- FALSE
  acc <- which(!vapply(tests, is.null, logical(1)))
  if (!length(acc)) return(list(evidence = ev, split = NULL))
  sup <- vapply(tests[acc], function(z) z$supported, logical(1))
  sc <- vapply(tests[acc], function(z) z$score, numeric(1))
  pick <- acc[order(!sup, -sc)[1]]
  ev$applied[pick] <- TRUE
  sp <- tests[[pick]]
  sp$region <- sprintf("%s:%d-%d", ev$chrom[pick], as.integer(ev$start[pick]), as.integer(ev$end[pick]))
  list(evidence = ev, split = sp)
}
