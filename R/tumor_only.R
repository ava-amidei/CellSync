# tumor_only.R
#
# Two things, for samples where the reference arm cannot do its job:
#
#   check_reference_arm()        flag the sample at classification time
#   call_variants_tumor_only()   an annotation-based fallback caller
#
# WHY THIS EXISTS. classify_variants_and_collect() separates somatic from germline by
# contrasting tumour cells against reference cells. Every gate in is_somatic_base is that
# contrast. When a sample has no reference cells -- a CD138-sorted well, a classification
# that collapsed to "ambiguous", clusters that never separated -- the contrast is
# undefined, and the pipeline currently produces zero calls with no explanation. Four
# samples in this cohort were dropped for exactly that reason.
#
# WHAT THE FALLBACK CAN AND CANNOT DO. Without a matched normal, germline and truncal
# somatic variants are not separable in principle: both sit in ~100% of the cells you
# have. The fallback does not pretend otherwise. It sorts variants into:
#
#   somatic_candidate     present in a subset of cells -> cannot be germline
#   germline_or_truncal   present in ~all cells -> germline OR a truncal driver, unresolved
#   hotspot_truncal       as above, but a COSMIC/ClinVar-pathogenic site
#   likely_germline       population allele frequency above threshold
#   fail_qc               too few evaluable cells or carriers
#
# Only `somatic_candidate` is a positive statement, and it is a CANDIDATE. Nothing here
# is equivalent to a reference-based somatic call and it must not be reported as one.
#
# ON THE POPULATION-FREQUENCY FILTER. It is weaker than it sounds with the annotation set
# currently in use. exac03 populates ExAC_ALL for only ~5% of panel variants, and absence
# from ExAC is not evidence of somatic origin -- a private germline SNP is absent by
# definition. The filter removes the handful of common polymorphisms and no more. The
# work of separating germline from somatic is done by the CARRIER FRACTION across cells,
# which is single-cell-specific and needs no database. Add gnomAD to the ANNOVAR
# protocols to strengthen the frequency arm; check_annotation_sources() reports what is
# actually present.

# ---------------------------------------------------------------------------
# Reference-arm check
# ---------------------------------------------------------------------------

#' @title Check whether a sample's reference arm can support somatic calling
#'
#' @description
#' Run after cell classification. Reports, per sample, whether the cells labelled
#' `reference` are numerous enough and clean enough to serve as a germline comparator,
#' and warns when they are not. Called automatically at the end of
#' `assign_cell_types()`/`rescue_recluster_assign()`; also usable standalone on a saved
#' SCE.
#'
#' Four failure modes are distinguished, because the remedy differs:
#'
#' \describe{
#'   \item{`no_reference`}{Zero reference cells. Either a sorted, near-pure tumour
#'     sample or a classification that collapsed. Somatic and LOH calling are impossible;
#'     CNV and clone inference still run (see Details).}
#'   \item{`low_reference`}{Below `min_ref_cells`. Calling runs but is badly
#'     underpowered -- see the detection limit in the returned table.}
#'   \item{`poor_separation`}{Mean silhouette below `min_silhouette`. The clusters the
#'     labels were derived from do not actually separate, so the labels are arbitrary.}
#'   \item{`contaminated_reference`}{A variant carried by most tumour cells is also
#'     carried by a substantial fraction of reference cells. The reference arm contains
#'     tumour; see `reference_purity_qc()` semantics in the diagnosis document.}
#' }
#'
#' @details
#' What still runs without a reference arm: QC, liftover, ANNOVAR, protein and VDJ
#' processing, clone inference (`infer_clones()` falls back to
#' `calibration_source = "tumor_neutral_fallback"`), and CNV *if*
#' `allow_algorithmic_ref = TRUE` -- though in a near-pure tumour the algorithmic
#' reference is the tumour's own modal karyotype, so copy number becomes relative to the
#' dominant clone and truncal gains/losses disappear.
#'
#' What does not run: somatic calling and LOH.
#'
#' @param sce SingleCellExperiment with a cell-classification column.
#' @param sample_col character(1); colData column holding the sample ID.
#' @param class_col character(1); colData column holding tumor/reference labels.
#' @param min_ref_cells integer(1); below this, calling is flagged as underpowered.
#' @param min_ref_cells_hard integer(1); below this, the reference arm is unusable.
#' @param min_silhouette numeric(1); mean silhouette below this is poor separation.
#' @param contamination_tumor_min numeric(1); tumour carrier fraction defining a
#'   tumour-clonal variant for the contamination check.
#' @param contamination_ref_min numeric(1); reference carrier fraction above which the
#'   reference arm is flagged as contaminated.
#' @param max_ref_tumor_v numeric(1); fraction of reference cells sharing the tumour's
#'   dominant heavy-chain V gene above which the reference arm is flagged.
#' @param min_phenotype_separation numeric(1); the largest absolute tumour-vs-reference
#'   difference in mean CLR across all protein markers must exceed this. Below it, the two
#'   arms are the same population split in two.
#' @param umap_df data.frame or NULL; optional `cell`/`UMAP1`/`UMAP2` coordinates for the
#'   separation check. Defaults to the embedding stored by cell classification.
#' @param warn logical(1); emit a `warning()` for each failing sample.
#' @param verbose logical(1); print a per-sample summary.
#' @return data.frame, one row per sample, with cell counts, `mean_silhouette`,
#'   contamination statistics, `detection_limit`, `status` and `recommendation`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' check_reference_arm(sce, warn = FALSE, verbose = FALSE)
#' @export
check_reference_arm <- function(sce,
                                sample_col = "Sample",
                                class_col = "cell_classification",
                                min_ref_cells = 50L,
                                min_ref_cells_hard = 20L,
                                min_silhouette = 0.10,
                                contamination_tumor_min = 0.80,
                                                          contamination_ref_min = 0.10,
                                max_ref_tumor_v = 0.60,
                                min_phenotype_separation = 0.40,
                                umap_df = NULL,
                                warn = TRUE,
                                verbose = TRUE) {

  .validate_sce(sce, "check_reference_arm")
  .validate_character_scalar(sample_col, "sample_col")
  .validate_character_scalar(class_col, "class_col")
  .validate_integer_scalar(min_ref_cells, "min_ref_cells", min = 0)
  .validate_integer_scalar(min_ref_cells_hard, "min_ref_cells_hard", min = 0)
  .validate_numeric_scalar(min_silhouette, "min_silhouette")
  .validate_logical_scalar(warn, "warn")
  .validate_logical_scalar(verbose, "verbose")

  cd <- SummarizedExperiment::colData(sce)

  # An unclassified SCE is a legitimate input, not an error: a sample can be rebuilt from
  # h5 specifically to reach the tumour-only caller, which needs no labels. Report it as a
  # status so the caller can branch, rather than stopping the run.
  if (!class_col %in% colnames(cd)) {
    out <- data.frame(
      sample = if (sample_col %in% colnames(cd)) as.character(cd[[sample_col]])[1] else "sample",
      n_cells = ncol(sce), n_tumor = NA_integer_, n_reference = NA_integer_,
      n_ambiguous = NA_integer_, mean_silhouette = NA_real_,
      contam_variant = NA_character_, contam_gene = NA_character_,
      contam_tumor_carrier = NA_real_, contam_ref_carrier = NA_real_,
      ref_frac_tumorV = NA_real_, phenotype_separation = NA_real_,
      ref_minus_tum_CD138 = NA_real_, ref_minus_tum_CD45 = NA_real_,
      detection_limit = NA_real_, status = "no_classification", flag_reasons = "",
      recommendation = sprintf(
        "colData$%s is absent, so there is no reference arm at all. Somatic and LOH calling are not possible. call_variants_tumor_only() runs on this object and will use every cell.",
        class_col),
      stringsAsFactors = FALSE)
    if (isTRUE(warn)) {
      warning(sprintf("check_reference_arm(): sample '%s' -- NO_CLASSIFICATION (%d cells).\n  %s",
                      out$sample, out$n_cells, out$recommendation), call. = FALSE)
    }
    if (isTRUE(verbose)) {
      .vmsg(TRUE, sprintf("  [reference arm] %-28s %-24s %d cells, unclassified",
                          out$sample, out$status, out$n_cells))
    }
    return(out)
  }

  cls <- as.character(cd[[class_col]])
  smp <- if (sample_col %in% colnames(cd)) as.character(cd[[sample_col]]) else rep("sample", ncol(sce))
  smp[is.na(smp)] <- "sample"

  if (is.null(umap_df)) umap_df <- S4Vectors::metadata(sce)$cell_classification_umap

  has_ngt <- "NGT" %in% SummarizedExperiment::assayNames(sce)
  NGT <- if (has_ngt) as.matrix(SummarizedExperiment::assay(sce, "NGT")) else NULL

  rows <- list()
  for (s in unique(smp)) {
    idx <- which(smp == s)
    c_s <- cls[idx]
    n_t <- sum(c_s == "tumor", na.rm = TRUE)
    n_r <- sum(c_s == "reference", na.rm = TRUE)
    n_a <- sum(c_s == "ambiguous", na.rm = TRUE)

    ## --- separation ---
    sil <- NA_real_
    if (!is.null(umap_df) && is.data.frame(umap_df) &&
        all(c("cell", "UMAP1", "UMAP2") %in% colnames(umap_df))) {
      m <- match(colnames(sce)[idx], umap_df$cell)
      keep <- !is.na(m)
      if (sum(keep) >= 3) {
        sil <- tryCatch(
          .cohort_silhouette_summary(umap_df[m[keep], , drop = FALSE], c_s[keep])$mean_silhouette,
          error = function(e) NA_real_)
      }
    }

    ## --- contamination ---
    worst_gene <- NA_character_; worst_var <- NA_character_
    tum_carr <- NA_real_; ref_carr <- NA_real_
    if (!is.null(NGT) && n_t > 0 && n_r > 0) {
      Tm <- NGT[, idx[c_s == "tumor"], drop = FALSE]
      Rm <- NGT[, idx[c_s == "reference"], drop = FALSE]
      ev_t <- .row_sums(Tm != 3); ev_r <- .row_sums(Rm != 3)
      pt <- .row_sums(matrix(Tm %in% c(1, 2), nrow = nrow(Tm))) / pmax(1, ev_t)
      pr <- .row_sums(matrix(Rm %in% c(1, 2), nrow = nrow(Rm))) / pmax(1, ev_r)
      ok <- ev_t >= max(5, 0.3 * n_t) & ev_r >= max(5, 0.3 * n_r)
      # upper bound excludes true germline, which sits near 1.0 in both arms
      cand <- which(ok & pt >= contamination_tumor_min &
                      pr >= contamination_ref_min & pr <= 0.60)
      if (length(cand)) {
        w <- cand[which.max(pr[cand])]
        worst_var <- rownames(sce)[w]
        worst_gene <- as.character(SummarizedExperiment::rowData(sce)$Gene.refGene[w])
        tum_carr <- round(pt[w], 3); ref_carr <- round(pr[w], 3)
      }
    }

    ## --- phenotype and clonotype checks ---
    #
    # The genotype check above cannot see the worst case. It looks for a variant that is
    # frequent in tumour and moderately frequent in reference, with an upper bound to
    # exclude germline. If the reference arm is *entirely* tumour, a truncal variant sits
    # at the same high frequency in BOTH arms and is discarded as germline -- the check
    # comes back clean on the most badly broken sample. TAP-0382 passed on genotype alone
    # while 91% of its "reference" cells carried the tumour's heavy-chain V gene and its
    # two arms differed by under 0.3 CLR on every plasma-cell marker.
    #
    # So also ask the two questions genotype cannot: do the arms look different, and do
    # the reference cells carry the tumour's clonotype?
    d_cd138 <- d_cd45 <- pheno_sep <- NA_real_
    if (n_t > 0 && n_r > 0 && "Protein" %in% altExpNames(sce)) {
      pr_ae <- altExp(sce, "Protein")
      an <- if ("clr" %in% assayNames(pr_ae)) "clr" else assayNames(pr_ae)[1]
      A <- as.matrix(SummarizedExperiment::assay(pr_ae, an))[, idx, drop = FALSE]
      ti <- c_s == "tumor"; ri <- c_s == "reference"
      dlt <- function(pat) { i <- grep(pat, rownames(A))
        if (!length(i)) return(NA_real_)
        mean(A[i[1], ri], na.rm = TRUE) - mean(A[i[1], ti], na.rm = TRUE) }
      d_cd138 <- dlt("CD138"); d_cd45 <- dlt("^CD45")
      # largest absolute arm-to-arm difference over all markers: how distinguishable the
      # two arms are at all. Two labels carved out of one population differ by very little.
      dd <- abs(rowMeans(A[, ri, drop = FALSE], na.rm = TRUE) -
                rowMeans(A[, ti, drop = FALSE], na.rm = TRUE))
      pheno_sep <- if (all(is.na(dd))) NA_real_ else max(dd, na.rm = TRUE)
    }

    ref_tumorV <- NA_real_
    ch <- as.character(cd$PrimaryHeavyClonotype)
    if (!is.null(ch) && any(!is.na(ch[idx])) && n_r > 0) {
      cs <- ch[idx]
      topv <- names(sort(table(sub("\\|.*", "", cs[!is.na(cs)])), decreasing = TRUE))[1]
      ref_tumorV <- mean(sub("\\|.*", "", cs[c_s == "reference"]) == topv, na.rm = TRUE)
    }

    ## --- detection limit: smallest clone fraction reaching p <= 0.01 ---
    det <- NA_real_
    if (n_t >= 5 && n_r >= 5) {
      for (f in seq(0.01, 1, by = 0.005)) {
        k <- ceiling(f * n_t)
        p <- tryCatch(stats::fisher.test(matrix(c(k, n_t - k, 0, n_r), 2),
                                         alternative = "greater")$p.value,
                      error = function(e) NA_real_)
        if (!is.na(p) && p <= 0.01) { det <- f; break }
      }
    }

    ## --- verdict ---
    # Three independent ways the reference arm can be tumour, any one of which is enough:
    # a shared tumour-clonal variant, the tumour's clonotype, or a phenotype that is
    # simply not distinguishable from the tumour arm.
    contam_geno  <- isTRUE(ref_carr >= contamination_ref_min)
    contam_clono <- isTRUE(ref_tumorV >= max_ref_tumor_v)
    contam_pheno <- isTRUE(pheno_sep < min_phenotype_separation) ||
                    (isTRUE(d_cd138 > 0) && isTRUE(d_cd45 < 0))

    status <- "ok"
    if (n_r == 0) status <- "no_reference"
    else if (n_r < min_ref_cells_hard) status <- "no_reference"
    else if (contam_geno || contam_clono || contam_pheno) status <- "contaminated_reference"
    else if (is.finite(sil) && sil < min_silhouette) status <- "poor_separation"
    else if (n_r < min_ref_cells) status <- "low_reference"
    if (n_t == 0 && n_r == 0) status <- "no_reference"

    reasons <- paste(c(
      if (contam_geno)  sprintf("tumour-clonal variant in %.0f%% of reference cells", 100 * ref_carr),
      if (contam_clono) sprintf("%.0f%% of reference cells carry the tumour's heavy V gene", 100 * ref_tumorV),
      if (isTRUE(pheno_sep < min_phenotype_separation))
        sprintf("arms differ by only %.2f CLR at most across all markers", pheno_sep),
      if (isTRUE(d_cd138 > 0) && isTRUE(d_cd45 < 0))
        "reference is CD138-higher and CD45-lower than tumour (inverted)"), collapse = "; ")

    rec <- switch(status,
      no_reference = "Somatic and LOH calling are not possible. Use call_variants_tumor_only(). CNV needs allow_algorithmic_ref = TRUE and becomes relative to the dominant clone; infer_clones() runs unchanged.",
      contaminated_reference = "The reference arm contains tumour cells (see flag_reasons). Re-label with assign_cell_types(assignment_mode = 'manual'), or drop the carriers, then re-run somatic AND CNV. Treat existing calls as unreliable.",
      poor_separation = "Clusters do not separate, so the labels are arbitrary. Re-cluster (higher leiden_resolution, different protein_assay) or use call_variants_tumor_only().",
      low_reference = sprintf("Only %d reference cells; calling runs but resolves nothing below ~%s clone fraction. Report the detection limit alongside the calls.",
                              n_r, if (is.na(det)) "NA" else paste0(round(100 * det, 1), "%")),
      "ok")

    rows[[length(rows) + 1]] <- data.frame(
      sample = s, n_cells = length(idx), n_tumor = n_t, n_reference = n_r,
      n_ambiguous = n_a, mean_silhouette = round(sil, 3),
      contam_variant = worst_var, contam_gene = worst_gene,
      contam_tumor_carrier = tum_carr, contam_ref_carrier = ref_carr,
      ref_frac_tumorV = round(ref_tumorV, 3), phenotype_separation = round(pheno_sep, 3),
      ref_minus_tum_CD138 = round(d_cd138, 3), ref_minus_tum_CD45 = round(d_cd45, 3),
      detection_limit = if (is.na(det)) NA_real_ else round(det, 3),
      status = status, flag_reasons = reasons, recommendation = rec,
      stringsAsFactors = FALSE)
  }

  out <- do.call(rbind, rows)
  bad <- out[out$status != "ok", , drop = FALSE]

  if (isTRUE(warn) && nrow(bad)) {
    for (i in seq_len(nrow(bad))) {
      warning(sprintf(
        "check_reference_arm(): sample '%s' -- %s (tumour %d / reference %d%s).\n  %s",
        bad$sample[i], toupper(bad$status[i]), bad$n_tumor[i], bad$n_reference[i],
        if (is.finite(bad$mean_silhouette[i])) sprintf(", silhouette %.2f", bad$mean_silhouette[i]) else "",
        bad$recommendation[i]), call. = FALSE)
    }
  }
  if (isTRUE(verbose)) {
    for (i in seq_len(nrow(out))) {
      .vmsg(TRUE, sprintf("  [reference arm] %-28s %-24s tumour %5d / reference %5d",
                          out$sample[i], out$status[i], out$n_tumor[i], out$n_reference[i]))
    }
  }
  S4Vectors::metadata(sce)$reference_arm_qc <- out
  out
}

# ---------------------------------------------------------------------------
# Which germline databases are actually present
# ---------------------------------------------------------------------------

#' @title Report which population-frequency annotations are available
#'
#' @description
#' The tumour-only caller leans on population allele frequency to remove common germline
#' variants. This reports which frequency columns are present in `rowData(sce)` and how
#' many variants each one actually annotates, so a weak filter is visible rather than
#' silently ineffective.
#'
#' @param sce SingleCellExperiment carrying ANNOVAR annotations.
#' @param pop_af_cols character vector; candidate frequency columns, best first.
#' @param verbose logical(1); print the summary.
#' @return data.frame with `column`, `present`, `n_annotated`, `frac_annotated`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' check_annotation_sources(sce, verbose = FALSE)
#' @export
check_annotation_sources <- function(sce,
                                     pop_af_cols = c("gnomAD_exome_ALL", "gnomad41_exome_AF",
                                                     "gnomAD_genome_ALL", "gnomad312_AF",
                                                     "AF", "ExAC_ALL", "X1000g2015aug_all"),
                                     verbose = TRUE) {
  .validate_sce(sce, "check_annotation_sources")
  rd <- SummarizedExperiment::rowData(sce)
  n <- nrow(rd)
  rows <- lapply(pop_af_cols, function(cn) {
    present <- cn %in% colnames(rd)
    k <- 0L
    if (present) {
      v <- suppressWarnings(as.numeric(as.character(rd[[cn]])))
      k <- sum(!is.na(v))
    }
    data.frame(column = cn, present = present, n_annotated = k,
               frac_annotated = if (n > 0) round(k / n, 4) else NA_real_,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  best <- out[out$present & out$n_annotated > 0, , drop = FALSE]
  if (isTRUE(verbose)) {
    .vmsg(TRUE, "Population-frequency annotations present:")
    if (!nrow(best)) {
      .vmsg(TRUE, "  NONE. The frequency filter will do nothing; calls rest entirely on carrier fraction.")
    } else {
      for (i in seq_len(nrow(best))) {
        .vmsg(TRUE, sprintf("  %-20s %6d / %d variants (%.1f%%)", best$column[i],
                            best$n_annotated[i], n, 100 * best$frac_annotated[i]))
      }
      if (!any(grepl("gnomad", best$column, ignore.case = TRUE))) {
        .vmsg(TRUE, "  No gnomAD. ExAC alone annotates a small minority of panel variants.")
        .vmsg(TRUE, "  Add 'gnomad41_exome' (operation 'f') to annovar_protocols to strengthen this.")
      }
    }
  }
  out
}

# ---------------------------------------------------------------------------
# Tumour-only variant calling
# ---------------------------------------------------------------------------

#' @title Annotation-based variant calling without a reference arm
#'
#' @description
#' Fallback for samples where `check_reference_arm()` returns `no_reference` or
#' `poor_separation`. Classifies variants using population allele frequency, COSMIC and
#' ClinVar membership, and the fraction of cells carrying the variant -- no
#' tumour-vs-reference contrast.
#'
#' The carrier fraction is what does most of the work, and it is single-cell specific:
#' a germline variant is present in essentially every cell, whereas a subclonal somatic
#' variant is present in a subset. A variant in ~100\% of cells is therefore germline OR a
#' truncal somatic driver, and those two cannot be told apart without a matched normal --
#' such variants are returned as `germline_or_truncal`, not as calls.
#'
#' @section Output categories:
#' \describe{
#'   \item{`somatic_candidate`}{Carrier fraction below `germline_carrier_min`, population
#'     AF below `pop_af_max`, passes QC. Too few carriers to be germline. **A candidate,
#'     not a validated somatic call.**}
#'   \item{`hotspot_truncal`}{Carrier fraction at or above `germline_carrier_min` but the
#'     site is COSMIC-listed or ClinVar pathogenic. Plausible truncal driver; confirm
#'     against bulk before reporting.}
#'   \item{`germline_or_truncal`}{Carrier fraction at or above `germline_carrier_min`,
#'     no hotspot evidence. Unresolvable without a matched normal.}
#'   \item{`likely_germline`}{Population AF above `pop_af_max`.}
#'   \item{`fail_qc`}{Too few evaluable cells or carriers.}
#' }
#'
#' @param sce SingleCellExperiment with NGT/DP/GQ/VAF assays and ANNOVAR annotations.
#' @param sample_col character(1); colData column holding the sample ID.
#' @param class_col character(1) or NULL; classification column. When present, only cells
#'   labelled `tumor_label` are used; when absent or when the sample has no such cells,
#'   all cells are used and `cells_used` records that.
#' @param tumor_label character(1); label marking tumour cells in `class_col`.
#' @param pop_af_max numeric(1); population allele frequency above which a variant is
#'   called `likely_germline`.
#' @param pop_af_cols character vector; candidate frequency columns, best first.
#' @param germline_carrier_min numeric(1); carrier fraction at or above which a variant
#'   cannot be distinguished from germline.
#' @param min_mut_cells integer(1); minimum carrier cells for a candidate.
#' @param min_carrier_frac numeric(1); minimum fraction of evaluable cells carrying the
#'   variant. **The most important specificity lever here.** Without a reference arm
#'   nothing else stops a handful of stray genotype calls from becoming a "candidate":
#'   on a 3770-cell sample, `min_mut_cells = 3` alone leaves >8000 of them. A real
#'   subclone occupies a meaningful share of the cells; three cells in four thousand is
#'   noise. Note the effective floor is `max(min_mut_cells, min_carrier_frac * n_eval)`,
#'   so small samples are governed by `min_mut_cells`.
#' @param min_median_vaf numeric(1); minimum median VAF across carrier cells. A real
#'   heterozygous call sits near 50 and a hemizygous/LOH call near 100; amplicon and
#'   ambient artifacts pile up in the 20-30 band.
#' @param min_af_consistency numeric(1); minimum `variant_AF_consistency_rate` from
#'   `qc_compute()`. **Off by default (0), deliberately.** That metric is a mean over
#'   *all* cells rather than over callable ones, so it tracks the variant's call rate as
#'   much as its genotype coherence: on TAP-0117 a threshold of 0.80 discarded DIS3
#'   `chr13:72775941:T/C` (COSMIC, 75\% of cells, median VAF 66) purely because its
#'   amplicon has low coverage. It is exposed as a parameter, and reported as a column,
#'   but it is not a safe filter as currently computed.
#' @param exclude_artifact_quadrant logical(1); drop variants whose
#'   `variant_qc_quadrant` is "Technical artifact-prone" (call rate below 20\%).
#' @param cluster_window_bp integer(1); candidates within this distance of another
#'   candidate in the same gene are marked `clustered_in_gene`. Several "mutations"
#'   packed into one amplicon window are usually one artifact, not several variants.
#'   Flagged for review, not filtered out.
#' @param min_eval_cells integer(1); minimum evaluable cells at the site.
#' @param dp.threshold,gq.threshold,vaf.threshold numeric(1); per-cell genotype quality
#'   thresholds. A cell counts as a carrier only if it clears all three.
#' @param hotspot_rescue logical(1); allow COSMIC/ClinVar sites past the carrier-fraction
#'   ceiling as `hotspot_truncal`.
#' @param cosmic_col,clinvar_col,dbsnp_col character(1); annotation columns.
#' @param panel character vector or NULL; gene panel.
#' @param restrict_to_panel logical(1); keep only panel genes.
#' @param exclude_intronic,protein_coding_only,exclude_synonymous logical(1); annotation
#'   gates, matching `classify_variants_and_collect()`.
#' @param verbose logical(1); print progress and a category tally.
#' @return list with `calls` (one row per variant per sample), `summary` (per-sample
#'   category counts) and `annotation_sources` (the `check_annotation_sources()` table).
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' res <- call_variants_tumor_only(sce, protein_coding_only = FALSE,
#'                                 exclude_synonymous = FALSE,
#'                                 exclude_intronic = FALSE, verbose = FALSE)
#' names(res)
#' @export
call_variants_tumor_only <- function(sce,
                                     sample_col = "Sample",
                                     class_col = "cell_classification",
                                     tumor_label = "tumor",
                                     pop_af_max = 0.001,
                                     pop_af_cols = c("gnomAD_exome_ALL", "gnomad41_exome_AF",
                                                     "gnomAD_genome_ALL", "gnomad312_AF",
                                                     "AF", "ExAC_ALL", "X1000g2015aug_all"),
                                     germline_carrier_min = 0.90,
                                     min_mut_cells = 3L,
                                     min_carrier_frac = 0.01,
                                     min_median_vaf = 35,
                                     min_af_consistency = 0,
                                     exclude_artifact_quadrant = TRUE,
                                     cluster_window_bp = 500L,
                                     min_eval_cells = 20L,
                                     dp.threshold = 10,
                                     gq.threshold = 30,
                                     vaf.threshold = 20,
                                     hotspot_rescue = TRUE,
                                     cosmic_col = "COSMIC99",
                                     clinvar_col = "CLNSIG",
                                     dbsnp_col = "avsnp150",
                                     panel = NULL,
                                     restrict_to_panel = FALSE,
                                     exclude_intronic = TRUE,
                                     protein_coding_only = TRUE,
                                     exclude_synonymous = TRUE,
                                     verbose = TRUE) {

  .validate_sce(sce, "call_variants_tumor_only")
  .validate_character_scalar(sample_col, "sample_col")
  .validate_character_scalar(tumor_label, "tumor_label")
  .validate_numeric_scalar(pop_af_max, "pop_af_max", min = 0, max = 1)
  .validate_numeric_scalar(germline_carrier_min, "germline_carrier_min", min = 0, max = 1)
  .validate_integer_scalar(min_mut_cells, "min_mut_cells", min = 1)
  .validate_numeric_scalar(min_carrier_frac, "min_carrier_frac", min = 0, max = 1)
  .validate_numeric_scalar(min_median_vaf, "min_median_vaf", min = 0, max = 100)
  .validate_numeric_scalar(min_af_consistency, "min_af_consistency", min = 0, max = 1)
  .validate_logical_scalar(exclude_artifact_quadrant, "exclude_artifact_quadrant")
  .validate_integer_scalar(cluster_window_bp, "cluster_window_bp", min = 0)
  .validate_integer_scalar(min_eval_cells, "min_eval_cells", min = 1)
  .validate_logical_scalar(hotspot_rescue, "hotspot_rescue")
  .validate_logical_scalar(restrict_to_panel, "restrict_to_panel")
  .validate_logical_scalar(verbose, "verbose")

  cd <- SummarizedExperiment::colData(sce)
  rd <- SummarizedExperiment::rowData(sce)
  n_var <- nrow(sce)

  ann <- check_annotation_sources(sce, pop_af_cols = pop_af_cols, verbose = verbose)

  ## --- population allele frequency: first column that annotates anything ---
  af_col <- NA_character_
  pop_af <- rep(NA_real_, n_var)
  usable <- ann[ann$present & ann$n_annotated > 0, , drop = FALSE]
  if (nrow(usable)) {
    af_col <- usable$column[1]
    pop_af <- suppressWarnings(as.numeric(as.character(rd[[af_col]])))
  }

  ## --- hotspot evidence ---
  nz <- function(x) !is.na(x) & nzchar(trimws(x)) & trimws(x) != "."
  in_cosmic <- if (cosmic_col %in% colnames(rd)) nz(as.character(rd[[cosmic_col]])) else rep(FALSE, n_var)
  clnsig <- if (clinvar_col %in% colnames(rd)) as.character(rd[[clinvar_col]]) else rep(NA_character_, n_var)
  clin_path <- !is.na(clnsig) & grepl("pathogenic", clnsig, ignore.case = TRUE) &
    !grepl("conflicting|benign", clnsig, ignore.case = TRUE)
  in_dbsnp <- if (dbsnp_col %in% colnames(rd)) grepl("^rs", as.character(rd[[dbsnp_col]])) else rep(FALSE, n_var)
  is_hotspot <- in_cosmic | clin_path

  ## --- annotation gate, matching classify_variants_and_collect() semantics ---
  func <- if ("Func.refGene" %in% colnames(rd)) as.character(rd$Func.refGene) else rep(NA_character_, n_var)
  efun <- if ("ExonicFunc.refGene" %in% colnames(rd)) as.character(rd$ExonicFunc.refGene) else rep(NA_character_, n_var)
  gene <- if ("Gene.refGene" %in% colnames(rd)) as.character(rd$Gene.refGene) else rep(NA_character_, n_var)

  anno_gate <- rep(TRUE, n_var)
  if (isTRUE(exclude_intronic)) anno_gate <- anno_gate & !grepl("intronic", func %||% "", ignore.case = TRUE)
  if (isTRUE(protein_coding_only)) {
    anno_gate <- anno_gate & grepl("exonic|splicing", func %||% "", ignore.case = TRUE) &
      !grepl("^ncRNA", func %||% "", ignore.case = TRUE)
  }
  if (isTRUE(exclude_synonymous)) anno_gate <- anno_gate & !grepl("^synonymous", efun %||% "", ignore.case = TRUE)
  anno_gate[is.na(anno_gate)] <- FALSE

  on_panel <- rep(TRUE, n_var)
  if (isTRUE(restrict_to_panel)) {
    if (is.null(panel) || !length(panel)) stop("restrict_to_panel = TRUE requires `panel`.", call. = FALSE)
    pset <- toupper(trimws(unlist(strsplit(as.character(panel), "[,;]"))))
    gsplit <- strsplit(toupper(trimws(gene %||% "")), "[,;]")
    on_panel <- vapply(gsplit, function(g) any(trimws(g) %in% pset), logical(1))
    on_panel[is.na(on_panel)] <- FALSE
  }

  ## --- assays ---
  NGT <- as.matrix(SummarizedExperiment::assay(sce, .resolve_assay_name(sce, c("NGT", "ngt"))))
  DP  <- as.matrix(SummarizedExperiment::assay(sce, .resolve_assay_name(sce, c("DP", "dp"))))
  GQ  <- as.matrix(SummarizedExperiment::assay(sce, .resolve_assay_name(sce, c("GQ", "gq"))))
  VAF <- as.matrix(SummarizedExperiment::assay(sce, .resolve_assay_name(sce, c("VAF", "vaf"))))
  if (max(VAF, na.rm = TRUE) <= 1.5) VAF <- VAF * 100  # some builds store 0-1

  smp <- if (sample_col %in% colnames(cd)) as.character(cd[[sample_col]]) else rep("sample", ncol(sce))
  smp[is.na(smp)] <- "sample"
  cls <- if (!is.null(class_col) && class_col %in% colnames(cd)) as.character(cd[[class_col]]) else NULL

  out <- list()
  for (s in unique(smp)) {
    in_s <- which(smp == s)
    use <- if (!is.null(cls) && any(cls[in_s] == tumor_label, na.rm = TRUE)) {
      in_s[cls[in_s] == tumor_label & !is.na(cls[in_s])]
    } else in_s
    cells_used <- if (length(use) == length(in_s)) "all_cells" else "tumor_labelled_only"
    .vmsg(verbose, sprintf("  [tumour-only] %s: %d of %d cells (%s)", s, length(use), length(in_s), cells_used))
    if (!length(use)) next

    ngt <- NGT[, use, drop = FALSE]
    ok_cell <- (DP[, use, drop = FALSE] >= dp.threshold) & (GQ[, use, drop = FALSE] >= gq.threshold)
    evaluable <- (ngt != 3) & ok_cell
    carrier <- matrix(ngt %in% c(1, 2), nrow = nrow(ngt)) & evaluable &
      (VAF[, use, drop = FALSE] >= vaf.threshold)

    n_eval <- .row_sums(evaluable)
    n_mut  <- .row_sums(carrier)
    n_hom  <- .row_sums(matrix(ngt == 2, nrow = nrow(ngt)) & evaluable)
    carrier_frac <- ifelse(n_eval > 0, n_mut / n_eval, NA_real_)
    med_vaf <- apply(ifelse(carrier, VAF[, use, drop = FALSE], NA_real_), 1, stats::median, na.rm = TRUE)
    med_dp  <- apply(ifelse(evaluable, DP[, use, drop = FALSE], NA_real_), 1, stats::median, na.rm = TRUE)

    ## --- categorise ---
    #
    # Specificity, in the absence of a reference arm. On TAP-0117 (3770 cells) the
    # annotation gate plus `min_mut_cells = 3` leaves 8144 "candidates" -- nearly all of
    # them a few stray genotype calls. Carrier fraction alone takes that to 86, adding
    # VAF coherence and the QC quadrant takes it to 26: a reviewable list holding TP53
    # (COSMIC + ClinVar pathogenic, 8% of cells), DIS3, BRAF and MYC. Carrier fraction
    # does most of the work; VAF coherence removes the 20-30% amplicon-artifact band.
    # AF-consistency is NOT in this set -- see min_af_consistency.
    gate <- anno_gate & on_panel
    category <- rep("fail_qc", n_var)

    enough_cells <- n_eval >= min_eval_cells &
      n_mut >= max(min_mut_cells, 1L) &
      (is.na(min_carrier_frac) | (!is.na(carrier_frac) & carrier_frac >= min_carrier_frac))
    vaf_coherent <- !is.na(med_vaf) & med_vaf >= min_median_vaf
    af_ok <- if (min_af_consistency > 0 && "variant_AF_consistency_rate" %in% colnames(rd)) {
      afc <- suppressWarnings(as.numeric(rd$variant_AF_consistency_rate))
      !is.na(afc) & afc >= min_af_consistency
    } else rep(TRUE, n_var)
    quad_ok <- if (isTRUE(exclude_artifact_quadrant) && "variant_qc_quadrant" %in% colnames(rd)) {
      qd <- as.character(rd$variant_qc_quadrant)
      is.na(qd) | !grepl("artifact", qd, ignore.case = TRUE)
    } else rep(TRUE, n_var)

    passes_qc <- gate & enough_cells & vaf_coherent & af_ok & quad_ok

    high_af <- !is.na(pop_af) & pop_af > pop_af_max
    ubiquitous <- !is.na(carrier_frac) & carrier_frac >= germline_carrier_min

    category[passes_qc] <- "somatic_candidate"
    category[passes_qc & ubiquitous] <- "germline_or_truncal"
    if (isTRUE(hotspot_rescue)) category[passes_qc & ubiquitous & is_hotspot] <- "hotspot_truncal"
    category[passes_qc & high_af] <- "likely_germline"

    ## --- flag candidates packed into one amplicon window of the same gene ---
    clustered <- rep(FALSE, n_var)
    kept0 <- which(category %in% c("somatic_candidate", "hotspot_truncal"))
    if (length(kept0) > 1 && cluster_window_bp > 0) {
      pos <- suppressWarnings(as.numeric(as.character(
        if ("POS" %in% colnames(rd)) rd$POS else rd$Start)))
      chr <- as.character(if ("CHROM" %in% colnames(rd)) rd$CHROM else NA)
      key <- paste(chr, gene, sep = "|")
      for (g in unique(key[kept0])) {
        gi <- kept0[key[kept0] == g]
        if (length(gi) < 2 || anyNA(pos[gi])) next
        d <- as.matrix(stats::dist(pos[gi]))
        diag(d) <- Inf
        clustered[gi[apply(d, 1, min) <= cluster_window_bp]] <- TRUE
      }
    }

    evidence <- rep("", n_var)
    evidence <- paste0(evidence, ifelse(high_af, sprintf("pop_af=%.4g;", pop_af), ""))
    evidence <- paste0(evidence, ifelse(in_cosmic, "COSMIC;", ""))
    evidence <- paste0(evidence, ifelse(clin_path, "ClinVar_pathogenic;", ""))
    evidence <- paste0(evidence, ifelse(in_dbsnp, "dbSNP;", ""))
    evidence <- paste0(evidence, ifelse(clustered, "clustered_in_gene;", ""))
    evidence <- paste0(evidence, ifelse(!gate, "failed_annotation_or_panel_gate;", ""))

    keep <- which(category != "fail_qc")
    if (!length(keep)) next
    out[[length(out) + 1]] <- data.frame(
      sample = s, cells_used = cells_used, n_cells_used = length(use),
      variant_id = rownames(sce)[keep], gene = gene[keep],
      func = func[keep], exonic_func = efun[keep],
      aa_change = if ("AAChange.refGene" %in% colnames(rd)) as.character(rd$AAChange.refGene)[keep] else NA_character_,
      n_eval_cells = n_eval[keep], n_carrier_cells = n_mut[keep], n_hom_cells = n_hom[keep],
      carrier_frac = round(carrier_frac[keep], 4),
      median_vaf = round(med_vaf[keep], 1), median_dp = round(med_dp[keep], 1),
      af_consistency = if ("variant_AF_consistency_rate" %in% colnames(rd))
        round(suppressWarnings(as.numeric(rd$variant_AF_consistency_rate))[keep], 3) else NA_real_,
      qc_quadrant = if ("variant_qc_quadrant" %in% colnames(rd))
        as.character(rd$variant_qc_quadrant)[keep] else NA_character_,
      pop_af = pop_af[keep], pop_af_source = af_col,
      in_cosmic = in_cosmic[keep], clinvar_pathogenic = clin_path[keep], in_dbsnp = in_dbsnp[keep],
      clustered_in_gene = clustered[keep],
      category = category[keep], evidence = evidence[keep],
      stringsAsFactors = FALSE)
  }

  calls <- if (length(out)) do.call(rbind, out) else
    data.frame(sample = character(0), category = character(0), stringsAsFactors = FALSE)

  summ <- if (nrow(calls)) {
    as.data.frame(stats::xtabs(~ sample + category, data = calls))
  } else data.frame()

  if (isTRUE(verbose) && nrow(calls)) {
    .vmsg(TRUE, "  categories:")
    tb <- table(calls$sample, calls$category)
    for (i in rownames(tb)) {
      .vmsg(TRUE, sprintf("    %-28s %s", i,
        paste(sprintf("%s=%d", colnames(tb), tb[i, ]), collapse = "  ")))
    }
    .vmsg(TRUE, "  NOTE: 'somatic_candidate' is a candidate, not a reference-based somatic call.")
  }

  list(calls = calls, summary = summ, annotation_sources = ann)
}

# ---------------------------------------------------------------------------
# Cross-sample recurrence
# ---------------------------------------------------------------------------

#' @title Flag tumour-only candidates that recur across unrelated patients
#'
#' @description
#' The strongest germline/artifact filter available when gnomAD is not annotated, and it
#' costs nothing: a somatic variant is private to one patient. The same
#' chromosome-position-allele turning up in several unrelated patients is a common
#' polymorphism or a systematic panel artifact, whatever COSMIC says about the site.
#'
#' Run this on the pooled `calls` tables from `call_variants_tumor_only()` across a
#' cohort. It found, on four samples, RB1 `chr13:48459808:T/C` sitting at 94-97\% of cells
#' with median VAF ~49 in three unrelated patients -- a textbook germline heterozygote
#' that `hotspot_truncal` had promoted in every one of them because the site is
#' COSMIC-listed.
#'
#' @details
#' Two flags, because they mean different things:
#' \describe{
#'   \item{`recurrent_germline_like`}{Seen in `min_samples`+ patients at a carrier
#'     fraction at or above `germline_frac`. Almost certainly a germline polymorphism.}
#'   \item{`recurrent_artifact_like`}{Seen in `min_samples`+ patients at a low carrier
#'     fraction. Almost certainly a recurrent technical artifact.}
#' }
#' Neither is removed. In a cohort enriched for one disease a genuine recurrent hotspot
#' (NRAS Q61, KRAS G12) can legitimately appear in several patients -- but it will differ
#' in carrier fraction between them, whereas a germline SNP sits near 50\% VAF in nearly
#' every cell of every carrier. Inspect before discarding.
#'
#' @param calls data.frame; pooled `calls` from `call_variants_tumor_only()`, or the
#'   `tumor_only_calls.csv` written by the cohort runner.
#' @param min_samples integer(1); number of distinct samples that makes a variant
#'   recurrent.
#' @param germline_frac numeric(1); carrier fraction at or above which a recurrent
#'   variant is called germline-like rather than artifact-like.
#' @param verbose logical(1); print the recurrent variants.
#' @return `calls` with `n_samples_seen`, `recurrent_germline_like` and
#'   `recurrent_artifact_like` columns added.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' res <- call_variants_tumor_only(sce, protein_coding_only = FALSE,
#'                                 exclude_synonymous = FALSE,
#'                                 exclude_intronic = FALSE, verbose = FALSE)
#' ## Pool calls from two samples (here the same sample twice, renamed).
#' calls2 <- res$calls
#' calls2$sample <- paste0(calls2$sample, "_rep")
#' calls <- flag_recurrent_candidates(rbind(res$calls, calls2), min_samples = 2L,
#'                                    verbose = FALSE)
#' head(calls[, c("n_samples_seen", "recurrent_germline_like",
#'                "recurrent_artifact_like")])
#' @export
flag_recurrent_candidates <- function(calls,
                                      min_samples = 3L,
                                      germline_frac = 0.80,
                                      verbose = TRUE) {
  .validate_data_frame(calls, "calls", allow_empty = TRUE)
  if (!nrow(calls)) return(calls)
  .validate_cols_exist(calls, c("sample", "variant_id", "carrier_frac"), "calls")
  .validate_integer_scalar(min_samples, "min_samples", min = 2)
  .validate_numeric_scalar(germline_frac, "germline_frac", min = 0, max = 1)

  cand <- calls$category %in% c("somatic_candidate", "hotspot_truncal", "germline_or_truncal")
  n_seen <- vapply(calls$variant_id, function(v) {
    length(unique(calls$sample[calls$variant_id == v & cand]))
  }, integer(1))

  calls$n_samples_seen <- as.integer(n_seen)
  recurrent <- calls$n_samples_seen >= min_samples
  calls$recurrent_germline_like <- recurrent & !is.na(calls$carrier_frac) &
    calls$carrier_frac >= germline_frac
  calls$recurrent_artifact_like <- recurrent & !calls$recurrent_germline_like

  if (isTRUE(verbose)) {
    rec <- calls[recurrent & cand, , drop = FALSE]
    if (nrow(rec)) {
      agg <- unique(rec[, c("variant_id", "gene", "n_samples_seen")])
      agg <- agg[order(-agg$n_samples_seen), , drop = FALSE]
      .vmsg(TRUE, sprintf("  %d variants recur in >= %d samples:", nrow(agg), min_samples))
      for (i in seq_len(nrow(agg))) {
        f <- rec$carrier_frac[rec$variant_id == agg$variant_id[i]]
        .vmsg(TRUE, sprintf("    %-22s %-8s %d samples, carrier_frac %.2f-%.2f  -> %s",
          agg$variant_id[i], agg$gene[i], agg$n_samples_seen[i], min(f), max(f),
          if (max(f) >= germline_frac) "GERMLINE-LIKE" else "artifact-like"))
      }
    } else .vmsg(TRUE, "  no variants recur across samples")
  }
  calls
}
