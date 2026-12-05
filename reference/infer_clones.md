# Infer clones with ADO-aware or simple method

Perform clone inference using an allelic-dropout (ADO) model or a simple
clustering heuristic.

## Usage

``` r
infer_clones(
  sce,
  method = c("ado", "simple"),
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = c("cell_classification", "final_label", "cell_classification2"),
  tumor_label = "tumor",
  reference_label = "reference",
  somatic_df = NULL,
  somatic_path = NULL,
  somatic_sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  somatic_category_col = c("Category", "category"),
  somatic_category_value = "SOMATIC",
  vaf_assay = c("VAF", "vaf"),
  dp_assay = c("DP", "dp"),
  ngt_assay = c("NGT", "ngt"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_assay = c("copy_number"),
  cnv_chr_col = c("CHROM", "chr", "chrom"),
  cnv_start_col = c("START", "startPos", "start_pos"),
  cnv_end_col = c("END", "endPos", "end_pos"),
  d_min = 10,
  analysis_median_dp_min = 10,
  analysis_callable_min = 0.1,
  calibration_callable_min = 0.75,
  calibration_alt_present_min = 0.3,
  median_af_range = c(0.2, 0.8),
  iqr_af_max = 0.6,
  cn_neutral_min = 1.6,
  cn_neutral_max = 2.6,
  min_ref_cells = 10,
  mu_alpha = 1,
  mu_beta = 20,
  extreme_low = 0.05,
  extreme_high = 0.95,
  epsilon = 0.005,
  rho = 0.01,
  loh_prior1 = 0.01,
  cn_loh_max = 1.4,
  cn_amp_min = 2.6,
  conf_min = 0.8,
  max_missing_ratio = 0.5,
  delta_ll_missing_assign = 2,
  delta_ll_merge_threshold = 8,
  min_cells_group = 5,
  small_group_delta_ll = 15,
  cn_neutral_min_frac = 0.8,
  vaf_gate = 0.01,
  dp_gate = 5,
  min_variant_prevalence = 0.001,
  max_k = 8,
  genotype_majority = 0.75,
  min_clone_frac = 0.02,
  samples = NULL,
  out_dir = "ADO",
  write_outputs = !is.null(out_dir),
  write_plots = TRUE,
  protein = FALSE,
  protein_zscore = TRUE,
  verbose = TRUE,
  gq_assay = c("GQ", "gq"),
  gq_min = 30,
  calibration_het_min = 0.75,
  min_calibration_variants = 4,
  include_vus = FALSE,
  baseline_clone = TRUE,
  anchor_free = TRUE,
  anchor_free_assignment_min = 0.8,
  cn_fallback = TRUE,
  cn_fallback_callable_min = 0.75,
  cn_fallback_min_clone_frac = 0.05,
  cn_fallback_min_arms = 2,
  cn_fallback_max_k = 4,
  joint_inference = TRUE,
  clone_candidate_min_cells = 10,
  clone_resolution_jaccard_min = 0.5,
  clone_defining_variants = NULL,
  shared_amplicon_dropout = TRUE,
  locus_loss = c("auto", "none"),
  locus_loss_min_expected = 8,
  locus_loss_min_frac = 0.1,
  doublet_filter = TRUE,
  doublet_depth_ratio = 1.3,
  doublet_max_frac = 0.15,
  mixture_flag = FALSE
)
```

## Arguments

- sce:

  SingleCellExperiment; for ADO method must include assays \`VAF\`,
  \`DP\`, and optionally \`NGT\`/\`GQ\`, plus a CNV altExp with
  \`copy_number\` and rowData CHROM/START/END columns. For simple
  method, only \`VAF\`/\`DP\` are required.

- method:

  character(1); \`"ado"\` or \`"simple"\`.

- sample_col:

  character vector; candidate colData column names for samples.

- class_col:

  character vector; candidate colData column names for cell class.

- tumor_label:

  character(1); label identifying tumor cells.

- reference_label:

  character(1); label identifying reference cells.

- somatic_df:

  data.frame or NULL; somatic variant list (optional).

- somatic_path:

  character(1) or NULL; CSV path for somatic variants.

- somatic_sample_col:

  character vector; candidate column names for sample IDs.

- somatic_category_col:

  character vector; candidate column names for category.

- somatic_category_value:

  character(1); primary category value to keep. When set to
  \`"SOMATIC"\` (default), LOH categories are also retained.

- vaf_assay:

  character vector; candidate assay names for VAF.

- dp_assay:

  character vector; candidate assay names for DP.

- ngt_assay:

  character vector; candidate assay names for NGT.

- cnv_altExp:

  character vector; candidate altExp names for CNV.

- cnv_assay:

  character vector; candidate CNV assay names (copy number).

- cnv_chr_col:

  character vector; CNV rowData chromosome column candidates.

- cnv_start_col:

  character vector; CNV rowData start column candidates.

- cnv_end_col:

  character vector; CNV rowData end column candidates.

- d_min:

  integer(1); minimum per-cell depth for a callable genotype.

- analysis_median_dp_min:

  numeric(1); minimum median callable depth for an analysis variant.

- analysis_callable_min:

  numeric(1); minimum callable tumor-cell fraction for an analysis
  variant.

- calibration_callable_min:

  numeric(1); minimum callable reference-cell fraction for an ADO
  calibration variant.

- calibration_alt_present_min:

  numeric(1); minimum fraction of callable reference cells with AF above
  the low-extreme cutoff.

- median_af_range:

  numeric vector length 2; acceptable median AF range for germline
  heterozygous calibration variants, on the 0–1 scale.

- iqr_af_max:

  numeric(1); maximum AF IQR for calibration variants.

- cn_neutral_min:

  numeric(1); minimum neutral CN.

- cn_neutral_max:

  numeric(1); maximum neutral CN.

- min_ref_cells:

  integer(1); minimum reference cells for calibration.

- mu_alpha:

  numeric(1); alpha prior for mutation rate.

- mu_beta:

  numeric(1); beta prior for mutation rate.

- extreme_low:

  numeric(1); low AF threshold for extremes.

- extreme_high:

  numeric(1); high AF threshold for extremes.

- epsilon:

  numeric(1); sequencing error rate.

- rho:

  numeric(1); beta-binomial dispersion parameter.

- loh_prior1:

  numeric(1); prior for LOH genotype.

- cn_loh_max:

  numeric(1); CN threshold for LOH.

- cn_amp_min:

  numeric(1); CN threshold for amplification.

- conf_min:

  numeric(1); minimum posterior confidence for a genotype call.

- max_missing_ratio:

  numeric(1); maximum fraction of missing analysis genotypes for a tumor
  cell to remain eligible for clone assignment.

- delta_ll_missing_assign:

  numeric(1); LL threshold for missing assignments.

- delta_ll_merge_threshold:

  numeric(1); added per-clone log-likelihood penalty in joint selection
  (score = BIC + 2 \* threshold \* (K - 1)); legacy mode uses this as
  the pairwise merge threshold.

- min_cells_group:

  integer(1); minimum cells per clone group.

- small_group_delta_ll:

  numeric(1); LL threshold for small-group merging.

- cn_neutral_min_frac:

  numeric(1); min neutral CN fraction for groups.

- vaf_gate:

  numeric(1); simple-method VAF gate.

- dp_gate:

  numeric(1); simple-method DP gate.

- min_variant_prevalence:

  numeric(1); simple-method prevalence threshold.

- max_k:

  integer(1); maximum clusters in simple or joint inference.

- genotype_majority:

  numeric(1); simple-method genotype threshold.

- min_clone_frac:

  numeric(1); minimum clone fraction to keep.

- samples:

  character vector or NULL; subset of samples to process.

- out_dir:

  character(1) or NULL; output directory for clone CSV/plots.

- write_outputs:

  logical(1); whether to write clone CSV outputs (ADO method only).

- write_plots:

  logical(1); whether to write clone plots (ADO method only).

- protein:

  logical(1); when TRUE, append chart columns for \`BCMA\`, \`GPRC5D\`,
  and \`CD38\` colored by per-clone protein values.

- protein_zscore:

  logical(1); when TRUE (default), z-score protein values per marker
  across clones before coloring. When FALSE, use per-clone normalized
  values directly (prefer CLR assay, then DSB; if unavailable, fall back
  to centered log1p from raw counts).

- verbose:

  logical(1); whether to emit progress messages.

- gq_assay:

  character vector; candidate assay names for genotype quality.

- gq_min:

  numeric(1); minimum genotype quality when a GQ assay is available.

- calibration_het_min:

  numeric(1); minimum heterozygous fraction among callable reference
  cells for an ADO calibration variant.

- min_calibration_variants:

  integer(1); minimum number of qualifying germline heterozygous
  variants required for empirical ADO calibration.

- include_vus:

  logical(1); whether variants labeled VUS/likely CHIP may define
  clones. Defaults to FALSE; such variants are also excluded from ADO
  calibration even when they are not used for clone definition.

- baseline_clone:

  logical(1); return a single explicitly unresolved null clone when
  tumor cells exist but no supported subdivision can be inferred.

- anchor_free:

  logical(1); allow likelihood-based inference of clone genotype anchors
  when all eligible tumor-cell genotypes are partial.

- anchor_free_assignment_min:

  numeric(1); minimum posterior mixture responsibility for assigning a
  cell to an anchor-free clone.

- cn_fallback:

  logical(1); when no somatic/LOH variants are available, allow
  conservative clone definition from recurrent chromosome-arm CN states.

- cn_fallback_callable_min:

  numeric(1); minimum finite-cell fraction for a chromosome arm to
  participate in the CN fallback.

- cn_fallback_min_clone_frac:

  numeric(1); minimum tumor-cell fraction for a recurrent CN profile.

- cn_fallback_min_arms:

  integer(1); minimum number of chromosome-arm state differences
  required to distinguish CN fallback clones.

- cn_fallback_max_k:

  integer(1); maximum number of CN fallback clones.

- joint_inference:

  logical(1); use joint read-level clone selection for all eligible
  cells (default TRUE). FALSE retains the legacy hard-key engine.

- clone_candidate_min_cells:

  integer(1); subdivisions below this count are retained as candidates
  rather than resolved clones (default 10).

- clone_resolution_jaccard_min:

  numeric(1); minimum cell-membership Jaccard overlap required to
  recover a clone in an available dropout sensitivity fit. Defaults to
  0.50 so only major membership instability, rather than small
  sensitivity shifts, makes a clone unresolved.

- clone_defining_variants:

  character or NULL; variant IDs that define clones in the joint model.
  Other analysis variants (for example synonymous or non-coding
  passengers) are genotyped per clone afterwards, shown in the plot with
  a "\[p\]" tag, and never move cells between clones. NULL uses all.

- shared_amplicon_dropout:

  logical(1); score variants on one amplicon jointly with one dropout
  event per cell and amplicon (exact for a shared template). FALSE
  restores the composite likelihood with total weight one.

- locus_loss:

  character(1); "auto" adds a HOMDEL (biallelic locus loss) state for
  amplicons where tumour cells, but not reference cells, often have zero
  reads despite adequate library depth; "none" disables it.

- locus_loss_min_expected:

  numeric(1); minimum expected reads (from the cell's library size and
  reference-cell depth) for zero reads to count as evidence of locus
  loss.

- locus_loss_min_frac:

  numeric(1); minimum tumour fraction of zero-read informative cells
  (and at least twice the reference rate plus 0.05) for an amplicon to
  receive the HOMDEL state.

- doublet_filter:

  logical(1); remove fitted components whose cells carry at least
  \`doublet_depth_ratio\` times the median reads and whose genotype is a
  50:50 blend of a larger clone with a normal cell or another clone,
  then refit without them. Removed cells are
  "unassigned_doublet_suspect".

- doublet_depth_ratio:

  numeric(1); minimum depth ratio for a doublet component.

- doublet_max_frac:

  numeric(1); maximum fraction of assigned cells a doublet component may
  hold.

- mixture_flag:

  logical(1); off by default (MIXED is never shown unless asked for).
  When TRUE, label a clone-variant cell "MIXED" in the plot when the
  clone's cells are bimodal at that variant beyond what calibrated
  allele dropout explains (two populations merged under one genotype).

## Value

list with \`sce\` (updated with \`colData\$clone_id\`) and
\`clone_info\`.

## Details

Joint inference uses AD counts when present, otherwise rounded VAF \*
DP. Directional dropout, reference error, allelic bias and dispersion
are estimated from reference cells with shrinkage; 5th/95th percentile
dropout scenarios assess assignment sensitivity. These are sensitivity
bounds, not p values. Shared amplicons receive total evidence weight one
when amplicon metadata is available; this is a conservative composite
likelihood, not haplotype phasing. Candidate models are initialized
deterministically, scored with penalized BIC, and every pairwise merge
is refitted over all loci. CN refinement requires recurrent profiles
separated on at least two arms, at least 20 cells per population, and 90
percent state agreement and parent-cell coverage. Small subdivisions or
clones with less than \`clone_resolution_jaccard_min\` membership
recovery in an available dropout-sensitivity fit have is_resolved =
FALSE and status candidate_subclone. A sensitivity fit that is
unavailable does not by itself make every clone unresolved. n_clones
includes candidates; n_resolved_subclones excludes them. The saved
clone_audit Rda records model comparisons and supporting data. Missing
plot values are gray; neutral CN is white. LOH marker annotations show
the underlying genotype on a second line, not independent clone-level
validation of LOH. Plot rows always use ordinary numeric clone labels;
resolution status is retained in the saved tables and audit object. Set
\`options(cellsync.clone_plot.hide_candidates = TRUE)\` to leave
candidate subclones out of the circle plot; they stay in every returned
and saved table, and the plotted clones are then numbered among
themselves. min_clone_frac applies only to the simple method.

The ADO method treats calls below the DP/GQ thresholds or with an NGT
missing code (\`3\`) as missing. Empirical ADO calibration requires
enough callable, CN-neutral, germline-heterozygous loci in reference
cells; if those controls are insufficient, the method reports that
status and uses the beta-prior mean rather than estimating dropout from
tumor cells. The returned \`clone_info\` includes per-sample summaries,
clone genotypes, clone fractions, and a cell-to-clone mapping.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  vaf <- matrix(c(0.2, 0.2, 0, 0), nrow = 1)
  dp <- matrix(10, nrow = 1, ncol = 4)
  coldata <- S4Vectors::DataFrame(
    sample = rep("S1", 4),
    cell_classification = c("tumor", "tumor", "reference", "reference")
  )
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
                                                    colData = coldata)
  infer_clones(sce, method = "simple", vaf_gate = 0.1, dp_gate = 1, min_variant_prevalence = 0)
}
#> Inferring clones...
#> Inferring clones (simple mode)...
#> Warning: Too few tumor cells to cluster into clones.
#> $sce
#> class: SingleCellExperiment 
#> dim: 1 4 
#> metadata(0):
#> assays(2): VAF DP
#> rownames: NULL
#> rowData names(0):
#> colnames: NULL
#> colData names(2): sample cell_classification
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
#> 
#> $clone_info
#> NULL
#> 
```
