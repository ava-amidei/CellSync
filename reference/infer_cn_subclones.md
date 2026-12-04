# Copy-number subclones (losses and LOH) within SNV clones

Splits existing SNV clones where part of the clone carries a one-copy
loss or a copy-neutral LOH that the rest does not. CN never moves a cell
between SNV clones; it can only divide one clone into two (and, with
\`max_depth \> 1\`, divide those again). Gains are not tested: a
benchmark against bulk-confirmed clonal events (2026-11-18) showed no
per-cell method separates a one-copy gain in this panel, whereas losses
and LOH become separable in some regions once allele imbalance at
germline heterozygous SNPs is combined with read depth.

Per-cell evidence for a region, both scaled to the sample's reference
cells:

- depth: from raw read counts, amplicons with a reference median below
  \`min_ref_reads\` dropped, median-ratio size factors, log2 ratio to
  the reference median, per-cell median over the region (the stored
  \`log2ratio\` assay is used only when read counts are absent);

- allele imbalance: mean \|VAF - 0.5\| over germline SNPs that are
  heterozygous in the reference cells and lie on the region's amplicons,
  minus the same cell's mean at het SNPs elsewhere (cell-level allele
  dropout raises imbalance genome-wide; LOH raises it only in the
  region).

A loss score is (z_depth + z_imbalance) / sqrt(2) (depth alone where a
cell has no SNP data); an LOH score is z_imbalance alone.

For each clone the pseudo-bulk depth is segmented (CBS). Segments with
at least \`min_amplicons\` amplicons are candidates for a subclonal loss
when the clone's copy number lies in \`loss_cn_range\`, and for a
subclonal copy-neutral LOH when the copy number is near two and the
clone's allele imbalance is part-way between the reference level and
full LOH (\`loh_frac_range\`). For each candidate a one- vs two-group
Gaussian mixture is fitted to the score. A split is accepted only if:

- the two-group model wins by at least \`min_delta_bic\`;

- the groups are separated well enough to assign cells (Ashman's D \>=
  \`min_separation_D\`);

- loss: the groups differ by about one copy (\`delta_cn_range\`); LOH:
  by at most \`loh_max_delta_cn\` copies, with an imbalance shift of at
  least \`min_baf_shift\`;

- each group has at least \`min_group_cells\` cells and
  \`min_group_frac\` of the clone;

- assignments from two independent halves of the data agree (odd/even
  amplicons for depth, alternate SNPs for allele imbalance; kappa \>=
  \`min_split_half_kappa\`);

- the separation beats the strongest the same test finds in reference
  cells subsampled to the clone's size.

An accepted loss is \`"supported"\` when both depth and allele imbalance
shift in the expected direction (one-sided Wilcoxon p \< \`snp_p_max\`
each), and \`"candidate"\` otherwise. An accepted LOH is supported by
construction (allele imbalance is its only evidence). Samples whose
reference depth is too noisy (\`ref_max_noise_log2\`) or that have too
few reference cells are skipped, with the reason. No "MIXED" labels are
produced.

## Usage

``` r
infer_cn_subclones(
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
  ref_max_noise_log2 = 1,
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
)
```

## Arguments

- sce:

  SingleCellExperiment with a CNV altExp.

- cell2clone:

  named character vector: cell barcode -\> SNV clone id.

- snps:

  optional list with \`vaf\` and \`dp\` (SNP x cell matrices, columns
  named by barcode, VAF on a 0-1 or 0-100 scale) and \`amplicon\` (CNV
  amplicon id per SNP row), e.g. from \[read_h5_germline_snps()\]. If
  NULL, rows of \`sce\` with an amplicon id in rowData
  (\`snp_amplicon_col\`) are used. Only SNPs heterozygous in the
  reference cells are kept.

- sample_col, class_col, reference_label:

  colData columns / value for sample and reference cells.

- cnv_altExp, count_assay, lr_assay:

  CNV altExp and its read-count and log2-ratio assays.

- snp_amplicon_col, vaf_assay, dp_assay:

  where to find SNP data in \`sce\` when \`snps\` is NULL.

- unassigned_labels:

  clone labels that mean "not in a clone".

- chromosomes:

  chromosomes to use (default autosomes).

- min_ref_reads:

  amplicons with a lower reference median read count are dropped.

- min_amplicons:

  minimum amplicons per tested segment.

- loss_cn_range:

  clone copy number range for a subclonal-loss candidate.

- test_loh:

  logical; also test subclonal copy-neutral LOH.

- loh_cn_range:

  clone copy number range for an LOH candidate.

- loh_frac_range:

  clone LOH fraction range for an LOH candidate.

- loh_full_imbalance:

  mean \|VAF - 0.5\| expected in a cell with full LOH.

- segment_alpha:

  CBS significance level.

- min_cell_amplicon_frac:

  a cell needs depth on this fraction of a region's amplicons.

- delta_cn_range:

  accepted copy-number difference between groups for a loss.

- loh_max_delta_cn:

  maximum copy-number difference between groups for an LOH split.

- min_baf_shift:

  minimum difference in mean \|VAF - 0.5\| between groups for an LOH
  split.

- min_group_cells, min_group_frac:

  minimum size of each group.

- min_split_half_kappa:

  minimum Cohen's kappa between odd- and even-amplicon assignments.

- min_delta_bic:

  minimum BIC improvement of two groups over one.

- min_separation_D:

  minimum separation of the two groups (2.6 ~ 90% correct assignment).

- calibrate_on_reference:

  require separation above the reference maximum.

- ref_subsamples:

  reference subsamples per clone size for calibration.

- min_ref_cells:

  fewer reference cells than this skips the sample.

- ref_max_noise_log2:

  skip the sample if the median robust SD (log2) of reference per-cell
  depth over blocks of \`min_amplicons\` amplicons exceeds this (1 = a
  one-copy loss is then less than one SD).

- snp_min_depth, snp_het_range, snp_min_ref_cells:

  SNP call depth, reference median VAF (0-1) for a het SNP, and
  reference cells needed to call it het.

- snp_min_cells, snp_p_max:

  informative cells per group and p-value for the support labels.

- imbalance_background:

  logical; score allele imbalance relative to each cell's own imbalance
  at het SNPs outside the region, so cell-level allele dropout is not
  mistaken for LOH.

- imbalance_background_min_snps:

  minimum het SNP calls outside the region for that background.

- loh_min_snps:

  minimum germline het SNPs in a region for it to be tested as an LOH
  (so each half of the split-half check has at least \`loh_min_snps /
  2\` SNPs).

- max_depth:

  maximum rounds of splitting per SNV clone.

- seed:

  seed for CBS permutations and reference subsampling (scoped).

- verbose:

  logical.

## Value

A list: \`assignments\` (one row per cell; \`cn_clone\` is the final
clone, equal to \`snv_clone\` when not split; groups are
\`\<clone\>\_cna\` = carries the loss/LOH, \`\<clone\>\_cnb\` = does
not; \`"unassigned_cn_missing"\` when a split region had no data for the
cell), \`evidence\` (every segment examined, with all statistics and
pass/fail flags), \`reference_calibration\`, \`sample_status\` (whether
splitting ran, why not, noise, het SNP count, clone counts before/after)
and \`parameters\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
cn <- infer_cn_subclones(som$sce, fit$clone_info$cell2clone, verbose = FALSE)
cn$sample_status
#>     sample depth_source n_reference_cells n_amplicons_used n_het_snps
#> 1 TAP-0000  read_counts                70              181          0
#>   reference_noise_sd_log2 cn_splitting skip_reason n_snv_clones n_clones_after
#> 1                0.124396          ran        <NA>            2              2
#>   n_splits_supported n_splits_candidate n_cells_unassigned_cn_missing
#> 1                  0                  0                             0
```
