# Add copy-number subclones to an \`infer_clones()\` result

Runs \[infer_cn_subclones()\] on the SNV clones from \[infer_clones()\]
and writes the accepted splits back into the clone result, so downstream
steps (clone reports, clone tables, patient reports) see the CN
subclones. A split SNV clone \`C0009\` is replaced by \`C0009_cna\`
(carries the loss/LOH) and \`C0009_cnb\` (does not); unsplit clones keep
their label. Cells in a split clone that had no data in the split region
become \`"Unassigned"\`, like other unassignable cells. Cells never move
between SNV clones.

Germline SNPs for the allele-imbalance evidence are read from the
sample's Tapestri h5: \`h5_path\` if given, otherwise
\`metadata(sce)\$file_path\` (set by \[create_sce_from_h5()\]). If no h5
is available, SNP rows already in \`sce\` are used when they carry an
amplicon id; otherwise only depth evidence is available, so LOH cannot
be tested.

## Usage

``` r
add_cn_subclones(
  clone_res,
  h5_path = NULL,
  snps = NULL,
  cnv_altExp = "CNV",
  verbose = TRUE,
  ...
)
```

## Arguments

- clone_res:

  list returned by \[infer_clones()\] (with \`sce\` and \`clone_info\`).

- h5_path:

  character(1) or NULL; Tapestri h5 for germline SNPs (see Description).

- snps:

  optional pre-read SNP list (as from \[read_h5_germline_snps()\]);
  overrides \`h5_path\`.

- cnv_altExp:

  character(1); CNV altExp name.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  further arguments passed to \[infer_cn_subclones()\] (all thresholds).

## Value

\`clone_res\` with, in \`clone_info\`: \`cell2clone\` (final clones,
including CN subclones), \`cell2clone_snv\` (the SNV clones before CN),
updated \`clone_summary\` (split rows replaced by their CN subclones,
with \`snv_clone_id\`, \`cn_split_region\`, \`cn_split_event\` and
\`cn_split_status\`), \`clone_fractions\` and \`clone_genotypes\` (CN
subclones inherit their SNV clone's genotype), and \`cn_subclones\` (the
full \[infer_cn_subclones()\] result: assignments, evidence, reference
calibration, per-sample status). \`colData(sce)\$clone_id\` holds the
final clones and \`colData(sce)\$snv_clone_id\` the SNV clones.
\`clone_info\$by_sample\` keeps the SNV-level detail. If the CNV altExp
is missing, the result is returned with \`cell2clone_snv\` added and
\`cn_subclones\$sample_status\$cn_splitting = "not run"\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
fit <- add_cn_subclones(fit, verbose = FALSE)
fit$clone_info$cn_subclones$sample_status
#>     sample depth_source n_reference_cells n_amplicons_used n_het_snps
#> 1 TAP-0000  read_counts                70              181          0
#>   reference_noise_sd_log2 cn_splitting skip_reason n_snv_clones n_clones_after
#> 1                0.124396          ran        <NA>            2              2
#>   n_splits_supported n_splits_candidate n_cells_unassigned_cn_missing
#> 1                  0                  0                             0
```
