# Estimate a per-variant background-error model

Estimate the per-variant sequencing background-error rate from
homozygous-reference reference cells and return it in the form
\`classify_variants_and_collect()\` expects for its \`bb_error_df\`
argument.

## Usage

``` r
estimate_bb_error_model(
  sce,
  class_col = c("cell_classification", "final_label", "cell_classification2",
    "tumor_call"),
  vaf_assay = c("VAF", "vaf"),
  dp_assay = c("DP", "dp"),
  ngt_assay = c("NGT", "ngt"),
  reference_label = "reference",
  min_dp = 10,
  min_cells = 5L,
  prior_strength = NULL,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain VAF, DP and NGT assays and a
  colData column giving cell classification.

- class_col:

  character vector; candidate colData column names for cell class.

- vaf_assay:

  character vector; candidate assay names for VAF.

- dp_assay:

  character vector; candidate assay names for depth.

- ngt_assay:

  character vector; candidate assay names for genotype.

- reference_label:

  character(1); colData value marking reference cells.

- min_dp:

  numeric(1); per-cell depth below which a cell contributes nothing.

- min_cells:

  integer(1); minimum contributing cells for a variant to use its own
  data; below this the variant is left to the global prior.

- prior_strength:

  numeric(1) or NULL; concentration \`a0 + b0\` of the global prior.
  \`NULL\` estimates it from the between-variant overdispersion.

- verbose:

  logical(1); whether to emit progress messages.

## Value

data.frame with \`variant_key\`, \`beta-binomial_a\`,
\`beta-binomial_b\`, \`Mean error\`, and the diagnostic columns
\`n_cells_used\`, \`alt_reads\`, \`total_reads\`, \`raw_error_rate\` and
\`shrunk\`.

## Details

Pass the result straight through: \`classify_variants_and_collect(sce,
bb_error_df = estimate_bb_error_model(sce), ...)\`.

The returned \`Mean error\` is the posterior mean \`a_i / (a_i + b_i)\`,
so it is already shrunk; \`raw_error_rate\` is the unshrunk observation,
kept for inspection.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  ngt <- matrix(c(0L, 0L, 0L, 1L), nrow = 2)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = matrix(0, 2, 2), DP = matrix(50, 2, 2), NGT = ngt)
  )
  SummarizedExperiment::colData(sce)$cell_classification <- c("reference", "reference")
  estimate_bb_error_model(sce, verbose = FALSE)
}
#> Warning: No variant had enough homozygous-reference coverage to fit an error model; falling back to a flat 1e-4 prior.
#>   variant_key beta-binomial_a beta-binomial_b Mean error n_cells_used alt_reads
#> 1        <NA>             0.1           999.9      1e-04            2         0
#> 2        <NA>             0.1           999.9      1e-04            1         0
#>   total_reads raw_error_rate shrunk
#> 1         100              0   TRUE
#> 2          50              0   TRUE
```
