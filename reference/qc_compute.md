# Compute QC metrics for single-cell variants

Calculate cell- and variant-level QC metrics and store them in
\`colData\` and \`rowData\`.

## Usage

``` r
qc_compute(
  sce,
  DP_THRESH = 10,
  GQ_THRESH = 20,
  VAF_THRESH = 5,
  AF_CUTOFF = NULL,
  CELL_CALL_RATE_THRESH = 0.05,
  cell_mutated_rate_hi_quantile = 0.99,
  vaf_assay = c("VAF", "vaf"),
  dp_assay = c("DP", "dp"),
  gq_assay = c("GQ", "gq"),
  ngt_assay = c("NGT", "ngt"),
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain assays \`VAF\`, \`DP\`, and \`GQ\`
  (case-insensitive via \`vaf_assay\`, \`dp_assay\`, \`gq_assay\`).
  Optional assay \`NGT\` enables mutation-rate metrics. Optional altExp
  \`Protein\` (assay \`Protein\`) and altExp \`CNV\` (assay
  \`read_counts\`) are used for library size.

- DP_THRESH:

  numeric(1); depth threshold for callable sites.

- GQ_THRESH:

  numeric(1); genotype quality threshold for callable sites.

- VAF_THRESH:

  numeric(1); VAF threshold for callable sites. Accepts either
  fraction-scale (0-1) or percent-scale (0-100) values; automatically
  mapped to the detected VAF assay scale.

- AF_CUTOFF:

  numeric(1) or NULL; deprecated and ignored.

- CELL_CALL_RATE_THRESH:

  numeric(1); minimum callable fraction per cell.

- cell_mutated_rate_hi_quantile:

  numeric(1); quantile used to flag high mutation burden.

- vaf_assay:

  character vector; candidate assay names for VAF.

- dp_assay:

  character vector; candidate assay names for DP.

- gq_assay:

  character vector; candidate assay names for GQ.

- ngt_assay:

  character vector or NULL; candidate assay names for NGT.

- verbose:

  logical(1); whether to emit progress messages.

## Value

SingleCellExperiment with additional QC fields in rowData/colData.

## Details

Adds colData: \`cell_call_rate\`, \`cell_median_DP\`,
\`cell_median_GQ\`, \`cell_mutated_rate\` (if NGT), \`protein_libsize\`,
\`cnv_libsize\`, QC flags, and \`low_quality\` score.
\`low_quality_score\` is the number of failed core QC criteria among
\`cell_call_rate\`, \`cell_median_DP\`, \`cell_median_GQ\`, and
\`cell_median_VAF\`; \`low_quality\` is \`TRUE\` when this score is
greater than zero. Adds rowData: \`variant_call_rate\`,
\`variant_mutated_rate\` (if NGT), \`variant_AF_consistency_rate\`, and
\`variant_qc_quadrant\`. Metadata \`qc_thresholds\` is populated.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE)) {
  vaf <- matrix(50, nrow = 2, ncol = 3)
  dp <- matrix(20, nrow = 2, ncol = 3)
  gq <- matrix(40, nrow = 2, ncol = 3)
  ngt <- matrix(1, nrow = 2, ncol = 3)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt)
  )
  sce <- qc_compute(sce)
}
#> Computing QC metrics...
#> Detected VAF scale: 0-100; using VAF threshold 5 (assay units).
#> QC metrics complete.
```
