# Build QC plots

Generate ggplot objects summarizing QC metrics; runs \`qc_compute()\` if
needed.

## Usage

``` r
qc_plots(
  sce,
  DP_THRESH = 10,
  GQ_THRESH = 20,
  VAF_THRESH = 5,
  AF_CUTOFF = NULL,
  CELL_CALL_RATE_THRESH = 0.05,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; see \`qc_compute()\` for required assays.

- DP_THRESH:

  numeric(1); depth threshold for callable sites.

- GQ_THRESH:

  numeric(1); genotype quality threshold for callable sites.

- VAF_THRESH:

  numeric(1); VAF threshold for callable sites.

- AF_CUTOFF:

  numeric(1) or NULL; deprecated and ignored.

- CELL_CALL_RATE_THRESH:

  numeric(1); minimum callable fraction per cell.

- verbose:

  logical(1); whether to emit progress messages.

## Value

Named list of ggplot objects: \`umap\`, \`cell_ecdf\`, \`cell_scatter\`,
\`cell_dp_callrate_scatter\`, \`cell_gq_vaf_scatter\`,
\`variant_scatter\`, \`variant_mutated_scatter\`, \`libsize\`, and
\`summary\`.

## Details

The \`summary\` plot uses patchwork if available; otherwise NULL.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE) &&
    requireNamespace("ggplot2", quietly = TRUE)) {
  vaf <- matrix(50, nrow = 2, ncol = 3)
  dp <- matrix(20, nrow = 2, ncol = 3)
  gq <- matrix(40, nrow = 2, ncol = 3)
  ngt <- matrix(c(1, 0, 1, 1, 0, 0), nrow = 2)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt)
  )
  qc_plots(sce)
}
#> Generating QC plots...
#> Computing QC metrics...
#> Detected VAF scale: 0-100; using VAF threshold 5 (assay units).
#> QC metrics complete.
#> QC plots complete.
#> $umap
#> NULL
#> 
#> $cell_ecdf

#> 
#> $cell_scatter

#> 
#> $cell_dp_callrate_scatter

#> 
#> $cell_gq_vaf_scatter

#> 
#> $variant_scatter

#> 
#> $variant_mutated_scatter

#> 
#> $libsize
#> NULL
#> 
#> $summary

#> 
```
