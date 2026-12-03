# Run QC compute and plots

Convenience wrapper that runs \`qc_compute()\` and optionally
\`qc_plot()\`.

## Usage

``` r
qc_run(
  sce,
  out_dir = "qc_plots",
  DP_THRESH = 10,
  GQ_THRESH = 20,
  VAF_THRESH = 5,
  AF_CUTOFF = NULL,
  CELL_CALL_RATE_THRESH = 0.05,
  plot_mode = c("all", "summary"),
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; see \`qc_compute()\` for required assays.

- out_dir:

  character(1) or NULL; output directory for plot files.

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

- plot_mode:

  character(1); \`"all"\` or \`"summary"\`.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with elements \`sce\` (updated SingleCellExperiment) and
\`plot_paths\` (named list or NULL).

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE)) {
  vaf <- matrix(50, nrow = 2, ncol = 3)
  dp <- matrix(20, nrow = 2, ncol = 3)
  gq <- matrix(40, nrow = 2, ncol = 3)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq)
  )
  qc_run(sce, out_dir = NULL)
}
#> Running QC compute + plots...
#> Computing QC metrics...
#> Detected VAF scale: 0-100; using VAF threshold 5 (assay units).
#> QC metrics complete.
#> QC run complete.
#> $sce
#> class: SingleCellExperiment 
#> dim: 2 3 
#> metadata(1): qc_thresholds
#> assays(3): VAF DP GQ
#> rownames: NULL
#> rowData names(1): variant_call_rate
#> colnames: NULL
#> colData names(13): cell_call_rate cell_median_DP ... low_quality_score
#>   low_quality
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
#> 
#> $plot_paths
#> NULL
#> 
```
