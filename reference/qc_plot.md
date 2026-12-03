# Save QC plots to disk

Write QC plot files to \`out_dir\` using \`ggsave()\`.

## Usage

``` r
qc_plot(
  sce,
  out_dir,
  prefix = "qc",
  format = "png",
  width = 7,
  height = 5,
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

  character(1); output directory for plot files.

- prefix:

  character(1); filename prefix.

- format:

  character(1); file extension (e.g., "png", "pdf").

- width:

  numeric(1); plot width in inches.

- height:

  numeric(1); plot height in inches.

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

  character(1); \`"all"\` to save all panels, \`"summary"\` to save only
  the combined plot.

- verbose:

  logical(1); whether to emit progress messages.

## Value

Named list of plot file paths.

## Details

Writes files to disk in \`out_dir\`.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE) &&
    requireNamespace("ggplot2", quietly = TRUE)) {
  vaf <- matrix(50, nrow = 2, ncol = 3)
  dp <- matrix(20, nrow = 2, ncol = 3)
  gq <- matrix(40, nrow = 2, ncol = 3)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq)
  )
  out <- tempfile()
  dir.create(out)
  qc_plot(sce, out_dir = out, plot_mode = "summary")
}
#> Saving QC plots...
#> Generating QC plots...
#> Computing QC metrics...
#> Detected VAF scale: 0-100; using VAF threshold 5 (assay units).
#> QC metrics complete.
#> QC plots complete.
#> Warning: Removed 3 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Killing locked device
#> QC plot files saved.
#> $summary
#> [1] "/tmp/Rtmpvortbz/file51f45641efdb/qc_summary.png"
#> 
```
