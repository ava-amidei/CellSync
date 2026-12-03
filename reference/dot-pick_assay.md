# Pick first available assay name

Pick first available assay name

## Usage

``` r
.pick_assay(se, candidates = c("dsb", "logcounts", "counts", "Protein"))
```

## Arguments

- se:

  SummarizedExperiment; object with assays.

- candidates:

  character vector; candidate assay names.

## Value

character(1) first matching assay name.

## Examples

``` r
if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = matrix(1, 1, 1)))
  .pick_assay(se, c("counts", "logcounts"))
}
#> [1] "counts"
```
