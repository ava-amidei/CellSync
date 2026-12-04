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
