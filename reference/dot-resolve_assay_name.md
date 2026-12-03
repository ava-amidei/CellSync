# Resolve assay name from candidates

Match a list of candidate assay names against a
\`SummarizedExperiment\`, using case-insensitive comparison as a
fallback.

## Usage

``` r
.resolve_assay_name(sce, candidates, error_if_missing = TRUE)
```

## Arguments

- sce:

  SummarizedExperiment; object containing assays.

- candidates:

  character vector; candidate assay names to match.

- error_if_missing:

  logical(1); whether to error if no match is found.

## Value

character(1) assay name or NULL if not found and \`error_if_missing\` is
FALSE.

## Examples

``` r
if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(A = matrix(1, 2, 2)))
  .resolve_assay_name(se, c("A", "B"))
}
#> [1] "A"
```
