# Resolve altExp name from candidates

Match a list of candidate altExp names against a
\`SingleCellExperiment\`, using case-insensitive comparison as a
fallback.

## Usage

``` r
.resolve_altExp_name(sce, candidates, error_if_missing = TRUE)
```

## Arguments

- sce:

  SingleCellExperiment; object containing altExps.

- candidates:

  character vector; candidate altExp names to match.

- error_if_missing:

  logical(1); whether to error if no match is found.

## Value

character(1) altExp name or NULL if not found and \`error_if_missing\`
is FALSE.
