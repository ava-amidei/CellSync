# Validate SingleCellExperiment input

Check that \`sce\` is a non-empty SingleCellExperiment unless
\`allow_empty\` is TRUE.

## Usage

``` r
.validate_sce(sce, fn_name = "function", allow_empty = FALSE)
```

## Arguments

- sce:

  SingleCellExperiment; object to validate.

- fn_name:

  character(1); function name used in error messages.

- allow_empty:

  logical(1); whether to allow zero-row/zero-column objects.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 1, 1)))
  .validate_sce(sce, "demo")
}
```
