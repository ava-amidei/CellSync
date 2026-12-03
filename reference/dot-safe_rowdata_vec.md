# Safely extract a rowData column

Return a character vector for the first matching column name, or a
default.

## Usage

``` r
.safe_rowdata_vec(
  sce_obj,
  candidates,
  default = NA_character_,
  use_rownames = FALSE
)
```

## Arguments

- sce_obj:

  SingleCellExperiment; object containing rowData.

- candidates:

  character vector; candidate column names.

- default:

  character(1); default value used when missing.

- use_rownames:

  logical(1); use rownames when no column is found.

## Value

character vector (length = nrow(sce_obj)).

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 1, 1)))
  .safe_rowdata_vec(sce, c("missing"), default = "NA")
}
#> [1] "NA"
```
