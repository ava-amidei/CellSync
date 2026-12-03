# Derive variant IDs from rowData

Choose the best available variant ID per row from \`rowData\`.

## Usage

``` r
.variant_ids_from_rowdata(sce_obj)
```

## Arguments

- sce_obj:

  SingleCellExperiment; rowData may include \`variant_id\`, \`ID\`, or
  \`Chr/Start/End/Ref/Alt\` columns.

## Value

character vector of variant IDs (length = nrow(sce_obj)).

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1, 1, 1)),
    rowData = S4Vectors::DataFrame(variant_id = "chr1:1:A/T")
  )
  .variant_ids_from_rowdata(sce)
}
#> [1] "chr1:1:A/T"
```
