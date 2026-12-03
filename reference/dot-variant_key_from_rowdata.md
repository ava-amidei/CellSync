# Build variant keys from rowData

Create \`chr:pos:ref/alt\` keys from available rowData columns.

## Usage

``` r
.variant_key_from_rowdata(sce_obj)
```

## Arguments

- sce_obj:

  SingleCellExperiment; rowData should contain CHROM/POS/REF/ALT or
  Chr/Start/Ref/Alt, or variant ID columns.

## Value

character vector of variant keys (length = nrow(sce_obj)).

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1, 1, 1)),
    rowData = S4Vectors::DataFrame(CHROM = "1", POS = 10, REF = "A", ALT = "T")
  )
  .variant_key_from_rowdata(sce)
}
#> [1] "chr1:10:A/T"
```
