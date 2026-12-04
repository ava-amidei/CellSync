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
