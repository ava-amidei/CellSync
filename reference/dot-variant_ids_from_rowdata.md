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
