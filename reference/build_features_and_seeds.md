# Build per-cell features and seed labels

Extract clonotype and marker features and define initial tumor/reference
seeds.

## Usage

``` r
build_features_and_seeds(sce, cfg = default_cell_classification_config())
```

## Arguments

- sce:

  SingleCellExperiment; must include colData sample identifiers and
  optionally clonotype columns or a VDJ altExp. Protein markers are read
  from Protein altExp or colData.

- cfg:

  list; configuration list.

## Value

data.frame with per-cell features and seed labels.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = matrix(0, 1, 2)),
    colData = S4Vectors::DataFrame(
      sample = c("S1", "S1"),
      PPID = c("P1", "P1"),
      clonotype = c("cl1", NA),
      row.names = c("cell1", "cell2")
    )
  )
  cfg <- default_cell_classification_config()
  build_features_and_seeds(sce, cfg)
}
#>    cell patient sample clonotype low_ref_expr high_tumor_expr tumor_seed
#> 1 cell1      P1     S1       cl1           NA              NA       TRUE
#> 2 cell2      P1     S1      <NA>           NA              NA      FALSE
#>   ref_seed init_label
#> 1    FALSE      tumor
#> 2     TRUE  reference
```
