# Normalize SCE cell names

Ensure \`colnames(sce)\` and \`rownames(colData(sce))\` are set;
propagate to altExps.

## Usage

``` r
.normalize_sce_cellnames(sce)
```

## Arguments

- sce:

  SingleCellExperiment.

## Value

SingleCellExperiment with normalized cell names.
