# Compute UMAP coordinates from VAF

Build a 2D embedding from VAF data for selected cells.

## Usage

``` r
compute_umap_from_vaf(sce, cells, cfg, sample_id = NULL, verbose = TRUE)
```

## Arguments

- sce:

  SingleCellExperiment; must contain a VAF assay.

- cells:

  integer or character vector; columns (cells) to include.

- cfg:

  list; configuration list with UMAP settings.

- sample_id:

  character(1) or NULL; label used in warnings.

- verbose:

  logical(1); whether to emit progress messages.

## Value

numeric matrix with two columns (UMAP coordinates), or NULL.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("uwot", quietly = TRUE)) {
  vaf <- matrix(runif(20), nrow = 4)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf))
  cfg <- default_cell_classification_config()
  compute_umap_from_vaf(sce, cells = seq_len(ncol(sce)), cfg = cfg)
}
#>            [,1]        [,2]
#> [1,]  0.5319656  0.74195175
#> [2,] -0.4460102  0.87831764
#> [3,]  0.7277473 -0.61992378
#> [4,] -0.6947361 -0.03564758
#> [5,] -0.1189667 -0.96469803
#> attr(,"scaled:center")
#> [1] -19.98544  18.28018
```
