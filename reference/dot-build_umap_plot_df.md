# Build a plotting data.frame for UMAP panels

Build a plotting data.frame for UMAP panels

## Usage

``` r
.build_umap_plot_df(
  sce,
  cfg,
  umap_coords,
  cluster_id,
  feat = NULL,
  marker_zscore = FALSE
)
```

## Arguments

- sce:

  SingleCellExperiment; used to retrieve marker expression.

- cfg:

  list; configuration list.

- umap_coords:

  matrix/data.frame; UMAP coordinates.

- cluster_id:

  integer vector; cluster IDs per cell.

- feat:

  data.frame or NULL; output of \`build_features_and_seeds()\`.

- marker_zscore:

  logical(1); z-score marker expression per marker.

## Value

data.frame with UMAP coordinates, clusters, clonotype, and markers.

## Examples

``` r
if (FALSE) { # \dontrun{
plot_df <- .build_umap_plot_df(sce, cfg, umap_coords, cluster_id)
} # }
```
