# Create UMAP plot list

Create UMAP plot list

## Usage

``` r
.make_umap_plots(
  df,
  include_final = FALSE,
  cluster_assay_label = NULL,
  point_size = 1.1,
  clonotype_title = "UMAP: Primary clonotype"
)
```

## Arguments

- df:

  data.frame; output from \`.build_umap_plot_df()\`.

- include_final:

  logical(1); include final label plot when present.

- cluster_assay_label:

  character(1) or NULL; optional subtitle for the cluster plot (e.g.,
  "VAF assay clustering").

- point_size:

  numeric(1); point size for UMAP plots.

- clonotype_title:

  character(1); title for the clonotype UMAP panel.

## Value

list of ggplot objects.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  df <- data.frame(
    UMAP1 = rnorm(4),
    UMAP2 = rnorm(4),
    sample = "S1",
    cluster_id = factor(1),
    CD38 = runif(4),
    CD138 = runif(4),
    CD3 = runif(4),
    CD7 = runif(4),
    clonotype_group = factor("No clonotype")
  )
  .make_umap_plots(df)
}
#> $umap_clusters

#> 
#> $umap_seeds
#> NULL
#> 
#> $marker_plots
#> $marker_plots$CD38

#> 
#> $marker_plots$CD138

#> 
#> $marker_plots$CD3

#> 
#> $marker_plots$CD7

#> 
#> 
#> $variant_plots
#> list()
#> 
#> $umap_marker_cell_type
#> NULL
#> 
#> $umap_marker_cell_type_per_cell
#> NULL
#> 
#> $umap_clonotype

#> 
#> $umap_cd38

#> 
#> $umap_cd138

#> 
#> $umap_cd3

#> 
#> $umap_cd7

#> 
```
