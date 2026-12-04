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
