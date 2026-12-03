# Compute silhouette summary for tumor/reference labels

Compute mean silhouette for tumor/reference labels using UMAP
coordinates.

## Usage

``` r
.cohort_silhouette_summary(umap_df, label_vec)
```

## Arguments

- umap_df:

  data.frame; must include \`UMAP1\`, \`UMAP2\`, and \`cell\`.

- label_vec:

  named character vector; tumor/reference labels per cell.

## Value

list with \`mean_silhouette\`, \`status\`, \`n_cells\`, \`n_tumor\`, and
\`n_reference\`.
