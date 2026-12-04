# Score silhouette metrics for UMAP embeddings

Compute per-sample and per-patient silhouette scores using UMAP
coordinates and classification labels, optionally writing summary files
and plots.

## Usage

``` r
score_silhouette(
  umap_df,
  output_dir = NULL,
  write_plots = TRUE,
  verbose = TRUE
)
```

## Arguments

- umap_df:

  data.frame; must include \`UMAP1\`, \`UMAP2\`, \`sample\`,
  \`final_label\`, \`seed_label\`, \`cluster_call\`, \`cd38\`, and
  \`clonotype_frequency\` columns.

- output_dir:

  character(1) or NULL; directory for output files.

- write_plots:

  logical(1); whether to write plots and summary files.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`scores\`, \`per_cell\`, \`patient_summary\`, \`plot_paths\`,
and \`umap_df\`.

## Details

When \`write_plots=TRUE\`, writes CSV/RDS summaries and cohort UMAP
panels to \`output_dir\`.

## Examples

``` r
if (requireNamespace("cluster", quietly = TRUE) &&
    requireNamespace("ggplot2", quietly = TRUE)) {
  umap_df <- data.frame(
    UMAP1 = rnorm(6),
    UMAP2 = rnorm(6),
    sample = rep("S1", 6),
    final_label = rep(c("tumor", "reference"), each = 3),
    seed_label = rep(c("tumor", "reference"), each = 3),
    cluster_call = rep("tumor", 6),
    cd38 = rnorm(6),
    clonotype_frequency = c(1, 0.5, 0.2, 1, 0.3, 0.1)
  )
  score_silhouette(umap_df, write_plots = FALSE)
}
#> Scoring silhouette metrics...
#> Warning: Unknown or uninitialised column: `sample`.
#> Silhouette scoring complete.
#> $scores
#> # A tibble: 1 × 10
#>   sample patient cohort  n_cells n_tumor n_reference mean_silhouette
#>   <chr>  <chr>   <chr>     <int>   <int>       <int>           <dbl>
#> 1 S1     S1      unknown       6       3           3           0.198
#> # ℹ 3 more variables: tumor_mean_silhouette <dbl>,
#> #   reference_mean_silhouette <dbl>, status <chr>
#> 
#> $per_cell
#> # A tibble: 6 × 14
#>   sample  UMAP1   UMAP2 final_label seed_label cluster_call   cd38
#>   <chr>   <dbl>   <dbl> <fct>       <fct>      <fct>         <dbl>
#> 1 S1      0.365 0.270   tumor       tumor      tumor        -0.880
#> 2 S1      0.483 0.0248  tumor       tumor      tumor        -0.848
#> 3 S1      1.24  0.457   tumor       tumor      tumor        -0.802
#> 4 S1      0.326 0.00595 reference   reference  tumor         1.10 
#> 5 S1     -0.398 1.46    reference   reference  tumor         0.246
#> 6 S1     -1.62  0.486   reference   reference  tumor         0.805
#> # ℹ 7 more variables: clonotype_frequency <dbl>, patient <chr>, cohort <chr>,
#> #   clonotype <chr>, clonotype_rank <dbl>, cd38_z <dbl>, silhouette_width <dbl>
#> 
#> $patient_summary
#> # A tibble: 1 × 8
#>   cohort  patient n_samples n_cells mean_silhouette tumor_mean_silhouette
#>   <chr>   <chr>       <int>   <int>           <dbl>                 <dbl>
#> 1 unknown S1              1       6           0.198                 0.545
#> # ℹ 2 more variables: reference_mean_silhouette <dbl>, status <chr>
#> 
#> $plot_paths
#> list()
#> 
#> $umap_df
#> # A tibble: 6 × 13
#>    UMAP1   UMAP2 sample final_label seed_label cluster_call   cd38
#>    <dbl>   <dbl> <chr>  <fct>       <fct>      <fct>         <dbl>
#> 1  0.365 0.270   S1     tumor       tumor      tumor        -0.880
#> 2  0.483 0.0248  S1     tumor       tumor      tumor        -0.848
#> 3  1.24  0.457   S1     tumor       tumor      tumor        -0.802
#> 4  0.326 0.00595 S1     reference   reference  tumor         1.10 
#> 5 -0.398 1.46    S1     reference   reference  tumor         0.246
#> 6 -1.62  0.486   S1     reference   reference  tumor         0.805
#> # ℹ 6 more variables: clonotype_frequency <dbl>, patient <chr>, cohort <chr>,
#> #   clonotype <chr>, clonotype_rank <dbl>, cd38_z <dbl>
#> 
```
