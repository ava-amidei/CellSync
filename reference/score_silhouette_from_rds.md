# Score silhouette metrics from an RDS file

Load a saved UMAP data.frame and run \`score_silhouette()\`.

## Usage

``` r
score_silhouette_from_rds(
  umap_path,
  output_dir = NULL,
  write_plots = TRUE,
  verbose = TRUE
)
```

## Arguments

- umap_path:

  character(1); path to an RDS file containing \`umap_df\`.

- output_dir:

  character(1) or NULL; directory for output files.

- write_plots:

  logical(1); whether to write plots and summary files.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list as returned by \`score_silhouette()\`.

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
  tmp <- tempfile(fileext = ".rds")
  saveRDS(umap_df, tmp)
  score_silhouette_from_rds(tmp, write_plots = FALSE)
}
#> Loading UMAP data from RDS...
#> Scoring silhouette metrics...
#> Warning: Unknown or uninitialised column: `sample`.
#> Silhouette scoring complete.
#> $scores
#> # A tibble: 1 × 10
#>   sample patient cohort  n_cells n_tumor n_reference mean_silhouette
#>   <chr>  <chr>   <chr>     <int>   <int>       <int>           <dbl>
#> 1 S1     S1      unknown       6       3           3         -0.0682
#> # ℹ 3 more variables: tumor_mean_silhouette <dbl>,
#> #   reference_mean_silhouette <dbl>, status <chr>
#> 
#> $per_cell
#> # A tibble: 6 × 14
#>   sample   UMAP1  UMAP2 final_label seed_label cluster_call    cd38
#>   <chr>    <dbl>  <dbl> <fct>       <fct>      <fct>          <dbl>
#> 1 S1     -1.69   -0.870 tumor       tumor      tumor         0.169 
#> 2 S1     -0.337  -1.05  tumor       tumor      tumor        -1.74  
#> 3 S1      0.0377 -0.324 tumor       tumor      tumor        -0.184 
#> 4 S1      1.44    1.29  reference   reference  tumor        -0.764 
#> 5 S1     -2.07   -1.33  reference   reference  tumor        -0.0585
#> 6 S1      0.0556 -1.32  reference   reference  tumor        -0.0911
#> # ℹ 7 more variables: clonotype_frequency <dbl>, patient <chr>, cohort <chr>,
#> #   clonotype <chr>, clonotype_rank <dbl>, cd38_z <dbl>, silhouette_width <dbl>
#> 
#> $patient_summary
#> # A tibble: 1 × 8
#>   cohort  patient n_samples n_cells mean_silhouette tumor_mean_silhouette
#>   <chr>   <chr>       <int>   <int>           <dbl>                 <dbl>
#> 1 unknown S1              1       6         -0.0682                 0.291
#> # ℹ 2 more variables: reference_mean_silhouette <dbl>, status <chr>
#> 
#> $plot_paths
#> list()
#> 
#> $umap_df
#> # A tibble: 6 × 13
#>     UMAP1  UMAP2 sample final_label seed_label cluster_call    cd38
#>     <dbl>  <dbl> <chr>  <fct>       <fct>      <fct>          <dbl>
#> 1 -1.69   -0.870 S1     tumor       tumor      tumor         0.169 
#> 2 -0.337  -1.05  S1     tumor       tumor      tumor        -1.74  
#> 3  0.0377 -0.324 S1     tumor       tumor      tumor        -0.184 
#> 4  1.44    1.29  S1     reference   reference  tumor        -0.764 
#> 5 -2.07   -1.33  S1     reference   reference  tumor        -0.0585
#> 6  0.0556 -1.32  S1     reference   reference  tumor        -0.0911
#> # ℹ 6 more variables: clonotype_frequency <dbl>, patient <chr>, cohort <chr>,
#> #   clonotype <chr>, clonotype_rank <dbl>, cd38_z <dbl>
#> 
```
