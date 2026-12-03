# Plot co-mutation statistics

Visualize pairwise event statistics as a scatter plot.

## Usage

``` r
comutation_plot(
  comutation_df,
  metric = c("fisher_q", "jaccard", "n_both"),
  out_path = NULL,
  verbose = TRUE
)
```

## Arguments

- comutation_df:

  data.frame; output from \`comutation_table()\`.

- metric:

  character(1); column used for point color.

- out_path:

  character(1) or NULL; file path to save the plot.

- verbose:

  logical(1); whether to emit progress messages.

## Value

ggplot object, or NULL if input is empty.

## Details

Writes a plot file when \`out_path\` is provided.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  mat <- matrix(c(1, 0, 1, 1, 0, 1), nrow = 3)
  colnames(mat) <- c("A", "B")
  df <- comutation_table(mat)
  comutation_plot(df)
}
#> Computing comutation table...
#> Comutation table complete.
#> Generating comutation plot...
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the CellSync package.
#>   Please report the issue at <https://github.com/ava-amidei/CellSync/issues>.
#> Comutation plot complete.
#> Warning: Removed 1 row containing missing values or values outside the scale range
#> (`geom_point()`).
```
