# Compute co-mutation statistics

Calculate pairwise co-occurrence metrics across events in a binary
matrix.

## Usage

``` r
comutation_table(event_matrix, min_freq = 0.05, verbose = TRUE)
```

## Arguments

- event_matrix:

  matrix-like; rows are cells and columns are events (must have column
  names). Non-zero values are treated as presence.

- min_freq:

  numeric(1); minimum event frequency to include (0-1).

- verbose:

  logical(1); whether to emit progress messages.

## Value

data.frame of event pairs with counts, Jaccard index, and Fisher tests.

## Examples

``` r
mat <- matrix(c(1, 0, 1, 1, 0, 1), nrow = 3)
colnames(mat) <- c("A", "B")
comutation_table(mat)
#> Computing comutation table...
#> Comutation table complete.
#>   event_1 event_2 n_both n_event_1 n_event_2 jaccard fisher_or  fisher_p
#> 1       A       B      2         2         2       1       Inf 0.3333333
#>    fisher_q
#> 1 0.3333333
```
