# Compute co-mutation statistics with missing-value handling

Calculate pairwise co-occurrence metrics across events in a binary
matrix using pairwise-complete observations per event pair. NAs are
treated as unknown and are removed per pair; event frequencies are
computed ignoring NA.

## Usage

``` r
comutation_table_clone(event_matrix, min_freq = 0.05)
```

## Arguments

- event_matrix:

  matrix-like; rows are cells and columns are events (should have column
  names). Non-zero values are treated as presence; NA indicates unknown.

- min_freq:

  numeric(1); minimum event frequency to include (0-1), computed with NA
  values removed.

## Value

data.frame of event pairs with counts, Jaccard index, Fisher tests, and
the number of observations used per pair.

## Examples

``` r
mat <- matrix(c(1, 0, NA, 1, 0, 1), nrow = 3)
colnames(mat) <- c("A", "B")
comutation_table_clone(mat)
#>   event_1 event_2 n_both n_event_1 n_event_2 jaccard fisher_or fisher_p n_used
#> 1       A       B     NA        NA        NA      NA        NA       NA      2
#>   fisher_q
#> 1       NA
```
