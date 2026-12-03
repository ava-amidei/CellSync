# Build VDJ clonotype table

Summarize dominant heavy and light chain gene combinations per cell.

## Usage

``` r
build_clone_table(vdj_counts, verbose = TRUE)
```

## Arguments

- vdj_counts:

  matrix-like; rows are V/D/J gene segments, columns are cells (must
  have rownames and colnames).

- verbose:

  logical(1); whether to emit progress messages.

## Value

data.frame with per-cell clonotype combinations and mean counts.

## Examples

``` r
mat <- matrix(0, nrow = 4, ncol = 2,
  dimnames = list(c("IGHV1", "IGHD1", "IGHJ1", "IGKJ1"), c("cell1", "cell2")))
mat["IGHV1", "cell1"] <- 5
mat["IGHD1", "cell1"] <- 5
mat["IGHJ1", "cell1"] <- 5
mat["IGKJ1", "cell1"] <- 3
build_clone_table(mat)
#>    Cell              IGH1 IGH.Counts.1 IGL1 IGL.Counts.1 IGH2 IGH.Counts.2 IGL2
#> 1 cell1 IGHV1|IGHD1|IGHJ1            5   NA           NA   NA           NA   NA
#>   IGL.Counts.2
#> 1           NA
```
