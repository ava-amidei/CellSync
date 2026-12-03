# Merge low-fraction ADO clones

Drop clones whose mean fraction across samples is below a threshold.

## Usage

``` r
merge_ado_clones(clone_info, min_clone_frac = 0.02, verbose = TRUE)
```

## Arguments

- clone_info:

  list; clone information from \`infer_clones()\` (ADO method).

- min_clone_frac:

  numeric(1); minimum mean clone fraction to keep.

- verbose:

  logical(1); whether to emit progress messages.

## Value

clone_info list with filtered \`clone_fractions\` and
\`clone_genotypes\`.

## Examples

``` r
clone_info <- list(
  clone_fractions = matrix(c(0.01, 0.5), nrow = 2, dimnames = list(c("C1", "C2"), "S1")),
  clone_genotypes = matrix(1, nrow = 1, ncol = 2, dimnames = list("v1", c("C1", "C2")))
)
merge_ado_clones(clone_info, min_clone_frac = 0.05)
#> Merging ADO clones...
#> Clone merge complete.
#> $clone_fractions
#>     S1
#> C2 0.5
#> 
#> $clone_genotypes
#>    C2
#> v1  1
#> 
```
