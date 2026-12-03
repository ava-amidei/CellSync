# Group clonotypes within samples

Group clonotypes within samples

## Usage

``` r
.make_clonotype_group(clonotype, sample)
```

## Arguments

- clonotype:

  character vector; clonotype IDs.

- sample:

  character vector; sample IDs.

## Value

factor with levels "Primary clonotype", "Other clonotype", "No
clonotype".

## Examples

``` r
.make_clonotype_group(c("A", NA), c("S1", "S1"))
#> [1] Primary clonotype No clonotype     
#> Levels: Primary clonotype Other clonotype No clonotype
```
