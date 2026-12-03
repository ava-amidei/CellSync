# Slugify strings

Replace non-alphanumeric characters with a separator and collapse runs.

## Usage

``` r
.slugify(x, replacement = "_")
```

## Arguments

- x:

  character vector (any length); values to slugify.

- replacement:

  character(1); replacement string for non-alphanumerics.

## Value

character vector of slugified values.

## Examples

``` r
.slugify(c("A sample", "B/C"))
#> [1] "A_sample" "B_C"     
```
