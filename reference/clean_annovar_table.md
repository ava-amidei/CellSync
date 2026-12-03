# Clean ANNOVAR character fields

Convert "." and empty strings to NA in character columns.

## Usage

``` r
clean_annovar_table(df)
```

## Arguments

- df:

  data.frame (any rows); ANNOVAR table.

## Value

data.frame with cleaned character columns.

## Examples

``` r
clean_annovar_table(data.frame(a = c(".", "x"), b = c("", "y")))
#>      a    b
#> 1 <NA> <NA>
#> 2    x    y
```
