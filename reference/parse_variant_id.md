# Parse variant IDs into fields

Split variant identifiers of the form \`"chr:POS:REF/ALT"\` into
components.

## Usage

``` r
parse_variant_id(variant_id_vec)
```

## Arguments

- variant_id_vec:

  character vector (any length); variant IDs in the form
  \`"chr:POS:REF/ALT"\`.

## Value

A tibble with columns \`variant_id\`, \`chr\`, \`pos\`, \`ref\`, and
\`alt\`.

## Examples

``` r
parse_variant_id(c("chr1:10:A/T", "chr2:20:G/-"))
#> # A tibble: 2 × 5
#>   variant_id  chr     pos ref   alt  
#>   <chr>       <chr> <int> <chr> <chr>
#> 1 chr1:10:A/T chr1     10 A     T    
#> 2 chr2:20:G/- chr2     20 G     -    
```
