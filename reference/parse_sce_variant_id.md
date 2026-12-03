# Parse SCE variant IDs for ANNOVAR joins

Convert \`"chr:POS:REF/ALT"\` variant IDs into a coordinate table with
ANNOVAR-style columns.

## Usage

``` r
parse_sce_variant_id(variant_id_vec)
```

## Arguments

- variant_id_vec:

  character vector (any length); variant IDs.

## Value

A tibble with \`sce_variant_id\`, \`Chr\`, \`Start\`, \`End\`, \`Ref\`,
and \`Alt\`.

## Examples

``` r
parse_sce_variant_id(c("chr1:10:A/T", "1:20:G/C"))
#> # A tibble: 2 × 6
#>   sce_variant_id Chr   Start   End Ref   Alt  
#>   <chr>          <chr> <int> <int> <chr> <chr>
#> 1 chr1:10:A/T    1        10    10 A     T    
#> 2 1:20:G/C       1        20    20 G     C    
```
