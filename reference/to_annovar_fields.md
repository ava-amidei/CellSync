# Convert variant fields to ANNOVAR-style coordinates

Compute start/end/ref/alt values for ANNOVAR input, adjusting for indels
and symbolic alleles.

## Usage

``` r
to_annovar_fields(chr, pos, ref, alt)
```

## Arguments

- chr:

  character vector (any length); chromosome names.

- pos:

  numeric vector (same length as \`chr\`); 1-based positions.

- ref:

  character vector (same length as \`chr\`); reference alleles.

- alt:

  character vector (same length as \`chr\`); alternate alleles.

## Value

A list with elements \`start\`, \`end\`, \`ref\`, and \`alt\` (all
vectors).

## Examples

``` r
to_annovar_fields(c("chr1", "chr1"), c(10, 11), c("A", "AT"), c("T", "A"))
#> $start
#> [1] 10 12
#> 
#> $end
#> [1] 10 12
#> 
#> $ref
#> [1] "A" "T"
#> 
#> $alt
#> [1] "T" "-"
#> 
```
