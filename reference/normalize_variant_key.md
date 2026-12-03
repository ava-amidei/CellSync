# Normalise a variant key to a minimal, convention-independent form

Reduce a variant key to a minimal representation so that keys written in
VCF convention and keys written in ANNOVAR convention compare equal when
they describe the same event.

## Usage

``` r
normalize_variant_key(key)
```

## Arguments

- key:

  character vector; keys of the form \`chr:pos:REF/ALT\`. Either allele
  may be \`"-"\` (ANNOVAR style) or carry a shared anchor base (VCF
  style).

## Value

character vector of normalised keys, \`chr:pos:REF\>ALT\`, with \`-\`
for an empty side.

## Details

Bulk callers write a deletion in VCF convention with a shared anchor
base (\`chr8:127738253:TC/T\`); the single-cell path stores it in
ANNOVAR convention with the anchor stripped (\`chr8:127738254:C/-\`).
Both describe deleting the same single base, but the literal keys
differ, so an exact-string join reports a false mismatch. Right-trimming
the shared suffix and then left-trimming the shared prefix collapses
both to \`chr8:127738254:C\>-\`.

Trim order matters: \`TCA\>TA\` is a deletion of C, which
prefix-trimming alone would mis-render as the substitution \`CA\>A\`.

## Examples

``` r
normalize_variant_key(c("chr8:127738253:TC/T", "chr8:127738254:C/-"))
#> [1] "chr8:127738254:C>-" "chr8:127738254:C>-"
```
