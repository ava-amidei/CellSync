# Resolve a liftover chain source

Prefer \`chain_url\` over \`chain_path\`, otherwise build a UCSC URL
from \`genome_from\` and \`genome_to\`.

## Usage

``` r
.resolve_chain_source(
  chain_path = NULL,
  chain_url = NULL,
  genome_from = "hg19",
  genome_to = "hg38"
)
```

## Arguments

- chain_path:

  character(1) or NULL; local path or URL to a chain file.

- chain_url:

  character(1) or NULL; explicit URL to a chain file.

- genome_from:

  character(1); source genome build (e.g. "hg19").

- genome_to:

  character(1); target genome build (e.g. "hg38").

## Value

character(1) path or URL to a chain file.

## Examples

``` r
.resolve_chain_source(chain_path = "chain.over", genome_from = "hg19", genome_to = "hg38")
#> [1] "chain.over"
```
