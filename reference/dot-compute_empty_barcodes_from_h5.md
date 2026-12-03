# Identify empty barcodes from H5

Determine empty barcodes based on protein (and optional DNA) quantiles.

## Usage

``` r
.compute_empty_barcodes_from_h5(
  h5_path,
  protein_quantile = 0.01,
  dna_quantile = NULL,
  chunk_size = 50000L
)
```

## Arguments

- h5_path:

  character(1); path to an H5 file.

- protein_quantile:

  numeric(1); protein quantile for empty definition.

- dna_quantile:

  numeric(1) or NULL; DNA quantile filter (optional).

- chunk_size:

  integer(1); chunk size for streaming reads.

## Value

list with empty barcode indices, totals, and thresholds.

## Examples

``` r
if (FALSE) { # \dontrun{
.compute_empty_barcodes_from_h5("file.h5")
} # }
```
