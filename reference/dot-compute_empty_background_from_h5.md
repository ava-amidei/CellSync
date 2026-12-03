# Compute empty protein background from H5

Build an empty-cell background matrix for DSB normalization.

## Usage

``` r
.compute_empty_background_from_h5(
  h5_path,
  protein_quantile = 0.01,
  dna_quantile = NULL,
  chunk_size = 50000L,
  max_barcodes = 50000,
  feature_reference = NULL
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

- max_barcodes:

  integer(1); maximum number of empty barcodes to keep.

- feature_reference:

  character vector or NULL; feature IDs to subset.

## Value

list with \`background_matrix\`, \`empty_barcodes\`, and metadata, or
NULL.

## Examples

``` r
if (FALSE) { # \dontrun{
.compute_empty_background_from_h5("file.h5")
} # }
```
