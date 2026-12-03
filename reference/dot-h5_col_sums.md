# Column sums for an H5 dataset

Compute column sums by streaming through an H5 dataset in chunks.

## Usage

``` r
.h5_col_sums(h5_path, dataset, n_cols, chunk_size = 50000L)
```

## Arguments

- h5_path:

  character(1); path to an H5 file.

- dataset:

  character(1); dataset path within the H5 file.

- n_cols:

  integer(1); number of columns in the dataset.

- chunk_size:

  integer(1); chunk size for streaming reads.

## Value

numeric vector of column sums (length = n_cols).

## Examples

``` r
if (FALSE) { # \dontrun{
.h5_col_sums("file.h5", "dataset", n_cols = 100)
} # }
```
