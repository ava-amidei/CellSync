# Row sums for an H5 dataset

Compute row sums by streaming through an H5 dataset in chunks.

## Usage

``` r
.h5_row_sums(h5_path, dataset, n_rows, chunk_size = 50000L)
```

## Arguments

- h5_path:

  character(1); path to an H5 file.

- dataset:

  character(1); dataset path within the H5 file.

- n_rows:

  integer(1); number of rows in the dataset.

- chunk_size:

  integer(1); chunk size for streaming reads.

## Value

numeric vector of row sums (length = n_rows).

## Examples

``` r
if (FALSE) { # \dontrun{
.h5_row_sums("file.h5", "dataset", n_rows = 100)
} # }
```
