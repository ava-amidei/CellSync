# Read the first available H5 dataset

Iterate over candidate paths and return the first dataset that can be
read.

## Usage

``` r
.h5_read_first(h5_path, paths)
```

## Arguments

- h5_path:

  character(1); path to an H5 file.

- paths:

  character vector; candidate dataset paths.

## Value

The first successfully read dataset, or NULL if none exist.

## Examples

``` r
if (FALSE) { # \dontrun{
.h5_read_first("file.h5", c("path1", "path2"))
} # }
```
