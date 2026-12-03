# Get dataset dimensions from an H5 file

Get dataset dimensions from an H5 file

## Usage

``` r
.h5_dataset_dims(h5_path, dataset)
```

## Arguments

- h5_path:

  character(1); path to an H5 file.

- dataset:

  character(1); dataset path within the H5 file.

## Value

integer vector of dataset dimensions, or NA on failure.

## Examples

``` r
if (FALSE) { # \dontrun{
.h5_dataset_dims("file.h5", "dataset")
} # }
```
