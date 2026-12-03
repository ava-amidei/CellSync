# Ensure output directory exists

Create a directory path (recursively) if it does not already exist.

## Usage

``` r
.ensure_out_dir(path)
```

## Arguments

- path:

  character(1) or NULL; directory path.

## Value

character(1) input path, invisibly.

## Details

This function creates directories on disk when \`path\` is non-empty.

## Examples

``` r
tmp <- tempfile()
.ensure_out_dir(tmp)
#> [1] "/tmp/RtmpyKXQCN/file1d0015124517"
dir.exists(tmp)
#> [1] TRUE
```
