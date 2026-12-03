# Download and/or decompress a chain file if needed

If \`chain_src\` is a URL, download it to a temporary file and gunzip
when the filename ends with \`.gz\`.

## Usage

``` r
.download_chain_if_needed(chain_src)
```

## Arguments

- chain_src:

  character(1); local path or http(s) URL.

## Value

character(1) path to a local file.

## Details

This function writes temporary files when \`chain_src\` is a URL.

## Examples

``` r
tmp <- tempfile(fileext = ".chain")
file.create(tmp)
#> [1] TRUE
.download_chain_if_needed(tmp)
#> [1] "/tmp/RtmpyKXQCN/file1d001ed2dec2.chain"
```
