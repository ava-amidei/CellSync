# Test whether a string is an http(s) URL

Test whether a string is an http(s) URL

## Usage

``` r
.is_url(x)
```

## Arguments

- x:

  character(1); string to test.

## Value

logical(1) indicating whether \`x\` is a URL starting with http:// or
https://.

## Examples

``` r
.is_url("https://example.org")
#> [1] TRUE
.is_url("not-a-url")
#> [1] FALSE
```
