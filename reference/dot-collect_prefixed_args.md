# Collect prefixed arguments from dots

Extract named arguments whose names start with a prefix and strip that
prefix.

## Usage

``` r
.collect_prefixed_args(dots, prefix)
```

## Arguments

- dots:

  list; typically \`list(...)\`.

- prefix:

  character(1); prefix to match.

## Value

list of extracted arguments with prefix removed.
