# Coerce a list argument

Ensure an input is a list, returning an empty list for NULL.

## Usage

``` r
.coerce_list_arg(x, name = "args")
```

## Arguments

- x:

  list or NULL; input to coerce.

- name:

  character(1); name used in error messages.

## Value

list (possibly empty).

## Examples

``` r
.coerce_list_arg(NULL)
#> list()
.coerce_list_arg(list(a = 1))
#> $a
#> [1] 1
#> 
```
