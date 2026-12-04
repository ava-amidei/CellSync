# Merge argument lists

Combine a base list with override values using \`modifyList()\`.

## Usage

``` r
.merge_arg_lists(base, overrides, name = "args")
```

## Arguments

- base:

  list or NULL; base argument list.

- overrides:

  list or NULL; values to override in \`base\`.

- name:

  character(1); name used in error messages.

## Value

list of merged arguments.
