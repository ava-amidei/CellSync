# Load cohort objects from a directory

Read \`.rds\` files and return a list keyed by sample id, handling cases
where the saved object is an SCE or a list containing \`sce\`.

## Usage

``` r
.load_cohort_objects(dir, pattern = "\\.rds$")
```

## Arguments

- dir:

  character(1); directory path.

- pattern:

  character(1); regex for files to load.

## Value

named list; each entry has \`sce\`, \`raw\`, and \`path\`.
