# Run cohort oncoprint with SCE auto-discovery

Discover one SCE file per sample folder (most recently modified
\`.sce\*\` file) and run \`cohort_oncoprint()\` end-to-end.

## Usage

``` r
cohort_oncoprint_autodiscover(
  results_dir,
  metadata = NULL,
  metadata_path = NULL,
  sample_dir_pattern = NULL,
  sce_pattern = "\\.sce(?:_MANE)?\\.(?:rda|rds|rdata)$",
  include_root = FALSE,
  strict = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- results_dir:

  character(1); directory containing per-sample folders.

- metadata:

  data.frame or NULL; optional external sample metadata.

- metadata_path:

  character(1) or NULL; path to metadata file.

- sample_dir_pattern:

  character vector or NULL; optional regex filters applied to sample
  folder names.

- sce_pattern:

  character(1); regex used to detect SCE files.

- include_root:

  logical(1); if TRUE, also search \`results_dir\` itself.

- strict:

  logical(1); if TRUE, error when any selected folder has no SCE.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  additional arguments passed to \`cohort_oncoprint()\`.

## Value

list with oncoprint result, selected SCE paths, and discovery manifest.

## Examples

``` r
res_dir <- tempfile("results_")
dir.create(file.path(res_dir, "TAP-0000"), recursive = TRUE, showWarnings = FALSE)
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
saveRDS(som$sce, file.path(res_dir, "TAP-0000", "TAP-0000.sce.rds"))
op <- cohort_oncoprint_autodiscover(res_dir,
                                    out_path = tempfile(fileext = ".pdf"),
                                    verbose = FALSE)
names(op)
#> [1] "oncoprint"          "sce_paths"          "discovery_manifest"
```
