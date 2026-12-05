# Annotate variants for a cohort

Run variant annotation per sample, writing annotated SCEs to
\`out_dir\`. Defaults to the in-R basic annotation
(\`annotate_variants_basic()\`).

## Usage

``` r
cohort_annotate_variants(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_annotated"),
  overwrite = FALSE,
  verbose = TRUE,
  annotation = c("basic", "annovar"),
  basic_args = list(),
  annovar_args = list(),
  annovar_multianno_dir = NULL,
  annovar_multianno_path = NULL,
  write_annovar_input = NULL,
  annovar_input_dir = NULL,
  sample_ids = NULL,
  ...,
  summary_path = file.path(out_dir, "cohort_annotate_variants_summary.csv")
)
```

## Arguments

- qc_dir:

  character(1); directory with input \`.rds\` files.

- out_dir:

  character(1); output directory for annotated \`.rds\` files.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- annotation:

  character(1); \`"basic"\` or \`"annovar"\`.

- basic_args:

  list; extra arguments passed to \`annotate_variants_basic()\`.

- annovar_args:

  list; extra arguments passed to \`add_annovar_annotations()\`.

- annovar_multianno_dir:

  character(1) or NULL; directory containing per-sample ANNOVAR
  multianno files.

- annovar_multianno_path:

  character vector or NULL; single multianno path or named vector/list
  with per-sample paths.

- write_annovar_input:

  logical(1) or NULL; when using annovar, write per-sample input files
  (default TRUE).

- annovar_input_dir:

  character(1) or NULL; directory for ANNOVAR input files.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- ...:

  optional overrides forwarded to the selected annotation function.
  Unprefixed arguments are applied to the active \`annotation\` path.
  Use \`basic\_\` or \`annovar\_\` prefixes to target a specific
  backend.

- summary_path:

  character(1) or NULL; output CSV path for the cohort summary (set to
  NULL to skip writing).

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.

## Examples

``` r
# \donttest{
base <- tempfile("cellsync_")
pkgs <- c("TxDb.Hsapiens.UCSC.hg38.knownGene", "BSgenome.Hsapiens.UCSC.hg38",
          "org.Hs.eg.db")
if (all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE))) {
    qc_dir <- file.path(base, "02_qc")
    dir.create(qc_dir, recursive = TRUE)
    invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
              file.path(qc_dir, "TAP-0000.qc.rds")))
    res <- cohort_annotate_variants(qc_dir = qc_dir,
                                    out_dir = file.path(base, "02_annotated"),
                                    annotate_alphamissense = FALSE,
                                    verbose = FALSE)
    res[, c("sample_id", "status")]
}
#>   sample_id status
#> 1  TAP-0000  saved
# }
```
