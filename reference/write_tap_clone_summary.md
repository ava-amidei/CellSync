# Write TAP clone summary CSV

Build a clone-level summary table and write \`\<TAP-ID\>\_summary.csv\`
with: TAP ID, clone number, clone fraction, somatic mutation labels
(HET/HOM), LOH labels, focal copy number for key genes, chromosome-arm
copy number (chr1-22 p/q), and normalized protein expression per clone
(z-scored by default).

## Usage

``` r
write_tap_clone_summary(
  clone_res = NULL,
  sce = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  sample_id = NULL,
  tap_id = NULL,
  protein_assay = c("clr", "dsb", "logcounts", "counts", "Protein", "ADT", "adt"),
  protein_scale = c("zscore", "raw"),
  protein_altExp = c("Protein", "protein"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_arm_altExp = c("CNV_arm", "cnv_arm"),
  cnv_assay = c("copy_number", "centered", "cn_centered", "log2ratio", "counts"),
  out_dir = ".",
  write_csv = TRUE,
  out_path = NULL,
  mutation_sep = ", ",
  loh_sep = ", ",
  verbose = TRUE
)
```

## Arguments

- clone_res:

  list or NULL; output from \`infer_clones()\` containing \`sce\` and
  \`clone_info\`.

- sce:

  SingleCellExperiment or NULL; used if \`clone_res\` is not provided.

- clone_info:

  list or NULL; clone info list if \`clone_res\` is not provided.

- clone_out_dir:

  character(1) or NULL; clone output directory containing
  \`step6_clone_variant_labels\_\*.csv\`.

- sample_id:

  character(1) or NULL; sample override for selecting clone rows.

- tap_id:

  character(1) or NULL; TAP ID override (for output filename and
  \`TAP_ID\` column). If NULL, parsed from \`sample_id\`.

- protein_assay:

  character vector; candidate protein assays to summarize.

- protein_scale:

  character(1); protein summary scale: \`"zscore"\` (default) or
  \`"raw"\` to return clone-level normalized protein means without
  z-scoring.

- protein_altExp:

  character vector; candidate Protein altExp names.

- cnv_altExp:

  character vector; candidate CNV altExp names.

- cnv_arm_altExp:

  character vector; candidate CNV arm altExp names.

- cnv_assay:

  character vector; candidate CNV assays for copy-number values.

- out_dir:

  character(1); output directory when \`out_path\` is NULL.

- write_csv:

  logical(1); whether to write CSV output.

- out_path:

  character(1) or NULL; explicit output CSV path.

- mutation_sep:

  character(1); separator for somatic mutation labels.

- loh_sep:

  character(1); separator for LOH labels.

- verbose:

  logical(1); whether to emit progress messages.

## Value

data.frame summary table. When \`write_csv = TRUE\`, an \`out_path\`
attribute is attached.
