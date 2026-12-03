# Clone-level feature table

Build a per-clone table with clone fractions, mutation labels, CNV
values, and protein marker summaries. Designed to run after
\`infer_clones()\` on a single sample or on per-sample results produced
by \`cohort_clones()\`.

## Usage

``` r
clone_feature_table(
  clone_res = NULL,
  sce = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  sample_id = NULL,
  tap_id_trim = FALSE,
  protein_assay = c("dsb", "clr", "logcounts", "counts", "Protein", "ADT", "adt"),
  protein_altExp = c("Protein", "protein"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_arm_altExp = c("CNV_arm", "cnv_arm"),
  gene_coords = NULL,
  mutation_sep = "; ",
  include_genotype = TRUE,
  write_csv = FALSE,
  out_path = NULL,
  verbose = TRUE
)
```

## Arguments

- clone_res:

  list or NULL; output from \`infer_clones()\` (or a \`.clones.rds\`)
  that contains \`sce\` and \`clone_info\`.

- sce:

  SingleCellExperiment or NULL; used if \`clone_res\` is not provided.

- clone_info:

  list or NULL; clone info list if \`clone_res\` is not provided.

- clone_out_dir:

  character(1) or NULL; directory with clone outputs (used to read
  \`step6_clone_variant_labels\_\*.csv\` if present).

- sample_id:

  character(1) or NULL; optional sample ID override.

- tap_id_trim:

  logical(1); if TRUE, extract the numeric portion from \`TAP-####\`
  (default FALSE).

- protein_assay:

  character vector; candidate protein assays to summarize.

- protein_altExp:

  character vector; candidate Protein altExp names.

- cnv_altExp:

  character vector; candidate CNV altExp names.

- cnv_arm_altExp:

  character vector; candidate CNV arm altExp names.

- gene_coords:

  data.frame or NULL; optional gene coordinate overrides with columns
  \`gene\`, \`chrom\`, \`start\`, and \`end\` (hg38). If NULL, gene
  positions are inferred from variant rowData when possible.

- mutation_sep:

  character(1); separator for mutation labels.

- include_genotype:

  logical(1); prepend genotype labels (HET/HOM/LOH) when building
  mutation strings (default TRUE).

- write_csv:

  logical(1); write the table to \`out_path\` if TRUE.

- out_path:

  character(1) or NULL; path for CSV output (required if \`write_csv\`
  is TRUE).

- verbose:

  logical(1); whether to emit progress messages.

## Value

data.frame with the requested columns.
