# Cohort oncoprint

Generate a multi-panel oncoprint combining CNV, SNV, and clinical
annotations across cohorts. This wraps the provided cohort oncoprint
script into a reusable function.

## Usage

``` r
cohort_oncoprint(
  sce_list = NULL,
  sce_paths = NULL,
  metadata = NULL,
  metadata_path = NULL,
  metadata_sample_col = c("TAP ID", "TAP_ID", "SampleID", "Sample", "sample",
    "sample_id", "PPID", "Patient", "patient"),
  metadata_cohort_col = c("Cohort", "cohort"),
  treatment_row_map = NULL,
  fish_row_map = NULL,
  treatment_cols = NULL,
  fish_cols = NULL,
  cohort_labels = NULL,
  cohort_filter = NULL,
  genes = c("TNFRSF17", "GPRC5D", "SLAMF7", "DIS3", "KRAS", "TP53", "BRAF", "CD38",
    "FCRL5"),
  sample_col = c("PPID", "Sample", "sample", "sample_id", "Patient", "patient"),
  out_path = file.path(.default_results_dir(), "cohort_report", "05_oncoprint",
    "Combined_Oncoprint_Final_wider.pdf"),
  sample_order = NULL,
  gain_thr = 2.4,
  loss_thr = 1.7,
  cnv_altExp = "CNV",
  cnv_assay = "copy_number",
  ngt_assay = c("ngt", "NGT"),
  binary_stage = FALSE,
  run = TRUE,
  verbose = TRUE
)
```

## Arguments

- sce_list:

  list or NULL; list of SingleCellExperiment objects.

- sce_paths:

  character vector or NULL; paths to \`.rds\` or \`.rda\` files
  containing SCE objects.

- metadata:

  data.frame or NULL; external sample metadata (one row per sample).

- metadata_path:

  character(1) or NULL; path to metadata file (.xlsx/.xls/.csv/.tsv).

- metadata_sample_col:

  character vector; candidate columns for sample IDs in metadata.

- metadata_cohort_col:

  character vector; candidate columns for cohort label in metadata.

- treatment_row_map:

  named character vector or NULL; optional mapping of oncoprint
  treatment row labels to metadata columns.

- fish_row_map:

  named character vector or NULL; optional mapping of oncoprint FISH row
  labels to metadata columns.

- treatment_cols:

  character vector or NULL; convenience input for treatment metadata
  columns. If \`treatment_row_map\` is NULL, this is auto-converted to a
  named map with labels equal to column names.

- fish_cols:

  character vector or NULL; convenience input for FISH metadata columns.
  If \`fish_row_map\` is NULL, this is auto-converted to a named map
  with labels equal to column names.

- cohort_labels:

  character vector or NULL; labels for each cohort (used when metadata
  missing).

- cohort_filter:

  character vector or NULL; restrict to these cohort labels (e.g., "I").

- genes:

  character vector; genes of interest.

- sample_col:

  character vector; candidate columns in colData for sample IDs (e.g.,
  PPID).

- out_path:

  character(1); file path for the output plot.

- sample_order:

  character vector or NULL; explicit sample ordering.

- gain_thr:

  numeric(1); CNV gain threshold.

- loss_thr:

  numeric(1); CNV loss threshold.

- cnv_altExp:

  character(1); CNV altExp name.

- cnv_assay:

  character(1); CNV assay name.

- ngt_assay:

  character vector; NGT assay candidates.

- binary_stage:

  logical(1); if TRUE, render Stage annotation as binary (known vs
  unknown). Default FALSE preserves multilevel stage coloring.

- run:

  logical(1); if FALSE, skip saving to disk.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with plot and supporting data frames.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
op <- cohort_oncoprint(sce_list = list(`TAP-0000` = som$sce),
                       out_path = tempfile(fileext = ".pdf"), verbose = FALSE)
names(op)
#> [1] "plot"            "out_path"        "patient_history" "cnv_data"       
#> [5] "mutation_data"   "onco_df"        
```
