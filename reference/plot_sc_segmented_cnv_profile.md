# Plot segmented CNV profiles per sample

Create a two-panel CNV plot per sample: pseudo-bulk log2ratio with
segments, and a state tile track (loss/neutral/gain) based on segment
copy number.

## Usage

``` r
plot_sc_segmented_cnv_profile(
  sce,
  out_dir,
  cnv_altExp_name = "CNV",
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  cell_type_col = "cell_classification",
  cell_type_to_plot = "tumor",
  del_threshold = 1.9,
  dup_threshold = 2.3,
  use_dynamic_gain_threshold = TRUE,
  segment_alpha = 0.05,
  undo_splits = "sdundo",
  undo_SD = 2,
  x_chr = 1:22,
  include_chrX = TRUE,
  write_plots = TRUE,
  store_calls = TRUE,
  calls_assay_name = "segmented_cnv_call",
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain a CNV altExp with assays
  \`copy_number\` and \`log2ratio\`. CNV rowData must include
  CHROM/START/END columns (case-insensitive). colData must include
  \`sample_col\` and \`cell_type_col\`.

- out_dir:

  character(1); output directory for PNGs.

- cnv_altExp_name:

  character(1); altExp name holding CNV assays.

- sample_col:

  character vector; candidate colData column names for sample IDs.

- cell_type_col:

  character(1); colData column with tumor/reference labels.

- cell_type_to_plot:

  character vector; cell types to plot (e.g., "tumor").

- del_threshold:

  numeric(1); copy number loss threshold.

- dup_threshold:

  numeric(1); copy number gain threshold.

- use_dynamic_gain_threshold:

  logical(1); adapt gain threshold by percentile.

- segment_alpha:

  numeric(1); DNAcopy segmentation alpha.

- undo_splits:

  character(1); DNAcopy undo.splits value.

- undo_SD:

  numeric(1); DNAcopy undo.SD value.

- x_chr:

  integer or character vector; chromosomes to include.

- include_chrX:

  logical(1); include chrX in plots.

- write_plots:

  logical(1); write PNG plots to \`out_dir\`.

- store_calls:

  logical(1); store segment-derived loss/neutral/gain calls in the CNV
  altExp.

- calls_assay_name:

  character(1); assay name used when storing calls.

- verbose:

  logical(1); whether to emit progress messages.

## Value

Invisible list with \`paths\` (named by sample), \`skipped\` reasons,
and \`sce\`. When \`store_calls\` is TRUE, \`sce\` contains a
bin-by-cell character assay named by \`calls_assay_name\` in
\`altExp(sce, cnv_altExp_name)\`.

## Details

Writes PNG files to \`out_dir\`. Samples without matching cells or
missing CNV data are skipped with a warning.

## Examples

``` r
# \donttest{
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
res <- plot_sc_segmented_cnv_profile(sce, out_dir = tempfile(), verbose = FALSE)
res$paths
#> $`TAP-0000`
#> [1] "/tmp/RtmpbDvT4s/file1d7e3729df96/TAP-0000_SC_Segmented_CNV_Profile_tumor.png"
#> 
# }
```
