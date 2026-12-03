# Process a cohort for somatic/LOH variants

Run variant classification, generate enrichment plots, and write summary
files.

## Usage

``` r
process_cohort(
  sce_obj,
  cohort_label,
  out_dir = ".",
  output_prefix = NULL,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = c("cell_classification", "final_label", "cell_classification2"),
  vaf_assay = c("VAF", "vaf"),
  dp_assay = c("DP", "dp"),
  gq_assay = c("GQ", "gq"),
  ngt_assay = c("NGT", "ngt"),
  somatic_ratio_threshold = 3,
  pvalue_method = "wilcox",
  write_plots = TRUE,
  panel = NULL,
  restrict_to_panel = FALSE,
  loh_panel = NULL,
  panel_config_path = NULL,
  verbose = TRUE
)
```

## Arguments

- sce_obj:

  SingleCellExperiment; must contain assays VAF/DP/GQ/NGT and colData
  sample/class columns.

- cohort_label:

  character(1); label used in output naming.

- out_dir:

  character(1); output directory for CSV/plots.

- output_prefix:

  character(1) or NULL; output filename prefix.

- sample_col:

  character vector; candidate colData column names for samples.

- class_col:

  character vector; candidate colData column names for classes.

- vaf_assay:

  character vector; candidate assay names for VAF.

- dp_assay:

  character vector; candidate assay names for DP.

- gq_assay:

  character vector; candidate assay names for GQ.

- ngt_assay:

  character vector; candidate assay names for NGT.

- somatic_ratio_threshold:

  numeric(1); somatic ratio threshold used in plotting.

- pvalue_method:

  character(1); p-value test to use ("wilcox" or "fisher").

- write_plots:

  logical(1); whether to write PDF/PNG plots.

- panel:

  character vector or NULL; optional gene list to restrict calls.

- restrict_to_panel:

  logical(1); if TRUE, restrict analysis to \`panel\` genes.

- loh_panel:

  character vector or NULL; ignored (kept for backwards compatibility).

- panel_config_path:

  character(1) or NULL; ignored (no external panels used).

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`sce\` (updated), \`plot\` (ggplot), and \`csv\`
(data.frame).

## Details

Writes CSV and plot files to \`out_dir\`. Adds
\`rowData(sce_obj)\$variant_type\` and
\`metadata(sce_obj)\$variant_type_matrix\`.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  sce_path <- system.file("extdata", "TAP-0000.sce.rds", package = "CellSync")
  sce <- readRDS(sce_path)
  n_cells <- ncol(SummarizedExperiment::assay(sce, "VAF"))
  SummarizedExperiment::colData(sce)$cell_classification <-
    rep(c("tumor", "reference"), length.out = n_cells)
  process_cohort(sce, cohort_label = "TAP-0000", out_dir = tempdir(), write_plots = FALSE)
}
#> Processing cohort...
#> Classifying variants and collecting metrics...
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
#> annotation_action='label': keeping 0 annotation-failing variants alongside 1000 passing (nothing removed).
#> Optional per-variant background-error filter disabled.
#> Variant classification complete.
#> Generating variant enrichment plot...
#> Variant enrichment plot complete.
#> Cohort processing complete.
#> $sce
#> class: SingleCellExperiment 
#> dim: 1000 200 
#> metadata(25): empty_protein_matrix empty_barcodes ... simulated
#>   variant_type_matrix
#> assays(4): VAF DP GQ NGT
#> rownames(1000): chr12:25245350:C/T chr17:7673802:C/T ...
#>   chr1:92538988:A/G chr2:109191559:G/A
#> rowData names(15): CHROM POS ... End variant_type
#> colnames(200): AAAATCCGGCCCGTCACA AAAGGCAGCGTAGCTTAC ...
#>   TTTCAGAATCGAACTAAG TTTTAAGACTAGGCAACT
#> colData names(32): Barcode Sample ... final_label cluster_label
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(4): CNV Protein VDJ CNV_arm
#> 
#> $plot
#> Warning: Removed 19 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).

#> 
#> $csv
#>  [1] variant_id               Gene.refGene             Sample                  
#>  [4] malignant_proportion     non_malignant_proportion LFC                     
#>  [7] neglog10p                p_value                  p_adj                   
#> [10] Category                
#> <0 rows> (or 0-length row.names)
#> 
```
