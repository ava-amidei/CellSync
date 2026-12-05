# Calculate single-cell CNV profiles (paper method, centered)

Perform per-sample normalization of CNV read counts, derive relative
ploidy, log2 ratios, and copy number, and store results in CNV altExp
assays.

## Usage

``` r
calculate_SC_CN_PaperMethod_Centered(
  sce,
  cnv_altExp_name = "CNV",
  counts_assay = c("counts", "read_counts"),
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  ref_col_norm = c("cell_classification", "cell_class", "Cell_Classification"),
  ref_val_norm = "reference",
  cell_type_col = c("cell_classification", "cell_class", "Cell_Classification"),
  excluded_cell_type = "excluded",
  min_ref_cells = 3,
  allow_algorithmic_ref = TRUE,
  min_algo_ref_cells = 10,
  algo_fraction_quiet = 0.1,
  min_lib_size_for_norm = 100,
  perform_gc_correction = TRUE,
  gc_col = "gc_content",
  loess_span = 0.4,
  min_bins_for_loess = 50,
  cn_cap = 7,
  cn_floor = 0,
  na_cn_value = NA_real_,
  center_log2ratio = TRUE,
  store_arm_level = TRUE,
  arm_altExp_name = "CNV_arm",
  arm_boundaries = NULL,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must include a CNV altExp with a counts assay
  (default candidates: \`counts\` or \`read_counts\`) and colData
  columns for sample and cell type annotations.

- cnv_altExp_name:

  character(1); altExp name holding CNV counts.

- counts_assay:

  character vector; candidate assay names in CNV altExp.

- sample_col:

  character vector; candidate colData column names for sample IDs.

- ref_col_norm:

  character vector; candidate colData column indicating reference cells.

- ref_val_norm:

  character(1); value in \`ref_col_norm\` denoting reference.

- cell_type_col:

  character vector; candidate colData column with cell type labels.

- excluded_cell_type:

  character(1); label to exclude from algorithmic refs.

- min_ref_cells:

  integer(1); minimum annotated reference cells.

- allow_algorithmic_ref:

  logical(1); allow algorithmic reference selection.

- min_algo_ref_cells:

  integer(1); minimum cells for algorithmic reference.

- algo_fraction_quiet:

  numeric(1); fraction of low-MAD cells to pick.

- min_lib_size_for_norm:

  numeric(1); minimum CNV library size per cell.

- perform_gc_correction:

  logical(1); apply GC correction (default TRUE). It may significantly
  increase analysis time; disable with \`perform_gc_correction =
  FALSE\`.

- gc_col:

  character(1); CNV rowData GC column used when GC correction is on.

- loess_span:

  numeric(1); loess span for GC correction.

- min_bins_for_loess:

  integer(1); minimum bins for GC loess fit.

- cn_cap:

  numeric(1); upper cap for copy number values.

- cn_floor:

  numeric(1); lower floor for copy number values.

- na_cn_value:

  numeric(1); value to use for missing CNs.

- center_log2ratio:

  logical(1); center log2 ratios using reference cells.

- store_arm_level:

  logical(1); store arm-level CN in \`arm_altExp_name\`.

- arm_altExp_name:

  character(1); altExp name for arm-level CN.

- arm_boundaries:

  data.frame or NULL; custom arm boundaries. When NULL, the built-in
  hg38 table is used and the object's recorded genome build must be
  hg38.

- verbose:

  logical(1); whether to emit progress messages.

## Value

SingleCellExperiment with updated CNV altExp assays.

## Details

Adds assays \`doubly_normalized\`, \`relative_ploidy\`, \`log2ratio\`,
and \`copy_number\` to \`altExp(sce, cnv_altExp_name)\`. When
\`store_arm_level\` is TRUE and CNV rowData contains CHROM/START/END,
adds \`altExp(sce, arm_altExp_name)\` with arm-level \`copy_number\`.
Updates \`metadata(sce)\$CNV_processing\` with reference selection and
parameter info.

Arm assignment uses hardcoded hg38 boundaries, so when
\`store_arm_level\` is TRUE and \`arm_boundaries\` is NULL this errors
if \`metadata(sce)\$genome_build\` records a build other than hg38 -
hg19 bin coordinates would otherwise be placed on the wrong arms.
Bin-level CN does not depend on the genome build, so \`store_arm_level =
FALSE\` and user-supplied \`arm_boundaries\` both bypass the check. Lift
coordinates over with \`standardize_sce_variants_to_hg38()\`, which
lifts the CNV altExp alongside the variants.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("SummarizedExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE)) {
  cnv_counts <- matrix(1, nrow = 2, ncol = 2)
  cnv_se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(read_counts = cnv_counts),
    rowData = S4Vectors::DataFrame(CHROM = c("chr1", "chr1"),
                                   START = c(1, 100),
                                   END = c(50, 150)),
    colData = S4Vectors::DataFrame(row.names = c("cell1", "cell2"))
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(0, 1, 2)),
    colData = S4Vectors::DataFrame(
      sample = c("S1", "S1"),
      cell_classification = c("reference", "tumor"),
      row.names = c("cell1", "cell2")
    )
  )
  SingleCellExperiment::altExp(sce, "CNV") <- cnv_se
  calculate_SC_CN_PaperMethod_Centered(sce, counts_assay = "read_counts")
}
#> GC column 'gc_content' missing; computing GC content.
#> Calculating GC content for altExp 'CNV'...
#> Assigned GC for 0/2 bins (may include NAs where sequence invalid).
#> Starting CNV calculation (Centered=TRUE) for 1 samples...
#> 
#> Processing sample: S1
#> GC correction is running
#> It may significantly increase analysis time; disable with perform_gc_correction = FALSE.
#> 
#> Combining results into main SCE object...
#> 
#> Final assays in altExp 'CNV': read_counts, doubly_normalized, relative_ploidy, copy_number, log2ratio
#> class: SingleCellExperiment 
#> dim: 1 2 
#> metadata(1): CNV_processing
#> assays(1): counts
#> rownames: NULL
#> rowData names(0):
#> colnames(2): cell1 cell2
#> colData names(2): sample cell_classification
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(2): CNV CNV_arm
```
