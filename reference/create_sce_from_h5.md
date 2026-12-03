# Create a SingleCellExperiment from Mission Bio H5 files

Import SNV (and optionally CNV/Protein/VDJ) layers from one or more
Mission Bio \`.h5\` files into a SingleCellExperiment.

## Usage

``` r
create_sce_from_h5(
  h5_dir = NULL,
  h5_path = NULL,
  genotype_quality_threshold = 10,
  read_depth_threshold = 10,
  AF_cutoff = 20,
  remove_duplicate_barcodes = TRUE,
  prefilter_h5_filtered = FALSE,
  prefilter_h5_filtered_value = 1L,
  include_protein = TRUE,
  compute_empty = TRUE,
  empty_protein_quantile = 0.01,
  empty_dna_quantile = NULL,
  empty_max_barcodes = 50000,
  empty_chunk_size = 50000L,
  max_cells = Inf,
  downsample_frac = NULL,
  downsample_seed = 42L,
  use_delayed_array = FALSE,
  run_qc = TRUE,
  verbose = TRUE,
  qc_args = list(),
  ...
)
```

## Arguments

- h5_dir:

  character(1) or NULL; directory containing \`.h5\` files, or a single
  \`.h5\` file path.

- h5_path:

  character(1) or NULL; alias for \`h5_dir\` when a single file is used.

- genotype_quality_threshold:

  numeric(1); GQ threshold for QC masks.

- read_depth_threshold:

  numeric(1); DP threshold for QC masks.

- AF_cutoff:

  numeric(1); allele frequency cutoff for NGT-based masks.

- remove_duplicate_barcodes:

  logical(1); drop duplicated barcodes.

- prefilter_h5_filtered:

  logical(1); when \`TRUE\`, keep only cells where
  \`/assays/dna_variants/ra/filtered\` equals
  \`prefilter_h5_filtered_value\` before importing matrices.

- prefilter_h5_filtered_value:

  integer(1); value (0 or 1) used when \`prefilter_h5_filtered = TRUE\`.

- include_protein:

  logical(1); load Protein altExp if present.

- compute_empty:

  logical(1); compute and store empty background matrices.

- empty_protein_quantile:

  numeric(1); protein quantile used to define empties.

- empty_dna_quantile:

  numeric(1) or NULL; optional DNA quantile.

- empty_max_barcodes:

  integer(1); cap on barcodes for empty computation.

- empty_chunk_size:

  integer(1); chunk size for streaming H5 reads.

- max_cells:

  numeric(1); maximum number of cells to keep. When the file has more
  than this after filtering, cells are subsampled down to \`max_cells\`
  and a warning is emitted. Defaults to \`Inf\` (keep every cell).

- downsample_frac:

  numeric(1) in (0, 1\] or NULL; keep this fraction of cells. Applied
  before \`max_cells\`, so setting both keeps \`min(max_cells, n \*
  downsample_frac)\` cells. Defaults to NULL (no fractional
  downsampling).

- downsample_seed:

  integer(1); seed used when subsampling. The caller's RNG stream is
  saved and restored, so this does not perturb downstream randomness.

- use_delayed_array:

  logical(1); when TRUE, load the large SNV layers (\`VAF\`, \`DP\`,
  \`GQ\`, \`NGT\`) and CNV \`read_counts\` as on-disk
  \`HDF5Array\`-backed \`DelayedMatrix\` objects instead of dense
  in-memory matrices. Requires the \`HDF5Array\` package. Trades speed
  for memory; see Details.

- run_qc:

  logical(1); call \`qc_compute()\` after import.

- verbose:

  logical(1); whether to emit progress messages.

- qc_args:

  list; additional arguments passed to \`qc_compute()\`.

- ...:

  named arguments; \`qc\_\`-prefixed values are passed to
  \`qc_compute()\`.

## Value

A SingleCellExperiment, or a named list of SingleCellExperiment objects
when multiple H5 files are provided.

## Details

Creates assays \`VAF\`, \`DP\`, \`GQ\`, \`DP_mask\`, \`GQ_mask\`,
\`AF_mask\`, and \`NGT\`/\`NGT_mask\` when available. Adds rowData
columns \`CHROM\`, \`POS\`, \`REF\`, \`ALT\`, \`variant_id\`, and
\`variant_QC\`. Adds colData columns \`Barcode\` and \`Sample\`. When
present, adds \`altExp(sce, "CNV")\` with \`read_counts\`, and
\`altExp(sce, "Protein")\`/\`altExp(sce, "VDJ")\` with count matrices.
Metadata includes \`file_path\`, \`import_mode\`, and empty-background
entries when \`compute_empty = TRUE\`.

The reference genome build is read from the H5 (trying
\`/assays/dna_variants/metadata/genome_version\`, then the
\`dna_read_counts\` equivalents) and recorded as
\`metadata(sce)\$genome_build\` (canonical \`"hg19"\`/\`"hg38"\`, or
\`NA\` when absent or unrecognised), alongside \`genome_build_raw\` and
\`genome_build_source\`. Downstream steps that depend on a specific
build - \`annotate_variants_basic()\` and
\`calculate_SC_CN_PaperMethod_Centered()\` - use this to refuse to run
against mismatched references instead of producing silently incorrect
annotations. Use \`standardize_sce_variants_to_hg38()\` to lift hg19
coordinates over.

All cells are kept by default. \`max_cells\` and \`downsample_frac\` are
the only ways to reduce the cell count, both are opt-in, and both
\`warning()\` when they take effect so a reduced object is never
mistaken for a complete one. \`metadata(sce)\$import_downsampled\`
records whether subsampling occurred, alongside \`import_n_cells_total\`
and \`import_n_cells_kept\`.

\`use_delayed_array = TRUE\` keeps the large matrices on disk and reads
blocks on demand, so peak memory becomes roughly independent of cell
count. The affected assays become \`DelayedMatrix\` objects. Import and
\`qc_compute()\` are supported on this path and return results identical
to the dense one; \`DelayedMatrixStats\` is used when installed and is
worth having. Other downstream steps have not been converted and may
need a dense matrix - realize one with \`as.matrix(assay(sce, "VAF"))\`,
or import without this option. Expect slower elementwise work in
exchange for the memory saving. Protein and VDJ layers are small and
always loaded densely.

## Examples

``` r
if (requireNamespace("rhdf5", quietly = TRUE) &&
    requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
  sce <- create_sce_from_h5(
    h5_path = h5,
    include_protein = FALSE,
    compute_empty = FALSE,
    run_qc = FALSE
  )
}
#> 
#> Processing H5 file: /home/runner/work/_temp/Library/CellSync/extdata/TAP-0000.h5
#>   Removed duplicated barcodes: 0
#>   SNV dimensions (variants x cells): 1000 x 200
#>   VDJ data loaded: 60 features.
#>   Genome build: hg19 (from H5 'hg19').
```
