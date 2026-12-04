# Call biallelic deletions from zero-coverage amplicons

Identifies loci where tumour cells have NO reads while reference cells
in the same sample amplify normally, which indicates loss of both copies
rather than a technical failure.

## Usage

``` r
call_deep_deletions(
  sce,
  cnv_altExp_name = "CNV",
  cell_type_col = "cell_classification",
  tumor_value = "tumor",
  reference_value = "reference",
  absent_threshold = 0.5,
  reference_max_dropout = 0.25,
  min_amplicons = 2L,
  include_single_amplicon = FALSE,
  gene_col = "gene",
  merge_window = 1e+05,
  min_tumor_cells = 20L,
  min_reference_cells = 10L,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment with a CNV altExp containing a \`read_counts\`
  assay and CHROM/START/END rowData.

- cnv_altExp_name:

  character(1); altExp holding the CNV data.

- cell_type_col:

  character(1); colData column with tumour/reference labels.

- tumor_value, reference_value:

  character(1); labels marking each population.

- absent_threshold:

  numeric(1); fraction of TUMOUR cells that must have zero reads for a
  locus to count as absent.

- reference_max_dropout:

  numeric(1); maximum fraction of REFERENCE cells allowed to have zero
  reads; above this the amplicon is not trusted as a control.

- min_amplicons:

  integer(1); amplicons required per gene for a strong call.

- include_single_amplicon:

  logical(1); also return single-amplicon candidates, marked as weak
  evidence.

- gene_col:

  character(1); rowData column naming the gene, when present.

- merge_window:

  numeric(1); adjacent candidate amplicons on the same chromosome within
  this many bp are merged into one lesion. Grouping is by contiguity
  because the CNV rowData typically has no gene annotation.

- min_tumor_cells, min_reference_cells:

  integer(1); minimum cells per population.

- verbose:

  logical(1); emit progress messages.

## Value

data.frame with one row per gene-level call: sample, gene, chrom, start,
end, n_amplicons, absent_frac, reference_dropout, n_zero_cells,
n_tumor_cells, evidence, and (when clone assignments are present in
colData) clone concentration statistics. Returns an empty data.frame
when nothing qualifies.

## Details

A biallelic deletion produces exactly zero reads, which is
indistinguishable from amplicon dropout in any single cell. The
copy-number pipeline cannot represent it:
\`calculate_SC_CN_PaperMethod_Centered()\` computes \`rel_ploidy = 0\`,
then \`log2(0) = -Inf\`, which is set to \`NA\`, so the bin is dropped
by every downstream \`na.rm = TRUE\` aggregation. Such loci are
therefore ABSENT from the segmented gain/loss calls entirely, not called
as deletions.

This function recovers them using the reference cells as an internal
amplicon control. Reference and tumour cells share the well, the panel
and the run, so:

- reads in reference cells but none in tumour cells -\> the amplicon
  works and the tumour has lost both copies (a deletion)

- no reads in either population -\> the amplicon itself failed (not a
  deletion)

**At least `min_amplicons` amplicons are required per gene.** A single
amplicon absent in some tumour cells, with reference cells also partly
dropping out, is not separable from noise; independent adjacent
amplicons agreeing is what makes the call safe. Single-amplicon
candidates are returned only when `include_single_amplicon = TRUE`, and
are then marked `evidence = "weak"` – they are excluded from
`evidence = "strong"` calls by design.

Note that a clonal (truncal) deletion is carried by every clone, so its
cells are spread across clones in proportion to clone size. Proportional
spread is therefore NOT evidence against a deletion; concentration in
one clone indicates a subclonal one.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
del <- call_deep_deletions(sce, verbose = FALSE)
nrow(del)
#> [1] 0
```
