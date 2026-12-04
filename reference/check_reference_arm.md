# Check whether a sample's reference arm can support somatic calling

Run after cell classification. Reports, per sample, whether the cells
labelled \`reference\` are numerous enough and clean enough to serve as
a germline comparator, and warns when they are not. Called automatically
at the end of \`assign_cell_types()\`/\`rescue_recluster_assign()\`;
also usable standalone on a saved SCE.

Four failure modes are distinguished, because the remedy differs:

- \`no_reference\`:

  Zero reference cells. Either a sorted, near-pure tumour sample or a
  classification that collapsed. Somatic and LOH calling are impossible;
  CNV and clone inference still run (see Details).

- \`low_reference\`:

  Below \`min_ref_cells\`. Calling runs but is badly underpowered – see
  the detection limit in the returned table.

- \`poor_separation\`:

  Mean silhouette below \`min_silhouette\`. The clusters the labels were
  derived from do not actually separate, so the labels are arbitrary.

- \`contaminated_reference\`:

  A variant carried by most tumour cells is also carried by a
  substantial fraction of reference cells. The reference arm contains
  tumour; see \`reference_purity_qc()\` semantics in the diagnosis
  document.

## Usage

``` r
check_reference_arm(
  sce,
  sample_col = "Sample",
  class_col = "cell_classification",
  min_ref_cells = 50L,
  min_ref_cells_hard = 20L,
  min_silhouette = 0.1,
  contamination_tumor_min = 0.8,
  contamination_ref_min = 0.1,
  max_ref_tumor_v = 0.6,
  min_phenotype_separation = 0.4,
  umap_df = NULL,
  warn = TRUE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment with a cell-classification column.

- sample_col:

  character(1); colData column holding the sample ID.

- class_col:

  character(1); colData column holding tumor/reference labels.

- min_ref_cells:

  integer(1); below this, calling is flagged as underpowered.

- min_ref_cells_hard:

  integer(1); below this, the reference arm is unusable.

- min_silhouette:

  numeric(1); mean silhouette below this is poor separation.

- contamination_tumor_min:

  numeric(1); tumour carrier fraction defining a tumour-clonal variant
  for the contamination check.

- contamination_ref_min:

  numeric(1); reference carrier fraction above which the reference arm
  is flagged as contaminated.

- max_ref_tumor_v:

  numeric(1); fraction of reference cells sharing the tumour's dominant
  heavy-chain V gene above which the reference arm is flagged.

- min_phenotype_separation:

  numeric(1); the largest absolute tumour-vs-reference difference in
  mean CLR across all protein markers must exceed this. Below it, the
  two arms are the same population split in two.

- umap_df:

  data.frame or NULL; optional \`cell\`/\`UMAP1\`/\`UMAP2\` coordinates
  for the separation check. Defaults to the embedding stored by cell
  classification.

- warn:

  logical(1); emit a \`warning()\` for each failing sample.

- verbose:

  logical(1); print a per-sample summary.

## Value

data.frame, one row per sample, with cell counts, \`mean_silhouette\`,
contamination statistics, \`detection_limit\`, \`status\` and
\`recommendation\`.

## Details

What still runs without a reference arm: QC, liftover, ANNOVAR, protein
and VDJ processing, clone inference (\`infer_clones()\` falls back to
\`calibration_source = "tumor_neutral_fallback"\`), and CNV \*if\*
\`allow_algorithmic_ref = TRUE\` – though in a near-pure tumour the
algorithmic reference is the tumour's own modal karyotype, so copy
number becomes relative to the dominant clone and truncal gains/losses
disappear.

What does not run: somatic calling and LOH.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
check_reference_arm(sce, warn = FALSE, verbose = FALSE)
#>     sample n_cells n_tumor n_reference n_ambiguous mean_silhouette
#> 1 TAP-0000     200     130          70           0              NA
#>   contam_variant contam_gene contam_tumor_carrier contam_ref_carrier
#> 1           <NA>        <NA>                   NA                 NA
#>   ref_frac_tumorV phenotype_separation ref_minus_tum_CD138 ref_minus_tum_CD45
#> 1               0              460.309            -460.309            427.689
#>   detection_limit status flag_reasons recommendation
#> 1            0.08     ok                          ok
```
