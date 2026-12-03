# Infer clones using a simple clustering heuristic

Cluster tumor cells based on presence/absence of variants and return
clone assignments.

## Usage

``` r
infer_clones_simple(
  sce,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = c("cell_classification", "final_label", "cell_classification2"),
  tumor_label = "tumor",
  vaf_assay = c("VAF", "vaf"),
  dp_assay = c("DP", "dp"),
  vaf_gate = 0.05,
  dp_gate = 5,
  min_variant_prevalence = 0.02,
  max_k = 8,
  genotype_majority = 0.9,
  min_clone_frac = 0.02,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain assays \`VAF\` and \`DP\` and
  colData columns for sample and class labels.

- sample_col:

  character vector; candidate colData column names for samples.

- class_col:

  character vector; candidate colData column names for cell class.

- tumor_label:

  character(1); label identifying tumor cells.

- vaf_assay:

  character vector; candidate assay names for VAF.

- dp_assay:

  character vector; candidate assay names for DP.

- vaf_gate:

  numeric(1); minimum VAF to call presence.

- dp_gate:

  numeric(1); minimum DP to call presence.

- min_variant_prevalence:

  numeric(1); minimum fraction of tumor cells with a variant.

- max_k:

  integer(1); maximum number of clusters to cut.

- genotype_majority:

  numeric(1); fraction threshold for clone genotype calls.

- min_clone_frac:

  numeric(1); minimum clone fraction to keep.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`sce\` (updated with \`colData\$clone_id\`) and
\`clone_info\` list containing \`cell2clone\`, \`clone_fractions\`,
\`clone_genotypes\`, and \`clone_summary\`.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  vaf <- matrix(c(0.2, 0.2, 0, 0), nrow = 1)
  dp <- matrix(10, nrow = 1, ncol = 4)
  coldata <- S4Vectors::DataFrame(
    sample = rep("S1", 4),
    cell_classification = c("tumor", "tumor", "reference", "reference")
  )
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
                                                    colData = coldata)
  infer_clones_simple(sce, vaf_gate = 0.1, dp_gate = 1, min_variant_prevalence = 0)
}
#> Inferring clones (simple mode)...
#> Warning: Too few tumor cells to cluster into clones.
#> $sce
#> class: SingleCellExperiment 
#> dim: 1 4 
#> metadata(0):
#> assays(2): VAF DP
#> rownames: NULL
#> rowData names(0):
#> colnames: NULL
#> colData names(2): sample cell_classification
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
#> 
#> $clone_info
#> NULL
#> 
```
