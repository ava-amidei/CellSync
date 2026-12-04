# Report which population-frequency annotations are available

The tumour-only caller leans on population allele frequency to remove
common germline variants. This reports which frequency columns are
present in \`rowData(sce)\` and how many variants each one actually
annotates, so a weak filter is visible rather than silently ineffective.

## Usage

``` r
check_annotation_sources(
  sce,
  pop_af_cols = c("gnomAD_exome_ALL", "gnomad41_exome_AF", "gnomAD_genome_ALL",
    "gnomad312_AF", "AF", "ExAC_ALL", "X1000g2015aug_all"),
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment carrying ANNOVAR annotations.

- pop_af_cols:

  character vector; candidate frequency columns, best first.

- verbose:

  logical(1); print the summary.

## Value

data.frame with \`column\`, \`present\`, \`n_annotated\`,
\`frac_annotated\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
check_annotation_sources(sce, verbose = FALSE)
#>              column present n_annotated frac_annotated
#> 1  gnomAD_exome_ALL   FALSE           0              0
#> 2 gnomad41_exome_AF   FALSE           0              0
#> 3 gnomAD_genome_ALL   FALSE           0              0
#> 4      gnomad312_AF   FALSE           0              0
#> 5                AF   FALSE           0              0
#> 6          ExAC_ALL   FALSE           0              0
#> 7 X1000g2015aug_all   FALSE           0              0
```
