# Write ANNOVAR input from a SingleCellExperiment

Create an ANNOVAR input file from \`rowData(sce)\` fields.

## Usage

``` r
write_annovar_input(
  sce,
  out_path = "Annovar_input.txt",
  drop_invalid_alleles = TRUE,
  invalid_out_path = NULL,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain rowData columns \`CHROM\`, \`POS\`,
  \`REF\`, \`ALT\`, and \`variant_id\`.

- out_path:

  character(1); file path to write.

- drop_invalid_alleles:

  logical(1); whether to drop rows with REF/ALT encodings that ANNOVAR
  cannot parse (for example containing \`+\`).

- invalid_out_path:

  character(1) or NULL; optional path to write dropped rows as a TSV.
  When \`NULL\`, defaults to \`paste0(out_path,
  ".unsupported_alleles.tsv")\`.

- verbose:

  logical(1); whether to emit progress messages.

## Value

character(1) path to the written file.

## Details

Writes a tab-delimited file with columns: Chr, Start, End, Ref, Alt, ID.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = matrix(0, nrow = 1, ncol = 1)),
    rowData = S4Vectors::DataFrame(
      CHROM = "chr1",
      POS = 1L,
      REF = "A",
      ALT = "T",
      variant_id = "chr1:1:A/T"
    )
  )
  tmp <- tempfile(fileext = ".txt")
  write_annovar_input(sce, out_path = tmp)
}
#> Warning: rowData$liftover_status missing; proceeding without liftover filtering.
#> Writing ANNOVAR input: /tmp/RtmpBiRUzh/file1c5a18e4cc2c.txt
#> ANNOVAR input written.
#> [1] "/tmp/RtmpBiRUzh/file1c5a18e4cc2c.txt"
```
