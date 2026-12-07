# Add ANNOVAR annotations to a SingleCellExperiment

Join ANNOVAR multianno outputs onto SCE \`rowData\` using variant IDs.

## Usage

``` r
add_annovar_annotations(
  sce,
  annovar_input_path,
  annovar_multianno_path,
  annovar_sep = "\t",
  annovar_csv_robust = TRUE,
  sce_variant_id_col = "variant_id",
  columns_to_keep = c("Chr", "Start", "End", "Ref", "Alt", "Func.refGene",
    "Gene.refGene", "ExonicFunc.refGene", "AAChange.refGene", "cytoBand", "avsnp150",
    "ExAC_ALL", "MetaSVM_pred", "MetaSVM_score", "CLNSIG", "CLNDISDB", "commpassIA18",
    "COSMIC99", "alpha_missense"),
  store_raw_in_metadata = FALSE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain
  \`rowData(sce)\[\[sce_variant_id_col\]\]\` in \`"chr:POS:REF/ALT"\`
  format.

- annovar_input_path:

  character(1); path to ANNOVAR input file.

- annovar_multianno_path:

  character(1); path to ANNOVAR multianno file.

- annovar_sep:

  character(1); field separator in multianno file.

- annovar_csv_robust:

  logical(1); robust parsing for CSV multianno files.

- sce_variant_id_col:

  character(1); rowData column containing variant IDs.

- columns_to_keep:

  character vector; annotation columns to keep (if present).

- store_raw_in_metadata:

  logical(1); store raw multianno table in metadata.

- verbose:

  logical(1); whether to emit progress messages.

## Value

SingleCellExperiment with additional rowData columns.

## Details

Adds annotation columns to \`rowData(sce)\` and records file paths in
\`metadata(sce)\$annovar_paths\`. May overwrite existing columns that
share names with incoming annotations.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE) &&
    requireNamespace("data.table", quietly = TRUE) &&
    requireNamespace("dplyr", quietly = TRUE) &&
    requireNamespace("tidyr", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = matrix(0, nrow = 1, ncol = 1)),
    rowData = S4Vectors::DataFrame(variant_id = "chr1:1:A/T")
  )
  ann_in <- tempfile(fileext = ".txt")
  ann_out <- tempfile(fileext = ".txt")
  write.table(
    data.frame(Chr = "1", Start = 1, End = 1, Ref = "A", Alt = "T", ID = "chr1:1:A/T"),
    ann_in, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t"
  )
  writeLines(
    "Chr\tStart\tEnd\tRef\tAlt\tFunc.refGene\n1\t1\t1\tA\tT\texonic",
    ann_out
  )
  add_annovar_annotations(
    sce,
    annovar_input_path = ann_in,
    annovar_multianno_path = ann_out,
    annovar_sep = "\t",
    columns_to_keep = c("Func.refGene")
  )
}
#> Reading ANNOVAR input: /tmp/RtmpwGRsEK/file1c8252893dd9.txt
#> Reading ANNOVAR multianno: /tmp/RtmpwGRsEK/file1c8210844c08.txt
#> Joining annotations onto SCE (lossless left-join)...
#> Done. rowData(sce) now contains original fields + ANNOVAR annotations.
#> class: SingleCellExperiment 
#> dim: 1 1 
#> metadata(2): annovar_paths annovar_multianno_row_counts
#> assays(1): VAF
#> rownames: NULL
#> rowData names(4): variant_id annovar_key ID Func.refGene
#> colnames: NULL
#> colData names(0):
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
```
