# Add GC content to CNV altExp rowData

Compute GC content for CNV bins and store it in \`rowData\` of a CNV
altExp.

## Usage

``` r
add_gc_content_to_cnv(
  sce,
  bsgenome = BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38,
  cnv_altExp_name = "CNV",
  rowData_chr_col = c("CHROM", "chr", "chrom"),
  rowData_start_col = c("START", "startPos", "start_pos"),
  rowData_end_col = c("END", "endPos", "end_pos"),
  new_gc_col_name = "gc_content",
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain CNV altExp with CHROM/START/END
  columns in its rowData.

- bsgenome:

  BSgenome; genome used to compute GC content.

- cnv_altExp_name:

  character(1); altExp name (default "CNV").

- rowData_chr_col:

  character vector; chromosome column candidates.

- rowData_start_col:

  character vector; start column candidates.

- rowData_end_col:

  character vector; end column candidates.

- new_gc_col_name:

  character(1); name for GC content column.

- verbose:

  logical(1); whether to emit progress messages.

## Value

SingleCellExperiment with updated CNV rowData.

## Details

Adds/overwrites \`new_gc_col_name\` in \`rowData(altExp(sce,
cnv_altExp_name))\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
    sce <- add_gc_content_to_cnv(
        sce,
        bsgenome = BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38,
        verbose = FALSE
    )
    summary(SummarizedExperiment::rowData(
        SingleCellExperiment::altExp(sce, "CNV"))$gc_content)
}
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2708  0.3805  0.4434  0.4482  0.5113  0.7019 
```
