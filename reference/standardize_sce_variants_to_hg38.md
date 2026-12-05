# Liftover SCE variant coordinates to hg38

Lift hg19 variant coordinates stored in \`rowData(sce)\` to hg38 using a
chain file, updating canonical CHROM/POS/REF/ALT fields and
\`variant_id\`.

## Usage

``` r
standardize_sce_variants_to_hg38(
  sce,
  chain_path = NULL,
  chain_url = NULL,
  genome_from = "hg19",
  genome_to = "hg38",
  keep_failed = TRUE,
  cnv_liftover = TRUE,
  cnv_altExp = c("CNV", "cnv"),
  cnv_chr_col = c("CHROM", "chr", "chrom"),
  cnv_start_col = c("START", "startPos", "start", "start_pos"),
  cnv_end_col = c("END", "endPos", "end", "end_pos"),
  cnv_keep_failed = TRUE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must have \`rowData(sce)\$variant_id\` or
  \`rownames(sce)\` in \`"chr:POS:REF/ALT"\` format. CNV liftover is
  applied to \`altExp(sce, cnv_altExp)\` when present.

- chain_path:

  character(1) or NULL; local chain file path.

- chain_url:

  character(1) or NULL; URL to chain file (http/https).

- genome_from:

  character(1); source genome build (default "hg19").

- genome_to:

  character(1); target genome build (default "hg38").

- keep_failed:

  logical(1); keep variants with liftover failures.

- cnv_liftover:

  logical(1); whether to liftover CNV altExp rowData.

- cnv_altExp:

  character vector; candidate altExp names for CNV data.

- cnv_chr_col:

  character vector; CNV rowData chromosome column candidates.

- cnv_start_col:

  character vector; CNV rowData start column candidates.

- cnv_end_col:

  character vector; CNV rowData end column candidates.

- cnv_keep_failed:

  logical(1); keep CNV rows with liftover failures.

- verbose:

  logical(1); whether to emit progress messages.

## Value

SingleCellExperiment with updated \`rowData\` and (optionally) CNV
altExp.

## Details

Adds/updates \`rowData(sce)\` columns: \`variant_id_hg19\`,
\`liftover_status\`, \`CHROM\`, \`POS\`, \`REF\`, \`ALT\`,
\`variant_id\`. Updates \`rownames(sce)\` to hg38 \`variant_id\` when
available and sets metadata \`genome_build\` and
\`genome_build_source\`. When CNV liftover is enabled, adds
\`CNV_CHROM_hg19\`, \`CNV_START_hg19\`, \`CNV_END_hg19\`, and
\`cnv_liftover_status\` to CNV rowData.

## Examples

``` r
h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
sce <- create_sce_from_h5(h5_path = h5, verbose = FALSE)
ch <- as.character(SummarizedExperiment::rowData(sce)$CHROM)
SummarizedExperiment::rowData(sce)$CHROM <- paste0("chr", ch)
## A one-block chain covering hg19 chr12:25.0-26.0 Mb (the KRAS region). In
## practice use UCSC's full hg19ToHg38.over.chain.
chain <- tempfile(fileext = ".chain")
writeLines(c(
    "chain 1000000 chr12 133851895 + 25000000 26000000 chr12 133275309 + 24847066 25847066 1",
    "1000000", ""), chain)
lifted <- standardize_sce_variants_to_hg38(sce, chain_path = chain,
                                           verbose = FALSE)
#> Discarding unchained sequences: chr17, chr11, chr21, chr4, chr20, chr9, chr18, chr13, chr6, chr8, chr7, chrX, chr1, chr15, chr10, chr14, chr16, chr2, chr5, chr3, chr22, chr19
#> Discarding unchained sequences: chr1, chr5, chr6, chr7, chr9, chr11, chr13, chr14, chr15, chr16, chr17, chr18, chrX, chr2, chr3, chr4, chr8, chr10, chr19, chr20, chr21, chr22
rd <- as.data.frame(SummarizedExperiment::rowData(lifted))
table(rd$liftover_status)
#> 
#>       ok unmapped 
#>        7      993 
```
