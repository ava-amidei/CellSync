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
if (FALSE) { # \dontrun{
# Requires a liftover chain file and Bioconductor genomes.
sce_hg19 <- sce_obj
sce_hg38 <- standardize_sce_variants_to_hg38(sce_hg19, chain_path = "hg19ToHg38.over.chain")
} # }
```
