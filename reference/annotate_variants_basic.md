# Basic in-R variant annotation

Annotate variants using TxDb/OrgDb/BSgenome to add gene and coding
effect fields to \`rowData(sce)\`.

## Usage

``` r
annotate_variants_basic(
  sce,
  genome_build = "hg38",
  txdb = NULL,
  orgdb = NULL,
  bsgenome = NULL,
  overwrite = FALSE,
  annotate_alphamissense = TRUE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; requires rowData columns \`CHROM\`, \`POS\`,
  \`REF\`, and \`ALT\`, or a \`variant_id\` column/rownames in
  \`"chr:POS:REF/ALT"\` format. Adds annotation columns to rowData.

- genome_build:

  character(1); genome build to annotate against, stored in metadata.
  Checked against \`metadata(sce)\$genome_build\` when that is recorded;
  a known mismatch is an error, not a warning. The built-in
  \`txdb\`/\`bsgenome\` fallbacks are hg38 only, so any other value
  requires \`txdb\` and \`bsgenome\` to be supplied explicitly.

- txdb:

  TxDb object or NULL; transcript database to use.

- orgdb:

  OrgDb object or NULL; gene annotation database.

- bsgenome:

  BSgenome object or NULL; genome for sequence context.

- overwrite:

  logical(1); whether to overwrite existing annotation columns.

- annotate_alphamissense:

  logical(1); whether to add AlphaMissense pathogenicity predictions for
  matching hg38 SNVs using \`AlphaMissenseR\`.

- verbose:

  logical(1); whether to emit progress messages.

## Value

SingleCellExperiment with added rowData annotation columns.

## Details

Adds \`gene_id\`, \`gene_name\`, \`region\`, \`aa_change\`,
\`aa_short\`, \`consequence\` (\`synonymous\`, \`nonsynonymous\`,
\`nonsense\`, \`frameshift\`), \`is_exonic\` and \`mutation_label\` to
\`rowData(sce)\`, plus \`alphamissense_pathogenicity\`,
\`alphamissense_class\`, \`alphamissense_uniprot_id\`,
\`alphamissense_transcript_id\` and \`alphamissense_protein_variant\`
when \`annotate_alphamissense = TRUE\`. It also sets metadata
\`variant_annotation\` and \`variant_annotation_genome\`.

When a variant overlaps several genes, a coding hit is preferred over
splice-site, UTR, promoter, intronic and intergenic hits. Protein
changes are reported on the gene's longest coding transcript, and
\`gene_name\` is the gene of that transcript.

Errors when \`metadata(sce)\$genome_build\` records a build other than
\`genome_build\`. Annotating hg19 coordinates against hg38 references
does not fail on its own - it returns populated but incorrect genes and
protein changes - so the mismatch is treated as fatal. Lift coordinates
over with \`standardize_sce_variants_to_hg38()\` first, or correct the
recorded build with \`metadata(sce)\$genome_build \<- "hg38"\` if it is
wrong. Objects with no recorded build are annotated without complaint.

## Examples

``` r
# \donttest{
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
pkgs <- c("TxDb.Hsapiens.UCSC.hg38.knownGene", "BSgenome.Hsapiens.UCSC.hg38",
          "org.Hs.eg.db")
if (all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE))) {
    sce <- annotate_variants_basic(sce, annotate_alphamissense = FALSE,
                                   verbose = FALSE)
    rd <- as.data.frame(SummarizedExperiment::rowData(sce))
    head(rd[!is.na(rd$aa_short), c("gene_name", "aa_short")])
}
#> 
#>                     gene_name aa_short
#> chr12:25245350:C/T       KRAS     G12D
#> chr17:7673802:C/T        TP53    R273H
#> chr11:108345878:T/C       ATM   Y2852H
#> chr11:12208074:T/C     MICAL2    V175A
#> chr4:84841184:C/T       WDFY3    T128T
#> chr12:25245276:C/T       KRAS     E37K
# }
```
