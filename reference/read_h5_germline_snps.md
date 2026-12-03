# Read germline SNP calls from a Tapestri h5 file

Reads per-cell VAF and depth for pass-filter single-nucleotide variants
on the given amplicons whose pseudo-bulk VAF is between 5% and 95%
(candidate germline heterozygous SNPs, including ones in LOH regions).
Heterozygosity is decided later, in reference cells, by
\[infer_cn_subclones()\].

## Usage

``` r
read_h5_germline_snps(
  h5_path,
  barcodes,
  amplicons,
  bulk_af_range = c(0.05, 0.95)
)
```

## Arguments

- h5_path:

  path to the Tapestri \`.h5\` file.

- barcodes:

  cell barcodes to return (columns), e.g. \`colnames(sce)\`.

- amplicons:

  CNV amplicon ids to keep, e.g. \`rownames(altExp(sce, "CNV"))\`.

- bulk_af_range:

  numeric(2); pseudo-bulk VAF (0-1) range for candidates.

## Value

list(vaf, dp, amplicon, id); \`vaf\`/\`dp\` are SNP x cell matrices (VAF
0-1).

## Examples

``` r
if (FALSE) { # \dontrun{
snps <- read_h5_germline_snps("sample.dna+protein.h5", colnames(sce), rownames(altExp(sce, "CNV")))
} # }
```
