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
h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
amplicons <- as.character(rhdf5::h5read(h5, "/assays/dna_read_counts/ca/id"))
barcodes <- as.character(rhdf5::h5read(h5, "/assays/dna_variants/ra/barcode"))
snps <- read_h5_germline_snps(h5, barcodes, amplicons, bulk_af_range = c(0, 1))
str(snps, max.level = 1)
#> List of 4
#>  $ vaf     : num [1:4, 1:200] 0 0.0227 0 0 0 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ dp      : num [1:4, 1:200] 41 44 56 84 111 25 58 108 244 76 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ amplicon: chr [1:4] "MM_AMP67" "wgCNV_AMP499" "MM_AMP218" "wgCNV_AMP226"
#>  $ id      : chr [1:4] "chr2:231134606:C/T" "chrX:140856857:C/T" "chr13:73346910:T/C" "chr8:95419742:A/G"
```
