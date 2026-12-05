## annotate_variants_basic() must name the simulated driver variants correctly.

skip_annotation_resources <- function() {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("GenomicFeatures")
}

drivers <- c("chr12:25245350:C/T", "chr17:7673802:C/T")

annotate_example <- function(sce) {
  suppressMessages(annotate_variants_basic(sce, annotate_alphamissense = FALSE,
                                           verbose = FALSE))
}

test_that("coding gene and canonical protein change are reported", {
  skip_annotation_resources()
  sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
  # KRAS G12D also lies in an intron of the antisense lncRNA LINC02731, and
  # TP53 R273H is R234H on a shorter isoform.
  out <- annotate_example(sce[drivers, ])
  rd <- SummarizedExperiment::rowData(out)
  expect_identical(rd$gene_name, c("KRAS", "TP53"))
  expect_identical(rd$region, c("coding", "coding"))
  expect_identical(rd$aa_short, c("G12D", "R273H"))
  expect_identical(rd$consequence, c("nonsynonymous", "nonsynonymous"))
  expect_identical(rd$mutation_label, c("KRAS G12D", "TP53 R273H"))
})

test_that("annotations stay on the right rows when a variant is dropped", {
  skip_annotation_resources()
  sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
  other <- setdiff(rownames(sce), drivers)[1]
  sce <- sce[c(other, drivers), ]
  rd <- SummarizedExperiment::rowData(sce)
  # An alt contig is dropped before annotation; the rows after it must not shift.
  rd$CHROM[1] <- "chr1_KI270706v1_random"
  SummarizedExperiment::rowData(sce) <- rd
  out <- SummarizedExperiment::rowData(annotate_example(sce))
  expect_true(is.na(out$gene_name[1]))
  expect_identical(out$gene_name[2:3], c("KRAS", "TP53"))
  expect_identical(out$aa_short[2:3], c("G12D", "R273H"))
})

test_that("the synonymous filter uses annotate_variants_basic() consequences", {
  skip_annotation_resources()
  sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
  out <- annotate_example(sce)
  expect_no_warning(
    res <- classify_variants_and_collect(out, sample_col = "Sample", verbose = FALSE)
  )
  rd <- SummarizedExperiment::rowData(res$sce)
  expect_setequal(rownames(res$sce)[rd$variant_type %in% "Somatic"], drivers)
})
