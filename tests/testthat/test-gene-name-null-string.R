## Regression tests: gene_name must never contain the literal string "NULL".
##
## AnnotationDbi::mapIds() returns a list rather than a vector as soon as a key
## is NA or unmapped, and as.character() renders those NULL elements as "NULL".
## That string passes both is.na() and nzchar(), so it survives every downstream
## filter and appears as a phantom gene.

test_that(".first_chr turns NULL list entries into NA, not the string NULL", {
  fc <- CellSync:::.first_chr

  # The exact shape mapIds() returns when some keys do not map.
  lst <- list(a = "TP53", b = NULL, c = "KRAS", d = character(0))
  out <- fc(lst)
  expect_identical(out, c("TP53", NA_character_, "KRAS", NA_character_))
  expect_false(any(out == "NULL", na.rm = TRUE))

  # Naive coercion is what produced the bug; confirm the two differ.
  expect_true(any(as.character(lst) == "NULL"))
})

test_that(".first_chr leaves atomic input unchanged", {
  fc <- CellSync:::.first_chr
  expect_identical(fc(c("A", NA, "B")), c("A", NA, "B"))
  expect_identical(fc(1:3), c("1", "2", "3"))
  expect_identical(fc(NULL), character(0))
  expect_identical(fc(character(0)), character(0))
})

test_that(".first_chr takes the first element of multi-value entries", {
  fc <- CellSync:::.first_chr
  expect_identical(fc(list(c("A", "B"), "C")), c("A", "C"))
})

test_that(".first_chr handles a CharacterList like locateVariants returns", {
  skip_if_not_installed("IRanges")
  cl <- IRanges::CharacterList(list("TP53", character(0), c("KRAS", "NRAS")))
  out <- CellSync:::.first_chr(cl)
  expect_identical(out, c("TP53", NA_character_, "KRAS"))
  expect_false(any(out == "NULL", na.rm = TRUE))
})

test_that("annotate_variants_basic never writes the string NULL into rowData", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("VariantAnnotation")
  # Attaching BSgenome emits import-masking warnings that are unrelated to the
  # assertions below; trigger them here rather than inside the expectations.
  suppressWarnings(suppressMessages(
    requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)
  ))

  # chr17:7675088 is a TP53 coding position: the positive control that
  # annotation is working at all.
  rd <- S4Vectors::DataFrame(
    CHROM = c("chr17", "chr2", "chr17", "chr2"),
    POS   = c(7676154, 30000000, 7675088, 30000100),
    REF   = c("C", "C", "C", "G"),
    ALT   = c("T", "T", "T", "A")
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = matrix(0, nrow = 4, ncol = 2)),
    rowData = rd
  )
  S4Vectors::metadata(sce)$genome_build <- "hg38"

  out <- suppressWarnings(
    annotate_variants_basic(sce, annotate_alphamissense = FALSE, verbose = FALSE)
  )
  ann <- as.data.frame(SummarizedExperiment::rowData(out))

  for (col in c("gene_name", "gene_id", "region", "mutation_label")) {
    expect_false(
      any(ann[[col]] == "NULL", na.rm = TRUE),
      info = paste0(col, " contains the literal string \"NULL\"")
    )
  }

  expect_true(any(ann$gene_name == "TP53", na.rm = TRUE))

  # The property the bug violated: an unresolved gene must be NA, never a
  # string. Stated as an implication so it holds whichever positions happen to
  # fall outside a gene in the installed TxDb.
  unresolved <- is.na(ann$gene_id)
  if (any(unresolved)) {
    expect_true(all(is.na(ann$gene_name[unresolved])))
  }
})

test_that("no NULL strings across the full bundled sample after liftover", {
  # The original failure was 297 of 1000 rows on this file. Needs the UCSC chain
  # file, which is not bundled, so this is skipped where it is unavailable.
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("rtracklayer")
  chain <- Sys.getenv("CELLSYNC_TEST_CHAIN", unset = "")
  skip_if(!nzchar(chain) || !file.exists(chain),
          "set CELLSYNC_TEST_CHAIN to a hg19ToHg38.over.chain to run this")
  h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
  skip_if(!nzchar(h5) || !file.exists(h5), "bundled H5 fixture not available")

  sce <- create_sce_from_h5(h5, include_protein = FALSE, compute_empty = FALSE,
                            run_qc = FALSE, verbose = FALSE)
  ch <- as.character(SummarizedExperiment::rowData(sce)$CHROM)
  SummarizedExperiment::rowData(sce)$CHROM <-
    ifelse(grepl("^chr", ch), ch, paste0("chr", ch))

  sce <- standardize_sce_variants_to_hg38(sce, chain_path = chain, verbose = FALSE)
  sce <- suppressWarnings(
    annotate_variants_basic(sce, annotate_alphamissense = FALSE, verbose = FALSE)
  )
  ann <- as.data.frame(SummarizedExperiment::rowData(sce))

  expect_false(any(ann$gene_name == "NULL", na.rm = TRUE))
  expect_false(any(ann$mutation_label == "NULL", na.rm = TRUE))
  expect_true(sum(!is.na(ann$gene_name)) > 0)
})
