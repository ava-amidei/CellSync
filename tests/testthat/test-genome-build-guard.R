## Guards against annotating one genome build against another's references.

test_that(".normalize_genome_build maps known spellings onto canonical builds", {
  nb <- CellSync:::.normalize_genome_build
  expect_identical(nb("hg38"), "hg38")
  expect_identical(nb("GRCh38"), "hg38")
  expect_identical(nb("  HG38 "), "hg38")
  expect_identical(nb("hg19"), "hg19")
  expect_identical(nb("GRCh37"), "hg19")
  expect_identical(nb("ucsc_hg19.fa"), "hg19")
  expect_identical(nb("hs37d5"), "hg19")
})

test_that(".normalize_genome_build returns NA for absent or unrecognised labels", {
  nb <- CellSync:::.normalize_genome_build
  expect_true(is.na(nb(NULL)))
  expect_true(is.na(nb(character(0))))
  expect_true(is.na(nb(NA_character_)))
  expect_true(is.na(nb("")))
  expect_true(is.na(nb("   ")))
  expect_true(is.na(nb("mm10")))
  expect_true(is.na(nb("T2T-CHM13")))
})

make_sce <- function(genome_build = NULL) {
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = matrix(0, nrow = 2, ncol = 2)),
    rowData = S4Vectors::DataFrame(
      CHROM = c("chr1", "chr1"), POS = c(100, 200),
      REF = c("A", "C"), ALT = c("G", "T")
    ),
    colData = S4Vectors::DataFrame(row.names = c("cell1", "cell2"))
  )
  if (!is.null(genome_build)) S4Vectors::metadata(sce)$genome_build <- genome_build
  sce
}

test_that(".get_sce_genome_build reads and normalizes recorded build", {
  gb <- CellSync:::.get_sce_genome_build
  expect_identical(gb(make_sce("hg19")), "hg19")
  expect_identical(gb(make_sce("GRCh38")), "hg38")
  expect_true(is.na(gb(make_sce())))
  expect_true(is.na(gb(make_sce("mm10"))))
})

test_that(".assert_genome_build errors only on a known mismatch", {
  ag <- CellSync:::.assert_genome_build

  # known mismatch -> error naming the caller and pointing at the liftover
  expect_error(
    ag(make_sce("hg19"), "hg38", "some_fn", "the target"),
    "genome build mismatch"
  )
  expect_error(
    ag(make_sce("hg19"), "hg38", "some_fn", "the target"),
    "standardize_sce_variants_to_hg38"
  )

  # matching builds -> silent pass
  expect_silent(ag(make_sce("hg38"), "hg38", "some_fn", "the target"))
  expect_silent(ag(make_sce("GRCh38"), "hg38", "some_fn", "the target"))

  # unknown build on either side -> permissive, so hand-built objects still work
  expect_silent(ag(make_sce(), "hg38", "some_fn", "the target"))
  expect_silent(ag(make_sce("mm10"), "hg38", "some_fn", "the target"))
  expect_silent(ag(make_sce("hg19"), NULL, "some_fn", "the target"))

  # mismatch in the other direction is equally fatal
  expect_error(
    ag(make_sce("hg38"), "hg19", "some_fn", "the target"),
    "genome build mismatch"
  )
})

test_that("annotate_variants_basic refuses hg19 data against hg38 references", {
  sce <- make_sce("hg19")
  # Must fail on the build check before touching TxDb/BSgenome or the network.
  expect_error(
    annotate_variants_basic(sce, annotate_alphamissense = FALSE, verbose = FALSE),
    "genome build mismatch"
  )
})

test_that("annotate_variants_basic rejects a non-hg38 build without matching resources", {
  sce <- make_sce("hg19")
  # Build now agrees, but the built-in TxDb/BSgenome fallbacks are hg38 only.
  expect_error(
    annotate_variants_basic(
      sce, genome_build = "hg19",
      annotate_alphamissense = FALSE, verbose = FALSE
    ),
    "hg38 only"
  )
})

# Returns the error message a call raises, or NA_character_ when it succeeds, so
# that "did not fail *for this reason*" is always a real assertion rather than a
# conditional one (a test with no expectation is reported as skipped).
err_msg <- function(expr) {
  tryCatch(
    {
      force(expr)
      NA_character_
    },
    error = function(e) conditionMessage(e)
  )
}

test_that("annotate_variants_basic build check is skipped when build is unrecorded", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  msg <- err_msg(annotate_variants_basic(
    make_sce(), annotate_alphamissense = FALSE, verbose = FALSE
  ))
  # May still fail for unrelated reasons; it must not fail on the build guard.
  expect_false(isTRUE(grepl("genome build mismatch", msg)))
})

make_cnv_sce <- function(genome_build = NULL) {
  cnv_se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(read_counts = matrix(1, nrow = 2, ncol = 2)),
    rowData = S4Vectors::DataFrame(
      CHROM = c("chr1", "chr1"), START = c(1, 100), END = c(50, 150)
    ),
    colData = S4Vectors::DataFrame(row.names = c("cell1", "cell2"))
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(0, 1, 2)),
    colData = S4Vectors::DataFrame(
      Sample = c("S1", "S1"),
      cell_classification = c("reference", "tumor"),
      row.names = c("cell1", "cell2")
    )
  )
  SingleCellExperiment::altExp(sce, "CNV") <- cnv_se
  if (!is.null(genome_build)) S4Vectors::metadata(sce)$genome_build <- genome_build
  sce
}

test_that("calculate_SC_CN_PaperMethod_Centered refuses hg19 against hg38 arm boundaries", {
  expect_error(
    calculate_SC_CN_PaperMethod_Centered(
      make_cnv_sce("hg19"), counts_assay = "read_counts", verbose = FALSE
    ),
    "genome build mismatch"
  )
  expect_error(
    calculate_SC_CN_PaperMethod_Centered(
      make_cnv_sce("hg19"), counts_assay = "read_counts", verbose = FALSE
    ),
    "arm boundary table"
  )
})

test_that("CNV arm-level guard is scoped to where hg38 boundaries are actually used", {
  # store_arm_level = FALSE never touches the hg38 table.
  msg <- err_msg(calculate_SC_CN_PaperMethod_Centered(
    make_cnv_sce("hg19"), counts_assay = "read_counts",
    store_arm_level = FALSE, perform_gc_correction = FALSE, verbose = FALSE
  ))
  expect_false(isTRUE(grepl("genome build mismatch", msg)))

  # Supplying custom boundaries hands responsibility to the caller.
  custom <- data.frame(
    chrom = c("chr1", "chr1"), arm = c("p", "q"),
    start = c(1, 125), end = c(124, 250), stringsAsFactors = FALSE
  )
  msg2 <- err_msg(calculate_SC_CN_PaperMethod_Centered(
    make_cnv_sce("hg19"), counts_assay = "read_counts",
    arm_boundaries = custom, perform_gc_correction = FALSE, verbose = FALSE
  ))
  expect_false(isTRUE(grepl("genome build mismatch", msg2)))
})

test_that("hg38 objects pass the CNV guard", {
  msg <- err_msg(calculate_SC_CN_PaperMethod_Centered(
    make_cnv_sce("hg38"), counts_assay = "read_counts",
    perform_gc_correction = FALSE, verbose = FALSE
  ))
  expect_false(isTRUE(grepl("genome build mismatch", msg)))
})

test_that("create_sce_from_h5 records the genome build from the H5", {
  skip_if_not_installed("rhdf5")
  h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
  skip_if(!nzchar(h5) || !file.exists(h5), "bundled H5 fixture not available")

  sce <- create_sce_from_h5(
    h5_path = h5, include_protein = FALSE,
    compute_empty = FALSE, run_qc = FALSE, verbose = FALSE
  )
  md <- S4Vectors::metadata(sce)
  expect_identical(md$genome_build, "hg19")
  expect_identical(md$genome_build_raw, "hg19")
  expect_identical(md$genome_build_source, "h5_metadata")
})

test_that("the recorded build makes the documented hg38 path fail loudly", {
  skip_if_not_installed("rhdf5")
  h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
  skip_if(!nzchar(h5) || !file.exists(h5), "bundled H5 fixture not available")

  sce <- create_sce_from_h5(
    h5_path = h5, include_protein = FALSE,
    compute_empty = FALSE, run_qc = FALSE, verbose = FALSE
  )
  # This is the exact call the vignette makes; before the fix it silently
  # produced hg38-based annotations for hg19 coordinates.
  expect_error(
    annotate_variants_basic(sce, annotate_alphamissense = FALSE, verbose = FALSE),
    "genome build mismatch"
  )
})
