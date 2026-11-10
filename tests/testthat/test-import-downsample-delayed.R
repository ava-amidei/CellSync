## Cell subsampling is opt-in and loud; the DelayedArray backend must return
## exactly what the dense one does.

fixture_h5 <- function() {
  h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
  skip_if(!nzchar(h5) || !file.exists(h5), "bundled H5 fixture not available")
  h5
}

import <- function(h5, ...) {
  create_sce_from_h5(
    h5_path = h5, include_protein = FALSE, compute_empty = FALSE,
    run_qc = FALSE, verbose = FALSE, ...
  )
}

test_that("every cell is kept by default and nothing warns", {
  h5 <- fixture_h5()
  expect_silent(sce <- import(h5))
  md <- S4Vectors::metadata(sce)
  expect_identical(ncol(sce), md$import_n_cells_total)
  expect_false(md$import_downsampled)
})

test_that("max_cells caps the import and warns", {
  h5 <- fixture_h5()
  expect_warning(sce <- import(h5, max_cells = 50), "subsampled")
  expect_identical(ncol(sce), 50L)
  expect_true(S4Vectors::metadata(sce)$import_downsampled)
})

test_that("downsample_frac keeps the requested fraction and warns", {
  h5 <- fixture_h5()
  expect_warning(sce <- import(h5, downsample_frac = 0.25), "subsampled")
  full <- suppressWarnings(import(h5))
  expect_identical(ncol(sce), as.integer(floor(ncol(full) * 0.25)))
})

test_that("max_cells and downsample_frac combine to the smaller of the two", {
  h5 <- fixture_h5()
  expect_warning(sce <- import(h5, downsample_frac = 0.5, max_cells = 20), "subsampled")
  expect_identical(ncol(sce), 20L)
})

test_that("a cap above the cell count does nothing", {
  h5 <- fixture_h5()
  expect_silent(sce <- import(h5, max_cells = 1e6))
  expect_false(S4Vectors::metadata(sce)$import_downsampled)
})

test_that("subsampling is reproducible and seed-controlled", {
  h5 <- fixture_h5()
  a <- suppressWarnings(import(h5, max_cells = 40, downsample_seed = 7))
  b <- suppressWarnings(import(h5, max_cells = 40, downsample_seed = 7))
  c <- suppressWarnings(import(h5, max_cells = 40, downsample_seed = 8))
  expect_identical(colnames(a), colnames(b))
  expect_false(identical(colnames(a), colnames(c)))
})

test_that("subsampling does not disturb the caller's RNG stream", {
  h5 <- fixture_h5()
  set.seed(99); expected <- runif(3)
  set.seed(99)
  invisible(suppressWarnings(import(h5, max_cells = 40)))
  expect_identical(runif(3), expected)
})

test_that("invalid downsampling arguments are rejected", {
  h5 <- fixture_h5()
  expect_error(import(h5, max_cells = 0), "max_cells")
  expect_error(import(h5, max_cells = -1), "max_cells")
  expect_error(import(h5, downsample_frac = 0), "downsample_frac")
  expect_error(import(h5, downsample_frac = 1.5))
})

test_that("the delayed backend returns DelayedMatrix assays with identical values", {
  skip_if_not_installed("HDF5Array")
  skip_if_not_installed("DelayedArray")
  h5 <- fixture_h5()

  dense <- import(h5)
  delayed <- import(h5, use_delayed_array = TRUE)

  expect_true(methods::is(SummarizedExperiment::assay(delayed, "VAF"), "DelayedMatrix"))
  expect_false(methods::is(SummarizedExperiment::assay(dense, "VAF"), "DelayedMatrix"))
  expect_true(S4Vectors::metadata(delayed)$import_delayed_array)

  for (a in SummarizedExperiment::assayNames(dense)) {
    expect_equal(
      as.matrix(SummarizedExperiment::assay(dense, a)),
      as.matrix(SummarizedExperiment::assay(delayed, a)),
      info = paste("assay", a)
    )
  }

  expect_identical(colnames(dense), colnames(delayed))
  expect_equal(
    as.data.frame(SummarizedExperiment::rowData(dense)),
    as.data.frame(SummarizedExperiment::rowData(delayed))
  )
})

test_that("qc_compute gives identical results on delayed and dense assays", {
  skip_if_not_installed("HDF5Array")
  skip_if_not_installed("DelayedArray")
  h5 <- fixture_h5()

  dense <- qc_compute(import(h5), verbose = FALSE)
  delayed <- qc_compute(import(h5, use_delayed_array = TRUE), verbose = FALSE)

  cd <- as.data.frame(SummarizedExperiment::colData(dense))
  cl <- as.data.frame(SummarizedExperiment::colData(delayed))
  expect_identical(names(cd), names(cl))
  for (nm in names(cd)) expect_equal(cd[[nm]], cl[[nm]], info = paste("colData", nm))

  rdd <- as.data.frame(SummarizedExperiment::rowData(dense))
  rdl <- as.data.frame(SummarizedExperiment::rowData(delayed))
  expect_identical(names(rdd), names(rdl))
  for (nm in names(rdd)) expect_equal(rdd[[nm]], rdl[[nm]], info = paste("rowData", nm))
})

test_that(".na_false matches the subassignment form it replaced", {
  nf <- CellSync:::.na_false
  x <- matrix(c(TRUE, FALSE, NA, TRUE), nrow = 2)
  expected <- x
  expected[is.na(expected)] <- FALSE
  expect_identical(nf(x), expected)
  expect_false(any(is.na(nf(x))))
})
