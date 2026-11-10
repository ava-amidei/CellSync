library(testthat)

make_qc_test_sce <- function(n_variants = 100L, ngt_cell2_missing = 96L) {
  cell_ids <- c("cell_1", "cell_2")
  var_ids <- paste0("var_", seq_len(n_variants))

  vaf <- matrix(10, nrow = n_variants, ncol = 2L, dimnames = list(var_ids, cell_ids))
  dp <- matrix(20, nrow = n_variants, ncol = 2L, dimnames = list(var_ids, cell_ids))
  gq <- matrix(30, nrow = n_variants, ncol = 2L, dimnames = list(var_ids, cell_ids))
  ngt <- matrix(1L, nrow = n_variants, ncol = 2L, dimnames = list(var_ids, cell_ids))

  if (ngt_cell2_missing > 0L) {
    ngt[seq_len(min(ngt_cell2_missing, n_variants)), 2L] <- 3L
  }

  SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt)
  )
}

test_that("qc_compute uses single call-rate gate with DP/GQ/VAF/NGT callable rules", {
  sce <- make_qc_test_sce(n_variants = 100L, ngt_cell2_missing = 96L)
  qc <- CellSync::qc_compute(sce, verbose = FALSE)
  cd <- as.data.frame(SummarizedExperiment::colData(qc))

  expect_true("cell_median_VAF" %in% colnames(cd))
  expect_equal(cd$cell_call_rate, c(1.00, 0.04), tolerance = 1e-8)
  expect_equal(as.logical(cd$low_quality), c(FALSE, TRUE))
  expect_equal(as.integer(cd$low_quality_score), c(0L, 1L))
  expect_equal(as.logical(cd$flag_low_callrate), c(FALSE, TRUE))

  thr <- S4Vectors::metadata(qc)$qc_thresholds
  expect_equal(unname(thr$DP_THRESH), 10)
  expect_equal(unname(thr$GQ_THRESH), 20)
  expect_equal(unname(thr$VAF_THRESH), 5)
  expect_equal(unname(thr$CELL_CALL_RATE_THRESH), 0.05)
})

test_that("NGT==3 at exactly 95% does not trigger low-quality drop (strictly < 5%)", {
  sce <- make_qc_test_sce(n_variants = 100L, ngt_cell2_missing = 95L)
  qc <- CellSync::qc_compute(sce, verbose = FALSE)
  cd <- as.data.frame(SummarizedExperiment::colData(qc))

  expect_equal(cd$cell_call_rate[[2]], 0.05, tolerance = 1e-8)
  expect_false(isTRUE(cd$low_quality[[2]]))
})

test_that("classification and somatic defaults align with post-QC filtering policy", {
  cfg <- CellSync::default_cell_classification_config()
  expect_equal(cfg$dp_threshold, 0)
  expect_equal(cfg$vaf_threshold, 0)

  fml <- formals(CellSync::classify_variants_and_collect)
  expect_equal(eval(fml$dp.threshold), 0)
  expect_equal(eval(fml$gq.threshold), 0)
  expect_equal(eval(fml$vaf.threshold), 0)
  expect_equal(eval(fml$min_mut_cells_tumor), 5)
  expect_equal(eval(fml$min_mut_cells_ref), 5)
})
