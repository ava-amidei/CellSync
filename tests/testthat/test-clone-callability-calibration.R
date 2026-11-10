library(testthat)

make_clone_callability_sce <- function(vaf, dp, ngt, gq, sample, cell_class, cn) {
  vaf <- as.matrix(vaf)
  nr <- nrow(vaf)
  nc <- ncol(vaf)
  variant_ids <- paste0("v", seq_len(nr))
  cell_ids <- paste0("cell", seq_len(nc))
  dimnames(vaf) <- list(variant_ids, cell_ids)

  as_clone_assay <- function(x) {
    x <- as.matrix(x)
    stopifnot(identical(dim(x), c(nr, nc)))
    dimnames(x) <- dimnames(vaf)
    x
  }

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(
      VAF = vaf,
      DP = as_clone_assay(dp),
      NGT = as_clone_assay(ngt),
      GQ = as_clone_assay(gq)
    ),
    rowData = S4Vectors::DataFrame(
      variant_id = variant_ids,
      CHROM = rep("chr1", nr),
      POS = seq_len(nr) * 100L,
      REF = rep("A", nr),
      ALT = rep("T", nr),
      row.names = variant_ids
    ),
    colData = S4Vectors::DataFrame(
      Sample = sample,
      cell_classification = cell_class,
      row.names = cell_ids
    )
  )

  cn <- as.matrix(cn)
  stopifnot(ncol(cn) == nc)
  colnames(cn) <- cell_ids
  rownames(cn) <- paste0("seg", seq_len(nrow(cn)))
  SingleCellExperiment::altExp(sce, "CNV") <-
    SingleCellExperiment::SingleCellExperiment(
      assays = list(copy_number = cn),
      rowData = S4Vectors::DataFrame(
        CHROM = rep("chr1", nrow(cn)),
        START = rep(1L, nrow(cn)),
        END = rep(100000L, nrow(cn)),
        row.names = rownames(cn)
      )
    )
  sce
}

run_clone_callability_test <- function(sce, somatic_df, ...) {
  suppressWarnings(infer_clones(
    sce,
    somatic_df = somatic_df,
    out_dir = NULL,
    write_outputs = FALSE,
    write_plots = FALSE,
    verbose = FALSE,
    ...
  ))
}

test_that("uncallable genotypes cannot create a wild-type clone", {
  sce <- make_clone_callability_sce(
    vaf = matrix(c(rep(50, 5), 0, 0, 50), 1),
    dp = matrix(c(rep(100, 5), 0, 100, 100), 1),
    ngt = matrix(c(rep(1, 5), 3, 3, 1), 1),
    gq = matrix(c(rep(99, 5), 0, 99, 0), 1),
    sample = rep("S1", 8),
    cell_class = rep("tumor", 8),
    cn = matrix(2, 1, 8)
  )
  somatic_df <- data.frame(
    variant_id = "v1", Sample = "S1", Category = "SOMATIC"
  )

  res <- run_clone_callability_test(sce, somatic_df)
  sample_res <- res$clone_info$by_sample$S1

  expect_equal(unname(sample_res$posteriors$MAP[1, 6:8]), rep(3L, 3))
  expect_equal(
    unname(res$clone_info$cell2clone[paste0("cell", 6:8)]),
    rep("Unassigned", 3)
  )
  expect_true(all(res$clone_info$cell2clone[paste0("cell", 1:5)] != "Unassigned"))
  expect_false(sample_res$ado_calibrated)
  expect_identical(sample_res$calibration_source, "prior_fallback_insufficient_reference")
  expect_equal(sample_res$ado_mu_default, 1 / 21)
})

test_that("samples without callable analysis variants receive an unresolved null clone", {
  sce <- make_clone_callability_sce(
    vaf = matrix(0, 1, 6),
    dp = matrix(0, 1, 6),
    ngt = matrix(3, 1, 6),
    gq = matrix(0, 1, 6),
    sample = rep("S1", 6),
    cell_class = rep("tumor", 6),
    cn = matrix(2, 1, 6)
  )
  somatic_df <- data.frame(
    variant_id = "v1", Sample = "S1", Category = "SOMATIC"
  )

  res <- run_clone_callability_test(sce, somatic_df)

  expect_length(res$clone_info$by_sample$S1$analysis_variants, 0L)
  expect_true(all(res$clone_info$cell2clone == "S1_C0001"))
  expect_equal(nrow(res$clone_info$by_sample$S1$clone_summary), 1L)
  expect_equal(nrow(res$clone_info$clone_summary), 1L)
  expect_false(res$clone_info$clone_summary$is_resolved)
  expect_identical(res$clone_info$by_sample$S1$resolution_status, "baseline_only")
  expect_identical(res$clone_info$by_sample$S1$inference_source, "baseline_no_clone_variants")
  expect_equal(res$clone_info$by_sample$S1$n_resolved_subclones, 0L)
  expect_named(
    res$clone_info$clone_summary,
    c(
      "clone_id_final", "n_cells", "genotype_key", "n_ado_children",
      "CN_conflict_flag", "is_resolved", "inference_source",
      "resolution_status", "sample"
    )
  )
})

test_that("single-sample variant metadata names are normalized safely", {
  sce <- make_clone_callability_sce(
    vaf = matrix(50, 1, 6),
    dp = matrix(100, 1, 6),
    ngt = matrix(1, 1, 6),
    gq = matrix(99, 1, 6),
    sample = rep("S1", 6),
    cell_class = rep("tumor", 6),
    cn = matrix(2, 1, 6)
  )
  vt <- matrix("somatic", nrow = 1, dimnames = list("v1", "mismatched-name"))
  S4Vectors::metadata(sce)$variant_type_matrix <- vt

  res <- run_clone_callability_test(sce, NULL)
  expect_identical(res$clone_info$by_sample$S1$analysis_variants, "v1")
  expect_equal(res$clone_info$by_sample$S1$n_clones, 1L)
  expect_identical(res$clone_info$by_sample$S1$resolution_status, "resolved")
})

test_that("VUS variants are excluded from clone definition and ADO calibration by default", {
  sce <- make_clone_callability_sce(
    vaf = matrix(50, 1, 6),
    dp = matrix(100, 1, 6),
    ngt = matrix(1, 1, 6),
    gq = matrix(99, 1, 6),
    sample = rep("S1", 6),
    cell_class = rep("tumor", 6),
    cn = matrix(2, 1, 6)
  )
  S4Vectors::metadata(sce)$variant_type_matrix <-
    matrix("vus", nrow = 1, dimnames = list("v1", "S1"))

  res_default <- run_clone_callability_test(sce, NULL)
  res_include <- run_clone_callability_test(sce, NULL, include_vus = TRUE)

  expect_length(res_default$clone_info$by_sample$S1$analysis_variants, 0L)
  expect_false(res_default$clone_info$by_sample$S1$calibration_df$germline_candidate)
  expect_identical(res_default$clone_info$by_sample$S1$resolution_status, "baseline_only")
  expect_identical(res_include$clone_info$by_sample$S1$analysis_variants, "v1")
  expect_identical(res_include$clone_info$by_sample$S1$resolution_status, "resolved")
})

test_that("anchor-free likelihood inference resolves partial genotype populations", {
  n_cells <- 12L
  true_genotype <- cbind(
    c(rep(1, 6), rep(0, 6)),
    c(rep(0, 6), rep(1, 6)),
    rep(0, n_cells)
  )
  missing_locus <- rep(1:3, length.out = n_cells)
  ngt <- t(true_genotype)
  for (cell_idx in seq_len(n_cells)) ngt[missing_locus[[cell_idx]], cell_idx] <- 3
  vaf <- ifelse(ngt == 1, 50, 0)
  dp <- matrix(100, 3, n_cells)
  gq <- matrix(99, 3, n_cells)
  dp[ngt == 3] <- 0
  gq[ngt == 3] <- 0

  sce <- make_clone_callability_sce(
    vaf = vaf, dp = dp, ngt = ngt, gq = gq,
    sample = rep("S1", n_cells),
    cell_class = rep("tumor", n_cells),
    cn = matrix(2, 1, n_cells)
  )
  somatic_df <- data.frame(
    variant_id = paste0("v", 1:3), Sample = "S1", Category = "SOMATIC"
  )

  res <- run_clone_callability_test(sce, somatic_df)

  expect_identical(res$clone_info$by_sample$S1$inference_source, "snv_joint_read_likelihood")
  expect_gte(res$clone_info$by_sample$S1$n_clones, 1L)
  expect_true(all(res$clone_info$by_sample$S1$clone_summary$resolution_status %in%
                    c("resolved", "candidate_subclone")))
  expect_equal(sum(res$clone_info$by_sample$S1$clone_summary$n_cells), n_cells)
  expect_true(nrow(res$clone_info$by_sample$S1$anchor_free_model_selection) >= 1L)
})

test_that("CN fallback can resolve recurrent arm-level populations", {
  n_cells <- 12L
  sce <- make_clone_callability_sce(
    vaf = matrix(0, 1, n_cells),
    dp = matrix(100, 1, n_cells),
    ngt = matrix(0, 1, n_cells),
    gq = matrix(99, 1, n_cells),
    sample = rep("S1", n_cells),
    cell_class = rep("tumor", n_cells),
    cn = matrix(2, 1, n_cells)
  )
  cn <- rbind(
    c(rep(2, 6), rep(3, 6)),
    c(rep(2, 6), rep(3, 6)),
    rep(2, n_cells),
    rep(2, n_cells)
  )
  colnames(cn) <- colnames(sce)
  rownames(cn) <- paste0("seg", 1:4)
  SingleCellExperiment::altExp(sce, "CNV") <-
    SingleCellExperiment::SingleCellExperiment(
      assays = list(copy_number = cn),
      rowData = S4Vectors::DataFrame(
        CHROM = c("chr1", "chr1", "chr2", "chr2"),
        START = c(1L, 124600000L, 1L, 93700000L),
        END = c(121600000L, 248956422L, 92700000L, 242193529L),
        row.names = rownames(cn)
      )
    )
  no_somatic <- data.frame(
    variant_id = character(), Sample = character(), Category = character()
  )

  res <- run_clone_callability_test(sce, no_somatic)

  expect_identical(res$clone_info$by_sample$S1$inference_source, "cn_fallback")
  expect_equal(res$clone_info$by_sample$S1$n_clones, 2L)
  expect_true(all(res$clone_info$by_sample$S1$clone_summary$is_resolved))
  expect_gte(length(res$clone_info$by_sample$S1$cn_fallback_informative_arms), 2L)
})

test_that("percent-scale VAF is detected when reference values are all zero", {
  sce <- make_clone_callability_sce(
    vaf = matrix(c(rep(0, 5), rep(50, 5)), 1),
    dp = matrix(100, 1, 10),
    ngt = matrix(c(rep(0, 5), rep(1, 5)), 1),
    gq = matrix(99, 1, 10),
    sample = rep("S1", 10),
    cell_class = c(rep("reference", 5), rep("tumor", 5)),
    cn = matrix(2, 1, 10)
  )
  somatic_df <- data.frame(
    variant_id = "v1", Sample = "S1", Category = "SOMATIC"
  )

  res <- run_clone_callability_test(sce, somatic_df, min_ref_cells = 5)

  expect_equal(
    unname(res$clone_info$by_sample$S1$posteriors$MAP[1, ]),
    rep(1L, 5)
  )
})

test_that("ADO calibration uses reference germline heterozygous variants only", {
  n_ref <- 6L
  n_tumor <- 6L
  sce <- make_clone_callability_sce(
    vaf = rbind(
      matrix(50, 5, n_ref + n_tumor),
      c(rep(0, n_ref), rep(50, n_tumor))
    ),
    dp = matrix(100, 6, n_ref + n_tumor),
    ngt = rbind(
      matrix(1, 5, n_ref + n_tumor),
      c(rep(0, n_ref), rep(1, n_tumor))
    ),
    gq = matrix(99, 6, n_ref + n_tumor),
    sample = rep("S1", n_ref + n_tumor),
    cell_class = c(rep("reference", n_ref), rep("tumor", n_tumor)),
    cn = matrix(2, 1, n_ref + n_tumor)
  )
  somatic_df <- data.frame(
    variant_id = "v6", Sample = "S1", Category = "SOMATIC"
  )

  res <- run_clone_callability_test(
    sce, somatic_df,
    min_ref_cells = 5,
    min_calibration_variants = 4
  )
  sample_res <- res$clone_info$by_sample$S1

  expect_true(sample_res$ado_calibrated)
  expect_identical(sample_res$calibration_source, "reference_germline_het")
  expect_setequal(sample_res$calibration_variants, paste0("v", 1:5))
  expect_false(sample_res$calibration_df$passed[
    sample_res$calibration_df$variant_id == "v6"
  ])
  expect_equal(sample_res$calibration_df$heterozygous_frac[1:5], rep(1, 5))
  expect_equal(sample_res$ado_mu_default, 1 / 27)
})

test_that("tumor cells are not substituted for missing ADO controls", {
  sce <- make_clone_callability_sce(
    vaf = matrix(50, 5, 6),
    dp = matrix(100, 5, 6),
    ngt = matrix(1, 5, 6),
    gq = matrix(99, 5, 6),
    sample = rep("S1", 6),
    cell_class = rep("tumor", 6),
    cn = matrix(2, 1, 6)
  )
  somatic_df <- data.frame(
    variant_id = "v5", Sample = "S1", Category = "SOMATIC"
  )

  res <- run_clone_callability_test(
    sce, somatic_df,
    min_calibration_variants = 4
  )
  sample_res <- res$clone_info$by_sample$S1
  candidate_rows <- sample_res$calibration_df$germline_candidate

  expect_false(sample_res$ado_calibrated)
  expect_identical(
    sample_res$calibration_source,
    "prior_fallback_insufficient_reference"
  )
  expect_length(sample_res$calibration_variants, 0L)
  expect_equal(sample_res$ado_mu_default, 1 / 21)
  expect_true(all(
    sample_res$calibration_df$exclusion_reason[candidate_rows] ==
      "insufficient_reference_cells"
  ))
})

test_that("ADO calibration evaluates CN neutrality within each sample", {
  sce <- make_clone_callability_sce(
    vaf = matrix(50, 4, 12),
    dp = matrix(100, 4, 12),
    ngt = matrix(1, 4, 12),
    gq = matrix(99, 4, 12),
    sample = rep(c("S1", "S2"), each = 6),
    cell_class = rep(c(rep("reference", 3), rep("tumor", 3)), 2),
    cn = matrix(c(NA_real_, rep(4, 5), rep(2, 6)), 1)
  )
  no_somatic <- data.frame(
    variant_id = character(0),
    Sample = character(0),
    Category = character(0)
  )

  res <- run_clone_callability_test(
    sce, no_somatic,
    min_ref_cells = 3,
    min_calibration_variants = 4
  )

  expect_false(res$clone_info$by_sample$S1$ado_calibrated)
  expect_true(res$clone_info$by_sample$S2$ado_calibrated)
  expect_equal(
    res$clone_info$by_sample$S1$calibration_df$neutral_cells,
    rep(0L, 4)
  )
  expect_equal(
    res$clone_info$by_sample$S2$calibration_df$neutral_cells,
    rep(3L, 4)
  )
})

test_that('native clone plot renders a baseline with no variant annotations', {
  skip_if_not_installed('ggplot2')
  sce <- make_clone_callability_sce(
    vaf = matrix(0, 1, 12), dp = matrix(50, 1, 12),
    ngt = matrix(0, 1, 12), gq = matrix(99, 1, 12),
    sample = rep('S1', 12), cell_class = rep('tumor', 12),
    cn = matrix(2, 1, 12))
  S4Vectors::metadata(sce)$variant_type_matrix <- matrix('germline', 1, 1,
    dimnames = list(rownames(sce), 'S1'))
  dest <- tempfile('native-empty-variants-')
  dir.create(dest)
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- suppressWarnings(infer_clones(sce, out_dir = dest,
    write_outputs = FALSE, write_plots = TRUE, protein = FALSE, verbose = FALSE))
  expect_equal(nrow(res$clone_info$clone_summary), 1L)
  expect_false(res$clone_info$clone_summary$is_resolved)
  expect_true(file.exists(file.path(dest, 'step6_circle_plot_S1.pdf')))
  expect_true(file.exists(file.path(dest, 'step6_circle_plot_S1.png')))
})
