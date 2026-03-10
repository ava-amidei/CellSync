library(testthat)

make_amp_artifact_sce <- function(vaf_scale = 100, include_cnv = TRUE) {
  stopifnot(vaf_scale %in% c(1, 100))

  variant_ids <- c("chr1:100:A/T", "chr1:200:G/C", "chr1:300:T/G")
  cells_tumor <- paste0("tumor_", seq_len(5))
  cells_ref <- paste0("ref_", seq_len(5))
  cell_ids <- c(cells_tumor, cells_ref)

  vaf_pct <- rbind(
    c(30, 30, 30, 30, 10, 0, 0, 0, 0, 0),  # amplified, low support (<5 cells >=20%)
    c(30, 30, 30, 30, 30, 0, 0, 0, 0, 0),  # amplified, adequate support (5 cells >=20%)
    c(30, 30, 30, 30, 10, 0, 0, 0, 0, 0)   # non-amplified, low support
  )
  vaf <- if (vaf_scale == 1) vaf_pct / 100 else vaf_pct
  dimnames(vaf) <- list(variant_ids, cell_ids)

  dp <- matrix(30, nrow = 3, ncol = 10, dimnames = dimnames(vaf))
  gq <- matrix(40, nrow = 3, ncol = 10, dimnames = dimnames(vaf))
  ngt <- rbind(
    c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0),
    c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0),
    c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0)
  )
  dimnames(ngt) <- dimnames(vaf)

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
    rowData = S4Vectors::DataFrame(
      CHROM = c("chr1", "chr1", "chr1"),
      POS = c(100L, 200L, 300L),
      REF = c("A", "G", "T"),
      ALT = c("T", "C", "G"),
      variant_id = variant_ids,
      Gene.refGene = c("GENE1", "GENE2", "GENE3")
    ),
    colData = S4Vectors::DataFrame(
      sample = rep("S1", length(cell_ids)),
      cell_classification = c(rep("tumor", 5), rep("reference", 5))
    )
  )
  rownames(sce) <- variant_ids
  colnames(sce) <- cell_ids

  if (isTRUE(include_cnv)) {
    cn <- rbind(
      c(rep(4, 5), rep(2, 5)),
      c(rep(4, 5), rep(2, 5)),
      c(rep(2, 5), rep(2, 5))
    )
    dimnames(cn) <- list(c("bin1", "bin2", "bin3"), cell_ids)

    cnv <- SummarizedExperiment::SummarizedExperiment(
      assays = list(copy_number = cn),
      rowData = S4Vectors::DataFrame(
        CHROM = c("chr1", "chr1", "chr1"),
        START = c(90L, 190L, 290L),
        END = c(110L, 210L, 310L)
      ),
      colData = S4Vectors::DataFrame(row.names = cell_ids)
    )
    SingleCellExperiment::altExp(sce, "CNV") <- cnv
  }

  sce
}

run_amp_artifact_call <- function(sce, amp_artifact_filter = TRUE) {
  SCynergy::classify_variants_and_collect(
    sce = sce,
    sample_col = "sample",
    class_col = "cell_classification",
    dp.threshold = 0,
    gq.threshold = 0,
    vaf.threshold = 0,
    malignant.prop.threshold = 0,
    non.malignant.prop.threshold = 0.30,
    somatic_ratio_threshold = 1,
    diff.threshold = 0,
    min_mut_cells_tumor = 5,
    min_mut_cells_ref = 0,
    dp.tumor.min = 0,
    dp.ref.min = 0,
    n_min_per_group = 1,
    q_main = 1,
    q_relaxed = 1,
    pvalue_method = "fisher",
    statistic = "p",
    exclude_intronic = FALSE,
    exclude_synonymous = FALSE,
    protein_coding_only = FALSE,
    restrict_to_panel = FALSE,
    amp_artifact_filter = amp_artifact_filter,
    amp_artifact_cn_threshold = 3,
    amp_artifact_vaf_threshold = 20,
    amp_artifact_min_cells = 5,
    germline_barrier = 0, # Makes regression_pass = TRUE and SomaticCall = TRUE for all where prop ratio > 1
    verbose = FALSE
  )
}

test_that("amplification artifact filter demotes low-support variants in amplified regions", {
  res <- run_amp_artifact_call(make_amp_artifact_sce())
  df <- res$plot.df

  v1 <- df[rownames(df) == "chr1:100:A/T", , drop = FALSE]
  v2 <- df[rownames(df) == "chr1:200:G/C", , drop = FALSE]
  v3 <- df[rownames(df) == "chr1:300:T/G", , drop = FALSE]

  expect_false(v1$SomaticCall[[1]])
  expect_equal(v1$Type[[1]], "Germline")
  expect_true(v1$AmpArtifactEligible[[1]])
  expect_true(v1$AmpArtifactCall[[1]])
  expect_equal(v1$AmpArtifactReason[[1]], "amp_cn_and_low_vaf_support")
  expect_gt(v1$AmpArtifactCN[[1]], 3)
  expect_equal(v1$AmpArtifactVAFHighCells[[1]], 4L)

  expect_true(v2$SomaticCall[[1]])
  expect_equal(v2$Type[[1]], "Somatic")
  expect_true(v2$AmpArtifactEligible[[1]])
  expect_false(v2$AmpArtifactCall[[1]])
  expect_gt(v2$AmpArtifactCN[[1]], 3)
  expect_equal(v2$AmpArtifactVAFHighCells[[1]], 5L)

  expect_true(v3$SomaticCall[[1]])
  expect_equal(v3$Type[[1]], "Somatic")
  expect_false(v3$AmpArtifactEligible[[1]])
  expect_false(v3$AmpArtifactCall[[1]])
  expect_lte(v3$AmpArtifactCN[[1]], 3)
  expect_equal(v3$AmpArtifactVAFHighCells[[1]], 4L)

  expect_equal(res$variant.type.mat["chr1:100:A/T", "S1"], "germline")
  expect_equal(res$variant.type.mat["chr1:200:G/C", "S1"], "somatic")
  expect_equal(res$variant.type.mat["chr1:300:T/G", "S1"], "somatic")
})

test_that("turning amplification artifact filter off preserves baseline somatic call", {
  res <- run_amp_artifact_call(make_amp_artifact_sce(), amp_artifact_filter = FALSE)
  df <- res$plot.df
  v1 <- df[rownames(df) == "chr1:100:A/T", , drop = FALSE]

  expect_true(v1$SomaticCall[[1]])
  expect_equal(v1$Type[[1]], "Somatic")
  expect_false(v1$AmpArtifactCall[[1]])
  expect_equal(res$variant.type.mat["chr1:100:A/T", "S1"], "somatic")
})

test_that("missing CNV data warns and skips amplification artifact demotion", {
  sce_no_cnv <- make_amp_artifact_sce(include_cnv = FALSE)
  expect_warning(
    res <- run_amp_artifact_call(sce_no_cnv, amp_artifact_filter = TRUE),
    "artifact filter enabled but CNV overlap/copy-number data unavailable"
  )

  df <- res$plot.df
  v1 <- df[rownames(df) == "chr1:100:A/T", , drop = FALSE]
  expect_true(v1$SomaticCall[[1]])
  expect_false(v1$AmpArtifactCall[[1]])
  expect_true(is.na(v1$AmpArtifactCN[[1]]))
})

test_that("amplification artifact support counting is consistent across VAF scales", {
  res_pct <- run_amp_artifact_call(make_amp_artifact_sce(vaf_scale = 100))
  res_frac <- run_amp_artifact_call(make_amp_artifact_sce(vaf_scale = 1))

  df_pct <- res_pct$plot.df[order(rownames(res_pct$plot.df)), c("SomaticCall", "AmpArtifactCall", "AmpArtifactVAFHighCells")]
  df_frac <- res_frac$plot.df[order(rownames(res_frac$plot.df)), c("SomaticCall", "AmpArtifactCall", "AmpArtifactVAFHighCells")]

  expect_identical(as.logical(df_pct$SomaticCall), as.logical(df_frac$SomaticCall))
  expect_identical(as.logical(df_pct$AmpArtifactCall), as.logical(df_frac$AmpArtifactCall))
  expect_identical(as.integer(df_pct$AmpArtifactVAFHighCells), as.integer(df_frac$AmpArtifactVAFHighCells))
})
