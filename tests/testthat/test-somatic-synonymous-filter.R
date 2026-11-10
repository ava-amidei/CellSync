library(testthat)

test_that("exclude_synonymous keeps an audit row but excludes it from somatic calls", {
  vaf <- matrix(
    c(
      60, 55, 0, 0,  # nonsynonymous
      40, 35, 0, 0   # synonymous
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("chr1:100:A/T", "chr1:101:G/A"),
      paste0("cell", 1:4)
    )
  )
  dp <- matrix(20, nrow = 2, ncol = 4, dimnames = dimnames(vaf))
  gq <- matrix(40, nrow = 2, ncol = 4, dimnames = dimnames(vaf))
  ngt <- matrix(
    c(
      1, 1, 0, 0,
      1, 1, 0, 0
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = dimnames(vaf)
  )

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
    rowData = S4Vectors::DataFrame(
      CHROM = c("chr1", "chr1"),
      POS = c(100L, 101L),
      REF = c("A", "G"),
      ALT = c("T", "A"),
      variant_id = c("chr1:100:A/T", "chr1:101:G/A"),
      ID = c("chr1:100:A/T", "chr1:101:G/A"),
      Gene.refGene = c("CRBN", "CRBN"),
      Func.refGene = c("exonic", "exonic"),
      ExonicFunc.refGene = c("nonsynonymous SNV", "synonymous SNV")
    ),
    colData = S4Vectors::DataFrame(
      sample = rep("S1", 4),
      cell_classification = c("tumor", "tumor", "reference", "reference")
    )
  )

  res <- CellSync::classify_variants_and_collect(
    sce,
    sample_col = "sample",
    class_col = "cell_classification",
    exclude_intronic = FALSE,
    exclude_synonymous = TRUE,
    protein_coding_only = FALSE,
    n_min_per_group = 1,
    dp.threshold = 0,
    gq.threshold = 0,
    vaf.threshold = 0,
    malignant.prop.threshold = 0,
    non.malignant.prop.threshold = 1,
    somatic_ratio_threshold = 1,
    diff.threshold = 0,
    min_mut_cells_tumor = 0,
    min_mut_cells_ref = 0,
    pvalue_method = "fisher",
    statistic = "p",
    verbose = FALSE
  )

  out <- res$plot.df

  expect_true(any(out$ID.hg38 == "chr1:100:A/T"))
  expect_true(any(out$ID.hg38 == "chr1:101:G/A"))
  expect_true(any(grepl("nonsynonymous", out$ExonicFunc.refGene, ignore.case = TRUE)))
  synonymous <- out$ID.hg38 == "chr1:101:G/A"
  expect_false(any(out$SomaticCall[synonymous]))
  expect_false(any(out$SomaticCandidate[synonymous]))
  expect_false(SummarizedExperiment::rowData(res$sce)$anno_filter_pass[2])
  expect_match(SummarizedExperiment::rowData(res$sce)$anno_filter_reason[2], "synonymous")
  tested <- out$SomaticCandidate %in% TRUE
  expect_equal(out$p_adj[tested], p.adjust(out$p_value[tested], method = "BH"))
  expect_identical(S4Vectors::metadata(res$sce)$somatic_p_adjust_method, "BH")
})
