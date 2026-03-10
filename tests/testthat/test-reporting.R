library(testthat)

test_that("variant table formatting resets rownames and includes AA change", {
  tbl <- data.frame(
    Gene.refGene = c("TP53", "KRAS"),
    variant_id = c("chr1:100A>T", "chr2:200G>C"),
    ID.hg38 = c("chr1:100A>T", "chr2:200G>C"),
    AAChange.refGene = c("p.R175H", "p.G12D"),
    malignant_proportion = c(0.7, 0.4),
    non_malignant_proportion = c(0.1, 0.2),
    LFC = c(2.3, 1.1),
    p_adj = c(0.01, 0.2),
    stringsAsFactors = FALSE
  )
  rownames(tbl) <- tbl$variant_id

  out <- SCynergy:::.report_prepare_variant_table(tbl, n = 15)

  expect_true(all(rownames(out) == as.character(seq_len(nrow(out)))))
  expect_equal(sum(names(out) == "Variant ID"), 1)
  expect_true("AA Change" %in% names(out))
})
