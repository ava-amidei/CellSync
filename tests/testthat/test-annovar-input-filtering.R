library(testthat)

test_that("write_annovar_input normalizes MissionBio plus indels and drops placeholders", {
  vaf <- matrix(0, nrow = 4, ncol = 1, dimnames = list(paste0("v", 1:4), "cell1"))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf),
    rowData = S4Vectors::DataFrame(
      CHROM = c("chr1", "chr1", "chr2", "chr2"),
      POS = c(100L, 101L, 200L, 201L),
      REF = c("A", "A", "C", "A"),
      ALT = c("T", "AT", "CA+CAA", "AG+*"),
      liftover_status = rep("ok", 4),
      variant_id = c(
        "chr1:100:A/T",
        "chr1:101:A/AT",
        "chr2:200:C/CA+CAA",
        "chr2:201:A/AG+*"
      )
    )
  )

  out_path <- tempfile(fileext = ".txt")
  dropped_path <- tempfile(fileext = ".tsv")

  res <- CellSync::write_annovar_input(
    sce = sce,
    out_path = out_path,
    invalid_out_path = dropped_path,
    verbose = FALSE
  )

  expect_identical(res, out_path)
  expect_true(file.exists(out_path))
  expect_true(file.exists(dropped_path))

  out_df <- utils::read.table(
    out_path,
    sep = "\t",
    stringsAsFactors = FALSE,
    col.names = c("Chr", "Start", "End", "Ref", "Alt", "ID")
  )
  expect_equal(nrow(out_df), 3L)
  expect_setequal(out_df$ID, c("chr1:100:A/T", "chr1:101:A/AT", "chr2:200:C/CA+CAA"))
  mb_row <- out_df[out_df$ID == "chr2:200:C/CA+CAA", ]
  expect_equal(mb_row$Start, 200L)
  expect_equal(mb_row$End, 200L)
  expect_equal(mb_row$Ref, "-")
  expect_equal(mb_row$Alt, "ACAA")

  dropped_df <- utils::read.delim(dropped_path, sep = "\t", stringsAsFactors = FALSE)
  expect_equal(nrow(dropped_df), 1L)
  expect_setequal(dropped_df$ID, "chr2:201:A/AG+*")
})
