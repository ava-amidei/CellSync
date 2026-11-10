# Synthetic software validation only: no patient objects or cohort scripts.
joint_test_sce <- function(af, cn = 2, depth = 200L) {
  af <- as.matrix(af); nr <- nrow(af); nc <- ncol(af)
  dn <- list(paste0("v", seq_len(nr)), paste0("cell", seq_len(nc)))
  dimnames(af) <- dn
  mat <- function(x) matrix(x, nr, nc, dimnames = dn)
  dp <- mat(depth); dp[!is.finite(af)] <- 0
  ngt <- ifelse(!is.finite(af), 3L, ifelse(af == 0, 0L, ifelse(af == 1, 2L, 1L)))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = af, DP = dp, AD = round(af * dp), NGT = ngt, GQ = mat(99)),
    rowData = S4Vectors::DataFrame(variant_id = dn[[1]], CHROM = "chr1",
      POS = seq_len(nr) * 100L, REF = "A", ALT = "T", Gene.refGene = dn[[1]]),
    colData = S4Vectors::DataFrame(Sample = rep("S1", nc),
      cell_classification = rep("tumor", nc), row.names = dn[[2]]))
  SingleCellExperiment::altExp(sce, "CNV") <- SingleCellExperiment::SingleCellExperiment(
    assays = list(copy_number = matrix(rep(cn, length.out = nc), 1, nc, dimnames = list("seg", dn[[2]]))),
    rowData = S4Vectors::DataFrame(CHROM = "chr1", START = 1L, END = 100000L))
  S4Vectors::metadata(sce)$variant_type_matrix <- matrix("somatic", nr, 1, dimnames = list(dn[[1]], "S1"))
  sce
}
joint_test_run <- function(sce, ...) infer_clones(sce, write_outputs = FALSE,
  write_plots = FALSE, out_dir = NULL, verbose = FALSE, ...)$clone_info$by_sample$S1

test_that("one heterozygous clone absorbs modest bidirectional dropout", {
  z <- joint_test_run(joint_test_sce(matrix(c(rep(0.5, 190), rep(0, 5), rep(1, 5)), 1)))
  expect_equal(z$n_clones, 1L)
  expect_equal(z$clone_summary$genotype_key, "1")
  expect_equal(z$clone_summary$n_cells, 200L)
  expect_identical(z$read_count_source, "AD")
})

test_that("two genuine mutation populations survive identical copy number", {
  x <- rbind(c(rep(0.5, 80), rep(0, 20)), c(rep(0, 80), rep(0.5, 20)))
  z <- joint_test_run(joint_test_sce(x))
  expect_equal(z$n_clones, 2L)
  expect_setequal(z$clone_summary$genotype_key, c("1|0", "0|1"))
  expect_equal(sort(z$clone_summary$n_cells), c(20L, 80L))
  expect_true(all(z$clone_summary$is_resolved))
  expect_true(all(z$split_evidence$cn_state == "CN2"))
})

test_that("a strong rare population is retained as a candidate", {
  z <- joint_test_run(joint_test_sce(matrix(c(rep(0, 100), rep(0.5, 6)), 1)))
  expect_equal(z$n_clones, 2L)
  i <- which(z$clone_summary$n_cells == 6L)
  expect_length(i, 1L)
  expect_identical(z$clone_summary$resolution_status[i], "candidate_subclone")
  expect_false(z$clone_summary$is_resolved[i])
})

test_that("amplified allele fractions use the same likelihood as clone selection", {
  z <- joint_test_run(joint_test_sce(matrix(c(rep(1/3, 50), rep(2/3, 50)), 1), cn = 3))
  expect_equal(z$n_clones, 1L)
  expect_equal(z$clone_summary$genotype_key, "1")
})

test_that("missing cells stay unassigned and do not manufacture WT populations", {
  z <- joint_test_run(joint_test_sce(matrix(c(rep(0.5, 30), rep(NA_real_, 10)), 1)))
  expect_equal(z$n_clones, 1L)
  expect_equal(sum(z$cell_to_group$clone_id_final == "unassigned_low_quality"), 10L)
})

test_that("read counts take precedence over rounded VAF and invalid AD is missing", {
  sce <- joint_test_sce(matrix(0.5, 1, 30))
  SummarizedExperiment::assay(sce, "AD")[1, ] <- c(rep(0, 29), 201)
  z <- joint_test_run(sce)
  expect_equal(z$clone_summary$genotype_key, "0")
  expect_equal(z$posteriors$MAP[1, 30], 3L)
})

test_that("joint model selection is deterministic and preserves caller RNG", {
  x <- joint_test_sce(rbind(c(rep(0.5, 40), rep(0, 20)), c(rep(0, 40), rep(0.5, 20))))
  set.seed(814); before <- .Random.seed
  a <- joint_test_run(x); b <- joint_test_run(x)
  expect_identical(a$cell_to_group, b$cell_to_group)
  expect_identical(.Random.seed, before)
})

test_that("plot rows equal final clones and missing CN is distinct from neutral", {
  sce <- joint_test_sce(rbind(c(rep(0.5, 40), rep(0, 20)), c(rep(0, 40), rep(0.5, 20))))
  dest <- tempfile("clone-plot-"); dir.create(dest)
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  warns <- character()
  z <- withCallingHandlers(infer_clones(sce, write_outputs = FALSE, write_plots = TRUE,
    out_dir = dest, verbose = FALSE)$clone_info$by_sample$S1,
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("circle plot failed", warns)))
  expect_false(is.null(z$plot_audit))
  expect_equal(length(z$plot_audit$clone_ids), z$n_clones)
  expect_false(anyNA(z$plot_audit$clone_ids))
  expect_equal(anyDuplicated(z$plot_audit$clone_ids), 0L)
  expect_false(identical(z$plot_audit$missing_color, z$plot_audit$neutral_cn_color))
  expect_true(anyNA(z$plot_audit$cn_centered))
  expect_true(any(z$plot_audit$cn_centered == 0, na.rm = TRUE))
  expect_true(all(file.exists(file.path(dest, paste0("step6_circle_plot_S1.", c("png", "pdf"))))))
})

test_that("plot group mapping ignores NA group assignments regardless of row order", {
  af <- rbind(
    c(rep(NA_real_, 10), rep(0.5, 40), rep(0, 20)),
    c(rep(NA_real_, 10), rep(0, 40), rep(0.5, 20))
  )
  sce <- joint_test_sce(af)
  dest <- tempfile("clone-plot-na-first-"); dir.create(dest)
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  warns <- character()
  z <- withCallingHandlers(
    infer_clones(sce, write_outputs = TRUE, write_plots = TRUE,
      out_dir = dest, verbose = FALSE)$clone_info$by_sample$S1,
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  group_map <- read.csv(file.path(dest, "step6_group_to_clone_S1.csv"), check.names = FALSE)
  expect_false(any(grepl("circle plot failed", warns)))
  expect_false(anyNA(group_map$clone_id_final))
  expect_true(all(group_map$is_true_group))
  expect_equal(length(z$plot_audit$clone_ids), z$n_clones)
  expect_true(all(file.exists(file.path(dest, paste0("step6_circle_plot_S1.", c("png", "pdf"))))))
})

test_that("clone plot CN annotation parses colon and underscore variant IDs", {
  variant_ids <- c("chr1:100:A/T", "1_200_200_G_C")
  sce <- joint_test_sce(matrix(0.5, nrow = 2, ncol = 30), cn = 1)
  rownames(sce) <- variant_ids
  SummarizedExperiment::rowData(sce)$variant_id <- variant_ids
  SummarizedExperiment::rowData(sce)$CHROM <- c("chr1", "chr1")
  SummarizedExperiment::rowData(sce)$POS <- c(100L, 200L)
  variant_types <- S4Vectors::metadata(sce)$variant_type_matrix
  rownames(variant_types) <- variant_ids
  S4Vectors::metadata(sce)$variant_type_matrix <- variant_types
  dest <- tempfile("clone-cn-parser-"); dir.create(dest)
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)

  infer_clones(sce, write_outputs = TRUE, write_plots = TRUE,
    out_dir = dest, verbose = FALSE)
  labels <- read.csv(file.path(dest, "step6_clone_variant_labels_S1.csv"), check.names = FALSE)
  labels <- labels[match(variant_ids, labels$variant_id), , drop = FALSE]
  expect_equal(labels$variant_id, variant_ids)
  expect_equal(labels$cn_state, c("CN1", "CN1"))
  expect_equal(labels$cn_n, c(30L, 30L))
  expect_equal(labels$region_id, c("seg:chr1:1-100000", "seg:chr1:1-100000"))
})

test_that("recurrent CN populations survive a shared mutation genotype", {
  sce <- joint_test_sce(matrix(0.5, 1, 60))
  cn <- rbind(c(rep(2, 30), rep(3, 30)), c(rep(2, 30), rep(3, 30)))
  colnames(cn) <- colnames(sce); rownames(cn) <- c("seg1", "seg2")
  SingleCellExperiment::altExp(sce, "CNV") <- SingleCellExperiment::SingleCellExperiment(
    assays = list(copy_number = cn),
    rowData = S4Vectors::DataFrame(CHROM = c("chr1", "chr2"), START = c(1L, 1L),
      END = c(121600000L, 92700000L)))
  z <- joint_test_run(sce)
  expect_equal(z$n_clones, 2L)
  expect_equal(z$clone_summary$genotype_key, c("1", "1"))
  expect_identical(z$inference_source, "snv_joint_read_likelihood_with_cn")
  expect_true(nrow(z$cn_split_evidence) > 0)
  expect_equal(z$clone_summary$n_cells, c(30L, 30L))
})

test_that("shared-amplicon duplicates do not multiply split evidence", {
  k <- c(rep(100, 90), rep(0, 5), rep(200, 5))
  ll <- .clone_read_loglik(k, rep(200, 100), rep(2, 100), 0.025, 0.025, 0.005, 0.01)
  run <- function(n) .clone_joint_fit(lapply(1:3, function(g) matrix(rep(ll[, g], each = n), n)),
    matrix(TRUE, n, 100), unit = rep("amplicon1", n))
  a <- run(1); b <- run(5)
  expect_equal(a$k, b$k)
  expect_equal(a$score, b$score, tolerance = 1e-7)
  expect_equal(a$hard_cluster, b$hard_cluster)
})

test_that("directional dropout has different reference-only and alternate-only probabilities", {
  ll <- .clone_read_loglik(c(0, 200), c(200, 200), c(2, 2), 0.15, 0.01, 0.005, 0.01)
  expect_gt(ll[1, "G1"], ll[2, "G1"])
  expect_equal(unname(ll[1, "G1"] - ll[2, "G1"]), log(15), tolerance = 0.01)
})

test_that("saved audit contains the actual model and calibration evidence", {
  dest <- tempfile("clone-audit-"); dir.create(dest)
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  sce <- joint_test_sce(matrix(c(rep(0.5, 40), rep(0, 20)), 1))
  infer_clones(sce, write_outputs = TRUE, write_plots = FALSE, out_dir = dest, verbose = FALSE)
  e <- new.env(); load(file.path(dest, "clone_audit_S1.Rda"), e)
  expect_true(all(c("error_model", "split_evidence", "model", "assignments", "metadata") %in% names(e$clone_audit)))
  expect_equal(nrow(e$clone_audit$assignments), 60L)
  expect_true(nrow(e$clone_audit$model$fit_table) > 0)
})

test_that("unmeasured alternate alleles cannot merge incompatible homozygous populations", {
  ids <- c("chr1:99:A/C", "chr1:100:C/A", "chr1:100:C/T")
  observed <- matrix(TRUE, 3, 120, dimnames = list(ids, NULL))
  genotype <- matrix(0L, 3, 120)
  genotype[1, 1:40] <- 1L
  genotype[2, 41:80] <- 2L
  genotype[3, 81:120] <- 2L
  observed[3, 41:80] <- FALSE
  observed[2, 81:120] <- FALSE
  ll <- lapply(0:2, function(g) ifelse(genotype == g, -1, -25))
  z <- .clone_joint_fit(ll, observed, max_k = 5, min_cells = 5,
    unit = rep("one_amplicon", 3))
  expect_equal(z$k, 3L)
  expect_equal(sort(z$cluster_sizes), rep(40L, 3))
  expect_false(any(apply(z$genotype[, 2:3, drop = FALSE], 1,
    function(g) any(g == 2L) && sum(g > 0L) > 1L)))
})

test_that("two heterozygous alternatives at one base remain a valid single clone", {
  observed <- matrix(TRUE, 2, 80,
    dimnames = list(c("chr1:100:C/A", "chr1:100:C/T"), NULL))
  ll <- lapply(0:2, function(g) matrix(if (g == 1L) -1 else -25, 2, 80))
  z <- .clone_joint_fit(ll, observed, max_k = 3, min_cells = 5)
  expect_equal(z$k, 1L)
  expect_equal(as.integer(z$genotype), c(1L, 1L))
})
