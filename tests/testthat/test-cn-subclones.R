make_cn_sce <- function(event = c("loss", "none", "gain", "loh", "ado"), n_ref = 200, n_a = 300, n_b = 200,
                        frac = 0.4, mean_reads = 30, nb_size = 5, seed = 11) {
  event <- match.arg(event)
  set.seed(seed)
  chroms <- paste0("chr", 1:10)
  amp <- data.frame(CHROM = rep(chroms, each = 30), START = rep(seq(1e6, by = 1e6, length.out = 30), 10))
  amp$END <- amp$START + 200
  n_amp <- nrow(amp); n <- n_ref + n_a + n_b
  bc <- sprintf("cell%04d", seq_len(n)); amp_id <- paste0("amp", seq_len(n_amp))
  cls <- rep(c("reference", "tumor", "tumor"), c(n_ref, n_a, n_b))
  clone <- rep(c("Unassigned", "A", "B"), c(n_ref, n_a, n_b))
  ev_cells <- n_ref + seq_len(round(frac * n_a))
  chr3 <- which(amp$CHROM == "chr3")
  cn <- matrix(2, n_amp, n)
  if (event == "loss") cn[chr3, ev_cells] <- 1
  if (event == "gain") cn[chr3, ev_cells] <- 3
  eff <- exp(rnorm(n_amp, 0, 0.4)); sf <- exp(rnorm(n, 0, 0.5))
  mu <- outer(eff, sf) * mean_reads * cn / 2
  rc <- matrix(rnbinom(length(mu), mu = mu, size = nb_size), n_amp)
  lr <- log2((rc + 0.5) / (outer(eff, sf) * mean_reads + 0.5))
  cnv <- SingleCellExperiment::SingleCellExperiment(assays = list(read_counts = rc, log2ratio = lr),
    rowData = S4Vectors::DataFrame(amp))
  colnames(cnv) <- bc; rownames(cnv) <- amp_id
  # Germline het SNPs: 8 on chr3 amplicons, 6 on every other chromosome.
  snp_amp <- c(chr3[seq(2, 30, by = 4)][1:8],
               unlist(lapply(setdiff(chroms, "chr3"), function(ch) which(amp$CHROM == ch)[seq(3, 30, by = 5)])))
  p <- matrix(0.5, length(snp_amp), n)
  if (event %in% c("loss", "loh")) p[1:8, ev_cells] <- matrix(sample(c(0.02, 0.98), 8 * length(ev_cells), TRUE), 8)
  # "ado": cell-level allele dropout at every SNP genome-wide (not LOH) in part of clone A.
  if (event == "ado") p[, ev_cells] <- ifelse(matrix(runif(length(snp_amp) * length(ev_cells)) < 0.6, length(snp_amp)),
                                              matrix(sample(c(0.02, 0.98), length(snp_amp) * length(ev_cells), TRUE), length(snp_amp)), 0.5)
  dp <- matrix(25L, length(snp_amp), n)
  vaf <- 100 * matrix(rbinom(length(p), 25, p), nrow(p)) / 25
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
    rowData = S4Vectors::DataFrame(amplicon_id = amp_id[snp_amp]))
  colnames(sce) <- bc; rownames(sce) <- paste0("snp", seq_along(snp_amp))
  sce$Sample <- "S1"; sce$cell_classification <- cls
  SingleCellExperiment::altExp(sce, "CNV") <- cnv
  list(sce = sce, cell2clone = setNames(clone, bc), event_cells = bc[ev_cells])
}

test_that("a planted one-copy loss in part of a clone is split and supported", {
  d <- make_cn_sce("loss")
  res <- infer_cn_subclones(d$sce, d$cell2clone, verbose = FALSE)
  expect_equal(res$sample_status$cn_splitting, "ran")
  expect_equal(res$sample_status$depth_source, "read_counts")
  a <- res$assignments
  expect_setequal(unique(na.omit(a$cn_clone[a$snv_clone %in% "A"])), c("A_cna", "A_cnb"))
  expect_true(all(a$cn_clone[a$snv_clone %in% "B"] == "B"))
  expect_gt(mean(a$cell_id[a$cn_clone %in% "A_cna"] %in% d$event_cells), 0.9)
  ev <- res$evidence[res$evidence$applied %in% TRUE, ]
  expect_equal(ev$chrom, "chr3"); expect_equal(ev$event, "loss"); expect_equal(ev$status, "supported")
  expect_false(any(grepl("MIXED", a$cn_clone)))
})

test_that("a planted copy-neutral LOH is split as an LOH event", {
  d <- make_cn_sce("loh")
  res <- infer_cn_subclones(d$sce, d$cell2clone, verbose = FALSE)
  ev <- res$evidence[res$evidence$applied %in% TRUE, ]
  expect_equal(nrow(ev), 1L)
  expect_equal(ev$event, "loh"); expect_equal(ev$chrom, "chr3")
  a <- res$assignments
  expect_gt(mean(a$cell_id[a$cn_clone %in% "A_cna"] %in% d$event_cells), 0.9)
})

test_that("gains, pure noise and cell-level allele dropout give no split", {
  for (e in c("gain", "none", "ado")) {
    d <- make_cn_sce(e)
    res <- infer_cn_subclones(d$sce, d$cell2clone, verbose = FALSE)
    expect_equal(res$sample_status$n_clones_after, res$sample_status$n_snv_clones)
  }
})

test_that("cells never change SNV clone", {
  d <- make_cn_sce("loss")
  a <- infer_cn_subclones(d$sce, d$cell2clone, verbose = FALSE)$assignments
  keep <- !is.na(a$snv_clone) & a$cn_clone != "unassigned_cn_missing"
  expect_true(all(startsWith(a$cn_clone[keep], a$snv_clone[keep])))
})

test_that("noisy reference depth skips CN splitting with a reason", {
  d <- make_cn_sce("loss", mean_reads = 2, nb_size = 0.3)
  res <- infer_cn_subclones(d$sce, d$cell2clone, verbose = FALSE)
  expect_equal(res$sample_status$cn_splitting, "skipped")
  expect_match(res$sample_status$skip_reason, "too noisy")
  expect_true(all(res$assignments$cn_clone == res$assignments$snv_clone, na.rm = TRUE))
})

test_that("without the per-cell background, cell-level allele dropout would be split as LOH", {
  d <- make_cn_sce("ado")
  res <- infer_cn_subclones(d$sce, d$cell2clone, imbalance_background = FALSE, verbose = FALSE)
  expect_gt(res$sample_status$n_clones_after, res$sample_status$n_snv_clones)
})

test_that("LOH regions with fewer than loh_min_snps het SNPs are not tested", {
  d <- make_cn_sce("loh")
  res <- infer_cn_subclones(d$sce, d$cell2clone, loh_min_snps = 9L, verbose = FALSE)
  expect_equal(res$sample_status$n_clones_after, res$sample_status$n_snv_clones)
  expect_false(any(res$evidence$event %in% "loh"))
})

fake_clone_res <- function(d) {
  c2c <- d$cell2clone
  sce <- d$sce
  SummarizedExperiment::colData(sce)$clone_id <- unname(c2c[colnames(sce)])
  geno <- matrix(c(1L, 0L, 1L, 1L), 2, dimnames = list(c("v1", "v2"), c("A", "B")))
  list(sce = sce, clone_info = list(
    method = "ado", cell2clone = c2c,
    clone_fractions = matrix(c(0.6, 0.4), 2, dimnames = list(c("A", "B"), "S1")),
    clone_genotypes = geno,
    clone_summary = data.frame(clone_id_final = c("A", "B"), n_cells = c(300L, 200L),
                               inference_source = "joint", sample = "S1"),
    resolution_summary = data.frame(sample = "S1", n_clones = 2L)))
}

test_that("add_cn_subclones writes CN subclones back into the clone result", {
  d <- make_cn_sce("loss")
  fit <- add_cn_subclones(fake_clone_res(d), snps = NULL, verbose = FALSE)
  ci <- fit$clone_info
  expect_setequal(setdiff(unique(ci$cell2clone), "Unassigned"), c("A_cna", "A_cnb", "B"))
  expect_identical(unname(ci$cell2clone_snv), unname(d$cell2clone[colnames(d$sce)]))
  expect_identical(fit$sce$clone_id, unname(ci$cell2clone))
  expect_identical(fit$sce$snv_clone_id, unname(d$cell2clone[colnames(d$sce)]))
  expect_setequal(ci$clone_summary$clone_id_final, c("A_cna", "A_cnb", "B"))
  expect_equal(sum(ci$clone_summary$n_cells), sum(ci$cell2clone %in% c("A_cna", "A_cnb", "B")))
  expect_equal(ci$clone_summary$snv_clone_id[ci$clone_summary$clone_id_final == "A_cna"], "A")
  expect_equal(ci$clone_summary$cn_split_event[ci$clone_summary$clone_id_final == "A_cna"], "loss")
  expect_setequal(colnames(ci$clone_genotypes), c("A_cna", "A_cnb", "B"))
  expect_identical(ci$clone_genotypes[, "A_cna"], ci$clone_genotypes[, "A_cnb"])
  expect_setequal(rownames(ci$clone_fractions), c("A_cna", "A_cnb", "B"))
  expect_lte(sum(ci$clone_fractions[c("A_cna", "A_cnb"), "S1"]), 0.6 + 1e-9)
  expect_equal(ci$resolution_summary$n_clones_after_cn, 3L)
  # SNV clone membership is preserved: every A cell is A_cna, A_cnb or Unassigned.
  a_cells <- names(d$cell2clone)[d$cell2clone == "A"]
  expect_true(all(ci$cell2clone[a_cells] %in% c("A_cna", "A_cnb", "Unassigned")))
  expect_true(all(ci$cell2clone[names(d$cell2clone)[d$cell2clone == "B"]] == "B"))
  expect_false(any(grepl("MIXED", ci$cell2clone)))
})

test_that("add_cn_subclones leaves an unsplit result unchanged and handles a missing CNV altExp", {
  d <- make_cn_sce("none")
  res0 <- fake_clone_res(d)
  fit <- add_cn_subclones(res0, verbose = FALSE)
  expect_identical(fit$clone_info$cell2clone[colnames(d$sce)], res0$clone_info$cell2clone[colnames(d$sce)])
  expect_identical(fit$clone_info$clone_genotypes, res0$clone_info$clone_genotypes)
  expect_setequal(fit$clone_info$clone_summary$clone_id_final, c("A", "B"))

  SingleCellExperiment::altExp(res0$sce, "CNV") <- NULL
  fit2 <- add_cn_subclones(res0, verbose = FALSE)
  expect_equal(fit2$clone_info$cn_subclones$sample_status$cn_splitting, "not run")
  expect_identical(fit2$clone_info$cell2clone, res0$clone_info$cell2clone)
})

test_that("the pipeline hook keeps the SNV result when the CN step errors", {
  d <- make_cn_sce("none")
  res0 <- fake_clone_res(d)
  out <- suppressWarnings(.run_cn_subclone_step(res0, list(min_amplicons = 2L), verbose = FALSE))
  expect_equal(out$clone_info$cn_subclones$sample_status$cn_splitting, "error")
  expect_identical(out$clone_info$cell2clone, res0$clone_info$cell2clone)
})
