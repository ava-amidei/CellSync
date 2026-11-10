# Synthetic software validation for the 2026-10-19 clone-model changes:
# LOH/DEL labels, locus loss (HOMDEL), shared amplicon dropout, locus-guided
# splits, doublet components, passenger (annotation-only) variants, MIXED flags.
# No patient objects are used.

sim_reads_v6 <- function(geno, depth_mean, ado = 0.07) {
  n <- length(geno)
  dp <- stats::rnbinom(n, size = 3, mu = depth_mean)
  dp[geno == 4] <- stats::rbinom(sum(geno == 4), 2, 0.05)
  p <- ifelse(geno == 2, 0.995, ifelse(geno == 1, 0.5, 0.002))
  het <- which(geno == 1); u <- stats::runif(length(het))
  p[het[u < ado]] <- 0.002; p[het[u > 1 - ado]] <- 0.995
  ad <- stats::rbinom(n, dp, pmin(pmax(stats::rbeta(n, p * 40, (1 - p) * 40), 0), 1))
  ad[geno == 4] <- 0
  list(ad = ad, dp = dp)
}

sim_inputs_v6 <- function(G, depth_cell, row_depth, ids) {
  nv <- nrow(G); nc <- ncol(G)
  AD <- DP <- matrix(0, nv, nc, dimnames = list(ids, NULL))
  for (v in seq_len(nv)) { r <- sim_reads_v6(G[v, ], row_depth[v] * depth_cell); AD[v, ] <- r$ad; DP[v, ] <- r$dp }
  callable <- DP >= 10
  ll <- replicate(3, matrix(0, nv, nc, dimnames = list(ids, NULL)), simplify = FALSE)
  cp <- ll
  for (v in seq_len(nv)) {
    i <- which(callable[v, ])
    l <- .clone_read_loglik(AD[v, i], DP[v, i], rep(2, length(i)), 0.07, 0.06, 1e-3, 0.2)
    k <- .clone_read_components(AD[v, i], DP[v, i], rep(2, length(i)), 1e-3, 0.2)
    for (g in 1:3) { ll[[g]][v, i] <- l[, g]; cp[[g]][v, i] <- k[, g] }
  }
  list(AD = AD, DP = DP, callable = callable, ll = ll,
       comps = list(g0 = cp[[1]], central = cp[[2]], g2 = cp[[3]],
                    drop_alt = rep(0.07, nv), drop_ref = rep(0.06, nv)))
}

test_that("allele-state labels: HOM is always LOH (CN LOH at two copies); deletion of WT is DEL", {
  expect_identical(.clone_variant_label(2, "CN1"), "LOH")
  expect_identical(.clone_variant_label(2, "CN2"), "CN LOH")
  expect_identical(.clone_variant_label(2, "uncertain"), "LOH")
  expect_identical(.clone_variant_label(2, "CN3P"), "LOH")
  expect_identical(.clone_variant_label(0, "CN1"), "DEL")
  expect_identical(.clone_variant_label(0, "CN2"), "WT")
  expect_identical(.clone_variant_label(1, "CN1"), "HET")
  expect_identical(.clone_variant_label(4, "CN2"), "HOMDEL")
  expect_identical(.clone_variant_label(3, "CN0"), "HOMDEL")
})

test_that("clone copy number uses the clone median with an interval, not a per-cell vote", {
  set.seed(11)
  expect_identical(.clone_cn_state_from_values(stats::rnorm(200, 1.1, 0.4))$state, "CN1")
  expect_identical(.clone_cn_state_from_values(stats::rnorm(200, 2.0, 0.5))$state, "CN2")
  expect_identical(.clone_cn_state_from_values(stats::rnorm(8, 1.0, 0.1))$state, "uncertain")
  expect_identical(.clone_cn_state_from_values(stats::rnorm(30, 1.5, 0.6))$state, "uncertain")
})

test_that("MIXED flags a merged mutant/WT clone but not dropout in a true HET clone", {
  set.seed(12)
  het <- sim_reads_v6(rep(1, 120), 60)
  expect_false(.clone_mixture_flag(het$ad, het$dp, rep(TRUE, 120), 1, 0.12, 0.12)$flag)
  mix <- sim_reads_v6(c(rep(2, 55), rep(0, 56)), 38)
  expect_true(.clone_mixture_flag(mix$ad, mix$dp, rep(TRUE, 111), 1, 0.12, 0.12)$flag)
})

test_that("shared amplicon dropout separates alleles that the composite likelihood merged", {
  set.seed(13)
  ids <- c("chr1:10:G/T", "chr16:11965430:A/C", "chr16:11965431:C/A", "chr16:11965431:C/T")
  unit <- c("trunk", "TNF", "TNF", "TNF")
  pop <- c(A = 150, B = 55, C = 55, D = 32)
  truth <- rep(names(pop), pop)
  gof <- list(A = c(2, 0, 2, 0), B = c(2, 0, 0, 2), C = c(2, 0, 0, 0), D = c(2, 2, 0, 0))
  G <- sapply(truth, function(p) gof[[p]])
  inp <- sim_inputs_v6(G, stats::rgamma(length(truth), 6, 6), c(60, 40, 40, 40), ids)
  z <- .clone_joint_fit(inp$ll, inp$callable, 8, 5, 0.8, 8, unit, components = inp$comps)
  cl <- function(p) as.integer(names(which.max(table(z$hard_cluster[z$confident & truth == p]))))
  expect_false(cl("B") == cl("C"))
  expect_equal(length(unique(c(cl("A"), cl("B"), cl("C"), cl("D")))), 4L)
})

test_that("cells with a lost locus become a HOMDEL clone instead of missing data", {
  set.seed(14)
  ids <- c("chr1:10:G/T", "chr16:11965431:C/A")
  unit <- c("trunk", "TNF")
  pop <- c(A = 150, E = 300)
  truth <- rep(names(pop), pop)
  G <- sapply(truth, function(p) if (p == "A") c(2, 2) else c(2, 4))
  dc <- stats::rgamma(length(truth), 6, 6)
  inp <- sim_inputs_v6(G, dc, c(60, 40), ids)
  rc <- stats::rgamma(100, 6, 6)
  dp_ref <- sapply(rc, function(s) stats::rnbinom(2, size = 3, mu = c(60, 40) * s))
  dt <- .clone_locus_depth_terms(inp$DP, dp_ref, dc, rc, unit)
  expect_identical(dt$units, "TNF")
  z <- .clone_joint_fit(inp$ll, inp$callable, 8, 5, 0.8, 8, unit, components = inp$comps,
    depth = dt[c("present", "lost", "informative", "enabled")])
  e_clone <- as.integer(names(which.max(table(z$hard_cluster[truth == "E"]))))
  expect_identical(z$genotype_keys[e_clone], "2|4")
  expect_gt(mean(z$confident[truth == "E"] & z$hard_cluster[truth == "E"] == e_clone), 0.9)
})

test_that("a high-depth blend of a clone with normal cells is flagged as doublets", {
  set.seed(15)
  ids <- c("chr1:10:G/T", "chr2:10:G/T", "chr3:10:G/T")
  pop <- c(A = 200, B = 80, F = 10)
  truth <- rep(names(pop), pop)
  gof <- list(A = c(2, 2, 0), B = c(2, 2, 2), F = c(1, 1, 0))
  G <- sapply(truth, function(p) gof[[p]])
  dc <- stats::rgamma(length(truth), 8, 8); dc[truth == "F"] <- dc[truth == "F"] * 1.7
  inp <- sim_inputs_v6(G, dc, c(60, 60, 60), ids)
  z <- .clone_joint_fit(inp$ll, inp$callable, 8, 5, 0.8, 8, c("u1", "u2", "u3"))
  d <- .clone_doublet_components(z, dc)
  expect_true(length(d$components) >= 1L)
  expect_gt(mean(truth[d$cells] == "F"), 0.8)
  # an ancestral HET population at ordinary depth is kept
  dc2 <- dc; dc2[truth == "F"] <- dc2[truth == "F"] / 1.7
  expect_length(.clone_doublet_components(z, dc2)$components, 0L)
})

test_that("passengers are genotyped per clone but never define clones", {
  set.seed(16)
  gp <- rbind(rep(1, 200), c(rep(1, 100), rep(0, 100)))
  ids <- c("chr1:1:A/T", "chr2:1:A/T")
  inp <- sim_inputs_v6(gp, rep(1, 200), c(80, 80), ids)
  expect_equal(.clone_joint_fit(inp$ll, inp$callable, 8, 5, 0.8, 8, c("u1", "u2"))$k, 2L)
  z <- .clone_joint_fit(inp$ll, inp$callable, 8, 5, 0.8, 8, c("u1", "u2"), fit_rows = c(TRUE, FALSE))
  expect_equal(z$k, 1L)
  expect_false(all(z$fit_rows))
})

test_that("end to end: HOM at one copy is LOH, HOM at two copies is CN LOH, WT at one copy is DEL", {
  skip_if_not(exists("infer_clones", mode = "function"))
  skip_if_not_installed("SingleCellExperiment")
  make_sce <- function(af, cn) {
    af <- matrix(af, 1); nc <- ncol(af)
    dn <- list("chr1:100:A/T", paste0("cell", seq_len(nc))); dimnames(af) <- dn
    m <- function(x) matrix(x, 1, nc, dimnames = dn)
    sce <- SingleCellExperiment::SingleCellExperiment(
      assays = list(VAF = af, DP = m(200), AD = round(af * 200), NGT = m(ifelse(af == 0, 0L, ifelse(af == 1, 2L, 1L))), GQ = m(99)),
      rowData = S4Vectors::DataFrame(variant_id = dn[[1]], CHROM = "chr1", POS = 100L, REF = "A", ALT = "T", Gene.refGene = "GENE1"),
      colData = S4Vectors::DataFrame(Sample = rep("S1", nc), cell_classification = rep("tumor", nc), row.names = dn[[2]]))
    SingleCellExperiment::altExp(sce, "CNV") <- SingleCellExperiment::SingleCellExperiment(
      assays = list(copy_number = matrix(cn, 1, nc, dimnames = list("seg", dn[[2]]))),
      rowData = S4Vectors::DataFrame(CHROM = "chr1", START = 1L, END = 100000L))
    S4Vectors::metadata(sce)$variant_type_matrix <- matrix("somatic", 1, 1, dimnames = list(dn[[1]], "S1"))
    sce
  }
  labels_for <- function(sce) {
    dest <- tempfile("clone-loh-"); dir.create(dest)
    on.exit(unlink(dest, recursive = TRUE), add = TRUE)
    infer_clones(sce, write_outputs = TRUE, write_plots = TRUE, out_dir = dest, verbose = FALSE)
    lab <- utils::read.csv(file.path(dest, "step6_clone_variant_labels_S1.csv"), check.names = FALSE)
    sort(unique(lab$final_label))
  }
  expect_identical(labels_for(make_sce(rep(1, 40), 1)), "LOH")
  expect_identical(labels_for(make_sce(rep(1, 40), 2)), "CN LOH")
  expect_identical(labels_for(make_sce(c(rep(1, 40), rep(0, 40)), 1)), c("DEL", "LOH"))
})
