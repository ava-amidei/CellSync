# Internal read likelihood shared by posterior calls and joint clone selection.
# drop_alt -> reference-only reads; drop_ref -> alternate-only reads.
.clone_read_loglik <- function(k, d, cn, drop_alt, drop_ref, error, rho, bias = 0.5,
                               amp_threshold = 2.6) {
  rho <- min(1 - 1e-6, max(1e-6, rho))
  bb <- function(p) {
    p <- pmin(1 - 1e-6, pmax(1e-6, p))
    a <- p * (1 - rho) / rho; b <- (1 - p) * (1 - rho) / rho
    lchoose(d, k) + lbeta(k + a, d - k + b) - lbeta(a, b)
  }
  lse <- function(x) { m <- apply(x, 1, max); m + log(rowSums(exp(x - m))) }
  g0 <- bb(error); g2 <- bb(1 - error)
  central <- bb(bias)
  amp <- which(is.finite(cn) & cn >= amp_threshold)
  if (length(amp)) {
    copies <- pmax(3L, round(cn[amp]))
    for (c in unique(copies)) {
      ii <- amp[copies == c]
      # Unknown allelic multiplicity is marginalized, not forced to 50%.
      ll <- vapply(seq_len(c - 1L), function(a) bb(a / c)[ii], numeric(length(ii)))
      dim(ll) <- c(length(ii), c - 1L)
      central[ii] <- lse(ll) - log(c - 1L)
    }
  }
  drop_alt <- pmin(0.49, pmax(1e-6, drop_alt))
  drop_ref <- pmin(0.49, pmax(1e-6, drop_ref))
  g1 <- lse(cbind(log1p(-drop_alt - drop_ref) + central,
                  log(drop_alt) + g0, log(drop_ref) + g2))
  cbind(G0 = g0, G1 = g1, G2 = g2)
}

# Read-likelihood components for one variant: pure-reference (g0), balanced
# heterozygous (central) and pure-alternate (g2) beta-binomial terms. These are
# the pieces .clone_read_loglik combines with per-variant dropout rates; the
# joint fit uses them directly so that dropout can be shared by all variants on
# one amplicon (one template molecule carries every position it covers).
.clone_read_components <- function(k, d, cn, error, rho, bias = 0.5, amp_threshold = 2.6) {
  rho <- min(1 - 1e-6, max(1e-6, rho))
  bb <- function(p) {
    p <- pmin(1 - 1e-6, pmax(1e-6, p))
    a <- p * (1 - rho) / rho; b <- (1 - p) * (1 - rho) / rho
    lchoose(d, k) + lbeta(k + a, d - k + b) - lbeta(a, b)
  }
  lse <- function(x) { m <- apply(x, 1, max); m + log(rowSums(exp(x - m))) }
  central <- bb(bias)
  amp <- which(is.finite(cn) & cn >= amp_threshold)
  if (length(amp)) {
    copies <- pmax(3L, round(cn[amp]))
    for (c in unique(copies)) {
      ii <- amp[copies == c]
      ll <- vapply(seq_len(c - 1L), function(a) bb(a / c)[ii], numeric(length(ii)))
      dim(ll) <- c(length(ii), c - 1L)
      central[ii] <- lse(ll) - log(c - 1L)
    }
  }
  cbind(g0 = bb(error), central = central, g2 = bb(1 - error))
}

# Deterministic soft mixture selection over clone genotypes.
#
# log_prob: three matrices (WT, HET, HOM) of per-variant read log likelihoods
#   with per-variant dropout already mixed into HET (as from .clone_read_loglik).
# observed: variants x cells, TRUE where the read observation is usable.
# unit: amplicon of each variant.
# components (optional): list(g0, central, g2) matrices from
#   .clone_read_components plus per-variant drop_alt and drop_ref. When given,
#   variants sharing an amplicon are scored jointly with ONE dropout event per
#   cell and amplicon, which is exact for shared templates. Without it, shared
#   amplicons fall back to the previous composite likelihood (total weight one).
# depth (optional): list(present, lost, informative, enabled) from
#   .clone_locus_depth_terms. Amplicons with enabled rows gain a HOMDEL state
#   (biallelic loss of the locus), scored from read depth versus reference cells.
# fit_rows: variants that define clones. The rest (for example passengers) are
#   genotyped per clone after the fit and never move cells between clones.
#
# Returned genotype codes are 0 WT, 1 HET, 2 HOM and 4 HOMDEL; 3 stays reserved
# for "missing" everywhere downstream. Values are read log likelihoods, NOT
# genotype posteriors, and no random-number state is used or changed.
.clone_joint_fit <- function(log_prob, observed, max_k = 8L, min_cells = 5L,
                             assignment_min = 0.8, split_penalty = 8,
                             unit = rownames(observed), fit_rows = NULL,
                             components = NULL, depth = NULL) {
  nv <- nrow(observed); nc <- ncol(observed)
  if (!nv || nc < min_cells) return(NULL)
  if (length(log_prob) != 3L) stop(".clone_joint_fit: log_prob must hold the WT, HET and HOM matrices")
  if (is.null(fit_rows)) fit_rows <- rep(TRUE, nv)
  fit_rows <- as.logical(fit_rows); fit_rows[is.na(fit_rows)] <- FALSE
  if (length(fit_rows) != nv) stop(".clone_joint_fit: fit_rows must have one value per variant")
  if (!any(fit_rows)) return(NULL)
  fit_idx <- which(fit_rows)
  variant_ids <- rownames(observed)
  if (is.null(variant_ids)) variant_ids <- as.character(seq_len(nv))
  if (is.null(unit)) unit <- as.character(seq_len(nv))
  unit <- as.character(unit)
  # Alternate alleles of one reference base cannot both be homozygous, nor can a
  # homozygous alternate coexist with another alternate at that base. Two
  # heterozygous alternates remain allowed. This constrains the genotype
  # likelihood rather than imputing missing observations as reference calls.
  locus_id <- sub("^([^:]+:[^:]+):.*$", "\\1", variant_ids)
  same_base <- Filter(function(ii) length(ii) > 1L, split(seq_len(nv), locus_id))
  clean <- function(x) { x[!is.finite(x)] <- 0; x }
  read_obs <- observed
  read_obs[is.na(read_obs)] <- FALSE
  lp_raw <- lapply(log_prob, function(x) { x <- clean(x); x[!read_obs] <- 0; x })
  use_depth <- !is.null(depth)
  if (use_depth) {
    enabled <- as.logical(depth$enabled); enabled[is.na(enabled)] <- FALSE
    d_present <- clean(depth$present); d_lost <- clean(depth$lost)
    d_inf <- as.logical(depth$informative) & matrix(enabled, nv, nc)
    d_present[!d_inf] <- 0; d_lost[!d_inf] <- 0
    observed <- observed | d_inf
  } else {
    enabled <- rep(FALSE, nv)
  }
  if (!is.null(components)) {
    comp <- lapply(components[c("g0", "central", "g2")], clean)
    drop_alt <- pmin(0.49, pmax(1e-6, as.numeric(components$drop_alt)))
    drop_ref <- pmin(0.49, pmax(1e-6, as.numeric(components$drop_ref)))
  }

  # ---- per-unit genotype tables ------------------------------------------
  # Each defining amplicon becomes one unit with an explicit table of allowed
  # genotype combinations over its variants and a per-cell log likelihood for
  # every combination.
  forbidden <- function(combo, rows) {
    for (ii in same_base) {
      jj <- match(intersect(ii, rows), rows)
      if (length(jj) < 2L) next
      s <- combo[jj]
      if (any(s == 3L) && sum(s > 1L) > 1L) return(TRUE)
    }
    FALSE
  }
  unit_tables <- list()
  for (u in unique(unit[fit_idx])) {
    rows <- fit_idx[unit[fit_idx] == u]
    chunks <- if (length(rows) <= 5L) list(rows) else as.list(rows)
    w <- if (length(rows) <= 5L) 1 else 1 / length(rows)
    exact <- !is.null(components) && length(rows) > 1L && length(rows) <= 5L
    for (rows_c in chunks) {
      n_r <- length(rows_c)
      combos <- as.matrix(expand.grid(rep(list(1:3), n_r)))
      dimnames(combos) <- NULL
      keep <- !vapply(seq_len(nrow(combos)), function(i) forbidden(combos[i, ], rows_c), logical(1))
      combos <- combos[keep, , drop = FALSE]
      ll <- matrix(0, nrow(combos), nc)
      if (exact) {
        da <- mean(drop_alt[rows_c]); dr <- mean(drop_ref[rows_c])
        if (da + dr >= 0.99) { s <- 0.99 / (da + dr); da <- da * s; dr <- dr * s }
        for (i in seq_len(nrow(combos))) {
          sa <- sb <- sc <- numeric(nc)
          for (j in seq_len(n_r)) {
            v <- rows_c[j]; s <- combos[i, j]; o <- read_obs[v, ]
            f <- if (s == 1L) comp$g0[v, ] else if (s == 2L) comp$central[v, ] else comp$g2[v, ]
            a <- if (s == 3L) comp$g2[v, ] else comp$g0[v, ]
            r <- if (s == 1L) comp$g0[v, ] else comp$g2[v, ]
            sa <- sa + ifelse(o, f, 0); sb <- sb + ifelse(o, a, 0); sc <- sc + ifelse(o, r, 0)
          }
          x1 <- log1p(-da - dr) + sa; x2 <- log(da) + sb; x3 <- log(dr) + sc
          m <- pmax(x1, x2, x3)
          ll[i, ] <- m + log(exp(x1 - m) + exp(x2 - m) + exp(x3 - m))
        }
      } else {
        wr <- if (length(rows) > 1L && n_r > 1L) 1 / n_r else 1
        for (i in seq_len(nrow(combos))) {
          for (j in seq_len(n_r)) ll[i, ] <- ll[i, ] + wr * lp_raw[[combos[i, j]]][rows_c[j], ]
        }
      }
      if (use_depth && any(enabled[rows_c])) {
        er <- rows_c[enabled[rows_c]]
        present_u <- colMeans(d_present[er, , drop = FALSE])
        lost_u <- colMeans(d_lost[er, , drop = FALSE])
        ll <- sweep(ll, 2, present_u, "+")
        combos <- rbind(combos, rep(4L, n_r))
        ll <- rbind(ll, lost_u)
      }
      unit_tables[[length(unit_tables) + 1L]] <- list(rows = rows_c, combos = combos, ll = ll,
        w = if (exact || n_r == 1L) w else 1, unit = u)
    }
  }
  n_units <- length(unit_tables)

  fit <- function(resp) {
    k <- ncol(resp); previous <- -Inf
    pick <- matrix(1L, k, n_units)
    for (iteration in seq_len(100L)) {
      for (a in seq_len(k)) for (t in seq_len(n_units)) {
        sc <- as.numeric(unit_tables[[t]]$ll %*% resp[, a])
        pick[a, t] <- which.max(sc)
      }
      mixing <- pmax(colMeans(resp), 1e-8); mixing <- mixing / sum(mixing)
      joint <- matrix(log(mixing), nc, k, byrow = TRUE)
      for (a in seq_len(k)) for (t in seq_len(n_units)) {
        joint[, a] <- joint[, a] + unit_tables[[t]]$w * unit_tables[[t]]$ll[pick[a, t], ]
      }
      mx <- apply(joint, 1, max); ex <- exp(joint - mx)
      denom <- rowSums(ex); resp <- ex / denom
      ll <- sum(mx + log(denom))
      if (is.finite(previous) && abs(ll - previous) < 1e-6) break
      previous <- ll
    }
    hard <- max.col(resp, ties.method = "first"); conf <- apply(resp, 1, max)
    sizes <- tabulate(hard[conf >= assignment_min], nbins = k)
    state <- matrix(1L, k, nv)
    for (t in seq_len(n_units)) state[, unit_tables[[t]]$rows] <- unit_tables[[t]]$combos[pick[, t], , drop = FALSE]
    fit_keys <- apply(state[, fit_idx, drop = FALSE], 1, paste, collapse = "|")
    if (any(sizes < min_cells) || anyDuplicated(fit_keys)) return(NULL)
    bic <- -2 * ll + ((k - 1) + k * length(unique(unit[fit_idx]))) * log(nc)
    list(k = k, state = state, responsibility = resp,
      hard_cluster = hard, hard_confidence = conf, confident = conf >= assignment_min,
      cluster_sizes = sizes, log_likelihood = ll, bic = bic,
      score = bic + 2 * split_penalty * (k - 1),
      entropy = -sum(resp * log(pmax(resp, 1e-12))))
  }

  # Dosage only initializes the read-level fit.
  mx <- Reduce(pmax, lp_raw)
  pr <- lapply(lp_raw, function(x) exp(x - mx))
  dosage <- (pr[[2]] + 2 * pr[[3]]) / Reduce(`+`, pr)
  if (use_depth) dosage[d_inf & d_lost > d_present + 2] <- -2
  dosage[!observed] <- NA_real_
  # A well-supported alternate-only observation at the same base can provide
  # a starting contrast for an unmeasured alternate. This affects starts only;
  # missing observations still contribute zero to the fitted likelihood.
  for (ii in same_base) for (v in ii) {
    other <- setdiff(ii, v)
    other_hom <- vapply(other, function(j) read_obs[j, ] &
      log_prob[[3]][j, ] > pmax(log_prob[[1]][j, ], log_prob[[2]][j, ]), logical(nc))
    dim(other_hom) <- c(nc, length(other))
    dosage[v, !read_obs[v, ] & rowSums(other_hom) > 0L] <- 0
  }
  for (v in seq_len(nv)) {
    x <- dosage[v, ]; dosage[v, !is.finite(x)] <- if (any(is.finite(x))) median(x, na.rm = TRUE) else 1
  }
  weights <- 1 / as.numeric(table(unit)[unit])
  features <- t(dosage[fit_idx, , drop = FALSE] * sqrt(weights[fit_idx]))
  # Cell-level evidence used to seed locus-guided splits.
  locus_flags <- lapply(fit_idx, function(v) {
    l1 <- lp_raw[[1]][v, ]; l2 <- lp_raw[[2]][v, ]; l3 <- lp_raw[[3]][v, ]
    out <- list(mut = pmax(l2, l3) > l1, hom = l3 > pmax(l1, l2))
    out <- lapply(out, function(f) { f[!read_obs[v, ]] <- NA; f })
    if (use_depth && enabled[v]) {
      f <- d_lost[v, ] > d_present[v, ]; f[!d_inf[v, ]] <- NA
      out$lost <- f
    }
    out
  })
  guided_starts <- function(prev) {
    starts <- list()
    if (is.null(prev)) return(starts)
    seen <- character(0)
    for (a in seq_len(prev$k)) {
      w <- prev$responsibility[, a]
      member <- prev$hard_cluster == a & prev$confident
      for (j in seq_along(fit_idx)) for (flag in locus_flags[[j]]) {
        f <- flag[member]; f <- f[!is.na(f)]
        # Split only where this component genuinely disagrees at this locus.
        n_yes <- sum(f); n_no <- length(f) - n_yes
        if (min(n_yes, n_no) < max(min_cells, 0.05 * length(f))) next
        sig <- paste(a, paste(which(flag & member), collapse = ","))
        if (sig %in% seen) next
        seen <- c(seen, sig)
        split_w <- ifelse(is.na(flag), 0.5, as.numeric(flag)) * w
        r <- prev$responsibility
        r[, a] <- w - split_w
        r <- cbind(r, split_w)
        if (sum(split_w) >= min_cells && sum(r[, a]) >= min_cells) starts[[length(starts) + 1L]] <- fit(r)
      }
    }
    starts
  }

  best <- list(fit(matrix(1, nc, 1)))
  prev <- best[[1]]
  max_k <- min(max_k, floor(nc / min_cells), nrow(unique(round(features, 5))))
  if (max_k > 1L) for (k in 2:max_k) {
    starts <- list()
    for (first in unique(c(1L, which.max(rowSums(features)), which.min(rowSums(features))))) {
      centers <- first
      while (length(centers) < k) {
        distances <- vapply(centers, function(i) rowSums(sweep(features, 2, features[i, ], "-")^2), numeric(nc))
        dim(distances) <- c(nc, length(centers))
        centers <- c(centers, which.max(apply(distances, 1, min)))
      }
      km <- tryCatch(stats::kmeans(features, features[centers, , drop = FALSE], iter.max = 100), error = function(e) NULL)
      if (!is.null(km)) {
        r <- matrix(0, nc, k); r[cbind(seq_len(nc), km$cluster)] <- 1
        starts[[length(starts) + 1L]] <- fit(r)
      }
    }
    # Whole-matrix k-means can mix reciprocal mutant populations when a shared
    # background dominates its distances. Every component of the best fit with
    # one fewer component is also split at each locus where its own cells
    # disagree (mutant or not, homozygous or not, locus lost or present). These
    # are starts only: the read fit, minimum support and BIC still decide.
    if (!is.null(prev) && prev$k == k - 1L) starts <- c(starts, guided_starts(prev))
    starts <- Filter(Negate(is.null), starts)
    if (length(starts)) {
      prev <- starts[[which.min(vapply(starts, `[[`, numeric(1), "score"))]]
      best[[length(best) + 1L]] <- prev
    } else {
      prev <- NULL
    }
  }
  best <- Filter(Negate(is.null), best)
  if (!length(best)) return(NULL)
  selected <- best[[which.min(vapply(best, `[[`, numeric(1), "score"))]]
  # Refit every possible pair merge jointly over ALL loci; repeat after a merge.
  merge_audit <- data.frame(k_before = integer(), group_a = integer(), group_b = integer(), score = numeric())
  repeat {
    if (selected$k < 2L) break
    merged <- list()
    for (a in seq_len(selected$k - 1L)) for (b in (a + 1L):selected$k) {
      r <- selected$responsibility; r[, a] <- r[, a] + r[, b]
      z <- fit(r[, -b, drop = FALSE])
      if (!is.null(z)) {
        merged[[length(merged) + 1L]] <- z
        merge_audit <- rbind(merge_audit, data.frame(k_before = selected$k, group_a = a, group_b = b, score = z$score))
      }
    }
    if (!length(merged)) break
    z <- merged[[which.min(vapply(merged, `[[`, numeric(1), "score"))]]
    if (z$score >= selected$score) break
    best[[length(best) + 1L]] <- z; selected <- z
  }
  # Genotype non-defining variants per component, one variant at a time, with
  # the fitted memberships held fixed.
  if (!all(fit_rows)) {
    for (v in which(!fit_rows)) {
      lv <- rbind(lp_raw[[1]][v, ], lp_raw[[2]][v, ], lp_raw[[3]][v, ])
      states <- 1:3
      if (use_depth && enabled[v]) {
        lv <- sweep(lv, 2, d_present[v, ], "+")
        lv <- rbind(lv, d_lost[v, ]); states <- c(states, 4L)
      }
      for (a in seq_len(selected$k)) {
        selected$state[a, v] <- states[which.max(as.numeric(lv %*% selected$responsibility[, a]))]
      }
    }
  }
  selected$genotype <- matrix(c(0L, 1L, 2L, 4L)[selected$state], nrow = selected$k)
  selected$genotype_keys <- apply(selected$genotype, 1, paste, collapse = "|")
  selected$fit_table <- do.call(rbind, lapply(best, function(z) data.frame(
    k = z$k, log_likelihood = z$log_likelihood, bic = z$bic, score = z$score)))
  selected$merge_audit <- merge_audit
  selected$multiallelic_loci <- same_base
  selected$fit_rows <- fit_rows
  selected$shared_dropout <- !is.null(components)
  selected$homdel_units <- unique(unit[enabled & fit_rows])
  selected
}

# ---- Locus depth model (biallelic locus loss) --------------------------------
# Reads at a locus scale with the cell's total library depth. Reference cells
# (two copies) give each variant row's expected depth per unit of library size,
# its negative-binomial size and an amplicon dropout (zero-inflation) rate.
# A tumour cell can then be scored as "locus present" (any of 1-4 copies) or
# "locus lost" (only ambient reads), instead of treating zero reads as missing.
.clone_depth_params <- function(dp_ref, sf_ref, min_expected = 8, min_cells = 20L) {
  dp_ref <- as.matrix(dp_ref)
  sf_ref <- as.numeric(sf_ref)
  ok_sf <- is.finite(sf_ref) & sf_ref > 0
  nr <- nrow(dp_ref)
  out <- data.frame(m = rep(NA_real_, nr), size = NA_real_, pi0 = NA_real_, n_ref = 0L)
  if (!any(ok_sf)) return(out)
  for (i in seq_len(nr)) {
    x <- as.numeric(dp_ref[i, ok_sf]); s <- sf_ref[ok_sf]
    good <- is.finite(x)
    if (sum(good) < min_cells) next
    m <- stats::median(x[good] / s[good])
    if (!is.finite(m) || m <= 0) next
    mu <- m * s
    inf <- good & mu >= min_expected
    if (sum(inf) < min_cells) next
    xi <- x[inf]; mui <- mu[inf]
    nz <- xi > 0
    size <- 50
    if (sum(nz) >= 5) {
      r <- xi[nz] / mui[nz]
      excess <- stats::var(r) - mean(1 / mui[nz])
      size <- 1 / max(excess, 0.02)
    }
    size <- min(max(size, 0.5), 50)
    nb0 <- mean(stats::dnbinom(0, size = size, mu = mui))
    pi0 <- (mean(xi == 0) - nb0) / max(1 - nb0, 1e-6)
    out$m[i] <- m
    out$size[i] <- size
    out$pi0[i] <- min(max(pi0, 0.001), 0.5)
    out$n_ref[i] <- sum(inf)
  }
  out
}

# Log likelihood of observed depth d under "present" (1-4 copies, equally
# weighted) and "lost" (eps x the two-copy mean: ambient or index-hopping reads).
.clone_depth_loglik <- function(d, mu, size, pi0, eps = 0.02, copies = 1:4) {
  d <- as.numeric(d); mu <- as.numeric(mu)
  zi <- function(mean) {
    p <- (1 - pi0) * stats::dnbinom(d, size = size, mu = pmax(mean, 1e-8))
    p[d == 0] <- p[d == 0] + pi0
    log(pmax(p, 1e-300))
  }
  per_copy <- vapply(copies, function(cc) zi(mu * cc / 2), numeric(length(d)))
  dim(per_copy) <- c(length(d), length(copies))
  m <- apply(per_copy, 1, max)
  present <- m + log(rowMeans(exp(per_copy - m)))
  cbind(present = present, lost = zi(mu * eps))
}

# Depth-based terms for the joint fit. Returns, per analysis row and tumour
# cell, the "present" and "lost" log likelihoods, which cells carry depth
# information, and which amplicon units show tumour-specific locus loss.
# Only those units receive the HOMDEL state; elsewhere it is disallowed.
.clone_locus_depth_terms <- function(dp_rows_tumor, dp_rows_ref, sf_tumor, sf_ref,
                                     unit, min_expected = 8, min_frac = 0.10,
                                     min_cells = 20L, eps = 0.02) {
  dp_rows_tumor <- as.matrix(dp_rows_tumor); dp_rows_ref <- as.matrix(dp_rows_ref)
  nv <- nrow(dp_rows_tumor); nc <- ncol(dp_rows_tumor)
  par <- .clone_depth_params(dp_rows_ref, sf_ref, min_expected = min_expected, min_cells = min_cells)
  present <- matrix(0, nv, nc, dimnames = dimnames(dp_rows_tumor))
  lost <- matrix(-1e4, nv, nc, dimnames = dimnames(dp_rows_tumor))
  informative <- matrix(FALSE, nv, nc, dimnames = dimnames(dp_rows_tumor))
  row_audit <- data.frame(row = seq_len(nv), unit = as.character(unit), m = par$m,
    size = par$size, pi0 = par$pi0, tumour_zero_frac = NA_real_, reference_zero_frac = NA_real_,
    n_tumour_informative = 0L, loss_detected = FALSE, stringsAsFactors = FALSE)
  sf_tumor <- as.numeric(sf_tumor); sf_ref <- as.numeric(sf_ref)
  for (i in seq_len(nv)) {
    if (!is.finite(par$m[i])) next
    mu_t <- par$m[i] * sf_tumor
    mu_r <- par$m[i] * sf_ref
    d_t <- as.numeric(dp_rows_tumor[i, ]); d_t[!is.finite(d_t)] <- NA_real_
    d_r <- as.numeric(dp_rows_ref[i, ])
    inf_t <- is.finite(mu_t) & mu_t >= min_expected & is.finite(d_t)
    inf_r <- is.finite(mu_r) & mu_r >= min_expected & is.finite(d_r)
    row_audit$n_tumour_informative[i] <- sum(inf_t)
    if (sum(inf_t) < min_cells || sum(inf_r) < min_cells) next
    f_t <- mean(d_t[inf_t] == 0); f_r <- mean(d_r[inf_r] == 0)
    row_audit$tumour_zero_frac[i] <- f_t
    row_audit$reference_zero_frac[i] <- f_r
    row_audit$loss_detected[i] <- f_t >= min_frac && f_t >= 2 * f_r + 0.05
    ll <- .clone_depth_loglik(d_t[inf_t], mu_t[inf_t], par$size[i], par$pi0[i], eps = eps)
    present[i, inf_t] <- ll[, "present"]
    lost[i, inf_t] <- ll[, "lost"]
    informative[i, inf_t] <- TRUE
  }
  loss_units <- unique(row_audit$unit[row_audit$loss_detected])
  enabled <- as.character(unit) %in% loss_units
  # Units without tumour-specific loss keep the three-state model exactly.
  present[!enabled, ] <- 0
  informative[!enabled, ] <- FALSE
  lost[!enabled, ] <- -1e4
  row_audit$homdel_enabled <- enabled
  list(present = present, lost = lost, informative = informative,
       units = loss_units, enabled = enabled, audit = row_audit)
}

# ---- Doublet components -------------------------------------------------------
# A fitted component is flagged as a doublet population when (i) its cells carry
# clearly more total reads than the assigned tumour cells overall, (ii) it is a
# minority population, and (iii) every defining genotype is what a 50:50 mix of
# one larger component with either a normal cell (all WT) or another component
# would produce, while differing from both parents somewhere. A pre-LOH
# ancestor (HET where descendants are HOM) has ordinary depth and is kept.
.clone_genotype_blend_ok <- function(gc, ga, gb) {
  ok <- is.finite(gc) & is.finite(ga) & is.finite(gb)
  if (!any(ok)) return(FALSE)
  gc <- gc[ok]; ga <- ga[ok]; gb <- gb[ok]
  lo <- pmin(ga, gb); hi <- pmax(ga, gb)
  allowed <- ifelse(lo == hi, gc == lo,
             ifelse(lo == 0 & hi == 1, gc %in% c(0, 1),
             ifelse(lo == 0 & hi == 2, gc == 1,
             ifelse(lo == 1 & hi == 2, gc %in% c(1, 2), FALSE))))
  all(allowed) && any(gc != ga) && any(gc != gb)
}

.clone_doublet_components <- function(z, depth, depth_ratio_min = 1.3, max_frac = 0.15) {
  empty <- list(components = integer(), cells = integer(), audit = data.frame())
  if (is.null(z) || z$k < 2L) return(empty)
  depth <- as.numeric(depth)
  conf <- z$confident; hard <- z$hard_cluster
  if (!any(conf)) return(empty)
  med_all <- stats::median(depth[conf], na.rm = TRUE)
  if (!is.finite(med_all) || med_all <= 0) return(empty)
  rows <- if (!is.null(z$fit_rows)) which(z$fit_rows) else seq_len(ncol(z$genotype))
  G <- z$genotype[, rows, drop = FALSE]
  G[!(G %in% 0:2)] <- NA
  n_conf <- sum(conf)
  sizes <- tabulate(hard[conf], nbins = z$k)
  audit <- list(); flagged <- integer()
  for (cc in seq_len(z$k)) {
    cells_c <- which(conf & hard == cc)
    if (!length(cells_c)) next
    ratio <- stats::median(depth[cells_c], na.rm = TRUE) / med_all
    frac <- length(cells_c) / n_conf
    parents <- NA_character_
    if (is.finite(ratio) && ratio >= depth_ratio_min && frac <= max_frac) {
      for (a in setdiff(seq_len(z$k), cc)) {
        if (sizes[a] <= sizes[cc]) next
        for (b in c(0L, setdiff(seq_len(z$k), c(cc, a)))) {
          gb <- if (b == 0L) rep(0, ncol(G)) else G[b, ]
          if (.clone_genotype_blend_ok(G[cc, ], G[a, ], gb)) {
            parents <- paste0(a, "+", if (b == 0L) "normal" else b)
            break
          }
        }
        if (!is.na(parents)) break
      }
    }
    is_doublet <- !is.na(parents)
    if (is_doublet) flagged <- c(flagged, cc)
    audit[[length(audit) + 1L]] <- data.frame(component = cc, n_cells = length(cells_c),
      fraction = frac, depth_ratio = ratio, blend_of = parents, doublet = is_doublet,
      stringsAsFactors = FALSE)
  }
  list(components = flagged, cells = which(conf & hard %in% flagged),
       audit = if (length(audit)) do.call(rbind, audit) else data.frame())
}

# ---- Mixed populations inside one clone ---------------------------------------
# A clone has one genotype per locus. When its cells are bimodal at a locus
# beyond what allele dropout explains, the clone is a merge of two populations
# and its single genotype misdescribes both. Reported as MIXED.
.clone_mixture_flag <- function(ad, dp, callable, g, drop_alt_high = 0.1, drop_ref_high = 0.1,
                                min_cells = 10L, min_frac = 0.15, min_support = 5L,
                                alpha = 1e-3, error_rate = 0.02) {
  res <- list(flag = FALSE, kind = "", n = 0L, frac_ref_only = NA_real_,
              frac_mutant = NA_real_, frac_alt_only = NA_real_)
  g <- suppressWarnings(as.integer(g))
  ad <- as.numeric(ad); dp <- as.numeric(dp)
  ok <- as.logical(callable) & is.finite(ad) & is.finite(dp) & dp > 0
  ok[is.na(ok)] <- FALSE
  n <- sum(ok)
  res$n <- n
  if (n < min_cells || !length(g) || is.na(g) || !(g %in% 0:2)) return(res)
  vaf <- ad[ok] / dp[ok]
  n_ref <- sum(vaf <= 0.05); n_mut <- sum(vaf >= 0.2)
  n_alt <- sum(vaf >= 0.95); n_het <- sum(vaf > 0.2 & vaf < 0.8)
  res$frac_ref_only <- n_ref / n; res$frac_mutant <- n_mut / n; res$frac_alt_only <- n_alt / n
  excess <- function(x, p) x >= min_support && x / n >= min_frac &&
    stats::pbinom(x - 1, n, min(max(p, error_rate), 0.99), lower.tail = FALSE) < alpha
  if (g == 0L && excess(n_mut, error_rate)) {
    res$flag <- TRUE; res$kind <- "mutant cells inside a WT clone"
  } else if (g == 1L && excess(n_ref, drop_alt_high) && n_mut >= min_support) {
    res$flag <- TRUE; res$kind <- "WT cells inside a mutant clone"
  } else if (g == 1L && excess(n_alt, drop_ref_high) && n_het >= min_support) {
    res$flag <- TRUE; res$kind <- "HOM and HET cells merged"
  } else if (g == 2L && excess(n_ref, error_rate)) {
    res$flag <- TRUE; res$kind <- "WT cells inside a mutant clone"
  } else if (g == 2L && excess(n_het, error_rate)) {
    res$flag <- TRUE; res$kind <- "HOM and HET cells merged"
  }
  res
}

# ---- Clone-level copy number and allele-state labels -----------------------
# Per-cell amplicon copy number is noisy, so the clone state comes from the
# clone median, accepted only when a distribution-free 95% interval for that
# median falls inside a single state.
.clone_cn_state_from_values <- function(vals, min_cells = 10L, breaks = c(0.5, 1.5, 2.6)) {
  vals <- as.numeric(vals); vals <- vals[is.finite(vals)]
  n <- length(vals)
  out <- list(state = "uncertain", conf = NA_real_, n_obs = n, median = NA_real_)
  if (n < min_cells) return(out)
  s <- sort(vals)
  med <- stats::median(s)
  lo_i <- max(1L, as.integer(stats::qbinom(0.025, n, 0.5)))
  hi_i <- min(n, n - lo_i + 1L)
  to_state <- function(x) as.character(cut(x, c(-Inf, breaks, Inf), right = FALSE,
    labels = c("CN0", "CN1", "CN2", "CN3P")))
  s_med <- to_state(med)
  out$median <- med
  out$conf <- mean(to_state(vals) == s_med)
  out$state <- if (identical(to_state(s[lo_i]), to_state(s[hi_i]))) s_med else "uncertain"
  out
}

# Allele state of one variant in one clone, from its genotype code
# (0 WT, 1 HET, 2 HOM, 3 missing, 4 locus lost) and clone copy number.
#   HOM with two copies (resolved)  -> CN LOH  (copy-neutral: mutant allele duplicated)
#   HOM otherwise (one copy, unresolved, gain)
#                                   -> LOH     (mutant kept, reference allele lost). A clone
#                                      cannot be homozygous for a somatic mutation without
#                                      losing the reference allele, so HOM is always LOH.
#   WT with one copy            -> DEL     (deletion without the mutation; not LOH)
#   no locus left               -> HOMDEL
.clone_variant_label <- function(g, cn_state = "uncertain") {
  g <- suppressWarnings(as.integer(g))
  if (!length(g) || is.na(g)) g <- 3L
  cn_state <- as.character(cn_state)
  if (!length(cn_state) || is.na(cn_state)) cn_state <- "uncertain"
  if (g == 4L) return("HOMDEL")
  if (g == 2L) return(if (cn_state == "CN2") "CN LOH" else "LOH")
  if (cn_state == "CN0") return(if (g == 1L) "HET" else "HOMDEL")
  if (g == 0L) return(if (cn_state == "CN1") "DEL" else "WT")
  if (g == 1L) return("HET")
  "MISSING"
}

#' @title Infer clones using a simple clustering heuristic
#'
#' @description
#'
#' Cluster tumor cells based on presence/absence of variants and return clone assignments.
#'
#' @param sce SingleCellExperiment; must contain assays `VAF` and `DP` and colData
#'   columns for sample and class labels.
#' @param sample_col character vector; candidate colData column names for samples.
#' @param class_col character vector; candidate colData column names for cell class.
#' @param tumor_label character(1); label identifying tumor cells.
#' @param vaf_assay character vector; candidate assay names for VAF.
#' @param dp_assay character vector; candidate assay names for DP.
#' @param vaf_gate numeric(1); minimum VAF to call presence.
#' @param dp_gate numeric(1); minimum DP to call presence.
#' @param min_variant_prevalence numeric(1); minimum fraction of tumor cells with a variant.
#' @param max_k integer(1); maximum number of clusters to cut.
#' @param genotype_majority numeric(1); fraction threshold for clone genotype calls.
#' @param min_clone_frac numeric(1); minimum clone fraction to keep.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `sce` (updated with `colData$clone_id`) and `clone_info` list
#'   containing `cell2clone`, `clone_fractions`, `clone_genotypes`, and `clone_summary`.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   vaf <- matrix(c(0.2, 0.2, 0, 0), nrow = 1)
#'   dp <- matrix(10, nrow = 1, ncol = 4)
#'   coldata <- S4Vectors::DataFrame(
#'     sample = rep("S1", 4),
#'     cell_classification = c("tumor", "tumor", "reference", "reference")
#'   )
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
#'                                                     colData = coldata)
#'   infer_clones_simple(sce, vaf_gate = 0.1, dp_gate = 1, min_variant_prevalence = 0)
#' }
#' @export
infer_clones_simple <- function(
  sce,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = c("cell_classification", "final_label", "cell_classification2"),
  tumor_label = "tumor",
  vaf_assay = c("VAF", "vaf"),
  dp_assay  = c("DP", "dp"),
  vaf_gate = 0.05,
  dp_gate  = 5,
  min_variant_prevalence = 0.02,
  max_k = 8,
  genotype_majority = 0.9,
  min_clone_frac = 0.02,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "dplyr"), attach = TRUE)
  .validate_sce(sce, "infer_clones_simple")
  .validate_character_vec(sample_col, "sample_col")
  .validate_character_vec(class_col, "class_col")
  .validate_character_scalar(tumor_label, "tumor_label")
  .validate_character_vec(vaf_assay, "vaf_assay")
  .validate_character_vec(dp_assay, "dp_assay")
  .validate_numeric_scalar(vaf_gate, "vaf_gate", min = 0)
  .validate_numeric_scalar(dp_gate, "dp_gate", min = 0)
  .validate_numeric_scalar(min_variant_prevalence, "min_variant_prevalence", min = 0, max = 1)
  .validate_integer_scalar(max_k, "max_k", min = 2)
  .validate_numeric_scalar(genotype_majority, "genotype_majority", min = 0, max = 1)
  .validate_numeric_scalar(min_clone_frac, "min_clone_frac", min = 0, max = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Inferring clones (simple mode)...")

  sample_col <- .resolve_colname(SummarizedExperiment::colData(sce), sample_col)
  class_col  <- .resolve_colname(SummarizedExperiment::colData(sce), class_col)
  vaf_name   <- .resolve_assay_name(sce, vaf_assay)
  dp_name    <- .resolve_assay_name(sce, dp_assay)

  class_vec <- tolower(as.character(SummarizedExperiment::colData(sce)[[class_col]]))
  tumor_idx <- which(class_vec == tumor_label)
  if (!length(tumor_idx)) {
    warning("No tumor cells found for clone inference.", call. = FALSE)
    .vmsg(verbose, "No tumor cells found; returning input SCE.")
    return(list(sce = sce, clone_info = NULL))
  }

  vaf <- SummarizedExperiment::assay(sce, vaf_name)[, tumor_idx, drop = FALSE]
  dp  <- SummarizedExperiment::assay(sce, dp_name)[,  tumor_idx, drop = FALSE]
  present <- (vaf >= vaf_gate) & (dp >= dp_gate)
  present[is.na(present)] <- FALSE

  # filter variants by prevalence
  prev <- Matrix::rowMeans(as(present, "dgCMatrix"), na.rm = TRUE)
  keep_rows <- which(prev >= min_variant_prevalence)
  if (!length(keep_rows)) {
    warning("No variants passed prevalence filter for clone inference.", call. = FALSE)
    return(list(sce = sce, clone_info = NULL))
  }
  X <- as.matrix(present[keep_rows, , drop = FALSE])

  if (ncol(X) < 3) {
    warning("Too few tumor cells to cluster into clones.", call. = FALSE)
    return(list(sce = sce, clone_info = NULL))
  }

  d  <- stats::dist(t(X), method = "binary")
  hc <- stats::hclust(d, method = "average")

  k <- min(max_k, max(2, round(ncol(X) / 100)))
  cl <- stats::cutree(hc, k = k)
  cl <- factor(cl)

  G <- sapply(levels(cl), function(cid) {
    cells <- which(cl == cid)
    Matrix::rowMeans(as(X[, cells, drop = FALSE], "dgCMatrix"), na.rm = TRUE) >= genotype_majority
  })
  colnames(G) <- paste0("C", seq_len(ncol(G)))
  rownames(G) <- rownames(X)

  tumor_samples <- as.character(SummarizedExperiment::colData(sce)[[sample_col]][tumor_idx])
  frac <- data.frame(sample = tumor_samples, clone = paste0("C", as.integer(cl))) |>
    dplyr::count(sample, clone, name = "n") |>
    dplyr::group_by(sample) |>
    dplyr::mutate(frac = n / sum(n)) |>
    dplyr::ungroup()

  clones <- sort(unique(frac$clone))
  samples_order <- unique(tumor_samples)
  frac_mat <- matrix(0, nrow = length(clones), ncol = length(samples_order),
              dimnames = list(clones, samples_order))
  for (s in samples_order) {
    tmp <- frac |> dplyr::filter(sample == s)
    frac_mat[tmp$clone, s] <- tmp$frac
  }

  tiny <- which(rowMeans(frac_mat) < min_clone_frac)
  if (length(tiny)) {
    keep <- setdiff(seq_len(nrow(frac_mat)), tiny)
    frac_mat <- frac_mat[keep, , drop = FALSE]
    G <- G[, keep, drop = FALSE]
    colnames(G) <- rownames(frac_mat) <- paste0("C", seq_len(nrow(frac_mat)))
  }

  cell2clone <- setNames(rep("Unassigned", ncol(sce)), colnames(sce))
  cell2clone[colnames(sce)[tumor_idx]] <- paste0("C", as.integer(cl))
  SummarizedExperiment::colData(sce)$clone_id <- cell2clone[colnames(sce)]

  clone_summary <- data.frame(
    clone_id = rownames(frac_mat),
    n_cells = as.integer(table(cell2clone[cell2clone != "Unassigned"])[rownames(frac_mat)]),
    stringsAsFactors = FALSE
  )

  .vmsg(verbose, "Clone inference complete.")
  list(
    sce = sce,
    clone_info = list(
      cell2clone = cell2clone,
      clone_fractions = frac_mat,
      clone_genotypes = G,
      clone_summary = clone_summary
    )
  )
}

#' @title Infer clones with ADO-aware or simple method
#'
#' @description
#'
#' Perform clone inference using an allelic-dropout (ADO) model or a simple
#' clustering heuristic.
#'
#' @param sce SingleCellExperiment; for ADO method must include assays `VAF`, `DP`,
#'   and optionally `NGT`/`GQ`, plus a CNV altExp with `copy_number` and rowData
#'   CHROM/START/END columns. For simple method, only `VAF`/`DP` are required.
#' @param method character(1); `"ado"` or `"simple"`.
#' @param sample_col character vector; candidate colData column names for samples.
#' @param class_col character vector; candidate colData column names for cell class.
#' @param tumor_label character(1); label identifying tumor cells.
#' @param reference_label character(1); label identifying reference cells.
#' @param somatic_df data.frame or NULL; somatic variant list (optional).
#' @param somatic_path character(1) or NULL; CSV path for somatic variants.
#' @param somatic_sample_col character vector; candidate column names for sample IDs.
#' @param somatic_category_col character vector; candidate column names for category.
#' @param somatic_category_value character(1); primary category value to keep.
#'   When set to `"SOMATIC"` (default), LOH categories are also retained.
#' @param vaf_assay character vector; candidate assay names for VAF.
#' @param dp_assay character vector; candidate assay names for DP.
#' @param ngt_assay character vector; candidate assay names for NGT.
#' @param gq_assay character vector; candidate assay names for genotype quality.
#' @param cnv_altExp character vector; candidate altExp names for CNV.
#' @param cnv_assay character vector; candidate CNV assay names (copy number).
#' @param cnv_chr_col character vector; CNV rowData chromosome column candidates.
#' @param cnv_start_col character vector; CNV rowData start column candidates.
#' @param cnv_end_col character vector; CNV rowData end column candidates.
#' @param d_min integer(1); minimum per-cell depth for a callable genotype.
#' @param gq_min numeric(1); minimum genotype quality when a GQ assay is available.
#' @param analysis_median_dp_min numeric(1); minimum median callable depth for an
#'   analysis variant.
#' @param analysis_callable_min numeric(1); minimum callable tumor-cell fraction
#'   for an analysis variant.
#' @param calibration_callable_min numeric(1); minimum callable reference-cell
#'   fraction for an ADO calibration variant.
#' @param calibration_alt_present_min numeric(1); minimum fraction of callable
#'   reference cells with AF above the low-extreme cutoff.
#' @param calibration_het_min numeric(1); minimum heterozygous fraction among
#'   callable reference cells for an ADO calibration variant.
#' @param min_calibration_variants integer(1); minimum number of qualifying
#'   germline heterozygous variants required for empirical ADO calibration.
#' @param include_vus logical(1); whether variants labeled VUS/likely CHIP may
#'   define clones. Defaults to FALSE; such variants are also excluded from ADO
#'   calibration even when they are not used for clone definition.
#' @param baseline_clone logical(1); return a single explicitly unresolved null
#'   clone when tumor cells exist but no supported subdivision can be inferred.
#' @param anchor_free logical(1); allow likelihood-based inference of clone
#'   genotype anchors when all eligible tumor-cell genotypes are partial.
#' @param anchor_free_assignment_min numeric(1); minimum posterior mixture
#'   responsibility for assigning a cell to an anchor-free clone.
#' @param cn_fallback logical(1); when no somatic/LOH variants are available,
#'   allow conservative clone definition from recurrent chromosome-arm CN states.
#' @param cn_fallback_callable_min numeric(1); minimum finite-cell fraction for a
#'   chromosome arm to participate in the CN fallback.
#' @param cn_fallback_min_clone_frac numeric(1); minimum tumor-cell fraction for
#'   a recurrent CN profile.
#' @param cn_fallback_min_arms integer(1); minimum number of chromosome-arm state
#'   differences required to distinguish CN fallback clones.
#' @param cn_fallback_max_k integer(1); maximum number of CN fallback clones.
#' @param joint_inference logical(1); use joint read-level clone selection for
#'   all eligible cells (default TRUE). FALSE retains the legacy hard-key engine.
#' @param clone_candidate_min_cells integer(1); subdivisions below this count
#'   are retained as candidates rather than resolved clones (default 10).
#' @param clone_resolution_jaccard_min numeric(1); minimum cell-membership
#'   Jaccard overlap required to recover a clone in an available dropout
#'   sensitivity fit. Defaults to 0.50 so only major membership instability,
#'   rather than small sensitivity shifts, makes a clone unresolved.
#' @param clone_defining_variants character or NULL; variant IDs that define
#'   clones in the joint model. Other analysis variants (for example synonymous
#'   or non-coding passengers) are genotyped per clone afterwards, shown in the
#'   plot with a "[p]" tag, and never move cells between clones. NULL uses all.
#' @param shared_amplicon_dropout logical(1); score variants on one amplicon
#'   jointly with one dropout event per cell and amplicon (exact for a shared
#'   template). FALSE restores the composite likelihood with total weight one.
#' @param locus_loss character(1); "auto" adds a HOMDEL (biallelic locus loss)
#'   state for amplicons where tumour cells, but not reference cells, often have
#'   zero reads despite adequate library depth; "none" disables it.
#' @param locus_loss_min_expected numeric(1); minimum expected reads (from the
#'   cell's library size and reference-cell depth) for zero reads to count as
#'   evidence of locus loss.
#' @param locus_loss_min_frac numeric(1); minimum tumour fraction of zero-read
#'   informative cells (and at least twice the reference rate plus 0.05) for an
#'   amplicon to receive the HOMDEL state.
#' @param doublet_filter logical(1); remove fitted components whose cells carry
#'   at least `doublet_depth_ratio` times the median reads and whose genotype is
#'   a 50:50 blend of a larger clone with a normal cell or another clone, then
#'   refit without them. Removed cells are "unassigned_doublet_suspect".
#' @param doublet_depth_ratio numeric(1); minimum depth ratio for a doublet component.
#' @param doublet_max_frac numeric(1); maximum fraction of assigned cells a doublet
#'   component may hold.
#' @param mixture_flag logical(1); off by default (MIXED is never shown unless asked for).
#'   When TRUE, label a clone-variant cell "MIXED" in the plot
#'   when the clone's cells are bimodal at that variant beyond what calibrated
#'   allele dropout explains (two populations merged under one genotype).
#' @param median_af_range numeric vector length 2; acceptable median AF range for
#'   germline heterozygous calibration variants, on the 0--1 scale.
#' @param iqr_af_max numeric(1); maximum AF IQR for calibration variants.
#' @param cn_neutral_min numeric(1); minimum neutral CN.
#' @param cn_neutral_max numeric(1); maximum neutral CN.
#' @param min_ref_cells integer(1); minimum reference cells for calibration.
#' @param mu_alpha numeric(1); alpha prior for mutation rate.
#' @param mu_beta numeric(1); beta prior for mutation rate.
#' @param extreme_low numeric(1); low AF threshold for extremes.
#' @param extreme_high numeric(1); high AF threshold for extremes.
#' @param epsilon numeric(1); sequencing error rate.
#' @param rho numeric(1); beta-binomial dispersion parameter.
#' @param loh_prior1 numeric(1); prior for LOH genotype.
#' @param cn_loh_max numeric(1); CN threshold for LOH.
#' @param cn_amp_min numeric(1); CN threshold for amplification.
#' @param conf_min numeric(1); minimum posterior confidence for a genotype call.
#' @param max_missing_ratio numeric(1); maximum fraction of missing analysis
#'   genotypes for a tumor cell to remain eligible for clone assignment.
#' @param delta_ll_missing_assign numeric(1); LL threshold for missing assignments.
#' @param delta_ll_merge_threshold numeric(1); added per-clone log-likelihood
#'   penalty in joint selection (score = BIC + 2 * threshold * (K - 1)); legacy
#'   mode uses this as the pairwise merge threshold.
#' @param min_cells_group integer(1); minimum cells per clone group.
#' @param small_group_delta_ll numeric(1); LL threshold for small-group merging.
#' @param cn_neutral_min_frac numeric(1); min neutral CN fraction for groups.
#' @param vaf_gate numeric(1); simple-method VAF gate.
#' @param dp_gate numeric(1); simple-method DP gate.
#' @param min_variant_prevalence numeric(1); simple-method prevalence threshold.
#' @param max_k integer(1); maximum clusters in simple or joint inference.
#' @param genotype_majority numeric(1); simple-method genotype threshold.
#' @param min_clone_frac numeric(1); minimum clone fraction to keep.
#' @param samples character vector or NULL; subset of samples to process.
#' @param out_dir character(1) or NULL; output directory for clone CSV/plots.
#' @param write_outputs logical(1); whether to write clone CSV outputs (ADO method only).
#' @param write_plots logical(1); whether to write clone plots (ADO method only).
#' @param protein logical(1); when TRUE, append chart columns for `BCMA`,
#'   `GPRC5D`, and `CD38` colored by per-clone protein values.
#' @param protein_zscore logical(1); when TRUE (default), z-score protein
#'   values per marker across clones before coloring. When FALSE, use per-clone
#'   normalized values directly (prefer CLR assay, then DSB; if unavailable,
#'   fall back to centered log1p from raw counts).
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `sce` (updated with `colData$clone_id`) and `clone_info`.
#' @details Joint inference uses AD counts when present, otherwise rounded VAF * DP.
#' Directional dropout, reference error, allelic bias and dispersion are estimated
#' from reference cells with shrinkage; 5th/95th percentile dropout scenarios
#' assess assignment sensitivity. These are sensitivity bounds, not p values.
#' Shared amplicons receive total evidence weight one when amplicon metadata is
#' available; this is a conservative composite likelihood, not haplotype phasing.
#' Candidate models are initialized deterministically, scored with penalized BIC,
#' and every pairwise merge is refitted over all loci. CN refinement requires
#' recurrent profiles separated on at least two arms, at least 20 cells per
#' population, and 90 percent state agreement and parent-cell coverage.
#' Small subdivisions or clones with less than `clone_resolution_jaccard_min`
#' membership recovery in an available dropout-sensitivity fit have
#' is_resolved = FALSE and status candidate_subclone. A sensitivity fit that is
#' unavailable does not by itself make every clone unresolved. n_clones includes
#' candidates; n_resolved_subclones excludes them. The saved clone_audit Rda
#' records model comparisons and supporting data.
#' Missing plot values are gray; neutral CN is white. LOH marker annotations
#' show the underlying genotype on a second line, not independent clone-level
#' validation of LOH. Plot rows always use ordinary numeric clone labels;
#' resolution status is retained in the saved tables and audit object.
#' Set `options(cellsync.clone_plot.hide_candidates = TRUE)` to leave candidate
#' subclones out of the circle plot; they stay in every returned and saved
#' table, and the plotted clones are then numbered among themselves.
#' min_clone_frac applies only to the simple method.
#'
#' The ADO method treats calls below the DP/GQ thresholds or with an
#'   NGT missing code (`3`) as missing. Empirical ADO calibration requires enough
#'   callable, CN-neutral, germline-heterozygous loci in reference cells; if
#'   those controls are insufficient, the method reports that status and uses
#'   the beta-prior mean rather than estimating dropout from tumor cells. The
#'   returned `clone_info` includes per-sample summaries, clone genotypes, clone
#'   fractions, and a cell-to-clone mapping.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   vaf <- matrix(c(0.2, 0.2, 0, 0), nrow = 1)
#'   dp <- matrix(10, nrow = 1, ncol = 4)
#'   coldata <- S4Vectors::DataFrame(
#'     sample = rep("S1", 4),
#'     cell_classification = c("tumor", "tumor", "reference", "reference")
#'   )
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
#'                                                     colData = coldata)
#'   infer_clones(sce, method = "simple", vaf_gate = 0.1, dp_gate = 1, min_variant_prevalence = 0)
#' }
#' @export
infer_clones <- function(
  sce,
  method = c("ado", "simple"),
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = c("cell_classification", "final_label", "cell_classification2"),
  tumor_label = "tumor",
  reference_label = "reference",
  somatic_df = NULL,
  somatic_path = NULL,
  somatic_sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  somatic_category_col = c("Category", "category"),
  somatic_category_value = "SOMATIC",
  vaf_assay = c("VAF", "vaf"),
  dp_assay  = c("DP", "dp"),
  ngt_assay = c("NGT", "ngt"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_assay = c("copy_number"),
  cnv_chr_col = c("CHROM", "chr", "chrom"),
  cnv_start_col = c("START", "startPos", "start_pos"),
  cnv_end_col = c("END", "endPos", "end_pos"),
  # Step 1 (variant sets)
  d_min = 10,
  analysis_median_dp_min = 10,
  analysis_callable_min = 0.10,
  calibration_callable_min = 0.75,
  calibration_alt_present_min = 0.30,
  median_af_range = c(0.20, 0.80),
  iqr_af_max = 0.60,
  cn_neutral_min = 1.6,
  cn_neutral_max = 2.6,
  min_ref_cells = 10,
  # Step 2/3 (mu_v calibration)
  mu_alpha = 1,
  mu_beta = 20,
  extreme_low = 0.05,
  extreme_high = 0.95,
  # Step 4 (posteriors)
  epsilon = 0.005,
  rho = 0.01,
  loh_prior1 = 0.01,
  cn_loh_max = 1.4,
  cn_amp_min = 2.6,
  # Step 5 (grouping)
  conf_min = 0.80,
  max_missing_ratio = 0.5,
  delta_ll_missing_assign = 2,
  # Step 6 (merge)
  delta_ll_merge_threshold = 8,
  min_cells_group = 5,
  small_group_delta_ll = 15,
  cn_neutral_min_frac = 0.8,
  # Simple mode parameters
  vaf_gate = 0.01,
  dp_gate  = 5,
  min_variant_prevalence = 0.001,
  max_k = 8,
  genotype_majority = 0.75,
  min_clone_frac = 0.02,
  samples = NULL,
  out_dir = "ADO",
  write_outputs = !is.null(out_dir),
  write_plots = TRUE,
  protein = FALSE,
  protein_zscore = TRUE,
  verbose = TRUE,
  # Appended to preserve the positional argument order of the existing API.
  gq_assay = c("GQ", "gq"),
  gq_min = 30,
  calibration_het_min = 0.75,
  min_calibration_variants = 4,
  include_vus = FALSE,
  baseline_clone = TRUE,
  anchor_free = TRUE,
  anchor_free_assignment_min = 0.80,
  cn_fallback = TRUE,
  cn_fallback_callable_min = 0.75,
  cn_fallback_min_clone_frac = 0.05,
  cn_fallback_min_arms = 2,
  cn_fallback_max_k = 4,
  joint_inference = TRUE,
  clone_candidate_min_cells = 10,
  clone_resolution_jaccard_min = 0.50,
  clone_defining_variants = NULL,
  shared_amplicon_dropout = TRUE,
  locus_loss = c("auto", "none"),
  locus_loss_min_expected = 8,
  locus_loss_min_frac = 0.10,
  doublet_filter = TRUE,
  doublet_depth_ratio = 1.3,
  doublet_max_frac = 0.15,
  mixture_flag = FALSE
) {
  method <- match.arg(method)
  locus_loss <- match.arg(locus_loss)
  if (!is.null(clone_defining_variants) && !is.character(clone_defining_variants)) {
    stop("clone_defining_variants must be NULL or a character vector of variant IDs")
  }
  .validate_logical_scalar(shared_amplicon_dropout, "shared_amplicon_dropout")
  .validate_logical_scalar(doublet_filter, "doublet_filter")
  .validate_logical_scalar(mixture_flag, "mixture_flag")
  .validate_numeric_scalar(locus_loss_min_expected, "locus_loss_min_expected", min = 1)
  .validate_numeric_scalar(locus_loss_min_frac, "locus_loss_min_frac", min = 0, max = 1)
  .validate_numeric_scalar(doublet_depth_ratio, "doublet_depth_ratio", min = 1)
  .validate_numeric_scalar(doublet_max_frac, "doublet_max_frac", min = 0, max = 1)
  .validate_numeric_scalar(clone_candidate_min_cells, "clone_candidate_min_cells", min = 1)
  .validate_numeric_scalar(clone_resolution_jaccard_min, "clone_resolution_jaccard_min", min = 0, max = 1)
  if (!is.logical(joint_inference) || length(joint_inference) != 1L || is.na(joint_inference)) stop("joint_inference must be TRUE or FALSE")
  .validate_sce(sce, "infer_clones")
  .validate_character_vec(sample_col, "sample_col")
  .validate_character_vec(class_col, "class_col")
  .validate_character_scalar(tumor_label, "tumor_label")
  .validate_character_scalar(reference_label, "reference_label")
  .validate_character_vec(vaf_assay, "vaf_assay")
  .validate_character_vec(dp_assay, "dp_assay")
  .validate_character_vec(ngt_assay, "ngt_assay")
  .validate_character_vec(gq_assay, "gq_assay")
  .validate_character_vec(cnv_altExp, "cnv_altExp")
  .validate_character_vec(cnv_assay, "cnv_assay")
  .validate_character_vec(cnv_chr_col, "cnv_chr_col")
  .validate_character_vec(cnv_start_col, "cnv_start_col")
  .validate_character_vec(cnv_end_col, "cnv_end_col")
  .validate_integer_scalar(d_min, "d_min", min = 0)
  .validate_numeric_scalar(gq_min, "gq_min", min = 0)
  .validate_numeric_scalar(analysis_median_dp_min, "analysis_median_dp_min", min = 0)
  .validate_numeric_scalar(analysis_callable_min, "analysis_callable_min", min = 0, max = 1)
  .validate_numeric_scalar(calibration_callable_min, "calibration_callable_min", min = 0, max = 1)
  .validate_numeric_scalar(calibration_alt_present_min, "calibration_alt_present_min", min = 0, max = 1)
  .validate_numeric_scalar(calibration_het_min, "calibration_het_min", min = 0, max = 1)
  .validate_integer_scalar(min_calibration_variants, "min_calibration_variants", min = 1)
  .validate_logical_scalar(include_vus, "include_vus")
  .validate_logical_scalar(baseline_clone, "baseline_clone")
  .validate_logical_scalar(anchor_free, "anchor_free")
  .validate_numeric_scalar(anchor_free_assignment_min, "anchor_free_assignment_min", min = 0, max = 1)
  .validate_logical_scalar(cn_fallback, "cn_fallback")
  .validate_numeric_scalar(cn_fallback_callable_min, "cn_fallback_callable_min", min = 0, max = 1)
  .validate_numeric_scalar(cn_fallback_min_clone_frac, "cn_fallback_min_clone_frac", min = 0, max = 1)
  .validate_integer_scalar(cn_fallback_min_arms, "cn_fallback_min_arms", min = 1)
  .validate_integer_scalar(cn_fallback_max_k, "cn_fallback_max_k", min = 2)
  if (!is.numeric(median_af_range) || length(median_af_range) != 2L ||
      any(!is.finite(median_af_range)) || median_af_range[1] < 0 ||
      median_af_range[2] > 1 || median_af_range[1] > median_af_range[2]) {
    stop("median_af_range must be two ordered finite numbers between 0 and 1.", call. = FALSE)
  }
  .validate_numeric_scalar(iqr_af_max, "iqr_af_max", min = 0, max = 1)
  .validate_integer_scalar(min_ref_cells, "min_ref_cells", min = 1)
  .validate_numeric_scalar(mu_alpha, "mu_alpha", min = 0)
  .validate_numeric_scalar(mu_beta, "mu_beta", min = 0)
  if (mu_alpha + mu_beta <= 0) {
    stop("mu_alpha + mu_beta must be greater than zero.", call. = FALSE)
  }
  .validate_numeric_scalar(extreme_low, "extreme_low", min = 0, max = 1)
  .validate_numeric_scalar(extreme_high, "extreme_high", min = 0, max = 1)
  if (extreme_low >= extreme_high) {
    stop("extreme_low must be less than extreme_high.", call. = FALSE)
  }
  .validate_numeric_scalar(epsilon, "epsilon", min = 0, max = 1)
  .validate_numeric_scalar(rho, "rho", min = 0, max = 1)
  .validate_numeric_scalar(conf_min, "conf_min", min = 0, max = 1)
  .validate_numeric_scalar(max_missing_ratio, "max_missing_ratio", min = 0, max = 1)
  .validate_numeric_scalar(delta_ll_missing_assign, "delta_ll_missing_assign", min = 0)
  .validate_numeric_scalar(delta_ll_merge_threshold, "delta_ll_merge_threshold", min = 0)
  .validate_integer_scalar(min_cells_group, "min_cells_group", min = 1)
  .validate_numeric_scalar(small_group_delta_ll, "small_group_delta_ll", min = 0)
  .validate_numeric_scalar(min_variant_prevalence, "min_variant_prevalence", min = 0, max = 1)
  .validate_integer_scalar(max_k, "max_k", min = 2)
  .validate_numeric_scalar(genotype_majority, "genotype_majority", min = 0, max = 1)
  .validate_numeric_scalar(min_clone_frac, "min_clone_frac", min = 0, max = 1)
  if (!is.null(out_dir)) .validate_character_scalar(out_dir, "out_dir")
  .validate_logical_scalar(write_outputs, "write_outputs")
  .validate_logical_scalar(write_plots, "write_plots")
  .validate_logical_scalar(protein, "protein")
  .validate_logical_scalar(protein_zscore, "protein_zscore")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Inferring clones...")
  if (method == "simple") {
    if ((isTRUE(write_outputs) || isTRUE(write_plots)) &&
        !(missing(out_dir) && missing(write_outputs) && missing(write_plots))) {
      warning("infer_clones: write_outputs/write_plots are only supported for method = 'ado'.", call. = FALSE)
    }
    return(infer_clones_simple(
      sce = sce,
      sample_col = sample_col,
      class_col = class_col,
      tumor_label = tumor_label,
      vaf_assay = vaf_assay,
      dp_assay = dp_assay,
      vaf_gate = vaf_gate,
      dp_gate = dp_gate,
      min_variant_prevalence = min_variant_prevalence,
      max_k = max_k,
      genotype_majority = genotype_majority,
      min_clone_frac = min_clone_frac,
      verbose = verbose
    ))
  }
  if (isTRUE(write_outputs) || isTRUE(write_plots)) {
    if (is.null(out_dir) || !nzchar(out_dir)) {
      warning("infer_clones: out_dir is NULL/empty; outputs disabled.", call. = FALSE)
      write_outputs <- FALSE
      write_plots <- FALSE
    } else {
      out_dir <- .ensure_out_dir(out_dir)
      if (!dir.exists(out_dir) || file.access(out_dir, 2) != 0) {
        warning("infer_clones: output directory not writable; outputs disabled: ", out_dir, call. = FALSE)
        write_outputs <- FALSE
        write_plots <- FALSE
      }
    }
  }

  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "dplyr",
                  "GenomicRanges", "IRanges"), attach = TRUE)

  sample_col <- .resolve_colname(SummarizedExperiment::colData(sce), sample_col)
  class_col  <- .resolve_colname(SummarizedExperiment::colData(sce), class_col)
  vaf_name   <- .resolve_assay_name(sce, vaf_assay)
  dp_name    <- .resolve_assay_name(sce, dp_assay)
  ngt_name   <- .resolve_assay_name(sce, ngt_assay, error_if_missing = FALSE)
  gq_name    <- .resolve_assay_name(sce, gq_assay, error_if_missing = FALSE)
  ad_name    <- .resolve_assay_name(sce, c("AD", "alt_read_count", "alt_counts"), error_if_missing = FALSE)

  cnv_name <- .resolve_altExp_name(sce, cnv_altExp, error_if_missing = FALSE)
  if (is.null(cnv_name)) {
    stop("CNV altExp not found; ADO clone inference requires CNV copy_number.")
  }
  cnv_sce <- SingleCellExperiment::altExp(sce, cnv_name)
  cnv_assay_name <- .resolve_assay_name(cnv_sce, cnv_assay)
  cnv_rd <- as.data.frame(SummarizedExperiment::rowData(cnv_sce))
  cnv_chr_col <- .resolve_colname(cnv_rd, cnv_chr_col)
  cnv_start_col <- .resolve_colname(cnv_rd, cnv_start_col)
  cnv_end_col <- .resolve_colname(cnv_rd, cnv_end_col)

  # --- helpers (matching ADO scripts) ---
  detect_vaf_scale <- function(vaf_mat) {
    vaf_values <- as.numeric(vaf_mat)
    vaf_values <- vaf_values[is.finite(vaf_values)]
    if (length(vaf_values) > 0 && max(vaf_values, na.rm = TRUE) > 1.5) return(100)
    1
  }
  callable_mask <- function(af, dp, ngt = NULL, gq = NULL) {
    out <- is.finite(af) & is.finite(dp) & dp >= d_min
    if (!is.null(ngt)) {
      out <- out & is.finite(ngt) & ngt != 3L
    }
    if (!is.null(gq)) {
      out <- out & is.finite(gq) & gq >= gq_min
    }
    out[is.na(out)] <- FALSE
    out
  }
  na_to_false <- function(x) { x[is.na(x)] <- FALSE; x }
  row_median_masked <- function(x, min_val) {
    if (requireNamespace("matrixStats", quietly = TRUE)) {
      x_masked <- x
      x_masked[x_masked < min_val] <- NA_real_
      return(matrixStats::rowMedians(x_masked, na.rm = TRUE))
    }
    apply(x, 1, function(v) {
      v2 <- v[v >= min_val]
      if (!length(v2)) return(NA_real_)
      median(v2)
    })
  }
  calc_af_stats <- function(af_mat, dp_mat, d_min) {
    af_masked <- af_mat
    af_masked[dp_mat < d_min] <- NA_real_
    if (requireNamespace("matrixStats", quietly = TRUE)) {
      med_af <- matrixStats::rowMedians(af_masked, na.rm = TRUE)
      q <- matrixStats::rowQuantiles(af_masked, probs = c(0.25, 0.75), na.rm = TRUE, drop = FALSE)
      if (is.null(dim(q))) {
        iqr_af <- rep(NA_real_, length(med_af))
      } else {
        iqr_af <- q[, 2] - q[, 1]
      }
    } else {
      med_af <- apply(af_masked, 1, function(v) {
        v2 <- v[!is.na(v)]
        if (!length(v2)) return(NA_real_)
        median(v2)
      })
      iqr_af <- apply(af_masked, 1, function(v) {
        v2 <- v[!is.na(v)]
        if (!length(v2)) return(NA_real_)
        IQR(v2)
      })
    }
    alt_present_frac <- rowMeans(af_masked > 0.05, na.rm = TRUE)
    list(median_af = med_af, iqr_af = iqr_af, alt_present_frac = alt_present_frac)
  }
  log_beta_binom <- function(k, n, p, rho) {
    rho <- max(min(rho, 1 - 1e-6), 1e-6)
    a <- p * (1 - rho) / rho
    b <- (1 - p) * (1 - rho) / rho
    lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b)
  }
  log_sum_exp <- function(log_vals) {
    m <- max(log_vals)
    if (!is.finite(m)) return(m)
    m + log(sum(exp(log_vals - m)))
  }
  logL_genotypes <- function(k, d, mu_v) {
    log_bin0 <- dbinom(k, d, epsilon, log = TRUE)
    log_bin2 <- dbinom(k, d, 1 - epsilon, log = TRUE)
    log_bb05 <- log_beta_binom(k, d, 0.5, rho)
    log_het <- vapply(seq_along(k), function(ii) {
      log_sum_exp(c(
        log(1 - mu_v) + log_bb05[ii],
        log(mu_v / 2) + log_bin0[ii],
        log(mu_v / 2) + log_bin2[ii]
      ))
    }, numeric(1))
    c(G0 = sum(log_bin0), G1 = sum(log_het), G2 = sum(log_bin2))
  }

  # Build variant_id and CNV segment mapping once
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  variant_id <- NULL
  if ("variant_id" %in% colnames(rd)) {
    variant_id <- as.character(rd$variant_id)
  } else if (all(c("Chr","Start","End","Ref","Alt") %in% colnames(rd))) {
    variant_id <- paste(rd[["Chr"]], rd[["Start"]], rd[["End"]], rd[["Ref"]], rd[["Alt"]], sep = "_")
  } else if (all(c("CHROM","POS","REF","ALT") %in% colnames(rd))) {
    end_pos <- as.numeric(rd[["POS"]]) + nchar(as.character(rd[["REF"]])) - 1L
    variant_id <- paste(rd[["CHROM"]], rd[["POS"]], end_pos, rd[["REF"]], rd[["ALT"]], sep = "_")
  } else {
    variant_id <- rownames(rd)
  }

  var_chr <- if ("Chr" %in% colnames(rd)) rd[["Chr"]] else if ("CHROM" %in% colnames(rd)) rd[["CHROM"]] else rd[[1]]
  var_start <- if ("Start" %in% colnames(rd)) rd[["Start"]] else if ("POS" %in% colnames(rd)) rd[["POS"]] else rd[[2]]
  var_end <- if ("End" %in% colnames(rd)) rd[["End"]] else if ("POS" %in% colnames(rd)) as.numeric(rd[["POS"]]) + nchar(as.character(rd[["REF"]])) - 1L else rd[[3]]
  if ("CHROM" %in% colnames(rd)) {
    missing_chr <- is.na(var_chr) | var_chr == ""
    if (any(missing_chr, na.rm = TRUE)) {
      var_chr[missing_chr] <- rd[["CHROM"]][missing_chr]
    }
  }
  if ("POS" %in% colnames(rd)) {
    pos_vals <- suppressWarnings(as.numeric(rd[["POS"]]))
    if ("Start" %in% colnames(rd)) {
      missing_start <- is.na(var_start) & !is.na(pos_vals)
      if (any(missing_start)) {
        var_start[missing_start] <- pos_vals[missing_start]
      }
    }
    if ("End" %in% colnames(rd)) {
      ref_len <- if ("REF" %in% colnames(rd)) nchar(as.character(rd[["REF"]])) else rep(1L, length(pos_vals))
      missing_end <- is.na(var_end) & !is.na(pos_vals)
      if (any(missing_end)) {
        var_end[missing_end] <- pos_vals[missing_end] + ref_len[missing_end] - 1L
      }
    }
  }
  var_start <- suppressWarnings(as.numeric(var_start))
  var_end <- suppressWarnings(as.numeric(var_end))
  keep_var <- !is.na(var_start) & !is.na(var_end)
  if (any(!keep_var)) {
    warning(sprintf("infer_clones: dropping %d variants with NA start/end.", sum(!keep_var)), call. = FALSE)
  }
  var_gr <- GenomicRanges::GRanges(
    seqnames = var_chr[keep_var],
    ranges = IRanges::IRanges(start = var_start[keep_var], end = var_end[keep_var])
  )
  cnv_gr <- GenomicRanges::GRanges(
    seqnames = cnv_rd[[cnv_chr_col]],
    ranges = IRanges::IRanges(start = cnv_rd[[cnv_start_col]], end = cnv_rd[[cnv_end_col]])
  )
  seg_idx_sub <- GenomicRanges::findOverlaps(var_gr, cnv_gr, select = "first")
  seg_idx <- rep(NA_integer_, length(variant_id))
  seg_idx[keep_var] <- seg_idx_sub
  seg_groups <- split(which(!is.na(seg_idx)), seg_idx[!is.na(seg_idx)])
  seg_idx_map <- setNames(seg_idx_sub, variant_id[keep_var])

  # Arm boundaries (hg38, as in ADO scripts)
  arm_boundaries_df <- data.frame(
    stringsAsFactors = FALSE,
    chrom = c(
      "chr1", "chr1", "chr2", "chr2", "chr3", "chr3", "chr4", "chr4",
      "chr5", "chr5", "chr6", "chr6", "chr7", "chr7", "chr8", "chr8",
      "chr9", "chr9", "chr10", "chr10", "chr11", "chr11", "chr12", "chr12",
      "chr13", "chr13", "chr14", "chr14", "chr15", "chr15", "chr16", "chr16",
      "chr17", "chr17", "chr18", "chr18", "chr19", "chr19", "chr20", "chr20",
      "chr21", "chr21", "chr22", "chr22", "chrX", "chrX", "chrY", "chrY"
    ),
    arm = rep(c("p", "q"), 24),
    start = c(
      1, 124600000, 1, 93700000, 1, 91000000, 1, 50000000,
      1, 48800000, 1, 60000000, 1, 60100000, 1, 45300000,
      1, 48500000, 1, 40000000, 1, 53700000, 1, 36900000,
      1, 17700000, 1, 17200000, 1, 19100000, 1, 37900000,
      1, 26700000, 1, 17500000, 1, 26300000, 1, 27900000,
      1, 12100000, 1, 15000000, 1, 60000000, 1, 12600000
    ),
    end = c(
      121600000, 248956422, 92700000, 242193529, 90000000, 198295559, 49000000, 190214555,
      47800000, 181538259, 59000000, 170805979, 59100000, 159345973, 44300000, 145138636,
      47500000, 138394717, 39000000, 133797422, 52700000, 135086622, 35900000, 133275309,
      16700000, 114364328, 16200000, 107043718, 18100000, 101991189, 36900000, 90338345,
      25700000, 83257441, 16500000, 80373285, 25300000, 58617616, 26900000, 64444167,
      11100000, 46709983, 14000000, 50818468, 59000000, 156040895, 11600000, 57227415
    )
  )
  arm_boundaries_df <- arm_boundaries_df[!(arm_boundaries_df$chrom %in% c("chrX", "chrY")), ]
  arm_boundaries_df$arm_label <- paste0(arm_boundaries_df$chrom, arm_boundaries_df$arm)

  # Variant -> arm label
  variant_arm <- rep(NA_character_, length(variant_id))
  chr_col <- if ("Chr" %in% colnames(rd)) "Chr" else if ("CHROM" %in% colnames(rd)) "CHROM" else colnames(rd)[1]
  pos_col <- if ("Start" %in% colnames(rd)) "Start" else if ("POS" %in% colnames(rd)) "POS" else colnames(rd)[2]
  arm_by_chr <- split(arm_boundaries_df, arm_boundaries_df$chrom)
  for (chr in names(arm_by_chr)) {
    idx <- which(rd[[chr_col]] == chr)
    if (!length(idx)) next
    pos <- rd[[pos_col]][idx]
    arm_rows <- arm_by_chr[[chr]]
    for (k in seq_len(nrow(arm_rows))) {
      in_arm <- pos >= arm_rows$start[k] & pos <= arm_rows$end[k]
      if (any(in_arm)) {
        variant_arm[idx[in_arm]] <- arm_rows$arm_label[k]
      }
    }
  }
  variant_arm_map <- setNames(variant_arm, variant_id)

  # Somatic list
  vt_mat <- S4Vectors::metadata(sce)$variant_type_matrix
  if (!is.null(vt_mat) && is.matrix(vt_mat) && nrow(vt_mat) > 0 && ncol(vt_mat) > 0) {
    if (!is.null(somatic_df) || (!is.null(somatic_path) && file.exists(somatic_path))) {
      warning("infer_clones: variant_type_matrix found; ignoring somatic_df/somatic_path in favor of metadata.", call. = FALSE)
    }
    if (is.null(rownames(vt_mat))) {
      warning("variant_type_matrix has no rownames; falling back to external sources or rowData.", call. = FALSE)
    } else {
      sce_sample_names <- unique(as.character(SummarizedExperiment::colData(sce)[[sample_col]]))
      sce_sample_names <- sce_sample_names[!is.na(sce_sample_names) & nzchar(sce_sample_names)]
      vt_sample_names <- colnames(vt_mat)
      vt_sample_name <- if (length(vt_sample_names)) vt_sample_names[[1]] else ""
      if (ncol(vt_mat) == 1L && length(sce_sample_names) == 1L &&
          !identical(vt_sample_name, sce_sample_names[[1]])) {
        warning(
          "infer_clones: normalizing the single variant_type_matrix sample name from '",
          if (nzchar(vt_sample_name)) vt_sample_name else "<unnamed>",
          "' to '", sce_sample_names[[1]], "'.",
          call. = FALSE
        )
        colnames(vt_mat) <- sce_sample_names
      }
      row_to_vid <- setNames(variant_id, rownames(sce))
      vt_rows <- rownames(vt_mat)
      vt_vids <- row_to_vid[vt_rows]
      missing_vid <- is.na(vt_vids) | vt_vids == ""
      vt_vids[missing_vid] <- vt_rows[missing_vid]
      gene_col <- intersect(c("Gene.refGene", "Gene", "gene_name"), colnames(rd))[1]
      gene_map <- if (!is.na(gene_col)) {
        setNames(as.character(rd[[gene_col]]), variant_id)
      } else {
        setNames(rep(NA_character_, length(variant_id)), variant_id)
      }
      somatic_df <- data.frame(
        variant_id = character(0),
        Sample = character(0),
        Category = character(0),
        LOH_subtype = character(0),
        Gene.refGene = character(0),
        stringsAsFactors = FALSE
      )
      for (s in colnames(vt_mat)) {
        vals <- vt_mat[, s]
        vals <- as.character(vals)
        som_idx <- which(tolower(vals) == "somatic")
        loh_idx <- which(grepl("^LOH(_[A-Z]+)?:", vals))
        vus_idx <- which(tolower(vals) %in% c("vus", "likely_chip", "likely chip"))
        if (length(som_idx)) {
          tmp <- data.frame(
            variant_id = vt_vids[som_idx],
            Sample = s,
            Category = "SOMATIC",
            LOH_subtype = NA_character_,
            stringsAsFactors = FALSE
          )
          tmp$Gene.refGene <- gene_map[tmp$variant_id]
          somatic_df <- rbind(somatic_df, tmp)
        }
        if (length(loh_idx)) {
          loh_gene <- sub("^LOH(_[A-Z]+)?:", "", vals[loh_idx])
          loh_subtype <- sub(":.*$", "", vals[loh_idx])
          loh_subtype <- toupper(trimws(loh_subtype))
          loh_subtype[!(loh_subtype %in% c("LOH_DEL", "LOH_CN", "LOH"))] <- "LOH"
          tmp <- data.frame(
            variant_id = vt_vids[loh_idx],
            Sample = s,
            Category = "LOH",
            LOH_subtype = loh_subtype,
            stringsAsFactors = FALSE
          )
          tmp$Gene.refGene <- gene_map[tmp$variant_id]
          missing_gene <- is.na(tmp$Gene.refGene) | tmp$Gene.refGene == ""
          if (any(missing_gene)) {
            tmp$Gene.refGene[missing_gene] <- loh_gene[missing_gene]
          }
          somatic_df <- rbind(somatic_df, tmp)
        }
        if (length(vus_idx)) {
          tmp <- data.frame(
            variant_id = vt_vids[vus_idx],
            Sample = s,
            Category = "VUS",
            LOH_subtype = NA_character_,
            stringsAsFactors = FALSE
          )
          tmp$Gene.refGene <- gene_map[tmp$variant_id]
          somatic_df <- rbind(somatic_df, tmp)
        }
      }
    }
  } else if (is.null(somatic_df) && !is.null(somatic_path) && file.exists(somatic_path)) {
    somatic_df <- read.csv(somatic_path, stringsAsFactors = FALSE)
  }
  if (is.null(somatic_df)) {
    if ("variant_type" %in% colnames(rd)) {
      somatic_df <- data.frame(
        variant_id = variant_id,
        Sample = SummarizedExperiment::colData(sce)[[sample_col]][1],
        Category = ifelse(toupper(as.character(rd$variant_type)) == "SOMATIC", "SOMATIC", "OTHER"),
        stringsAsFactors = FALSE
      )
    } else {
      warning("somatic_df/path not provided; using all variants as analysis candidates (ADO logic expects somatic list).", call. = FALSE)
      somatic_df <- data.frame(
        variant_id = variant_id,
        Sample = SummarizedExperiment::colData(sce)[[sample_col]][1],
        Category = "SOMATIC",
        stringsAsFactors = FALSE
      )
    }
  }
  somatic_sample_col <- .resolve_colname(somatic_df, somatic_sample_col, error_if_missing = FALSE)
  somatic_category_col <- .resolve_colname(somatic_df, somatic_category_col, error_if_missing = FALSE)

  # sample list
  sample_vec_all <- as.character(SummarizedExperiment::colData(sce)[[sample_col]])
  all_samples <- unique(sample_vec_all)
  if (is.null(samples) || !length(samples)) {
    samples_use <- all_samples
  } else {
    samples_use <- samples
  }

  match_sample <- function(sample_vec, target) {
    exact_idx <- which(sample_vec == target)
    if (length(exact_idx) > 0) return(sample_vec[exact_idx])
    if (!grepl("TAP-", target)) {
      grep(target, sample_vec, value = TRUE)
    } else {
      character(0)
    }
  }

  # outputs
  by_sample <- list()
  all_clone_genotypes <- list()
  all_clone_ids <- character(0)
  all_variants <- character(0)
  cell2clone <- setNames(rep("Unassigned", ncol(sce)), colnames(sce))

  for (s in samples_use) {
    sample_matches <- match_sample(all_samples, s)
    if (length(sample_matches) == 0) {
      warning("No matching sample found for: ", s, call. = FALSE)
      next
    }
    sample_ids <- sample_matches
    sample_tag <- gsub("[^A-Za-z0-9._-]", "_", paste(sample_ids, collapse = "_"))

    cell_idx <- which(sample_vec_all %in% sample_ids)
    if (!length(cell_idx)) next
    sce_s <- sce[, cell_idx]
    class_s <- tolower(trimws(as.character(SummarizedExperiment::colData(sce_s)[[class_col]])))
    class_s[is.na(class_s)] <- "other"
    tumor_idx <- which(class_s == tumor_label)
    ref_idx <- which(class_s == reference_label)
    other_idx <- setdiff(seq_along(class_s), c(tumor_idx, ref_idx))

    if (!length(tumor_idx)) {
      warning("No tumor cells for sample: ", sample_tag, call. = FALSE)
      next
    }

    som_s_all <- somatic_df
    if (!is.null(somatic_sample_col) && somatic_sample_col %in% colnames(som_s_all)) {
      som_s_all <- som_s_all[som_s_all[[somatic_sample_col]] %in% sample_ids, , drop = FALSE]
    }
    som_s <- som_s_all
    if (!is.null(somatic_category_col) && somatic_category_col %in% colnames(som_s_all)) {
      cat_vals <- toupper(trimws(as.character(som_s_all[[somatic_category_col]])))
      som_val <- toupper(trimws(as.character(somatic_category_value)))
      # Default behavior: keep both SOMATIC and LOH categories for clone analysis.
      keep_mask <- cat_vals == som_val
      if (identical(som_val, "SOMATIC")) {
        keep_mask <- keep_mask | grepl("^LOH", cat_vals)
        if (isTRUE(include_vus)) keep_mask <- keep_mask | cat_vals == "VUS"
      }
      som_s <- som_s_all[keep_mask, , drop = FALSE]
      if (nrow(som_s) == 0) {
        loh_s <- som_s_all[grepl("^LOH", cat_vals), , drop = FALSE]
        if (nrow(loh_s) > 0) {
          .vmsg(verbose, "infer_clones: no somatic variants for sample ", sample_tag,
                "; using LOH variants for clone definition.")
          som_s <- loh_s
        }
      }
    }

    analysis_idx <- which(variant_id %in% som_s$variant_id)
    analysis_candidates <- variant_id[analysis_idx]

    dp <- as.matrix(SummarizedExperiment::assay(sce_s, dp_name))
    vaf <- as.matrix(SummarizedExperiment::assay(sce_s, vaf_name))
    ngt <- if (!is.null(ngt_name)) as.matrix(SummarizedExperiment::assay(sce_s, ngt_name)) else NULL
    gq <- if (!is.null(gq_name)) as.matrix(SummarizedExperiment::assay(sce_s, gq_name)) else NULL
    cnv_s <- SingleCellExperiment::altExp(sce_s, cnv_name)
    cnv_cn_s <- SummarizedExperiment::assay(cnv_s, cnv_assay_name)

    has_reference_calibration <- length(ref_idx) >= min_ref_cells
    calibration_source <- if (has_reference_calibration) {
      "reference_germline_het"
    } else {
      "prior_fallback_insufficient_reference"
    }
    calib_cells_idx <- if (has_reference_calibration) ref_idx else integer(0)

    # VAF units are assay-wide; reference-only values can all be zero at
    # somatic loci and would therefore misclassify percent-scale tumor values.
    vaf_scale <- detect_vaf_scale(vaf)

    # Step 1: retain only analysis variants with adequate callable tumor coverage.
    analysis_variants <- character(0)
    analysis_df <- data.frame()
    analysis_counts <- data.frame()
    if (length(analysis_idx)) {
      dp_sub <- as.matrix(dp[analysis_idx, tumor_idx, drop = FALSE])
      vaf_sub <- as.matrix(vaf[analysis_idx, tumor_idx, drop = FALSE]) / vaf_scale
      ngt_sub <- if (!is.null(ngt)) as.matrix(ngt[analysis_idx, tumor_idx, drop = FALSE]) else NULL
      gq_sub <- if (!is.null(gq)) as.matrix(gq[analysis_idx, tumor_idx, drop = FALSE]) else NULL
      analysis_callable <- callable_mask(vaf_sub, dp_sub, ngt_sub, gq_sub)
      analysis_callable_frac <- rowMeans(analysis_callable)
      analysis_missing_frac <- 1 - analysis_callable_frac
      analysis_median_dp <- vapply(seq_len(nrow(dp_sub)), function(i) {
        x <- dp_sub[i, analysis_callable[i, ], drop = TRUE]
        if (length(x)) stats::median(x) else NA_real_
      }, numeric(1))
      analysis_pass <- is.finite(analysis_callable_frac) &
        analysis_callable_frac >= analysis_callable_min &
        is.finite(analysis_median_dp) &
        analysis_median_dp >= analysis_median_dp_min

      analysis_variants <- analysis_candidates[analysis_pass]
      analysis_df <- data.frame(
        variant_id = analysis_candidates,
        callable_frac = analysis_callable_frac,
        median_dp = analysis_median_dp,
        missing_frac = analysis_missing_frac,
        passed = analysis_pass,
        exclusion_reason = ifelse(
          analysis_pass,
          "",
          ifelse(
            !is.finite(analysis_callable_frac) | analysis_callable_frac < analysis_callable_min,
            "low_callable_fraction",
            "low_median_callable_depth"
          )
        ),
        stringsAsFactors = FALSE
      )

      analysis_counts <- data.frame(
        filter = c(
          "analysis_candidate_intersection",
          "analysis_callable_fraction",
          "analysis_median_callable_depth",
          "analysis_retained"
        ),
        passed = c(
          length(analysis_candidates),
          sum(is.finite(analysis_callable_frac) & analysis_callable_frac >= analysis_callable_min),
          sum(is.finite(analysis_median_dp) & analysis_median_dp >= analysis_median_dp_min),
          sum(analysis_pass)
        ),
        failed = c(
          0L,
          sum(!is.finite(analysis_callable_frac) | analysis_callable_frac < analysis_callable_min),
          sum(!is.finite(analysis_median_dp) | analysis_median_dp < analysis_median_dp_min),
          sum(!analysis_pass)
        ),
        stringsAsFactors = FALSE
      )
    }

    # Step 1: ADO calibration candidates must be non-somatic, heterozygous in
    # reference cells, well covered, and copy-number neutral. A somatic locus is
    # expected to be WT in reference cells and therefore cannot identify ADO.
    n_vars <- length(variant_id)
    cal_callable_frac <- rep(NA_real_, n_vars)
    cal_median_af <- rep(NA_real_, n_vars)
    cal_iqr_af <- rep(NA_real_, n_vars)
    cal_alt_present_frac <- rep(NA_real_, n_vars)
    cal_heterozygous_frac <- rep(NA_real_, n_vars)
    cal_neutral_cells <- rep(0L, n_vars)

    noncalibration_ids <- unique(analysis_candidates)
    if (!is.null(somatic_category_col) && somatic_category_col %in% colnames(som_s_all)) {
      cal_category <- toupper(trimws(as.character(som_s_all[[somatic_category_col]])))
      noncalibration_ids <- union(
        noncalibration_ids,
        as.character(som_s_all$variant_id[
          cal_category %in% c("SOMATIC", "VUS") | grepl("^LOH", cal_category)
        ])
      )
    }
    germline_candidate <- !(variant_id %in% noncalibration_ids)

    if (has_reference_calibration && length(seg_groups)) {
      for (seg_name in names(seg_groups)) {
        seg <- as.integer(seg_name)
        vars <- seg_groups[[seg_name]]
        cn_vec <- as.numeric(cnv_cn_s[seg, calib_cells_idx])
        neutral_mask <- is.finite(cn_vec) &
          cn_vec >= cn_neutral_min & cn_vec <= cn_neutral_max
        neutral_cells <- calib_cells_idx[neutral_mask]
        cal_neutral_cells[vars] <- length(neutral_cells)
        if (!length(neutral_cells)) next
        dp_seg <- as.matrix(dp[vars, neutral_cells, drop = FALSE])
        vaf_seg <- as.matrix(vaf[vars, neutral_cells, drop = FALSE]) / vaf_scale
        ngt_seg <- if (!is.null(ngt)) as.matrix(ngt[vars, neutral_cells, drop = FALSE]) else NULL
        gq_seg <- if (!is.null(gq)) as.matrix(gq[vars, neutral_cells, drop = FALSE]) else NULL
        cal_callable <- callable_mask(vaf_seg, dp_seg, ngt_seg, gq_seg)
        cal_callable_frac[vars] <- rowMeans(cal_callable)
        vaf_masked <- vaf_seg
        vaf_masked[!cal_callable] <- NA_real_
        af_stats <- calc_af_stats(vaf_masked, dp_seg, d_min = 0)
        cal_median_af[vars] <- af_stats$median_af
        cal_iqr_af[vars] <- af_stats$iqr_af
        cal_alt_present_frac[vars] <- af_stats$alt_present_frac
        denom <- rowSums(cal_callable)
        if (!is.null(ngt_seg)) {
          het_num <- rowSums(cal_callable & ngt_seg == 1L)
        } else {
          central_af <- vaf_seg >= median_af_range[1] & vaf_seg <= median_af_range[2]
          central_af[is.na(central_af)] <- FALSE
          het_num <- rowSums(cal_callable & central_af)
        }
        cal_heterozygous_frac[vars] <- ifelse(denom > 0, het_num / denom, NA_real_)
      }
    }

    cal_pass_candidate <- has_reference_calibration &
      germline_candidate &
      cal_neutral_cells >= min_ref_cells &
      is.finite(cal_callable_frac) & cal_callable_frac >= calibration_callable_min &
      is.finite(cal_median_af) & cal_median_af >= median_af_range[1] & cal_median_af <= median_af_range[2] &
      is.finite(cal_iqr_af) & cal_iqr_af <= iqr_af_max &
      is.finite(cal_alt_present_frac) & cal_alt_present_frac >= calibration_alt_present_min &
      is.finite(cal_heterozygous_frac) & cal_heterozygous_frac >= calibration_het_min

    ado_calibrated <- sum(cal_pass_candidate) >= min_calibration_variants
    if (!ado_calibrated && has_reference_calibration) {
      calibration_source <- "prior_fallback_insufficient_variants"
    }
    cal_pass_all <- cal_pass_candidate & ado_calibrated
    calibration_variants <- variant_id[cal_pass_all]

    cal_exclusion_reason <- rep("", n_vars)
    cal_exclusion_reason[!germline_candidate] <- "somatic_or_loh"
    cal_exclusion_reason[germline_candidate & !has_reference_calibration] <- "insufficient_reference_cells"
    cal_exclusion_reason[germline_candidate & has_reference_calibration & cal_neutral_cells < min_ref_cells] <- "insufficient_cn_neutral_reference_cells"
    cal_exclusion_reason[germline_candidate & has_reference_calibration & cal_neutral_cells >= min_ref_cells &
                           (!is.finite(cal_callable_frac) | cal_callable_frac < calibration_callable_min)] <- "low_callable_fraction"
    cal_exclusion_reason[germline_candidate & has_reference_calibration & cal_neutral_cells >= min_ref_cells &
                           is.finite(cal_callable_frac) & cal_callable_frac >= calibration_callable_min &
                           (!is.finite(cal_heterozygous_frac) | cal_heterozygous_frac < calibration_het_min)] <- "not_consistently_heterozygous"
    cal_exclusion_reason[germline_candidate & has_reference_calibration &
                           !cal_pass_candidate & cal_exclusion_reason == ""] <- "failed_af_quality_filters"
    cal_exclusion_reason[cal_pass_candidate & !ado_calibrated] <- "insufficient_number_of_calibration_variants"
    cal_exclusion_reason[cal_pass_all] <- ""

    cal_df <- data.frame(
      variant_id = variant_id,
      germline_candidate = germline_candidate,
      callable_frac = cal_callable_frac,
      median_af = cal_median_af,
      iqr_af = cal_iqr_af,
      alt_present_frac = cal_alt_present_frac,
      heterozygous_frac = cal_heterozygous_frac,
      neutral_cells = cal_neutral_cells,
      passed = cal_pass_all,
      exclusion_reason = cal_exclusion_reason,
      stringsAsFactors = FALSE
    )

    calibration_counts <- data.frame(
      filter = c(
        "calibration_all_variants",
        "calibration_non_somatic_germline_candidates",
        "calibration_quality_and_heterozygosity",
        "calibration_retained"
      ),
      passed = c(
        n_vars,
        sum(germline_candidate),
        sum(cal_pass_candidate),
        sum(cal_pass_all)
      ),
      failed = c(
        0L,
        sum(!germline_candidate),
        sum(germline_candidate & !cal_pass_candidate),
        n_vars - sum(cal_pass_all)
      ),
      stringsAsFactors = FALSE
    )

    # Step 2/3: mu_v calibration
    calib_idx <- match(calibration_variants, variant_id)
    calib_idx <- calib_idx[!is.na(calib_idx)]
    mu_tbl <- data.frame(
      variant_id = variant_id[calib_idx],
      n_callable_neutral = rep(NA_integer_, length(calib_idx)),
      k_extreme_0_05_0_95 = rep(NA_integer_, length(calib_idx)),
      mu_hat = rep(NA_real_, length(calib_idx)),
      mu_shrunk = rep(NA_real_, length(calib_idx)),
      median_af_neutral = rep(NA_real_, length(calib_idx)),
      iqr_af_neutral = rep(NA_real_, length(calib_idx)),
      alt_present_frac_neutral = rep(NA_real_, length(calib_idx)),
      frac_extreme_0_1_0_9 = rep(NA_real_, length(calib_idx)),
      frac_extreme_0_2_0_8 = rep(NA_real_, length(calib_idx)),
      miss_frac = rep(NA_real_, length(calib_idx)),
      neutral_cells = rep(NA_integer_, length(calib_idx)),
      calibration_source = rep(calibration_source, length(calib_idx)),
      stringsAsFactors = FALSE
    )

    if (length(calib_idx)) {
      for (i in seq_along(calib_idx)) {
        v_idx <- calib_idx[[i]]
        seg <- seg_idx[[v_idx]]
        if (is.na(seg)) next
        cn_vec <- as.numeric(cnv_cn_s[seg, calib_cells_idx])
        neutral_mask <- is.finite(cn_vec) &
          cn_vec >= cn_neutral_min & cn_vec <= cn_neutral_max
        neutral_cells <- calib_cells_idx[neutral_mask]
        mu_tbl$neutral_cells[i] <- length(neutral_cells)
        if (!length(neutral_cells)) next
        dp_v <- as.numeric(dp[v_idx, neutral_cells])
        af_v <- as.numeric(vaf[v_idx, neutral_cells]) / vaf_scale
        ngt_v <- if (!is.null(ngt)) as.numeric(ngt[v_idx, neutral_cells]) else NULL
        gq_v <- if (!is.null(gq)) as.numeric(gq[v_idx, neutral_cells]) else NULL
        callable <- callable_mask(af_v, dp_v, ngt_v, gq_v)
        af_use <- af_v[callable]
        mu_tbl$n_callable_neutral[i] <- length(af_use)
        mu_tbl$miss_frac[i] <- mean(!callable)
        if (!length(af_use)) {
          mu_tbl$mu_shrunk[i] <- (mu_alpha) / (mu_alpha + mu_beta)
          next
        }
        n_v <- length(af_use)
        k_v <- sum(af_use < extreme_low | af_use > extreme_high)
        mu_tbl$k_extreme_0_05_0_95[i] <- k_v
        mu_tbl$mu_hat[i] <- k_v / n_v
        mu_tbl$mu_shrunk[i] <- (k_v + mu_alpha) / (n_v + mu_alpha + mu_beta)
        mu_tbl$median_af_neutral[i] <- median(af_use)
        mu_tbl$iqr_af_neutral[i] <- IQR(af_use)
        mu_tbl$alt_present_frac_neutral[i] <- mean(af_use > extreme_low)
        mu_tbl$frac_extreme_0_1_0_9[i] <- mean(af_use < 0.1 | af_use > 0.9)
        mu_tbl$frac_extreme_0_2_0_8[i] <- mean(af_use < 0.2 | af_use > 0.8)
      }
    }

    mu_valid <- mu_tbl$mu_shrunk[is.finite(mu_tbl$mu_shrunk)]
    mu_prior <- mu_alpha / (mu_alpha + mu_beta)
    mu_default <- if (ado_calibrated && length(mu_valid)) median(mu_valid) else mu_prior
    mu_map <- if (nrow(mu_tbl)) setNames(mu_tbl$mu_shrunk, mu_tbl$variant_id) else setNames(numeric(0), character(0))

    # Reference-only calibration. Keep separate directional counts and posterior
    # uncertainty; do not learn a high dropout rate from a putative tumor subclone.
    amp_col <- intersect(c("amplicon_id", "amplicon", "amplicon_name", "AMPLICON_ID", "AMPLICON"), names(rd))
    amp_unit <- if (length(amp_col)) as.character(rd[[amp_col[1]]]) else variant_id
    missing_amp <- is.na(amp_unit) | !nzchar(amp_unit)
    amp_unit[missing_amp] <- variant_id[missing_amp]
    cal_direction <- data.frame(variant_id = NA_character_, n = 0, low = 0, high = 0,
                                bias = 0.5, dispersion = rho)[rep(1L, length(calibration_variants)), , drop = FALSE]
    cal_direction$variant_id <- calibration_variants
    for (i in seq_along(calibration_variants)) {
      v <- match(calibration_variants[i], variant_id); seg <- seg_idx[v]
      if (is.na(seg)) next
      neutral <- is.finite(cnv_cn_s[seg, calib_cells_idx]) &
        cnv_cn_s[seg, calib_cells_idx] >= cn_neutral_min & cnv_cn_s[seg, calib_cells_idx] <= cn_neutral_max
      cc <- calib_cells_idx[which(neutral)]
      af <- as.numeric(vaf[v, cc]) / vaf_scale; dd <- as.numeric(dp[v, cc])
      ok <- callable_mask(af, dd, if (!is.null(ngt)) as.numeric(ngt[v, cc]) else NULL,
                          if (!is.null(gq)) as.numeric(gq[v, cc]) else NULL)
      af <- af[ok]; dd <- dd[ok]
      cal_direction$n[i] <- length(af)
      cal_direction$low[i] <- sum(af < extreme_low)
      cal_direction$high[i] <- sum(af > extreme_high)
      central <- af >= extreme_low & af <= extreme_high
      if (sum(central) >= max(2L, min_ref_cells)) {
        p <- median(af[central]); cal_direction$bias[i] <- p
        vv <- stats::var(af[central]); invd <- mean(1 / dd[central])
        cal_direction$dispersion[i] <- min(0.2, max(rho, (vv / (p * (1 - p)) - invd) / (1 - invd)))
      }
    }
    error_model <- data.frame(variant_id = NA_character_,
      unit = NA_character_, source = "prior",
      drop_alt = mu_prior / 2, drop_ref = mu_prior / 2,
      drop_alt_low = stats::qbeta(0.05, mu_alpha / 2, mu_beta + mu_alpha / 2),
      drop_alt_high = stats::qbeta(0.95, mu_alpha / 2, mu_beta + mu_alpha / 2),
      drop_ref_low = stats::qbeta(0.05, mu_alpha / 2, mu_beta + mu_alpha / 2),
      drop_ref_high = stats::qbeta(0.95, mu_alpha / 2, mu_beta + mu_alpha / 2),
      error = epsilon, bias = 0.5, dispersion = rho, stringsAsFactors = FALSE)[rep(1L, length(analysis_variants)), , drop = FALSE]
    error_model$variant_id <- analysis_variants
    error_model$unit <- amp_unit[match(analysis_variants, variant_id)]
    if (nrow(error_model)) for (i in seq_len(nrow(error_model))) {
      ii <- which(amp_unit[match(cal_direction$variant_id, variant_id)] == error_model$unit[i])
      if (!length(ii)) ii <- seq_len(nrow(cal_direction))
      if (length(ii)) {
        z <- cal_direction[ii, , drop = FALSE]
        # Average across reference loci: duplicated markers do not inflate precision.
        a <- mu_alpha / 2 + mean(z$low); b <- mu_alpha / 2 + mean(z$high)
        c <- mu_beta + mean(z$n - z$low - z$high)
        error_model$drop_alt[i] <- a / (a + b + c)
        error_model$drop_ref[i] <- b / (a + b + c)
        error_model$drop_alt_low[i] <- stats::qbeta(0.05, a, b + c)
        error_model$drop_alt_high[i] <- stats::qbeta(0.95, a, b + c)
        error_model$drop_ref_low[i] <- stats::qbeta(0.05, b, a + c)
        error_model$drop_ref_high[i] <- stats::qbeta(0.95, b, a + c)
        error_model$bias[i] <- (20 * 0.5 + mean(z$n) * median(z$bias)) / (20 + mean(z$n))
        error_model$dispersion[i] <- median(z$dispersion)
        error_model$source[i] <- if (any(amp_unit[match(z$variant_id, variant_id)] == error_model$unit[i])) "reference_amplicon" else "reference_sample"
      }
      v <- match(error_model$variant_id[i], variant_id)
      af <- as.numeric(vaf[v, calib_cells_idx]) / vaf_scale
      dd <- as.numeric(dp[v, calib_cells_idx])
      ok <- callable_mask(af, dd, if (!is.null(ngt)) as.numeric(ngt[v, calib_cells_idx]) else NULL,
                          if (!is.null(gq)) as.numeric(gq[v, calib_cells_idx]) else NULL)
      if (sum(ok) >= min_ref_cells && mean(af[ok] < extreme_low) >= 0.9) {
        error_model$error[i] <- min(0.1, max(1e-6,
          (epsilon * 1000 + sum(round(af[ok] * dd[ok]))) / (1000 + sum(dd[ok]))))
      }
    }

    # Step 4: genotype posteriors for analysis variants
    analysis_idx2 <- match(analysis_variants, variant_id)
    analysis_idx2 <- analysis_idx2[!is.na(analysis_idx2)]
    no_analysis_variants <- !length(analysis_idx2)
    if (isTRUE(no_analysis_variants)) {
      warning(
        "No analysis variants available for sample: ", sample_tag,
        if (isTRUE(baseline_clone)) {
          ". Somatic substructure is undetermined; the null baseline clone or CN fallback will be used."
        } else {
          ". Clonal structure is undetermined; tumor cells will remain unassigned."
        },
        call. = FALSE
      )
      .vmsg(
        verbose,
        "infer_clones: no somatic/LOH analysis variants for sample ",
        sample_tag,
        if (isTRUE(baseline_clone)) {
          "; evaluating CN fallback and the null baseline clone."
        } else {
          "; leaving tumor cells unassigned."
        }
      )
    }
    sce_t <- sce_s[, tumor_idx]
    cells <- colnames(sce_t)
    dp_t <- as.matrix(SummarizedExperiment::assay(sce_t, dp_name))
    vaf_t <- as.matrix(SummarizedExperiment::assay(sce_t, vaf_name))
    ad_t <- if (!is.null(ad_name)) as.matrix(SummarizedExperiment::assay(sce_t, ad_name)) else NULL
    ngt_t <- if (!is.null(ngt_name)) as.matrix(SummarizedExperiment::assay(sce_t, ngt_name)) else NULL
    gq_t <- if (!is.null(gq_name)) as.matrix(SummarizedExperiment::assay(sce_t, gq_name)) else NULL
    cnv_t <- SingleCellExperiment::altExp(sce_t, cnv_name)
    cnv_cn_t <- SummarizedExperiment::assay(cnv_t, cnv_assay_name)

    post0 <- matrix(NA_real_, nrow = length(analysis_idx2), ncol = length(cells))
    post1 <- post0; post2 <- post0
    MAP <- matrix(3L, nrow = length(analysis_idx2), ncol = length(cells))
    conf <- matrix(NA_real_, nrow = length(analysis_idx2), ncol = length(cells))
    DP_mat <- matrix(NA_real_, nrow = length(analysis_idx2), ncol = length(cells))
    AD_mat <- matrix(NA_real_, nrow = length(analysis_idx2), ncol = length(cells))
    rownames(post0) <- rownames(post1) <- rownames(post2) <- rownames(MAP) <- rownames(conf) <- analysis_variants
    colnames(post0) <- colnames(post1) <- colnames(post2) <- colnames(MAP) <- colnames(conf) <- cells
    rownames(DP_mat) <- rownames(AD_mat) <- analysis_variants
    colnames(DP_mat) <- colnames(AD_mat) <- cells

    default_prior <- c(P0 = 1 / 3, P1 = 1 / 3, P2 = 1 / 3)
    read_log <- replicate(3, matrix(0, nrow(MAP), ncol(MAP), dimnames = dimnames(MAP)), simplify = FALSE)
    read_log_low <- read_log_high <- read_log
    read_comp <- read_log
    read_callable <- matrix(FALSE, nrow(MAP), ncol(MAP), dimnames = dimnames(MAP))

    for (ii in seq_along(analysis_idx2)) {
      v_idx <- analysis_idx2[[ii]]
      dp_v <- as.numeric(dp_t[v_idx, ])
      af_v <- as.numeric(vaf_t[v_idx, ]) / vaf_scale
      ad_v <- if (is.null(ad_t)) round(af_v * dp_v) else as.numeric(ad_t[v_idx, ])
      ad_v[!is.finite(ad_v) | ad_v < 0 | ad_v > dp_v | ad_v != round(ad_v)] <- NA_real_
      DP_mat[ii, ] <- dp_v
      AD_mat[ii, ] <- ad_v
      ngt_v <- if (!is.null(ngt_t)) as.numeric(ngt_t[v_idx, ]) else NULL
      gq_v <- if (!is.null(gq_t)) as.numeric(gq_t[v_idx, ]) else NULL
      callable <- callable_mask(af_v, dp_v, ngt_v, gq_v) & is.finite(ad_v)
      cn_v <- rep(NA_real_, length(dp_v))
      seg <- seg_idx[[v_idx]]
      if (!is.na(seg)) {
        cn_v <- as.numeric(cnv_cn_t[seg, ])
      }

      mu_v <- mu_map[variant_id[[v_idx]]]
      if (length(mu_v) == 0 || !is.finite(mu_v) || is.na(mu_v)) {
        mu_v <- mu_default
      }
      mu_v <- min(max(mu_v, 1e-6), 1 - 1e-6)

      idx <- which(callable)
      read_callable[ii, ] <- callable
      if (isTRUE(joint_inference) && length(idx)) {
        e <- error_model[ii, ]
        likelihood <- function(da, dr) .clone_read_loglik(ad_v[idx], dp_v[idx], cn_v[idx],
          da, dr, e$error, e$dispersion, e$bias, cn_amp_min)
        ll <- likelihood(e$drop_alt, e$drop_ref)
        lo <- likelihood(e$drop_alt_low, e$drop_ref_low)
        hi <- likelihood(e$drop_alt_high, e$drop_ref_high)
        cpn <- .clone_read_components(ad_v[idx], dp_v[idx], cn_v[idx], e$error,
          e$dispersion, e$bias, cn_amp_min)
        for (g in 1:3) {
          read_log[[g]][ii, idx] <- ll[, g]
          read_log_low[[g]][ii, idx] <- lo[, g]
          read_log_high[[g]][ii, idx] <- hi[, g]
          read_comp[[g]][ii, idx] <- cpn[, g]
        }
        mx <- apply(ll, 1, max); p <- exp(ll - mx); p <- p / rowSums(p)
        post0[ii, idx] <- p[, 1]; post1[ii, idx] <- p[, 2]; post2[ii, idx] <- p[, 3]
        MAP[ii, idx] <- max.col(p, ties.method = "first") - 1L
        conf[ii, idx] <- apply(p, 1, max)
        next
      }
      if (length(idx)) {
        d <- dp_v[idx]
        k <- ad_v[idx]

        log_bin0 <- dbinom(k, d, epsilon, log = TRUE)
        log_bin2 <- dbinom(k, d, 1 - epsilon, log = TRUE)

        log_bb05 <- log_beta_binom(k, d, 0.5, rho)
        log_bb13 <- log_beta_binom(k, d, 1 / 3, rho)
        log_bb23 <- log_beta_binom(k, d, 2 / 3, rho)

        cn_idx <- cn_v[idx]
        is_amp <- is.finite(cn_idx) & cn_idx >= cn_amp_min
        is_loh <- is.finite(cn_idx) & cn_idx <= cn_loh_max

        log_het <- rep(NA_real_, length(idx))
        if (any(is_amp)) {
          log_w1 <- log((1 - mu_v) / 2)
          log_w2 <- log((1 - mu_v) / 2)
          log_w3 <- log(mu_v / 2)
          log_w4 <- log(mu_v / 2)
          log_het[is_amp] <- vapply(which(is_amp), function(j) {
            log_sum_exp(c(
              log_w1 + log_bb13[j],
              log_w2 + log_bb23[j],
              log_w3 + log_bin0[j],
              log_w4 + log_bin2[j]
            ))
          }, numeric(1))
        }
        if (any(!is_amp)) {
          log_w1 <- log(1 - mu_v)
          log_w2 <- log(mu_v / 2)
          log_w3 <- log(mu_v / 2)
          log_het[!is_amp] <- vapply(which(!is_amp), function(j) {
            log_sum_exp(c(
              log_w1 + log_bb05[j],
              log_w2 + log_bin0[j],
              log_w3 + log_bin2[j]
            ))
          }, numeric(1))
        }

        prior0 <- rep(default_prior[["P0"]], length(idx))
        prior1 <- rep(default_prior[["P1"]], length(idx))
        prior2 <- rep(default_prior[["P2"]], length(idx))
        if (any(is_loh)) {
          prior1[is_loh] <- loh_prior1
          prior0[is_loh] <- (1 - loh_prior1) / 2
          prior2[is_loh] <- (1 - loh_prior1) / 2
        }

        log_post0 <- log_bin0 + log(prior0)
        log_post1 <- log_het + log(prior1)
        log_post2 <- log_bin2 + log(prior2)

        for (j in seq_along(idx)) {
          lp <- c(log_post0[j], log_post1[j], log_post2[j])
          lden <- log_sum_exp(lp)
          p <- exp(lp - lden)
          post0[ii, idx[j]] <- p[[1]]
          post1[ii, idx[j]] <- p[[2]]
          post2[ii, idx[j]] <- p[[3]]
          MAP[ii, idx[j]] <- which.max(p) - 1L
          conf[ii, idx[j]] <- max(p)
        }
      }
    }

    # Variants that define clones; the rest are genotyped per clone afterwards.
    clone_fit_rows <- rep(TRUE, length(analysis_variants))
    if (!is.null(clone_defining_variants) && length(analysis_variants)) {
      clone_fit_rows <- analysis_variants %in% clone_defining_variants
      if (!any(clone_fit_rows)) {
        warning("infer_clones: no clone_defining_variants among the analysis variants for ",
                sample_tag, "; using all analysis variants.", call. = FALSE)
        clone_fit_rows[] <- TRUE
      }
    }
    clone_fit_rows_plot <- setNames(clone_fit_rows, analysis_variants)
    # Biallelic locus loss: zero reads where the cell's library size predicts
    # plenty is evidence of deletion, not missing data. Only amplicons where
    # tumour cells show this far more often than reference cells get the state.
    locus_depth <- NULL
    if (isTRUE(joint_inference) && length(analysis_variants) && identical(locus_loss, "auto") &&
        length(ref_idx) >= 20L) {
      sf_all <- colSums(dp, na.rm = TRUE)
      ref_med <- stats::median(sf_all[ref_idx])
      if (is.finite(ref_med) && ref_med > 0) {
        dp_rows <- dp[analysis_idx2, , drop = FALSE]
        locus_depth <- .clone_locus_depth_terms(dp_rows[, tumor_idx, drop = FALSE],
          dp_rows[, ref_idx, drop = FALSE], sf_all[tumor_idx] / ref_med, sf_all[ref_idx] / ref_med,
          error_model$unit, min_expected = locus_loss_min_expected, min_frac = locus_loss_min_frac)
        dimnames(locus_depth$present) <- dimnames(locus_depth$lost) <-
          dimnames(locus_depth$informative) <- dimnames(read_callable)
        if (length(locus_depth$units)) {
          .vmsg(verbose, "infer_clones: locus-loss (HOMDEL) state enabled for ", sample_tag,
                " at ", paste(locus_depth$units, collapse = ", "))
        } else {
          locus_depth <- NULL
        }
      }
    }
    read_observed <- read_callable
    if (!is.null(locus_depth)) read_observed <- read_callable | locus_depth$informative

    low_confidence <- is.finite(conf) & conf < conf_min
    MAP[low_confidence] <- 3L

    # Step 5/6: grouping + merging
    MAP_adj <- MAP

    n_missing <- colSums(MAP_adj == 3L)
    missing_ratio <- if (length(analysis_variants)) {
      n_missing / length(analysis_variants)
    } else {
      rep(1, length(cells))
    }
    good_cells <- !isTRUE(no_analysis_variants) & missing_ratio <= max_missing_ratio
    if (isTRUE(joint_inference) && length(analysis_variants)) {
      # Missingness is counted per defining amplicon, not per variant row:
      # several alleles on one amplicon are one observation, and a cell whose
      # locus is confidently lost is observed, not missing.
      fr <- which(clone_fit_rows)
      obs_unit <- rowsum(read_observed[fr, , drop = FALSE] * 1, error_model$unit[fr]) > 0
      good_cells <- colSums(read_observed[fr, , drop = FALSE]) > 0 &
        colMeans(!obs_unit) <= max_missing_ratio
    }
    doublet_idx <- integer(0)
    doublet_audit <- data.frame()

    keys <- rep(NA_character_, length(cells))
    for (i in seq_along(cells)) {
      keys[i] <- paste(MAP_adj[, i], collapse = "|")
    }
    if (isTRUE(no_analysis_variants)) {
      keys[] <- "NO_VARIANTS"
    }
    is_complete <- !grepl("3", keys, fixed = TRUE)

    cell_df <- data.frame(
      cell_id = cells,
      key = keys,
      is_complete = is_complete,
      n_missing = n_missing,
      missing_ratio = missing_ratio,
      good_cell = good_cells,
      stringsAsFactors = FALSE
    )

    good_idx <- which(cell_df$good_cell)
    comp_idx <- good_idx[cell_df$is_complete[good_idx]]
    part_idx <- good_idx[!cell_df$is_complete[good_idx]]

    comp_keys <- unique(cell_df$key[comp_idx])
    part_keys <- unique(cell_df$key[part_idx])

    comp_groups <- lapply(comp_keys, function(k) cells[cell_df$key == k & cell_df$good_cell])
    names(comp_groups) <- comp_keys
    comp_ids <- sprintf("G%04d", seq_along(comp_keys))
    names(comp_ids) <- comp_keys

    parse_key_matrix <- function(keys_vec, expected_ncol) {
      if (!length(keys_vec)) {
        return(matrix(numeric(0), nrow = 0, ncol = expected_ncol))
      }
      if (!is.null(expected_ncol) && is.finite(expected_ncol) && expected_ncol == 0) {
        return(matrix(numeric(0), nrow = length(keys_vec), ncol = 0))
      }
      key_rows <- lapply(keys_vec, function(k) as.integer(strsplit(k, "\\|", fixed = FALSE)[[1]]))
      key_len <- vapply(key_rows, length, integer(1))
      if (length(unique(key_len)) != 1L) {
        stop("infer_clones: inconsistent key lengths encountered during grouping.")
      }
      key_mat_local <- do.call(rbind, key_rows)
      if (is.null(dim(key_mat_local))) {
        key_mat_local <- matrix(key_mat_local, nrow = length(key_rows), byrow = TRUE)
      }
      if (!is.null(expected_ncol) && ncol(key_mat_local) != expected_ncol) {
        stop(sprintf(
          "infer_clones: key width (%d) does not match analysis variant count (%d).",
          ncol(key_mat_local), expected_ncol
        ))
      }
      key_mat_local
    }

    comp_mat <- parse_key_matrix(comp_keys, expected_ncol = length(analysis_variants))

    fit_anchor_free_mixture <- function(cell_indices) {
      if (isTRUE(joint_inference)) {
        cols_of <- function(x) if (is.matrix(x)) x[, cell_indices, drop = FALSE] else x
        comp_for <- function(scenario) {
          if (!isTRUE(shared_amplicon_dropout)) return(NULL)
          suffix <- switch(scenario, mid = "", low = "_low", high = "_high")
          lapply(list(g0 = read_comp[[1]], central = read_comp[[2]], g2 = read_comp[[3]],
            drop_alt = error_model[[paste0("drop_alt", suffix)]],
            drop_ref = error_model[[paste0("drop_ref", suffix)]]), cols_of)
        }
        depth_cols <- if (is.null(locus_depth)) NULL else
          lapply(locus_depth[c("present", "lost", "informative", "enabled")], cols_of)
        run_fit <- function(ll, scenario) .clone_joint_fit(
          lapply(ll, function(x) x[, cell_indices, drop = FALSE]),
          read_callable[, cell_indices, drop = FALSE], max_k, min_cells_group,
          anchor_free_assignment_min, delta_ll_merge_threshold, error_model$unit,
          fit_rows = clone_fit_rows, components = comp_for(scenario), depth = depth_cols)
        z <- run_fit(read_log, "mid")
        if (!is.null(z)) {
          z$sensitivity <- list(low = run_fit(read_log_low, "low"), high = run_fit(read_log_high, "high"))
        }
        return(z)
      }
      if (!length(cell_indices) || !length(analysis_variants)) return(NULL)
      n_cell_fit <- length(cell_indices)
      n_var_fit <- length(analysis_variants)
      if (n_cell_fit < min_cells_group) return(NULL)

      posterior_list <- lapply(list(post0, post1, post2), function(p) {
        p_use <- as.matrix(p[, cell_indices, drop = FALSE])
        p_use[!is.finite(p_use)] <- 1 / 3
        pmax(p_use, 1e-12)
      })
      observed <- MAP_adj[, cell_indices, drop = FALSE] != 3L
      log_prob <- lapply(posterior_list, log)
      for (g in seq_along(log_prob)) log_prob[[g]][!observed] <- 0

      expected_dosage <- posterior_list[[2]] + 2 * posterior_list[[3]]
      expected_dosage[!observed] <- NA_real_
      feature_mat <- t(expected_dosage)
      for (j in seq_len(ncol(feature_mat))) {
        vals <- feature_mat[, j]
        fill <- if (any(is.finite(vals))) stats::median(vals[is.finite(vals)]) else 1
        vals[!is.finite(vals)] <- fill
        feature_mat[, j] <- vals
      }
      unique_features <- nrow(unique(round(feature_mat, 4)))
      max_k_fit <- min(max_k, floor(n_cell_fit / min_cells_group), unique_features)
      max_k_fit <- max(1L, as.integer(max_k_fit))

      fit_one_k <- function(k) {
        if (k == 1L) {
          responsibility <- matrix(1, nrow = n_cell_fit, ncol = 1L)
        } else {
          km <- tryCatch(
            stats::kmeans(feature_mat, centers = k, nstart = 20, iter.max = 100),
            error = function(e) NULL
          )
          if (is.null(km)) return(NULL)
          responsibility <- matrix(0, nrow = n_cell_fit, ncol = k)
          responsibility[cbind(seq_len(n_cell_fit), km$cluster)] <- 1
        }

        genotype <- matrix(0L, nrow = k, ncol = n_var_fit)
        log_likelihood <- -Inf
        for (iteration in seq_len(100L)) {
          for (cluster_idx in seq_len(k)) {
            weights <- responsibility[, cluster_idx]
            for (variant_idx in seq_len(n_var_fit)) {
              scores <- vapply(seq_len(3L), function(g) {
                sum(weights * log_prob[[g]][variant_idx, ])
              }, numeric(1))
              genotype[cluster_idx, variant_idx] <- which.max(scores) - 1L
            }
          }

          mixing <- pmax(colMeans(responsibility), 1e-8)
          mixing <- mixing / sum(mixing)
          log_joint <- matrix(log(mixing), nrow = n_cell_fit, ncol = k, byrow = TRUE)
          for (cluster_idx in seq_len(k)) {
            for (variant_idx in seq_len(n_var_fit)) {
              g <- genotype[cluster_idx, variant_idx] + 1L
              log_joint[, cluster_idx] <- log_joint[, cluster_idx] +
                log_prob[[g]][variant_idx, ]
            }
          }
          row_max <- apply(log_joint, 1, max)
          exp_joint <- exp(log_joint - row_max)
          row_denom <- rowSums(exp_joint)
          new_responsibility <- exp_joint / row_denom
          new_log_likelihood <- sum(row_max + log(row_denom))
          if (is.finite(log_likelihood) && abs(new_log_likelihood - log_likelihood) < 1e-6) {
            responsibility <- new_responsibility
            log_likelihood <- new_log_likelihood
            break
          }
          responsibility <- new_responsibility
          log_likelihood <- new_log_likelihood
        }

        hard_cluster <- max.col(responsibility, ties.method = "first")
        hard_confidence <- apply(responsibility, 1, max)
        confident <- hard_confidence >= anchor_free_assignment_min
        cluster_sizes <- tabulate(hard_cluster[confident], nbins = k)
        if (any(cluster_sizes < min_cells_group)) return(NULL)
        genotype_keys <- apply(genotype, 1, paste, collapse = "|")
        if (anyDuplicated(genotype_keys)) return(NULL)
        entropy <- -sum(responsibility * log(pmax(responsibility, 1e-12)))
        n_parameters <- (k - 1L) + k * n_var_fit
        bic <- -2 * log_likelihood + n_parameters * log(n_cell_fit)
        icl <- bic + 2 * entropy
        list(
          k = k,
          genotype = genotype,
          genotype_keys = genotype_keys,
          responsibility = responsibility,
          hard_cluster = hard_cluster,
          hard_confidence = hard_confidence,
          confident = confident,
          cluster_sizes = cluster_sizes,
          log_likelihood = log_likelihood,
          bic = bic,
          icl = icl
        )
      }

      fits <- Filter(Negate(is.null), lapply(seq_len(max_k_fit), fit_one_k))
      if (!length(fits)) return(NULL)
      fit_table <- data.frame(
        k = vapply(fits, `[[`, integer(1), "k"),
        log_likelihood = vapply(fits, `[[`, numeric(1), "log_likelihood"),
        bic = vapply(fits, `[[`, numeric(1), "bic"),
        icl = vapply(fits, `[[`, numeric(1), "icl"),
        stringsAsFactors = FALSE
      )
      selected <- fits[[which.min(fit_table$icl)]]
      selected$fit_table <- fit_table
      selected
    }

    anchor_free_model <- NULL
    anchor_free_used <- FALSE
    joint_idx <- if (isTRUE(joint_inference)) good_idx else part_idx
    if ((isTRUE(joint_inference) && length(good_idx)) ||
        (isTRUE(anchor_free) && !length(comp_keys) && length(part_idx))) {
      anchor_free_model <- fit_anchor_free_mixture(joint_idx)
      if (isTRUE(joint_inference) && isTRUE(doublet_filter) && !is.null(anchor_free_model)) {
        dbl <- .clone_doublet_components(anchor_free_model, colSums(dp_t, na.rm = TRUE)[joint_idx],
          depth_ratio_min = doublet_depth_ratio, max_frac = doublet_max_frac)
        doublet_audit <- dbl$audit
        if (length(dbl$cells)) {
          doublet_idx <- joint_idx[dbl$cells]
          .vmsg(verbose, "infer_clones: ", length(doublet_idx), " cells in ",
                length(dbl$components), " doublet-like component(s) removed for ", sample_tag)
          joint_idx <- setdiff(joint_idx, doublet_idx)
          good_idx <- setdiff(good_idx, doublet_idx)
          cell_df$good_cell[doublet_idx] <- FALSE
          anchor_free_model <- fit_anchor_free_mixture(joint_idx)
        }
      }
      if (!is.null(anchor_free_model)) {
        anchor_free_used <- TRUE
        comp_keys <- anchor_free_model$genotype_keys
        comp_groups <- lapply(seq_along(comp_keys), function(k) {
          assigned <- anchor_free_model$confident & anchor_free_model$hard_cluster == k
          cells[joint_idx[assigned]]
        })
        names(comp_groups) <- comp_keys
        comp_ids <- sprintf("G%04d", seq_along(comp_keys))
        names(comp_ids) <- comp_keys
        comp_mat <- parse_key_matrix(comp_keys, expected_ncol = length(analysis_variants))
        part_keys <- character(0)
      } else if (isTRUE(joint_inference)) {
        # Failure of a joint model must not silently restore hard-pattern clones.
        comp_keys <- part_keys <- character(0)
        comp_groups <- list(); comp_ids <- character(0)
        comp_mat <- matrix(integer(), 0, length(analysis_variants))
      }
    }

    part_groups <- list()
    part_assignments <- list()
    part_reasons <- list()

    for (pk in part_keys) {
      pvec <- as.integer(strsplit(pk, "\\|", fixed = FALSE)[[1]])
      match_idx <- integer(0)
      if (nrow(comp_mat) > 0) {
        match_idx <- which(apply(comp_mat, 1, function(kvec) {
          ok <- TRUE
          for (j in seq_along(pvec)) {
            if (pvec[j] != 3L && kvec[j] != pvec[j]) {
              ok <- FALSE
              break
            }
          }
          ok
        }))
      }
      if (length(match_idx) == 1) {
        match_key <- comp_keys[[match_idx]]
        part_assignments[[pk]] <- comp_ids[[match_key]]
        part_reasons[[pk]] <- "missing_match_unique"
        comp_groups[[match_key]] <- c(comp_groups[[match_key]], cells[cell_df$key == pk & cell_df$good_cell])
      } else if (length(match_idx) > 1) {
        missing_idx <- which(pvec == 3L)
        cells_pk <- cells[cell_df$key == pk & cell_df$good_cell]
        c_idx_pk <- match(cells_pk, cells)
        c_idx_pk <- c_idx_pk[is.finite(c_idx_pk)]
        if (length(missing_idx) > 0 && length(c_idx_pk) > 0) {
          cand_keys <- comp_keys[match_idx]
          cand_genos <- comp_mat[match_idx, missing_idx, drop = FALSE]
          cand_ll <- rep(0, length(cand_keys))
          has_data <- FALSE
          for (col in seq_along(missing_idx)) {
            m <- missing_idx[col]
            miss_v <- analysis_variants[[m]]
            mu_v <- mu_map[miss_v]
            if (length(mu_v) == 0 || !is.finite(mu_v) || is.na(mu_v)) {
              mu_v <- mu_default
            }
            mu_v <- min(max(mu_v, 1e-6), 1 - 1e-6)
            dp_pk <- DP_mat[m, c_idx_pk]
            ad_pk <- AD_mat[m, c_idx_pk]
            af_pk <- as.numeric(vaf_t[analysis_idx2[[m]], c_idx_pk]) / vaf_scale
            ngt_pk <- if (!is.null(ngt_t)) as.numeric(ngt_t[analysis_idx2[[m]], c_idx_pk]) else NULL
            gq_pk <- if (!is.null(gq_t)) as.numeric(gq_t[analysis_idx2[[m]], c_idx_pk]) else NULL
            callable <- which(callable_mask(af_pk, dp_pk, ngt_pk, gq_pk) & is.finite(ad_pk))
            if (!length(callable)) next
            has_data <- TRUE
            ll <- logL_genotypes(ad_pk[callable], dp_pk[callable], mu_v)
            g_vec <- cand_genos[, col]
            ll_names <- paste0("G", g_vec)
            cand_ll <- cand_ll + ll[ll_names]
          }
          if (has_data) {
            ord <- order(cand_ll, decreasing = TRUE)
            best_key <- cand_keys[ord[1]]
            delta_ll <- if (length(ord) > 1) cand_ll[ord[1]] - cand_ll[ord[2]] else Inf
            if (delta_ll >= delta_ll_missing_assign) {
              part_assignments[[pk]] <- comp_ids[[best_key]]
              part_reasons[[pk]] <- "missing_match_likelihood"
              comp_groups[[best_key]] <- c(comp_groups[[best_key]], cells_pk)
            } else {
              part_assignments[[pk]] <- NA_character_
              part_reasons[[pk]] <- "missing_match_ambiguous"
            }
          } else {
            part_assignments[[pk]] <- NA_character_
            part_reasons[[pk]] <- "missing_match_ambiguous"
          }
        } else {
          part_assignments[[pk]] <- NA_character_
          part_reasons[[pk]] <- "missing_match_ambiguous"
        }
      } else {
        part_assignments[[pk]] <- NA_character_
        part_reasons[[pk]] <- "missing_match_none"
      }
    }

    groups_step5 <- data.frame(
      group_id_step5 = character(0),
      key = character(0),
      n_cells = integer(0),
      is_complete = logical(0),
      parent_complete_group = character(0),
      n_missing_in_key = integer(0),
      stringsAsFactors = FALSE
    )
    for (k in comp_keys) {
      groups_step5 <- rbind(groups_step5, data.frame(
        group_id_step5 = comp_ids[[k]],
        key = k,
        n_cells = length(comp_groups[[k]]),
        is_complete = TRUE,
        parent_complete_group = NA_character_,
        n_missing_in_key = sum(strsplit(k, "\\|", fixed = FALSE)[[1]] == "3"),
        stringsAsFactors = FALSE
    ))
  }

  write_posteriors_csv <- function(path, variants, cells, MAP, conf, DP_mat, AD_mat) {
    if (!length(variants) || !length(cells)) {
      utils::write.csv(data.frame(
        variant_id = character(0),
        cell_id = character(0),
        MAP = integer(0),
        conf = numeric(0),
        dp = numeric(0),
        ad = numeric(0),
        stringsAsFactors = FALSE
      ), path, row.names = FALSE, quote = TRUE)
      return(invisible(path))
    }
    con <- file(path, open = "wt")
    on.exit(close(con), add = TRUE)
    writeLines("variant_id,cell_id,MAP,conf,dp,ad", con)
    for (j in seq_along(cells)) {
      df <- data.frame(
        variant_id = variants,
        cell_id = rep(cells[[j]], length(variants)),
        MAP = as.integer(MAP[, j]),
        conf = as.numeric(conf[, j]),
        dp = as.numeric(DP_mat[, j]),
        ad = as.numeric(AD_mat[, j]),
        stringsAsFactors = FALSE
      )
      utils::write.table(df, con, sep = ",", row.names = FALSE, col.names = FALSE, quote = TRUE)
    }
    invisible(path)
  }
    if (length(part_groups)) {
      part_ids <- sprintf("G%04d", seq_along(part_groups) + length(comp_keys))
      names(part_ids) <- names(part_groups)
      for (pk in names(part_groups)) {
        groups_step5 <- rbind(groups_step5, data.frame(
          group_id_step5 = part_ids[[pk]],
          key = pk,
          n_cells = length(part_groups[[pk]]),
          is_complete = FALSE,
          parent_complete_group = NA_character_,
          n_missing_in_key = sum(strsplit(pk, "\\|", fixed = FALSE)[[1]] == "3"),
          stringsAsFactors = FALSE
        ))
      }
    }

    cell_to_group <- data.frame(
      cell_id = cells,
      group_id_step5 = NA_character_,
      key = keys,
      is_complete = is_complete,
      assignment_reason = NA_character_,
      stringsAsFactors = FALSE
    )
    for (k in comp_keys) {
      cid <- comp_ids[[k]]
      member_idx <- cell_to_group$cell_id %in% comp_groups[[k]] & cell_df$good_cell
      cell_to_group$group_id_step5[member_idx] <- cid
      cell_to_group$assignment_reason[member_idx] <- if (isTRUE(anchor_free_used)) {
        "anchor_free_likelihood"
      } else {
        "complete_key"
      }
    }
    for (pk in names(part_assignments)) {
      if (!is.na(part_assignments[[pk]])) {
        cell_to_group$group_id_step5[cell_to_group$key == pk & cell_df$good_cell] <- part_assignments[[pk]]
        cell_to_group$assignment_reason[cell_to_group$key == pk & cell_df$good_cell] <- part_reasons[[pk]]
      } else {
        cell_to_group$assignment_reason[cell_to_group$key == pk & cell_df$good_cell] <- part_reasons[[pk]]
      }
    }
    if (length(part_groups)) {
      for (pk in names(part_groups)) {
        if (is.na(part_assignments[[pk]])) {
          gid <- part_ids[[pk]]
          cell_to_group$group_id_step5[cell_to_group$key == pk & cell_df$good_cell] <- gid
          cell_to_group$assignment_reason[cell_to_group$key == pk & cell_df$good_cell] <- part_reasons[[pk]]
        }
      }
    }
    cell_to_group$group_id_step5[!cell_df$good_cell] <- "unassigned_low_quality"
    cell_to_group$assignment_reason[!cell_df$good_cell] <- "unassigned_low_quality"
    if (length(doublet_idx)) cell_to_group$assignment_reason[doublet_idx] <- "unassigned_doublet_suspect"

    infer_cn_fallback_groups <- function() {
      cnv_rd_local <- as.data.frame(SummarizedExperiment::rowData(cnv_t))
      arm_rows <- arm_boundaries_df
      arm_cn_local <- matrix(
        NA_real_, nrow = nrow(arm_rows), ncol = length(cells),
        dimnames = list(arm_rows$arm_label, cells)
      )
      for (arm_idx in seq_len(nrow(arm_rows))) {
        overlaps <- which(
          as.character(cnv_rd_local[[cnv_chr_col]]) == arm_rows$chrom[[arm_idx]] &
            as.numeric(cnv_rd_local[[cnv_start_col]]) <= arm_rows$end[[arm_idx]] &
            as.numeric(cnv_rd_local[[cnv_end_col]]) >= arm_rows$start[[arm_idx]]
        )
        if (length(overlaps)) {
          arm_cn_local[arm_idx, ] <- apply(
            cnv_cn_t[overlaps, , drop = FALSE], 2,
            function(x) if (any(is.finite(x))) stats::median(x[is.finite(x)]) else NA_real_
          )
        }
      }

      finite_frac <- rowMeans(is.finite(arm_cn_local))
      state <- matrix(NA_integer_, nrow = nrow(arm_cn_local), ncol = ncol(arm_cn_local),
                      dimnames = dimnames(arm_cn_local))
      state[is.finite(arm_cn_local) & arm_cn_local < 0.5] <- 0L
      state[is.finite(arm_cn_local) & arm_cn_local >= 0.5 & arm_cn_local < 1.5] <- 1L
      state[is.finite(arm_cn_local) & arm_cn_local >= 1.5 & arm_cn_local < 2.6] <- 2L
      state[is.finite(arm_cn_local) & arm_cn_local >= 2.6] <- 3L

      min_profile_cells <- max(
        min_cells_group,
        as.integer(ceiling(cn_fallback_min_clone_frac * length(cells)))
      )
      informative <- vapply(seq_len(nrow(state)), function(i) {
        if (!is.finite(finite_frac[[i]]) || finite_frac[[i]] < cn_fallback_callable_min) return(FALSE)
        tab <- sort(table(state[i, ]), decreasing = TRUE)
        length(tab) >= 2L && sum(tab >= min_profile_cells) >= 2L
      }, logical(1))
      if (!any(informative)) return(NULL)

      state_use <- state[informative, , drop = FALSE]
      pattern <- apply(state_use, 2, function(x) {
        paste(ifelse(is.na(x), "X", as.character(x)), collapse = "|")
      })
      pattern_counts <- sort(table(pattern), decreasing = TRUE)
      candidate_patterns <- names(pattern_counts[pattern_counts >= min_profile_cells])
      if (length(candidate_patterns) < 2L) return(NULL)

      parse_cn_pattern <- function(x) strsplit(x, "|", fixed = TRUE)[[1]]
      cn_distance <- function(a, b) {
        av <- parse_cn_pattern(a)
        bv <- parse_cn_pattern(b)
        observed <- av != "X" & bv != "X"
        if (!any(observed)) return(Inf)
        sum(av[observed] != bv[observed])
      }
      selected <- candidate_patterns[[1]]
      if (length(candidate_patterns) > 1L) {
        for (candidate in candidate_patterns[-1]) {
          distances <- vapply(selected, function(existing) {
            cn_distance(candidate, existing)
          }, numeric(1))
          if (all(distances >= cn_fallback_min_arms)) selected <- c(selected, candidate)
          if (length(selected) >= cn_fallback_max_k) break
        }
      }
      if (length(selected) < 2L) return(NULL)

      assignments <- rep(NA_integer_, length(cells))
      for (cell_idx_local in seq_along(cells)) {
        distances <- vapply(selected, function(candidate) {
          cn_distance(pattern[[cell_idx_local]], candidate)
        }, numeric(1))
        best <- which(distances == min(distances))
        if (length(best) == 1L && is.finite(distances[[best]])) assignments[[cell_idx_local]] <- best
      }
      group_cells_local <- lapply(seq_along(selected), function(k) cells[which(assignments == k)])
      group_sizes_local <- lengths(group_cells_local)
      keep <- group_sizes_local >= min_profile_cells
      selected <- selected[keep]
      group_cells_local <- group_cells_local[keep]
      if (length(selected) < 2L) return(NULL)
      names(group_cells_local) <- selected
      list(
        keys = selected,
        cells = group_cells_local,
        informative_arms = rownames(state_use),
        arm_states = state_use
      )
    }

    inference_source <- if (isTRUE(joint_inference)) "snv_joint_read_likelihood" else if (isTRUE(anchor_free_used)) "snv_anchor_free" else "snv_complete_anchor"
    resolution_status <- "resolved"
    baseline_only <- FALSE
    cn_fallback_result <- NULL
    cn_split_evidence <- data.frame()

    # Preserve supported CN populations even when they share an SNV genotype.
    # This is a conservative refinement, not a phylogeny or a per-segment noise fit.
    if (isTRUE(joint_inference) && isTRUE(cn_fallback) && nrow(groups_step5) && length(analysis_variants)) {
      cn_proposal <- infer_cn_fallback_groups()
      if (!is.null(cn_proposal)) for (i in seq_len(nrow(groups_step5))) {
        gid <- groups_step5$group_id_step5[i]
        members <- cell_to_group$cell_id[which(cell_to_group$group_id_step5 == gid)]
        parts <- lapply(cn_proposal$cells, intersect, y = members)
        parts <- parts[lengths(parts) >= max(20L, clone_candidate_min_cells)]
        if (length(parts) < 2L || sum(lengths(parts)) / length(members) < 0.9 ||
            nrow(groups_step5) + length(parts) - 1L > max_k) next
        states <- lapply(parts, function(cc) {
          apply(cn_proposal$arm_states[, match(cc, cells), drop = FALSE], 1, function(x) {
            tab <- table(x)
            if (sum(tab) < 20 || max(tab) / sum(tab) < 0.9) return(NA_character_)
            names(tab)[which.max(tab)]
          })
        })
        pairs <- utils::combn(seq_along(parts), 2)
        separated <- apply(pairs, 2, function(p) {
          sum(!is.na(states[[p[1]]]) & !is.na(states[[p[2]]]) &
                states[[p[1]]] != states[[p[2]]], na.rm = TRUE) >= max(2L, cn_fallback_min_arms)
        })
        if (!all(separated)) next
        ord <- order(lengths(parts), decreasing = TRUE); parts <- parts[ord]; states <- states[ord]
        # Ambiguous CN cells remain unassigned, rather than manufacturing a third group.
        ambiguous <- setdiff(members, unlist(parts, use.names = FALSE))
        cell_to_group$group_id_step5[cell_to_group$cell_id %in% ambiguous] <- "unassigned_low_quality"
        cell_to_group$assignment_reason[cell_to_group$cell_id %in% ambiguous] <- "cn_split_ambiguous"
        template <- groups_step5[i, , drop = FALSE]
        for (j in seq_along(parts)) {
          id <- if (j == 1L) gid else paste0(gid, "_CN", j)
          row <- template; row$group_id_step5 <- id; row$n_cells <- length(parts[[j]])
          if (j == 1L) groups_step5[i, ] <- row else groups_step5 <- rbind(groups_step5, row)
          cc <- cell_to_group$cell_id %in% parts[[j]]
          cell_to_group$group_id_step5[cc] <- id
          cell_to_group$assignment_reason[cc] <- "joint_read_and_supported_cn"
          cn_split_evidence <- rbind(cn_split_evidence, data.frame(group_id_step5 = id,
            arm = names(states[[j]]), state = unname(states[[j]]), n_cells = length(parts[[j]]),
            min_state_fraction = 0.9, stringsAsFactors = FALSE))
        }
      }
      if (nrow(cn_split_evidence)) inference_source <- "snv_joint_read_likelihood_with_cn"
    }

    if (!nrow(groups_step5) && isTRUE(no_analysis_variants) && isTRUE(cn_fallback)) {
      cn_fallback_result <- infer_cn_fallback_groups()
      if (!is.null(cn_fallback_result)) {
        cn_keys <- cn_fallback_result$keys
        cn_ids <- sprintf("G%04d", seq_along(cn_keys))
        names(cn_ids) <- cn_keys
        groups_step5 <- do.call(rbind, lapply(seq_along(cn_keys), function(k) {
          data.frame(
            group_id_step5 = cn_ids[[k]],
            key = paste0("CN:", cn_keys[[k]]),
            n_cells = length(cn_fallback_result$cells[[k]]),
            is_complete = TRUE,
            parent_complete_group = NA_character_,
            n_missing_in_key = 0L,
            stringsAsFactors = FALSE
          )
        }))
        cell_to_group$group_id_step5 <- "unassigned_low_quality"
        cell_to_group$assignment_reason <- "cn_fallback_ambiguous"
        for (k in seq_along(cn_keys)) {
          idx <- cell_to_group$cell_id %in% cn_fallback_result$cells[[k]]
          cell_to_group$group_id_step5[idx] <- cn_ids[[k]]
          cell_to_group$assignment_reason[idx] <- "cn_fallback"
        }
        inference_source <- "cn_fallback"
      }
    }

    if (!nrow(groups_step5) && isTRUE(baseline_clone)) {
      baseline_only <- TRUE
      inference_source <- if (isTRUE(no_analysis_variants)) {
        "baseline_no_clone_variants"
      } else {
        "baseline_no_supported_anchor"
      }
      resolution_status <- "baseline_only"
      baseline_key <- if (length(analysis_variants)) {
        paste(rep(3L, length(analysis_variants)), collapse = "|")
      } else {
        "NO_VARIANTS"
      }
      groups_step5 <- data.frame(
        group_id_step5 = "G_BASELINE",
        key = baseline_key,
        n_cells = length(cells),
        is_complete = FALSE,
        parent_complete_group = NA_character_,
        n_missing_in_key = length(analysis_variants),
        stringsAsFactors = FALSE
      )
      cell_to_group$group_id_step5 <- "G_BASELINE"
      cell_to_group$assignment_reason <- inference_source
    }

    cell_to_group_step5 <- cell_to_group

    # Step 6 merge
    groups_use <- groups_step5
    group_ids <- groups_use$group_id_step5
    group_keys <- setNames(groups_use$key, groups_use$group_id_step5)
    group_complete <- setNames(groups_use$is_complete, groups_use$group_id_step5)
    group_cells <- lapply(group_ids, function(gid) {
      cell_to_group$cell_id[which(cell_to_group$group_id_step5 %in% gid)]
    })
    names(group_cells) <- group_ids
    group_sizes <- setNames(groups_use$n_cells, group_ids)

    key_mat <- parse_key_matrix(group_keys[group_ids], expected_ncol = length(analysis_variants))
    rownames(key_mat) <- group_ids

    parent <- setNames(group_ids, group_ids)
    size_map <- setNames(group_sizes, group_ids)
    find_parent <- function(x) {
      while (parent[[x]] != x) {
        parent[[x]] <- parent[[parent[[x]]]]
        x <- parent[[x]]
      }
      x
    }

    cn_state_summary <- function(cn_vals, min_cells = 20) {
      vals <- cn_vals[is.finite(cn_vals)]
      n_obs <- length(vals)
      if (n_obs < min_cells) return(list(state = "uncertain", conf = NA_real_, n_obs = n_obs))
      state <- ifelse(vals < 0.5, "CN0",
                      ifelse(vals < 1.5, "CN1",
                             ifelse(vals < 2.6, "CN2", "CN3P")))
      tab <- table(state)
      state_mode <- names(tab)[which.max(tab)]
      conf <- max(tab) / n_obs
      list(state = state_mode, conf = conf, n_obs = n_obs)
    }
    get_cn_state_for_cells <- function(split_idx, cell_indices) {
      source <- "none"
      cell_indices <- cell_indices[is.finite(cell_indices)]
      if (!is.na(seg_idx_map[analysis_variants[[split_idx]]])) {
        source <- "segment"
        cn_vals <- cnv_cn_t[seg_idx_map[analysis_variants[[split_idx]]], cell_indices]
      } else if (!is.na(variant_arm_map[analysis_variants[[split_idx]]]) &&
                 variant_arm_map[analysis_variants[[split_idx]]] %in% rownames(arm_cn)) {
        source <- "arm"
        cn_vals <- arm_cn[variant_arm_map[analysis_variants[[split_idx]]], cell_indices]
      } else {
        cn_vals <- rep(NA_real_, length(cell_indices))
      }
      info <- cn_state_summary(cn_vals)
      info$source <- source
      info
    }
    cn_states_incompatible <- function(stateA, stateB) {
      if (stateA == "uncertain" || stateB == "uncertain") return(FALSE)
      if (stateA == stateB) return(FALSE)
      low_states <- c("CN0", "CN1")
      high_states <- c("CN2", "CN3P")
      (stateA %in% low_states && stateB %in% high_states) ||
        (stateB %in% low_states && stateA %in% high_states)
    }

    # Build arm CN matrix for tumor cells
    cnv_rd_s <- as.data.frame(SummarizedExperiment::rowData(cnv_t))
    arm_labels <- unique(arm_boundaries_df$arm_label)
    arm_cn <- matrix(NA_real_, nrow = length(arm_labels), ncol = length(cells),
                     dimnames = list(arm_labels, cells))
    for (k in seq_len(nrow(arm_boundaries_df))) {
      chr <- arm_boundaries_df$chrom[k]
      a_start <- arm_boundaries_df$start[k]
      a_end <- arm_boundaries_df$end[k]
      arm_label <- arm_boundaries_df$arm_label[k]
      seg_idx_arm <- which(cnv_rd_s[[cnv_chr_col]] == chr &
                             cnv_rd_s[[cnv_start_col]] <= a_end &
                             cnv_rd_s[[cnv_end_col]] >= a_start)
      if (length(seg_idx_arm) > 0) {
        arm_cn[arm_label, ] <- apply(cnv_cn_t[seg_idx_arm, , drop = FALSE], 2, median)
      }
    }

    merge_log <- data.frame(
      groupA = character(0),
      groupB = character(0),
      split_locus = character(0),
      CN_state_summary = character(0),
      CN_conflict_flag = logical(0),
      mu_v = numeric(0),
      DeltaLL = numeric(0),
      decision = character(0),
      stringsAsFactors = FALSE
    )

    candidates <- list()
    if (!isTRUE(joint_inference) && length(group_ids) >= 2) {
      for (i in seq_len(length(group_ids) - 1)) {
        for (j in (i + 1):length(group_ids)) {
          g1 <- group_ids[[i]]
          g2 <- group_ids[[j]]
          k1 <- key_mat[g1, ]
          k2 <- key_mat[g2, ]
          dist <- 0
          split_idx <- NA_integer_
          for (v in seq_along(k1)) {
            if (k1[v] != 3L && k2[v] != 3L && k1[v] != k2[v]) {
              dist <- dist + 1
              split_idx <- v
              if (dist > 1) break
            }
          }
          if (dist == 1) {
            candidates[[length(candidates) + 1]] <- list(g1 = g1, g2 = g2, split_idx = split_idx)
          }
        }
      }
    }

    if (length(candidates)) {
      for (cand in candidates) {
        g1 <- cand$g1; g2 <- cand$g2; split_idx <- cand$split_idx
        v_id <- analysis_variants[[split_idx]]
        cells1 <- group_cells[[g1]]
        cells2 <- group_cells[[g2]]
        c_idx1 <- match(cells1, cells)
        c_idx2 <- match(cells2, cells)
        dp1 <- DP_mat[split_idx, c_idx1]
        ad1 <- AD_mat[split_idx, c_idx1]
        dp2 <- DP_mat[split_idx, c_idx2]
        ad2 <- AD_mat[split_idx, c_idx2]
        af1 <- as.numeric(vaf_t[analysis_idx2[[split_idx]], c_idx1]) / vaf_scale
        af2 <- as.numeric(vaf_t[analysis_idx2[[split_idx]], c_idx2]) / vaf_scale
        ngt1 <- if (!is.null(ngt_t)) as.numeric(ngt_t[analysis_idx2[[split_idx]], c_idx1]) else NULL
        ngt2 <- if (!is.null(ngt_t)) as.numeric(ngt_t[analysis_idx2[[split_idx]], c_idx2]) else NULL
        gq1 <- if (!is.null(gq_t)) as.numeric(gq_t[analysis_idx2[[split_idx]], c_idx1]) else NULL
        gq2 <- if (!is.null(gq_t)) as.numeric(gq_t[analysis_idx2[[split_idx]], c_idx2]) else NULL

        cnA <- get_cn_state_for_cells(split_idx, c_idx1)
        cnB <- get_cn_state_for_cells(split_idx, c_idx2)
        cn_conflict <- cn_states_incompatible(cnA$state, cnB$state)

        idx1 <- which(callable_mask(af1, dp1, ngt1, gq1) & is.finite(ad1))
        idx2 <- which(callable_mask(af2, dp2, ngt2, gq2) & is.finite(ad2))
        if (!length(idx1) || !length(idx2)) {
          merge_log <- rbind(merge_log, data.frame(
            groupA = g1,
            groupB = g2,
            split_locus = v_id,
            CN_state_summary = sprintf(
              "A=%s(%.2f,n=%d,%s) | B=%s(%.2f,n=%d,%s)",
              cnA$state, cnA$conf, cnA$n_obs, cnA$source,
              cnB$state, cnB$conf, cnB$n_obs, cnB$source
            ),
            CN_conflict_flag = cn_conflict,
            mu_v = NA_real_,
            DeltaLL = NA_real_,
            decision = "keep_insufficient_dp",
            stringsAsFactors = FALSE
          ))
          next
        }

        k1 <- ad1[idx1]; d1 <- dp1[idx1]
        k2 <- ad2[idx2]; d2 <- dp2[idx2]
        mu_v <- mu_map[v_id]
        if (length(mu_v) == 0 || !is.finite(mu_v) || is.na(mu_v)) mu_v <- mu_default
        mu_v <- min(max(mu_v, 1e-6), 1 - 1e-6)

        logL_per_cell <- function(k, d, mu_v) {
          log_bin0 <- dbinom(k, d, epsilon, log = TRUE)
          log_bin2 <- dbinom(k, d, 1 - epsilon, log = TRUE)
          log_bb05 <- log_beta_binom(k, d, 0.5, rho)
          log_het <- vapply(seq_along(k), function(ii) {
            log_sum_exp(c(
              log(1 - mu_v) + log_bb05[ii],
              log(mu_v / 2) + log_bin0[ii],
              log(mu_v / 2) + log_bin2[ii]
            ))
          }, numeric(1))
          list(G0 = log_bin0, G1 = log_het, G2 = log_bin2)
        }
        log_mix_sum <- function(ll_a, ll_b, pi) {
          log_pi <- log(pi)
          log_1pi <- log(1 - pi)
          m <- pmax(log_pi + ll_a, log_1pi + ll_b)
          sum(m + log(exp(log_pi + ll_a - m) + exp(log_1pi + ll_b - m)))
        }

        k_all <- c(k1, k2)
        d_all <- c(d1, d2)
        ll_cell <- logL_per_cell(k_all, d_all, mu_v)
        ll0 <- sum(ll_cell$G0)
        ll1 <- sum(ll_cell$G1)
        ll2 <- sum(ll_cell$G2)
        ll_h0 <- max(c(ll0, ll1, ll2))

        geno_names <- c("G0", "G1", "G2")
        pis <- seq(0.05, 0.95, by = 0.05)
        ll_h1 <- -Inf
        for (ga in geno_names) {
          for (gb in geno_names) {
            if (ga == gb) next
            ll_a <- ll_cell[[ga]]
            ll_b <- ll_cell[[gb]]
            for (pi in pis) {
              ll_mix <- log_mix_sum(ll_a, ll_b, pi)
              if (ll_mix > ll_h1) ll_h1 <- ll_mix
            }
          }
        }
        delta_ll <- ll_h1 - ll_h0
        decision <- "keep"
        sizeA <- group_sizes[[g1]]
        sizeB <- group_sizes[[g2]]
        small_complete <- (sizeA < min_cells_group && isTRUE(group_complete[[g1]])) ||
          (sizeB < min_cells_group && isTRUE(group_complete[[g2]]))
        if (delta_ll < delta_ll_merge_threshold || (small_complete && delta_ll < small_group_delta_ll)) {
          decision <- "merge"
          pA <- find_parent(g1); pB <- find_parent(g2)
          if (pA != pB) {
            if (size_map[[pA]] >= size_map[[pB]]) {
              parent[[pB]] <- pA
              size_map[[pA]] <- size_map[[pA]] + size_map[[pB]]
            } else {
              parent[[pA]] <- pB
              size_map[[pB]] <- size_map[[pB]] + size_map[[pA]]
            }
          }
        }
        cn_summary_str <- sprintf(
          "A=%s(%.2f,n=%d,%s) | B=%s(%.2f,n=%d,%s)",
          cnA$state, cnA$conf, cnA$n_obs, cnA$source,
          cnB$state, cnB$conf, cnB$n_obs, cnB$source
        )
        merge_log <- rbind(merge_log, data.frame(
          groupA = g1,
          groupB = g2,
          split_locus = v_id,
          CN_state_summary = cn_summary_str,
          CN_conflict_flag = cn_conflict,
          mu_v = mu_v,
          DeltaLL = delta_ll,
          decision = decision,
          stringsAsFactors = FALSE
        ))
      }
    }

    clone_id <- setNames(vapply(group_ids, find_parent, character(1)), group_ids)
    unique_clones <- unique(clone_id)
    clone_map <- setNames(sprintf("C%04d", seq_along(unique_clones)), unique_clones)

    cell_to_group$clone_id_final <- ifelse(
      cell_to_group$group_id_step5 %in% group_ids,
      clone_map[clone_id[cell_to_group$group_id_step5]],
      "unassigned_low_quality"
    )

    clone_id_for_group <- clone_map[clone_id[group_ids]]
    clone_has_complete <- tapply(group_complete[group_ids], clone_id_for_group, any)
    clone_has_complete[is.na(clone_has_complete)] <- FALSE

    # Reassign small clones to nearest parent (dist==1)
    clone_cell_counts <- table(cell_to_group$clone_id_final)
    clone_ids_all <- names(clone_cell_counts)
    clone_ids_all <- clone_ids_all[clone_ids_all != "unassigned_low_quality"]
    clone_key_map <- setNames(rep(NA_character_, length(clone_ids_all)), clone_ids_all)
    for (cid in clone_ids_all) {
      gids <- cell_to_group$group_id_step5[cell_to_group$clone_id_final == cid]
      keys <- group_keys[gids]
      if (length(keys)) clone_key_map[[cid]] <- names(sort(table(keys), decreasing = TRUE))[1]
    }
    dist_keys <- function(k1, k2) {
      if (is.na(k1) || is.na(k2)) return(Inf)
      v1 <- as.integer(strsplit(k1, "\\|", fixed = FALSE)[[1]])
      v2 <- as.integer(strsplit(k2, "\\|", fixed = FALSE)[[1]])
      sum(v1 != 3L & v2 != 3L & v1 != v2)
    }
    small_clones <- clone_ids_all[clone_cell_counts[clone_ids_all] < min_cells_group &
                                   clone_has_complete[clone_ids_all]]
    large_clones <- clone_ids_all[clone_cell_counts[clone_ids_all] >= min_cells_group &
                                   clone_has_complete[clone_ids_all]]
    if (length(small_clones) && length(large_clones)) {
      for (sc in small_clones) {
        key_sc <- clone_key_map[[sc]]
        dists <- sapply(large_clones, function(lc) dist_keys(key_sc, clone_key_map[[lc]]))
        candidates <- large_clones[dists == 1]
        if (length(candidates)) {
          best <- candidates[which.max(clone_cell_counts[candidates])]
          idx <- cell_to_group$clone_id_final == sc
          cell_to_group$clone_id_final[idx] <- best
          cell_to_group$assignment_reason[idx] <-
            paste(cell_to_group$assignment_reason[idx], "reassigned_small_clone_dist1", sep = ";")
        }
      }
    }

    clone_id_for_group_final <- setNames(rep(NA_character_, length(group_ids)), group_ids)
    for (gid in group_ids) {
      group_idx <- which(cell_to_group$group_id_step5 %in% gid)
      vals <- unique(cell_to_group$clone_id_final[group_idx])
      vals <- vals[!is.na(vals) & nzchar(vals)]
      if (length(vals)) clone_id_for_group_final[[gid]] <- vals[1]
    }
    clone_has_complete_final <- tapply(group_complete[group_ids], clone_id_for_group_final[group_ids], any)
    clone_has_complete_final[is.na(clone_has_complete_final)] <- FALSE
    if (!length(clone_has_complete_final)) clone_has_complete_final <- setNames(logical(0), character(0))
    missing_clone_ids <- setdiff(unique(cell_to_group$clone_id_final), names(clone_has_complete_final))
    if (length(missing_clone_ids)) clone_has_complete_final[missing_clone_ids] <- FALSE

    clone_cell_counts <- table(cell_to_group$clone_id_final)
    small_clones <- names(clone_cell_counts[clone_cell_counts < min_cells_group])
    small_clones <- setdiff(small_clones, "unassigned_low_quality")
    small_clones <- small_clones[clone_has_complete_final[small_clones]]
    if (!isTRUE(no_analysis_variants) && length(small_clones)) {
      idx <- cell_to_group$clone_id_final %in% small_clones
      cell_to_group$assignment_reason[idx] <-
        paste(cell_to_group$assignment_reason[idx], "dropped_small_clone", sep = ";")
      cell_to_group$clone_id_final[idx] <- "unassigned_low_quality"
    }

    clone_cell_counts <- table(cell_to_group$clone_id_final)
    clone_ids_final <- setdiff(names(clone_cell_counts), "unassigned_low_quality")
    if (isTRUE(baseline_only)) {
      true_clone_ids <- clone_ids_final
    } else if (isTRUE(no_analysis_variants)) {
      true_clone_ids <- clone_ids_final[clone_has_complete_final[clone_ids_final]]
    } else {
      true_clone_ids <- clone_ids_final[clone_has_complete_final[clone_ids_final] &
                                          clone_cell_counts[clone_ids_final] >= min_cells_group]
    }

    primary_complete_group <- setNames(rep(NA_character_, length(true_clone_ids)), true_clone_ids)
    if (length(true_clone_ids)) {
      for (cid in true_clone_ids) {
        if (isTRUE(baseline_only)) {
          primary_complete_group[[cid]] <- "G_BASELINE"
          next
        }
        g_in_clone <- group_ids[clone_id_for_group_final == cid & group_complete[group_ids]]
        if (length(g_in_clone)) {
          sizes <- group_sizes[g_in_clone]
          primary_complete_group[[cid]] <- g_in_clone[which.max(sizes)]
        }
      }
    }

    cell_to_group$is_true_clone <- FALSE
    if (length(true_clone_ids)) {
      for (cid in true_clone_ids) {
        gid_true <- primary_complete_group[[cid]]
        if (!is.na(gid_true)) {
          idx <- cell_to_group$group_id_step5 %in% gid_true & cell_to_group$clone_id_final %in% cid
          cell_to_group$is_true_clone[idx] <- TRUE
        }
      }
    }
    cell_to_group$parent_true_clone <- ifelse(
      cell_to_group$clone_id_final %in% true_clone_ids,
      cell_to_group$clone_id_final,
      NA_character_
    )
    cell_to_group$assignment_reason <- ifelse(
      cell_to_group$group_id_step5 %in% group_ids & !cell_to_group$is_true_clone,
      paste(cell_to_group$assignment_reason, "ado_merge", sep = ";"),
      cell_to_group$assignment_reason
    )

    clone_summary <- data.frame(
      clone_id_final = clone_ids_final,
      n_cells = as.integer(clone_cell_counts[clone_ids_final]),
      genotype_key = rep(NA_character_, length(clone_ids_final)),
      n_ado_children = rep(NA_integer_, length(clone_ids_final)),
      CN_conflict_flag = rep(FALSE, length(clone_ids_final)),
      is_resolved = rep(!baseline_only, length(clone_ids_final)),
      inference_source = rep(inference_source, length(clone_ids_final)),
      resolution_status = rep(resolution_status, length(clone_ids_final)),
      stringsAsFactors = FALSE
    )
    split_evidence <- data.frame()
    if (isTRUE(joint_inference) && !is.null(anchor_free_model) && !baseline_only) {
      z <- anchor_free_model
      # Match components through their cell assignments, not numeric labels.
      stable <- rep(TRUE, z$k)
      sensitivity_jaccard_min <- rep(NA_real_, z$k)
      sensitivity_scenarios_evaluated <- integer(z$k)
      for (other in z$sensitivity) {
        # A global sensitivity-fit failure is not clone-specific evidence of
        # non-resolution. Only compare scenarios that produced a valid model.
        if (is.null(other)) next
        for (a in seq_len(z$k)) {
          ii <- which(z$hard_cluster == a & z$confident)
          b <- if (length(ii)) which.max(tabulate(other$hard_cluster[ii], nbins = other$k)) else NA_integer_
          jj <- if (!is.na(b)) which(other$hard_cluster == b & other$confident) else integer()
          jaccard <- length(intersect(ii, jj)) / max(1, length(union(ii, jj)))
          sensitivity_scenarios_evaluated[a] <- sensitivity_scenarios_evaluated[a] + 1L
          sensitivity_jaccard_min[a] <- if (is.na(sensitivity_jaccard_min[a])) {
            jaccard
          } else {
            min(sensitivity_jaccard_min[a], jaccard)
          }
          stable[a] <- stable[a] && jaccard >= clone_resolution_jaccard_min
        }
      }
      for (i in seq_len(nrow(clone_summary))) {
        cid <- clone_summary$clone_id_final[i]
        gids <- group_ids[which(clone_id_for_group_final == cid)]
        a <- match(group_keys[gids[1]], z$genotype_keys)
        if (is.na(a)) next
        candidate <- !stable[a] || (z$k > 1L && clone_summary$n_cells[i] < clone_candidate_min_cells)
        clone_summary$is_resolved[i] <- !candidate
        clone_summary$resolution_status[i] <- if (candidate) "candidate_subclone" else "resolved"
        member <- which(cell_to_group$clone_id_final == cid)
        # Explicit per-variant comparisons avoid recycling over component rows.
        distinct <- if (z$k > 1) which(vapply(seq_len(ncol(z$genotype)),
          function(v) any(z$genotype[-a, v] != z$genotype[a, v]), logical(1))) else integer()
        use <- if (length(distinct)) distinct else seq_along(analysis_variants)
        for (v in use) split_evidence <- rbind(split_evidence, data.frame(
          clone_id_final = cid, variant_id = analysis_variants[v],
          genotype = c("WT", "HET", "HOM", "MISSING", "HOMDEL")[z$genotype[a, v] + 1L],
          distinguishes_clone = v %in% distinct,
          callable_cells = sum(read_callable[v, member]), n_cells = length(member),
          assignment_confidence = median(z$hard_confidence[z$hard_cluster == a]),
          dropout_stable = stable[a],
          sensitivity_jaccard_min = sensitivity_jaccard_min[a],
          sensitivity_scenarios_evaluated = sensitivity_scenarios_evaluated[a],
          status = clone_summary$resolution_status[i],
          stringsAsFactors = FALSE))
      }
      if (any(!clone_summary$is_resolved)) resolution_status <- "contains_candidates"
      cell_to_group$assignment_confidence <- NA_real_
      cell_to_group$assignment_confidence[joint_idx] <- z$hard_confidence
    }
    if (length(analysis_variants) && !isTRUE(baseline_only)) {
      for (i in seq_len(nrow(clone_summary))) {
        cid <- clone_summary$clone_id_final[i]
        gids <- cell_to_group$group_id_step5[cell_to_group$clone_id_final == cid]
        keys <- group_keys[gids]
        if (length(keys)) {
          key_counts <- sort(table(keys), decreasing = TRUE)
          key_names <- names(key_counts)
          key_missing <- vapply(key_names, function(k) sum(strsplit(k, "\\|", fixed = FALSE)[[1]] == "3"), integer(1))
          min_missing <- min(key_missing)
          cand <- key_names[key_missing == min_missing]
          cand_counts <- key_counts[cand]
          clone_summary$genotype_key[i] <- names(cand_counts)[which.max(cand_counts)]
        }
      }
    }
    if ((isTRUE(no_analysis_variants) || isTRUE(baseline_only)) && nrow(clone_summary)) {
      clone_summary$genotype_key[] <- NA_character_
    }
    if (nrow(split_evidence)) {
      split_evidence$cn_state <- "unavailable"
      split_evidence$cn_confidence <- NA_real_
      split_evidence$cn_callable_cells <- 0L
      split_evidence$drop_alt <- error_model$drop_alt[match(split_evidence$variant_id, error_model$variant_id)]
      split_evidence$drop_ref <- error_model$drop_ref[match(split_evidence$variant_id, error_model$variant_id)]
      split_evidence$model_score <- anchor_free_model$score
      split_evidence$score_gain_over_one_clone <- {
        one <- anchor_free_model$fit_table$score[anchor_free_model$fit_table$k == 1]
        if (length(one)) min(one) - anchor_free_model$score else NA_real_
      }
      for (i in seq_len(nrow(split_evidence))) {
        vi <- match(split_evidence$variant_id[i], analysis_variants)
        cc <- which(cell_to_group$clone_id_final == split_evidence$clone_id_final[i])
        info <- get_cn_state_for_cells(vi, cc)
        split_evidence$cn_state[i] <- info$state
        split_evidence$cn_confidence[i] <- info$conf
        split_evidence$cn_callable_cells[i] <- info$n_obs
      }
    }
    n_ado_children <- sapply(clone_summary$clone_id_final, function(cid) {
      gids <- cell_to_group$group_id_step5[cell_to_group$clone_id_final == cid]
      length(unique(gids)) - 1
    })
    clone_summary$n_ado_children <- n_ado_children
    if (nrow(merge_log) > 0 && "CN_conflict_flag" %in% colnames(merge_log)) {
      conflict_rows <- merge_log$decision == "merge" & merge_log$CN_conflict_flag
      if (any(conflict_rows, na.rm = TRUE)) {
        for (i in which(conflict_rows)) {
          gidA <- merge_log$groupA[i]
          gidB <- merge_log$groupB[i]
          cloneA <- clone_id_for_group_final[gidA]
          cloneB <- clone_id_for_group_final[gidB]
          if (!is.na(cloneA) && !is.na(cloneB) && cloneA == cloneB) {
            clone_summary$CN_conflict_flag[clone_summary$clone_id_final == cloneA] <- TRUE
          }
        }
      }
    }

    # Build clone genotypes (unprefixed) for outputs/plots
    geno_mat_local <- NULL
    if (nrow(clone_summary)) {
      geno_mat_local <- matrix(NA_integer_, nrow = length(analysis_variants), ncol = nrow(clone_summary),
                               dimnames = list(analysis_variants, clone_summary$clone_id_final))
      for (i in seq_len(nrow(clone_summary))) {
        key <- clone_summary$genotype_key[i]
        if (!is.na(key) && nzchar(key)) {
          geno_vec <- as.integer(strsplit(key, "\\|", fixed = FALSE)[[1]])
          if (length(geno_vec) == length(analysis_variants)) {
            geno_mat_local[, i] <- geno_vec
          }
        }
      }
    }

    # Optional outputs/plots (unprefixed clone ids, matches ADO script)
    plot_audit <- NULL
    if (isTRUE(write_outputs) || isTRUE(write_plots)) {
      # Step 1/3/4 exports
      if (isTRUE(write_outputs)) {
        if (!is.null(analysis_df)) {
          utils::write.csv(analysis_df,
                           file = file.path(out_dir, paste0("step1_analysis_variants_", sample_tag, ".csv")),
                           row.names = FALSE, quote = TRUE)
        }
        if (!is.null(mu_tbl)) {
          utils::write.csv(mu_tbl,
                           file = file.path(out_dir, paste0("step3_mu_v_", sample_tag, ".csv")),
                           row.names = FALSE, quote = TRUE)
        }
        tryCatch({
          write_posteriors_csv(
            path = file.path(out_dir, paste0("step4_posteriors_", sample_tag, ".csv")),
            variants = analysis_variants,
            cells = cells,
            MAP = MAP,
            conf = conf,
            DP_mat = DP_mat,
            AD_mat = AD_mat
          )
        }, error = function(e) {
          warning("infer_clones: failed to write step4_posteriors CSV for ", sample_tag, ": ", e$message, call. = FALSE)
        })
      }

      # Step 5 exports
      subset_summary <- data.frame(
        sample = sample_tag,
        n_tumor_cells = length(tumor_idx),
        n_reference_cells = length(ref_idx),
        n_other_cells = length(other_idx),
        clone_cells_used = "tumor",
        excluded_cells = length(ref_idx) + length(other_idx),
        stringsAsFactors = FALSE
      )
      if (isTRUE(write_outputs)) {
        utils::write.csv(cell_to_group_step5,
                         file = file.path(out_dir, paste0("step5_cell_to_group_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
        utils::write.csv(groups_step5,
                         file = file.path(out_dir, paste0("step5_groups_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
        utils::write.csv(subset_summary,
                         file = file.path(out_dir, paste0("step5_cell_subset_summary_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
      }

      # Step 6 exports
      group_to_clone <- data.frame(
        group_id_step5 = group_ids,
        key = group_keys[group_ids],
        n_cells = group_sizes[group_ids],
        is_complete = group_complete[group_ids],
        clone_id_final = NA_character_,
        is_true_group = FALSE,
        stringsAsFactors = FALSE
      )
      for (i in seq_len(nrow(group_to_clone))) {
        gid <- group_to_clone$group_id_step5[i]
        idx <- which(cell_to_group$group_id_step5 %in% gid)
        if (length(idx)) {
          clone_ids_i <- unique(cell_to_group$clone_id_final[idx])
          clone_ids_i <- clone_ids_i[!is.na(clone_ids_i) & nzchar(clone_ids_i)]
          if (length(clone_ids_i)) group_to_clone$clone_id_final[i] <- clone_ids_i[1]
          group_to_clone$is_true_group[i] <- any(cell_to_group$is_true_clone[idx], na.rm = TRUE)
        }
      }

      results_summary <- data.frame(
        sample = sample_tag,
        clone_id_final = clone_summary$clone_id_final,
        n_cells = clone_summary$n_cells,
        is_true_clone = clone_summary$clone_id_final %in% true_clone_ids,
        parent_true_clone = ifelse(clone_summary$clone_id_final %in% true_clone_ids,
                                   clone_summary$clone_id_final,
                                   NA_character_),
        genotype_key = clone_summary$genotype_key,
        n_ado_children = clone_summary$n_ado_children,
        CN_conflict_flag = clone_summary$CN_conflict_flag,
        is_resolved = clone_summary$is_resolved,
        inference_source = clone_summary$inference_source,
        resolution_status = clone_summary$resolution_status,
        stringsAsFactors = FALSE
      )

      if (isTRUE(write_outputs)) {
        utils::write.csv(cell_to_group[, c("cell_id", "group_id_step5", "clone_id_final",
                                           "is_true_clone", "parent_true_clone", "assignment_reason")],
                         file = file.path(out_dir, paste0("step6_final_clone_assignments_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
        utils::write.csv(group_to_clone,
                         file = file.path(out_dir, paste0("step6_group_to_clone_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
        utils::write.csv(clone_summary,
                         file = file.path(out_dir, paste0("step6_final_clones_summary_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
        clone_audit <- list(error_model = error_model, split_evidence = split_evidence,
          cn_split_evidence = cn_split_evidence,
          model = if (isTRUE(joint_inference)) anchor_free_model else NULL,
          assignments = cell_to_group, clone_summary = clone_summary,
          metadata = list(engine = inference_source, correction = "No hypothesis tests; penalized model selection",
            read_count_source = if (is.null(ad_name)) "rounded_VAF_times_DP" else ad_name,
            joint_inference = joint_inference, split_penalty = delta_ll_merge_threshold,
            min_cells = min_cells_group, candidate_min_cells = clone_candidate_min_cells,
            resolution_jaccard_min = clone_resolution_jaccard_min))
        save(clone_audit, file = file.path(out_dir, paste0("clone_audit_", sample_tag, ".Rda")))
        utils::write.csv(merge_log,
                         file = file.path(out_dir, paste0("step6_merge_log_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
        utils::write.csv(results_summary,
                         file = file.path(out_dir, paste0("step6_results_summary_", sample_tag, ".csv")),
                         row.names = FALSE, quote = TRUE)
      }

      if (isTRUE(write_plots)) {
        tryCatch({
          cn_loh_max <- 1.4
          loh_min_cells <- max(1L, as.integer(min_cells_group))
          min_radius <- 0.2
          min_child_radius <- 0.015

          pack_circles <- function(radii, step = 0.1, max_iter = 20000) {
            radii <- suppressWarnings(as.numeric(radii))
            radii[!is.finite(radii) | radii < 0] <- 0
            n <- length(radii)
            x <- numeric(n)
            y <- numeric(n)
            if (n == 0) return(data.frame(x = numeric(0), y = numeric(0), r = numeric(0)))
            x[1] <- 0
            y[1] <- 0
            if (n > 1L) {
              for (i in 2:n) {
                placed <- FALSE
                t <- 0
                for (iter in seq_len(max_iter)) {
                  t <- t + step
                  r <- step * t
                  xi <- r * cos(t)
                  yi <- r * sin(t)
                  ok <- TRUE
                  for (j in seq_len(i - 1L)) {
                    ri <- suppressWarnings(as.numeric(radii[i]))
                    rj <- suppressWarnings(as.numeric(radii[j]))
                    if (!isTRUE(is.finite(ri)) || !isTRUE(is.finite(rj))) next
                    d <- sqrt((xi - x[j])^2 + (yi - y[j])^2)
                    if (isTRUE(is.finite(d) && d < (ri + rj))) {
                      ok <- FALSE
                      break
                    }
                  }
                  if (ok) {
                    x[i] <- xi
                    y[i] <- yi
                    placed <- TRUE
                    break
                  }
                }
                if (!placed) {
                  x[i] <- max(x[seq_len(i - 1L)]) + radii[i]
                  y[i] <- 0
                }
              }
            }
            data.frame(x = x, y = y, r = radii)
          }

          pack_within_parent <- function(child_r, parent_r, edge_frac = 0.8) {
            child_r <- suppressWarnings(as.numeric(child_r))
            child_r[!is.finite(child_r) | child_r < 0] <- 0
            n <- length(child_r)
            x <- numeric(n)
            y <- numeric(n)
            if (n == 0) return(data.frame(x = numeric(0), y = numeric(0), r = numeric(0)))
            if (!isTRUE(is.finite(parent_r))) {
              parent_r <- suppressWarnings(max(child_r, na.rm = TRUE) * 2)
            }
            if (!isTRUE(is.finite(parent_r)) || parent_r <= 0) parent_r <- 1
            angles <- seq(0, 2 * pi, length.out = max(24, n * 4))
            for (i in seq_len(n)) {
              placed <- FALSE
              if (!isTRUE(is.finite(child_r[i]))) next
              margin <- max(0.05, min(child_r, na.rm = TRUE) * 0.2)
              angle_offset <- (i - 1) * (pi / 12)
              radius_target <- parent_r - child_r[i] - margin
              if (!isTRUE(is.finite(radius_target)) || radius_target <= 0) {
                x[i] <- 0
                y[i] <- 0
                next
              }
              radius_floor <- min(parent_r * edge_frac, radius_target)
              radii <- seq(radius_target, radius_floor, length.out = 5)
              for (radius in radii) {
                for (ang in angles + angle_offset) {
                  xi <- radius * cos(ang)
                  yi <- radius * sin(ang)
                  if (isTRUE(sqrt(xi^2 + yi^2) + child_r[i] > parent_r)) next
                  ok <- TRUE
                  for (j in seq_len(i - 1)) {
                    d <- sqrt((xi - x[j])^2 + (yi - y[j])^2)
                    if (isTRUE(is.finite(d) && d < (child_r[i] + child_r[j]))) {
                      ok <- FALSE
                      break
                    }
                  }
                  if (ok) {
                    x[i] <- xi
                    y[i] <- yi
                    placed <- TRUE
                    break
                  }
                }
                if (placed) break
              }
              if (!placed) {
                xi <- radius_target * cos(angle_offset)
                yi <- radius_target * sin(angle_offset)
                x[i] <- xi
                y[i] <- yi
              }
            }
            data.frame(x = x, y = y, r = child_r)
          }

          parse_protein_change <- function(x) {
            if (is.na(x) || x == "") return(NA_character_)
            parts <- unlist(strsplit(x, ","))
            for (p in parts) {
              fields <- unlist(strsplit(p, ":"))
              p_field <- fields[grep("^p\\.", fields)]
              if (length(p_field) > 0) return(sub("^p\\.", "", p_field[1]))
            }
            NA_character_
          }

          is_non_coding_gene <- function(gene) {
            if (is.na(gene) || gene == "") return(TRUE)
            gene <- toupper(gene)
            if (grepl("^LINC", gene)) return(TRUE)
            if (grepl("-AS\\d*$", gene)) return(TRUE)
            FALSE
          }

          pick_gene_with_flag <- function(gene_str) {
            if (is.na(gene_str) || gene_str == "") {
              return(list(gene = NA_character_, all_non_coding = FALSE))
            }
            parts <- strsplit(gene_str, ";", fixed = TRUE)[[1]]
            parts <- parts[nzchar(parts)]
            if (length(parts) > 0) {
              keep <- parts[!vapply(parts, is_non_coding_gene, logical(1))]
              if (length(keep) > 0) {
                return(list(gene = keep[1], all_non_coding = FALSE))
              }
              return(list(gene = NA_character_, all_non_coding = TRUE))
            }
            list(gene = NA_character_, all_non_coding = FALSE)
          }

          parse_variant_id <- function(variant_ids) {
            if (!length(variant_ids)) {
              return(data.frame(variant_id = character(), chrom = character(),
                                pos = integer(), ref = character(), alt = character(),
                                stringsAsFactors = FALSE))
            }
            parse_one <- function(id) {
              if (is.na(id) || !nzchar(id)) {
                return(c(chrom = NA_character_, pos = NA_character_, ref = NA_character_, alt = NA_character_))
              }
              delimiter <- if (grepl(":", id, fixed = TRUE)) ":" else "_"
              fields <- strsplit(id, delimiter, fixed = TRUE)[[1]]
              chrom <- if (length(fields) >= 1L) fields[1] else NA_character_
              pos <- if (length(fields) >= 2L) fields[2] else NA_character_
              ref <- alt <- NA_character_
              if (delimiter == ":") {
                if (length(fields) >= 4L) {
                  ref <- fields[3]
                  alt <- fields[4]
                } else if (length(fields) >= 3L && grepl("/", fields[3], fixed = TRUE)) {
                  alleles <- strsplit(fields[3], "/", fixed = TRUE)[[1]]
                  ref <- alleles[1]
                  if (length(alleles) >= 2L) alt <- alleles[2]
                }
              } else if (length(fields) >= 5L) {
                # Legacy ANNOVAR-style chromosome_start_end_ref_alt key.
                ref <- fields[length(fields) - 1L]
                alt <- fields[length(fields)]
              } else if (length(fields) >= 4L) {
                # Compact chromosome_position_ref_alt key.
                ref <- fields[3]
                alt <- fields[4]
              } else if (length(fields) >= 3L && grepl("/", fields[3], fixed = TRUE)) {
                alleles <- strsplit(fields[3], "/", fixed = TRUE)[[1]]
                ref <- alleles[1]
                if (length(alleles) >= 2L) alt <- alleles[2]
              }
              chrom <- if (!is.na(chrom) && nzchar(chrom)) {
                paste0("chr", sub("^chr", "", chrom, ignore.case = TRUE))
              } else {
                NA_character_
              }
              c(chrom = chrom, pos = pos, ref = ref, alt = alt)
            }
            parsed <- t(vapply(variant_ids, parse_one, character(4)))
            chrom <- parsed[, "chrom"]
            pos <- suppressWarnings(as.integer(parsed[, "pos"]))
            ref <- parsed[, "ref"]
            alt <- parsed[, "alt"]
            data.frame(variant_id = variant_ids, chrom = chrom, pos = pos, ref = ref, alt = alt, stringsAsFactors = FALSE)
          }

          cn_arm_summary <- function(arm_cn_all, loss_thr = 1.4, gain_thr = 2.6, max_items_per_type = 10L, items_per_line = 8L) {
            if (is.null(arm_cn_all)) return("CN: NA")
            if (is.null(names(arm_cn_all)) || length(names(arm_cn_all)) != length(arm_cn_all)) {
              names(arm_cn_all) <- rownames(arm_cn_plot)
            }
            valid <- is.finite(arm_cn_all)
            if (!any(valid)) return("CN: NA")
            losses <- names(arm_cn_all)[valid & arm_cn_all <= loss_thr]
            gains <- names(arm_cn_all)[valid & arm_cn_all >= gain_thr]
            losses <- losses[!is.na(losses) & nzchar(losses)]
            gains <- gains[!is.na(gains) & nzchar(gains)]
            losses_clean <- sub("^chr", "", losses)
            gains_clean <- sub("^chr", "", gains)
            losses_clean <- trimws(losses_clean)
            gains_clean <- trimws(gains_clean)
            losses_clean <- losses_clean[nzchar(losses_clean)]
            gains_clean <- gains_clean[nzchar(gains_clean)]
            if (length(losses_clean) == 0 && length(gains_clean) == 0) return("CN: neutral")
            format_cn_items <- function(items, sign_prefix, max_items = 10L, per_line = 4L) {
              if (!length(items)) return(character(0))
              items <- unique(items)
              items <- items[!is.na(items) & nzchar(items)]
              if (!length(items)) return(character(0))
              show_n <- min(length(items), as.integer(max_items))
              shown <- paste0(sign_prefix, items[seq_len(show_n)])
              per_line <- max(1L, as.integer(per_line))
              line_id <- ceiling(seq_along(shown) / per_line)
              lines <- vapply(split(shown, line_id), function(x) paste(x, collapse = ","), character(1))
              if (length(items) > show_n) lines[length(lines)] <- paste0(lines[length(lines)], ",...")
              lines
            }
            format_cn_block <- function(prefix, lines) {
              if (!length(lines)) return(character(0))
              c(paste0(prefix, lines[1]), if (length(lines) > 1) paste0("         ", lines[-1]) else character(0))
            }
            loss_lines <- format_cn_items(losses_clean, "-", max_items = max_items_per_type, per_line = items_per_line)
            gain_lines <- format_cn_items(gains_clean, "+", max_items = max_items_per_type, per_line = items_per_line)
            if (length(loss_lines) > 0 && length(gain_lines) > 0) {
              return(paste(c(format_cn_block("CN loss: ", loss_lines), format_cn_block("CN gain: ", gain_lines)), collapse = "\n"))
            }
            if (length(loss_lines) > 0) return(paste(format_cn_block("CN loss: ", loss_lines), collapse = "\n"))
            paste(format_cn_block("CN gain: ", gain_lines), collapse = "\n")
          }

          genotype_label <- function(g) {
            if (is.na(g) || g == 3L) return("MISSING")
            if (g == 0L) return("WT")
            if (g == 1L) return("HET")
            if (g == 2L) return("HOM")
            if (g == 4L) return("HOMDEL")
            "MISSING"
          }

          # Allele state from the clone genotype and clone-level copy number:
          # LOH only when the mutant allele is kept and the reference allele is
          # lost (HOM at one copy = LOH; HOM at two copies = CN LOH). A deletion
          # in a clone that never had the mutation is DEL, not LOH.
          final_label_for_variant <- function(g, cn_state) .clone_variant_label(g, cn_state)

          group_tbl <- group_to_clone
          assign_tbl <- cell_to_group
          if (is.null(group_tbl) || !nrow(group_tbl) || is.null(assign_tbl) || !nrow(assign_tbl)) {
            return(NULL)
          }

          # which() prevents NA logical indices from creating phantom plot rows.
          group_tbl <- group_tbl[which(group_tbl$clone_id_final %in% clone_summary$clone_id_final), , drop = FALSE]
          true_groups <- group_tbl[which(group_tbl$is_true_group %in% TRUE), , drop = FALSE]
          ado_groups <- group_tbl[which(group_tbl$is_true_group %in% FALSE), , drop = FALSE]
          if (anyDuplicated(true_groups$clone_id_final) ||
              !setequal(true_groups$clone_id_final, clone_summary$clone_id_final)) {
            stop("Plot clone IDs do not match the final clone summary")
          }
          if (!nrow(true_groups)) return(NULL)

          true_sizes <- suppressWarnings(as.numeric(true_groups$n_cells))
          true_sizes[!is.finite(true_sizes) | true_sizes <= 0] <- 1
          true_r <- sqrt(true_sizes)
          max_true_r <- suppressWarnings(max(true_r, na.rm = TRUE))
          if (!is.finite(max_true_r) || max_true_r <= 0) max_true_r <- 1
          scale <- 1 / max_true_r
          true_r <- pmax(true_r * scale, min_radius)
          true_r[!is.finite(true_r)] <- min_radius
          order_true <- order(true_sizes, decreasing = TRUE)
          true_groups <- true_groups[order_true, , drop = FALSE]
          true_r <- true_r[order_true]

          packed_true <- pack_circles(true_r)
          true_groups$x <- packed_true$x
          true_groups$y <- packed_true$y
          true_groups$r <- packed_true$r

          clone_plot_palette <- getOption("cellsync.clone_plot.palette", NULL)
          true_groups$color <- if (is.character(clone_plot_palette) && length(clone_plot_palette)) {
            rep(clone_plot_palette, length.out = nrow(true_groups))
          } else grDevices::hcl.colors(nrow(true_groups), palette = "Pastel 1")

          rd_plot <- as.data.frame(SummarizedExperiment::rowData(sce))
          # ANNOVAR columns first, then the annotate_variants_basic() columns.
          gene_col_sce <- intersect(c("Gene.refGene", "Gene", "gene_name"), colnames(rd_plot))[1]
          prot_col_sce <- intersect(c("AAChange.refGene", "aa_change"), colnames(rd_plot))[1]
          gene_map <- if (!is.na(gene_col_sce)) {
            setNames(as.character(rd_plot[[gene_col_sce]]), variant_id)
          } else {
            setNames(rep(NA_character_, length(variant_id)), variant_id)
          }
          prot_map <- if (!is.na(prot_col_sce)) {
            setNames(as.character(rd_plot[[prot_col_sce]]), variant_id)
          } else {
            setNames(rep(NA_character_, length(variant_id)), variant_id)
          }

          variants_s <- somatic_df
          if (!is.null(variants_s) && !is.null(somatic_sample_col) && somatic_sample_col %in% colnames(variants_s)) {
            variants_s <- variants_s[variants_s[[somatic_sample_col]] %in% sample_ids, , drop = FALSE]
          }
          if (is.null(variants_s)) variants_s <- data.frame()
          if (!"variant_id" %in% colnames(variants_s)) variants_s$variant_id <- character(0)
          if (!"Category" %in% colnames(variants_s)) variants_s$Category <- "SOMATIC"

          normalize_loh_subtype <- function(x) {
            x <- toupper(trimws(as.character(x)))
            x[!nzchar(x)] <- NA_character_
            x[!(x %in% c("LOH_DEL", "LOH_CN", "LOH")) & !is.na(x)] <- "LOH"
            x
          }

          category <- toupper(trimws(variants_s$Category))
          loh_category_mask <- grepl("^LOH", category)
          gene_col_csv <- if ("Gene.refGene" %in% colnames(variants_s)) {
            "Gene.refGene"
          } else if ("Gene" %in% colnames(variants_s)) {
            "Gene"
          } else {
            NA_character_
          }

          somatic_df_plot <- variants_s[category == "SOMATIC", , drop = FALSE]
          loh_df <- variants_s[loh_category_mask, , drop = FALSE]
          somatic_df_plot <- somatic_df_plot[!is.na(somatic_df_plot$variant_id), , drop = FALSE]
          loh_df <- loh_df[!is.na(loh_df$variant_id), , drop = FALSE]
          somatic_df_plot <- somatic_df_plot[somatic_df_plot$variant_id %in% analysis_variants, , drop = FALSE]
          loh_df <- loh_df[loh_df$variant_id %in% analysis_variants, , drop = FALSE]
          somatic_order <- somatic_df_plot$variant_id[!duplicated(somatic_df_plot$variant_id)]
          loh_variant_ids <- unique(loh_df$variant_id)

          # LOH: collapse to gene-level using plot.df when available
          loh_selected <- FALSE
          pick_gene <- function(x) {
            if (is.na(x) || x == "") return(NA_character_)
            parts <- strsplit(x, ";", fixed = TRUE)[[1]]
            parts <- trimws(parts)
            parts <- parts[nzchar(parts)]
            if (!length(parts)) return(NA_character_)
            parts[1]
          }
          loh_genes <- character(0)
          if (!is.na(gene_col_csv) && nrow(loh_df)) {
            gene_raw <- as.character(loh_df[[gene_col_csv]])
            loh_genes <- vapply(gene_raw, pick_gene, character(1))
            loh_genes <- loh_genes[!is.na(loh_genes) & loh_genes != ""]
            loh_genes <- unique(loh_genes)
          }

          plot_df_all <- S4Vectors::metadata(sce)$variant_plot_df
          if (!isTRUE(joint_inference) && length(loh_genes) && !is.null(plot_df_all) && nrow(plot_df_all)) {
            pdf <- as.data.frame(plot_df_all, stringsAsFactors = FALSE)
            if ("Sample" %in% colnames(pdf)) {
              pdf <- pdf[pdf$Sample %in% sample_ids, , drop = FALSE]
            }
            gene_col_plot <- if ("Gene.refGene" %in% colnames(pdf)) {
              "Gene.refGene"
            } else if ("Gene.refGene_annovar" %in% colnames(pdf)) {
              "Gene.refGene_annovar"
            } else if ("Gene" %in% colnames(pdf)) {
              "Gene"
            } else {
              NA_character_
            }
            if (is.na(gene_col_plot)) {
              pdf <- pdf[0, , drop = FALSE]
            } else if (nrow(pdf)) {
              gene_pick <- vapply(as.character(pdf[[gene_col_plot]]), pick_gene, character(1))
              pdf$.__gene__ <- gene_pick
              pdf <- pdf[pdf$.__gene__ %in% loh_genes, , drop = FALSE]
            }
            if (nrow(pdf)) {
              if (!"variant_id" %in% colnames(pdf)) {
                vid_map <- setNames(variant_id, rownames(sce))
                vid <- vid_map[rownames(pdf)]
                missing_vid <- is.na(vid) | vid == ""
                if (any(missing_vid) && "ID.hg38" %in% colnames(pdf)) {
                  source_ids <- if ("ID" %in% colnames(rd_plot)) as.character(rd_plot$ID) else rownames(rd_plot)
                  idx <- match(as.character(pdf$ID.hg38[missing_vid]), source_ids)
                  vid[missing_vid] <- variant_id[idx]
                }
                vid[is.na(vid) | vid == ""] <- rownames(pdf)[is.na(vid) | vid == ""]
                pdf$variant_id <- vid
              }
              pdf <- pdf[!is.na(pdf$variant_id) & pdf$variant_id != "", , drop = FALSE]
              pdf <- pdf[pdf$variant_id %in% analysis_variants, , drop = FALSE]
            }
            if (nrow(pdf)) {
              p_vals <- if ("p_adj" %in% colnames(pdf)) {
                suppressWarnings(as.numeric(pdf$p_adj))
              } else if ("p_value" %in% colnames(pdf)) {
                suppressWarnings(as.numeric(pdf$p_value))
              } else {
                rep(Inf, nrow(pdf))
              }
              p_vals[!is.finite(p_vals)] <- Inf
              lfc_vals <- if ("LFC" %in% colnames(pdf)) {
                suppressWarnings(as.numeric(pdf$LFC))
              } else {
                rep(Inf, nrow(pdf))
              }
              lfc_vals[!is.finite(lfc_vals)] <- Inf
              best_idx <- unlist(lapply(split(seq_len(nrow(pdf)), pdf$.__gene__), function(idx) {
                ord <- order(p_vals[idx], lfc_vals[idx], pdf$variant_id[idx])
                idx[ord[1]]
              }))
              loh_variant_ids <- unique(pdf$variant_id[best_idx])
              loh_selected <- TRUE
            }
          }
          if (length(loh_variant_ids) && !loh_selected && !is.na(gene_col_csv) && nrow(loh_df)) {
            gene_raw <- as.character(loh_df[[gene_col_csv]])
            gene_pick <- vapply(gene_raw, pick_gene, character(1))
            gene_pick[is.na(gene_pick) | gene_pick == ""] <- loh_df$variant_id[is.na(gene_pick) | gene_pick == ""]
            best_idx <- unlist(lapply(split(seq_len(nrow(loh_df)), gene_pick), function(idx) idx[1]))
            loh_variant_ids <- unique(loh_df$variant_id[best_idx])
          }

          loh_subtype_by_vid <- setNames(rep(NA_character_, 0), character(0))
          if (nrow(loh_df) > 0) {
            subtype_col <- if ("LOH_subtype" %in% colnames(loh_df)) {
              "LOH_subtype"
            } else if ("loh_subtype" %in% colnames(loh_df)) {
              "loh_subtype"
            } else {
              NA_character_
            }
            subtype_vals <- rep(NA_character_, nrow(loh_df))
            if (!is.na(subtype_col)) {
              subtype_vals <- as.character(loh_df[[subtype_col]])
            }
            cat_vals_loh <- toupper(trimws(as.character(loh_df$Category)))
            cat_is_subtype <- grepl("^LOH_[A-Z]+$", cat_vals_loh)
            needs_subtype <- is.na(subtype_vals) | !nzchar(trimws(subtype_vals))
            fallback_mask <- needs_subtype & cat_is_subtype
            subtype_vals[fallback_mask] <- cat_vals_loh[fallback_mask]
            subtype_vals <- normalize_loh_subtype(subtype_vals)
            subtype_df <- data.frame(
              variant_id = as.character(loh_df$variant_id),
              loh_subtype = subtype_vals,
              stringsAsFactors = FALSE
            )
            subtype_df <- subtype_df[!is.na(subtype_df$variant_id) & subtype_df$variant_id != "", , drop = FALSE]
            subtype_df <- subtype_df[!duplicated(subtype_df$variant_id), , drop = FALSE]
            if (nrow(subtype_df) > 0) {
              loh_subtype_by_vid <- setNames(subtype_df$loh_subtype, subtype_df$variant_id)
            }
          }

          csv_gene_map <- setNames(rep(NA_character_, 0), character(0))
          if (!is.na(gene_col_csv)) {
            csv_gene_map <- setNames(as.character(variants_s[[gene_col_csv]]), variants_s$variant_id)
          }

          analysis_index <- setNames(seq_along(analysis_variants), analysis_variants)

          cells_plot <- as.character(assign_tbl$cell_id)
          sample_cells <- intersect(unique(cells_plot), colnames(sce))
          if (!length(sample_cells)) return(NULL)
          sce_s <- sce[, sample_cells]
          cnv_s <- SingleCellExperiment::altExp(sce_s, cnv_name)
          cnv_cn <- SummarizedExperiment::assay(cnv_s, cnv_assay_name)
          cnv_rd_plot <- as.data.frame(SummarizedExperiment::rowData(cnv_s))
          cell_pos_map <- setNames(seq_along(sample_cells), sample_cells)

          variant_row_idx <- setNames(seq_along(variant_id), variant_id)
          loh_row_idx <- variant_row_idx[loh_variant_ids]
          loh_row_idx <- loh_row_idx[!is.na(loh_row_idx)]
          loh_row_pos <- if (length(loh_row_idx) > 0) {
            setNames(seq_along(loh_row_idx), names(loh_row_idx))
          } else {
            setNames(integer(0), character(0))
          }
          dp_loh <- NULL
          vaf_loh <- NULL
          vaf_scale_loh <- 1
          if (length(loh_row_idx) > 0) {
            dp_loh <- as.matrix(SummarizedExperiment::assay(sce_s, dp_name)[loh_row_idx, , drop = FALSE])
            vaf_loh <- as.matrix(SummarizedExperiment::assay(sce_s, vaf_name)[loh_row_idx, , drop = FALSE])
            vaf_scale_loh <- detect_vaf_scale(vaf_loh)
          }

          arm_labels <- unique(arm_boundaries_df$arm_label)
          arm_cn_plot <- matrix(NA_real_, nrow = length(arm_labels), ncol = ncol(cnv_cn),
                                dimnames = list(arm_labels, colnames(cnv_cn)))
          for (k in seq_len(nrow(arm_boundaries_df))) {
            chr <- arm_boundaries_df$chrom[k]
            a_start <- arm_boundaries_df$start[k]
            a_end <- arm_boundaries_df$end[k]
            arm_label <- arm_boundaries_df$arm_label[k]
            seg_idx_arm <- which(cnv_rd_plot[[cnv_chr_col]] == chr &
                                   cnv_rd_plot[[cnv_start_col]] <= a_end &
                                   cnv_rd_plot[[cnv_end_col]] >= a_start)
            if (length(seg_idx_arm) > 0) {
              arm_cn_plot[arm_label, ] <- apply(cnv_cn[seg_idx_arm, , drop = FALSE], 2, median)
            }
          }

          somatic_variant_ids <- somatic_order
          label_variant_ids <- unique(c(somatic_variant_ids, loh_variant_ids))
          annotated_variant_ids <- label_variant_ids
          variant_loci <- parse_variant_id(annotated_variant_ids)

          map_to_arm <- function(chrom, pos) {
            arm_rows <- arm_boundaries_df[arm_boundaries_df$chrom == chrom, , drop = FALSE]
            if (nrow(arm_rows) == 0 || !is.finite(pos)) return(NA_character_)
            for (k in seq_len(nrow(arm_rows))) {
              if (pos >= arm_rows$start[k] && pos <= arm_rows$end[k]) return(arm_rows$arm_label[k])
            }
            NA_character_
          }
          variant_loci$arm_label <- vapply(seq_len(nrow(variant_loci)), function(i) {
            map_to_arm(variant_loci$chrom[i], variant_loci$pos[i])
          }, character(1))

          seg_idx_list <- vector("list", nrow(variant_loci))
          region_id <- rep(NA_character_, nrow(variant_loci))
          region_type <- rep(NA_character_, nrow(variant_loci))
          for (i in seq_len(nrow(variant_loci))) {
            chrom <- variant_loci$chrom[i]
            pos <- variant_loci$pos[i]
            if (is.na(chrom) || !is.finite(pos)) next
            seg_idx <- which(cnv_rd_plot[[cnv_chr_col]] == chrom &
                               cnv_rd_plot[[cnv_start_col]] <= pos &
                               cnv_rd_plot[[cnv_end_col]] >= pos)
            seg_idx_list[[i]] <- seg_idx
            if (length(seg_idx) > 0) {
              seg_start <- min(cnv_rd_plot[[cnv_start_col]][seg_idx])
              seg_end <- max(cnv_rd_plot[[cnv_end_col]][seg_idx])
              region_id[i] <- paste0("seg:", chrom, ":", seg_start, "-", seg_end)
              region_type[i] <- "segment"
            } else if (!is.na(variant_loci$arm_label[i])) {
              region_id[i] <- paste0("arm:", variant_loci$arm_label[i])
              region_type[i] <- "arm"
            } else {
              region_id[i] <- "unknown"
              region_type[i] <- "unknown"
            }
          }

          variant_region <- data.frame(
            variant_id = variant_loci$variant_id,
            chrom = variant_loci$chrom,
            pos = variant_loci$pos,
            arm_label = variant_loci$arm_label,
            region_id = region_id,
            region_type = region_type,
            stringsAsFactors = FALSE
          )

          variant_cn_by_cell <- vector("list", nrow(variant_loci))
          for (i in seq_len(nrow(variant_loci))) {
            vid <- variant_loci$variant_id[i]
            seg_idx <- seg_idx_list[[i]]
            cn_vals <- rep(NA_real_, ncol(cnv_cn))
            if (length(seg_idx) > 0) {
              cn_vals <- apply(cnv_cn[seg_idx, , drop = FALSE], 2, median, na.rm = TRUE)
            } else if (!is.na(variant_loci$arm_label[i])) {
              cn_vals <- arm_cn_plot[variant_loci$arm_label[i], ]
            }
            names(cn_vals) <- colnames(cnv_cn)
            variant_cn_by_cell[[i]] <- cn_vals
            names(variant_cn_by_cell)[i] <- vid
          }

          if ("LFC" %in% colnames(loh_df)) {
            loh_df$LFC <- suppressWarnings(as.numeric(loh_df$LFC))
          } else if (nrow(loh_df) > 0) {
            loh_df$LFC <- rep(NA_real_, nrow(loh_df))
          }
          alt_loss_by_region <- setNames(rep(FALSE, 0), character(0))
          if (nrow(loh_df) > 0 && nrow(variant_region) > 0) {
            loh_map <- merge(loh_df, variant_region, by = "variant_id", all.x = TRUE)
            loh_map <- loh_map[!is.na(loh_map$region_id), , drop = FALSE]
            if (nrow(loh_map) > 0) {
              region_ids <- unique(loh_map$region_id)
              alt_loss_by_region <- setNames(rep(FALSE, length(region_ids)), region_ids)
              for (rid in region_ids) {
                vals <- loh_map$LFC[loh_map$region_id == rid]
                vals <- vals[is.finite(vals)]
                if (length(vals) >= 2) {
                  alt_loss_by_region[rid] <- mean(vals <= -3) > 0.5
                }
              }
            }
          }

          get_gene_label <- function(vid) {
            gene_csv <- unname(csv_gene_map[vid])
            if (!length(gene_csv)) gene_csv <- NA_character_
            csv_pick <- pick_gene_with_flag(gene_csv)
            if (!is.na(csv_pick$gene) && csv_pick$gene != "") return(csv_pick$gene)
            if (isTRUE(csv_pick$all_non_coding)) return(NA_character_)
            gene_sce <- gene_map[[vid]]
            sce_pick <- pick_gene_with_flag(gene_sce)
            if (!is.na(sce_pick$gene) && sce_pick$gene != "") return(sce_pick$gene)
            if (isTRUE(sce_pick$all_non_coding)) return(NA_character_)
            "VAR"
          }

          variant_loci_map <- setNames(seq_len(nrow(variant_loci)), variant_loci$variant_id)
          get_short_variant <- function(vid) {
            prot <- parse_protein_change(prot_map[[vid]])
            if (!is.na(prot) && prot != "") return(prot)
            idx <- variant_loci_map[[vid]]
            if (!is.null(idx)) {
              chrom <- variant_loci$chrom[idx]
              pos <- variant_loci$pos[idx]
              ref <- variant_loci$ref[idx]
              alt <- variant_loci$alt[idx]
              if (!is.na(chrom) && !is.na(pos) && !is.na(ref) && !is.na(alt)) {
                return(paste0(sub("^chr", "", chrom), ":", pos, " ", ref, ">", alt))
              }
            }
            vid
          }

          compute_cn_state <- function(vid, cell_ids, min_cells = 10) {
            # Clone-level copy number at the locus: the clone median of per-cell
            # values, accepted only when its 95% interval sits inside one state
            # (per-cell amplicon CN is too noisy for a per-cell majority vote).
            # Falls back to the chromosome arm when the locus is unresolved.
            out <- list(state = "uncertain", conf = NA_real_, n_obs = 0L)
            cn_vals <- variant_cn_by_cell[[vid]]
            if (!is.null(cn_vals)) {
              res <- .clone_cn_state_from_values(cn_vals[cell_ids], min_cells = min_cells)
              out <- list(state = res$state, conf = res$conf, n_obs = res$n_obs)
            }
            if (identical(out$state, "uncertain")) {
              idx <- variant_loci_map[vid]
              arm <- if (length(idx) && !is.na(idx)) variant_loci$arm_label[idx] else NA_character_
              if (!is.na(arm) && arm %in% rownames(arm_cn_plot)) {
                res <- .clone_cn_state_from_values(
                  arm_cn_plot[arm, intersect(cell_ids, colnames(arm_cn_plot))], min_cells = min_cells)
                if (!identical(res$state, "uncertain")) {
                  out <- list(state = res$state, conf = res$conf, n_obs = res$n_obs)
                }
              }
            }
            out
          }

          clone_mixture_check <- function(vid, g, cell_ids) {
            none <- list(flag = FALSE, kind = "")
            if (!isTRUE(mixture_flag)) return(none)
            vi <- match(vid, rownames(DP_mat))
            if (is.na(vi)) return(none)
            cols <- match(cell_ids, colnames(DP_mat))
            cols <- cols[!is.na(cols)]
            if (!length(cols)) return(none)
            em <- error_model[match(vid, error_model$variant_id), , drop = FALSE]
            .clone_mixture_flag(AD_mat[vi, cols], DP_mat[vi, cols], read_callable[vi, cols], g,
              drop_alt_high = if (nrow(em) && is.finite(em$drop_alt_high)) em$drop_alt_high else 0.1,
              drop_ref_high = if (nrow(em) && is.finite(em$drop_ref_high)) em$drop_ref_high else 0.1)
          }

          support_in_clone <- function(vid, cell_ids) {
            idx <- analysis_index[vid]
            if (length(idx) == 0 || is.na(idx)) {
              return(list(n_support = 0L, n_evaluable = 0L, n_het = 0L, n_hom = 0L))
            }
            map_cols <- match(cell_ids, colnames(MAP))
            map_cols <- map_cols[is.finite(map_cols)]
            if (!length(map_cols)) {
              return(list(n_support = 0L, n_evaluable = 0L, n_het = 0L, n_hom = 0L))
            }
            map_vals <- suppressWarnings(as.integer(MAP[idx, map_cols, drop = TRUE]))
            conf_vals <- suppressWarnings(as.numeric(conf[idx, map_cols, drop = TRUE]))
            dp_vals <- suppressWarnings(as.numeric(DP_mat[idx, map_cols, drop = TRUE]))
            evaluable <- is.finite(map_vals) & is.finite(conf_vals) & is.finite(dp_vals) &
              conf_vals >= conf_min & dp_vals >= d_min
            n_evaluable <- sum(evaluable, na.rm = TRUE)
            n_het <- sum(evaluable & map_vals == 1L, na.rm = TRUE)
            n_hom <- sum(evaluable & map_vals == 2L, na.rm = TRUE)
            n_support <- sum(evaluable & map_vals %in% c(1L, 2L), na.rm = TRUE)
            list(
              n_support = as.integer(n_support),
              n_evaluable = as.integer(n_evaluable),
              n_het = as.integer(n_het),
              n_hom = as.integer(n_hom)
            )
          }

          hom_call_frac_min <- 0.85
          hom_call_min_votes_clone <- 3L
          hom_call_min_votes_cell <- 2L

          support_label <- function(support) {
            if (!is.finite(support$n_het) || !is.finite(support$n_hom)) {
              return("HET")
            }
            n_het <- as.integer(support$n_het)
            n_hom <- as.integer(support$n_hom)
            n_alt <- n_het + n_hom
            if (!isTRUE(is.finite(n_alt)) || n_alt <= 0L) return("HET")
            hom_frac <- n_hom / n_alt
            if (n_hom >= hom_call_min_votes_clone && isTRUE(is.finite(hom_frac)) && hom_frac >= hom_call_frac_min) {
              return("HOM")
            }
            "HET"
          }

          total_tumor_cells_plot <- length(unique(as.character(assign_tbl$cell_id)))
          dot_divisor <- if (total_tumor_cells_plot <= 1000L) {
            2L
          } else if (total_tumor_cells_plot <= 2000L) {
            3L
          } else {
            4L
          }

          default_clone_dot_state <- function(clone_id) {
            key <- clone_key[[clone_id]]
            if (is.null(key) || is.na(key) || !nzchar(key)) return("WT")
            g <- suppressWarnings(as.integer(strsplit(key, "\\|", fixed = FALSE)[[1]]))
            g <- g[is.finite(g)]
            if (any(g == 1L, na.rm = TRUE)) return("HET")
            if (any(g == 2L, na.rm = TRUE)) return("HOM")
            "WT"
          }

          get_clone_anchor_indices <- function(clone_id) {
            key <- clone_key[[clone_id]]
            if (is.null(key) || is.na(key) || !nzchar(key)) return(integer(0))
            g <- suppressWarnings(as.integer(strsplit(key, "\\|", fixed = FALSE)[[1]]))
            if (!length(g)) return(integer(0))
            valid <- which(g %in% c(0L, 1L, 2L))
            if (!length(valid)) return(integer(0))
            het <- valid[g[valid] == 1L]
            if (length(het)) het else valid
          }

          classify_clone_cells_for_dots <- function(clone_id, cell_ids) {
            cell_ids <- as.character(cell_ids)
            if (!length(cell_ids)) return(character(0))
            default_state <- default_clone_dot_state(clone_id)
            anchor_idx <- get_clone_anchor_indices(clone_id)
            if (!length(anchor_idx) || nrow(MAP) == 0) {
              return(rep(default_state, length(cell_ids)))
            }
            anchor_idx <- anchor_idx[anchor_idx >= 1L & anchor_idx <= nrow(MAP)]
            if (!length(anchor_idx)) return(rep(default_state, length(cell_ids)))
            map_cols <- match(cell_ids, colnames(MAP))
            bad_cols <- is.na(map_cols)
            map_cols[bad_cols] <- 1L
            map_vals <- as.matrix(MAP[anchor_idx, map_cols, drop = FALSE])
            conf_vals <- as.matrix(conf[anchor_idx, map_cols, drop = FALSE])
            dp_vals <- as.matrix(DP_mat[anchor_idx, map_cols, drop = FALSE])
            states <- rep(default_state, length(cell_ids))
            state_codes <- c(0L, 1L, 2L)
            for (j in seq_along(cell_ids)) {
              if (bad_cols[j]) next
              g <- suppressWarnings(as.integer(map_vals[, j]))
              cvals <- suppressWarnings(as.numeric(conf_vals[, j]))
              dvals <- suppressWarnings(as.numeric(dp_vals[, j]))
              eval_mask <- is.finite(g) & is.finite(cvals) & is.finite(dvals) &
                g %in% state_codes & cvals >= conf_min & dvals >= d_min
              g_eval <- g[eval_mask]
              if (!length(g_eval)) next
              n_wt <- sum(g_eval == 0L, na.rm = TRUE)
              n_het <- sum(g_eval == 1L, na.rm = TRUE)
              n_hom <- sum(g_eval == 2L, na.rm = TRUE)
              n_alt <- n_het + n_hom
              if (n_alt > 0L) {
                hom_frac <- n_hom / n_alt
                if (n_hom >= hom_call_min_votes_cell && isTRUE(is.finite(hom_frac)) && hom_frac >= hom_call_frac_min) {
                  states[j] <- "HOM"
                } else {
                  states[j] <- "HET"
                }
              } else if (n_wt > 0L) {
                states[j] <- "WT"
              }
            }
            states
          }

          allocate_dot_counts <- function(state_counts, n_dots) {
            state_levels <- c("WT", "HET", "HOM")
            counts <- suppressWarnings(as.numeric(state_counts[state_levels]))
            counts[!is.finite(counts)] <- 0
            total_counts <- sum(counts)
            if (!is.finite(total_counts) || total_counts <= 0) {
              out <- setNames(c(0L, 0L, 0L), state_levels)
              out["WT"] <- as.integer(n_dots)
              return(out)
            }
            raw <- counts / total_counts * n_dots
            base <- floor(raw)
            remainder <- n_dots - sum(base)
            frac <- raw - base
            out <- base
            if (remainder > 0) {
              ord <- order(frac, decreasing = TRUE)
              for (k in seq_len(remainder)) out[ord[(k - 1L) %% length(ord) + 1L]] <- out[ord[(k - 1L) %% length(ord) + 1L]] + 1L
            } else if (remainder < 0) {
              ord <- order(frac, decreasing = FALSE)
              rem_n <- abs(remainder)
              k <- 1L
              while (rem_n > 0 && k <= (length(ord) * 5L)) {
                idx <- ord[(k - 1L) %% length(ord) + 1L]
                if (out[idx] > 0L) {
                  out[idx] <- out[idx] - 1L
                  rem_n <- rem_n - 1L
                }
                k <- k + 1L
              }
            }
            setNames(as.integer(out), state_levels)
          }

          interleave_dot_states <- function(dot_counts) {
            cnt <- setNames(as.integer(dot_counts[c("WT", "HET", "HOM")]), c("WT", "HET", "HOM"))
            cnt[is.na(cnt) | cnt < 0L] <- 0L
            order_pref <- c("HET", "HOM", "WT")
            out <- character(0)
            while (sum(cnt) > 0L) {
              for (st in order_pref) {
                if (cnt[[st]] > 0L) {
                  out <- c(out, st)
                  cnt[[st]] <- cnt[[st]] - 1L
                }
              }
            }
            out
          }

          darken_color <- function(col, factor = 0.55) {
            rgb <- grDevices::col2rgb(col) / 255
            rgb <- pmax(0, pmin(1, rgb * factor))
            grDevices::rgb(rgb[1], rgb[2], rgb[3])
          }

          build_cn_centered_strip <- function(arm_cn_all, arm_order, clip = 2) {
            vals <- rep(NA_real_, length(arm_order))
            names(vals) <- arm_order
            if (!is.null(arm_cn_all)) {
              if (is.null(names(arm_cn_all)) || length(names(arm_cn_all)) != length(arm_cn_all)) {
                names(arm_cn_all) <- rownames(arm_cn_plot)
              }
              common <- intersect(names(arm_cn_all), arm_order)
              if (length(common)) vals[common] <- suppressWarnings(as.numeric(arm_cn_all[common]))
            }
            centered <- vals - 2
            centered[is.finite(centered)] <- pmax(-clip, pmin(clip, centered[is.finite(centered)]))
            centered
          }

          pack_equal_within_parent <- function(n_dots, parent_r, dot_r, min_dot_r = 0.006) {
            n_dots <- suppressWarnings(as.integer(n_dots))
            if (!isTRUE(is.finite(n_dots)) || n_dots <= 0L) {
              return(data.frame(x = numeric(0), y = numeric(0), r = numeric(0)))
            }
            if (!isTRUE(is.finite(parent_r)) || parent_r <= 0) parent_r <- 1
            if (!isTRUE(is.finite(dot_r)) || dot_r <= 0) dot_r <- parent_r * 0.05
            build_grid <- function(r_use) {
              margin <- max(r_use * 1.1, parent_r * 0.03)
              eff_r <- parent_r - margin
              if (!isTRUE(is.finite(eff_r)) || eff_r <= r_use) return(NULL)
              step_x <- r_use * 2.1
              step_y <- sqrt(3) * r_use * 1.05
              y_seq <- seq(-eff_r, eff_r, by = step_y)
              pts <- vector("list", length(y_seq))
              ptr <- 1L
              for (iy in seq_along(y_seq)) {
                y <- y_seq[iy]
                x_max <- sqrt(max(eff_r^2 - y^2, 0))
                if (!isTRUE(is.finite(x_max)) || x_max <= 0) next
                x_start <- -x_max + if (iy %% 2L == 0L) r_use else 0
                if (x_start > x_max) next
                x_seq <- seq(x_start, x_max, by = step_x)
                if (!length(x_seq)) next
                pts[[ptr]] <- cbind(x = x_seq, y = rep(y, length(x_seq)))
                ptr <- ptr + 1L
              }
              pts <- pts[seq_len(max(ptr - 1L, 0L))]
              if (!length(pts)) return(NULL)
              xy <- do.call(rbind, pts)
              keep <- (xy[, "x"]^2 + xy[, "y"]^2) <= (eff_r - r_use)^2
              xy <- xy[keep, , drop = FALSE]
              if (!nrow(xy)) return(NULL)
              ord <- order(xy[, "x"]^2 + xy[, "y"]^2)
              xy <- xy[ord, , drop = FALSE]
              data.frame(x = xy[, "x"], y = xy[, "y"], r = rep(r_use, nrow(xy)))
            }
            r_use <- dot_r
            packed <- NULL
            for (iter in seq_len(8L)) {
              packed <- build_grid(r_use)
              if (!is.null(packed) && nrow(packed) >= n_dots) {
                return(packed[seq_len(n_dots), , drop = FALSE])
              }
              r_use <- r_use * 0.88
              if (r_use < min_dot_r) break
            }
            theta <- pi * (3 - sqrt(5))
            idx <- seq_len(n_dots) - 1
            rad <- sqrt((idx + 0.5) / n_dots) * max(parent_r - r_use * 1.5, r_use)
            data.frame(
              x = rad * cos(theta * idx),
              y = rad * sin(theta * idx),
              r = rep(max(r_use, min_dot_r), n_dots)
            )
          }

          build_variant_lines <- function(key, cell_ids) {
            gvec <- as.integer(strsplit(key, "\\|", fixed = FALSE)[[1]])
            detail_rows <- list()
            somatic_lines <- character(0)
            loh_lines <- character(0)
            if (length(label_variant_ids) == 0) {
              return(list(lines = "WT", detail = data.frame()))
            }
            add_variant <- function(vid, category) {
              gene <- get_gene_label(vid)
              if (is.na(gene) || gene == "") return()
              short_var <- get_short_variant(vid)
              region_id <- variant_region$region_id[match(vid, variant_region$variant_id)]
              alt_loss <- FALSE
              if (!is.na(region_id) && region_id %in% names(alt_loss_by_region)) {
                alt_loss <- isTRUE(alt_loss_by_region[[region_id]])
              }
              if (category == "LOH") {
                support <- support_in_clone(vid, cell_ids)
                subclonal_flag <- is.finite(support$n_support) && support$n_support >= min_cells_group
                short_var_label <- short_var
                row_pos <- loh_row_pos[vid]
                callable <- logical(0)
                cn_info <- compute_cn_state(vid, cell_ids)
                loh_flag <- FALSE
                if (length(row_pos) > 0 && !is.na(row_pos)) {
                  cell_pos <- cell_pos_map[cell_ids]
                  cell_pos <- cell_pos[!is.na(cell_pos)]
                  if (length(cell_pos) > 0) {
                    af_v <- vaf_loh[row_pos, cell_pos] / vaf_scale_loh
                    dp_v <- dp_loh[row_pos, cell_pos]
                    callable <- is.finite(af_v) & is.finite(dp_v) & dp_v >= d_min
                    if (sum(callable, na.rm = TRUE) >= loh_min_cells) {
                      loh_flag <- TRUE
                    }
                  }
                }
                if (!loh_flag && cn_info$state == "CN1" && alt_loss) {
                  loh_flag <- TRUE
                }
                subclonal_fallback <- !loh_flag && subclonal_flag
                final_label <- NA_character_
                if (loh_flag) {
                  loh_subtype <- unname(loh_subtype_by_vid[vid])
                  if (!length(loh_subtype) || is.na(loh_subtype) || !nzchar(loh_subtype)) {
                    loh_subtype <- "LOH"
                  }
                  if (loh_subtype == "LOH") {
                    if (cn_info$state == "CN1") {
                      loh_subtype <- "LOH_DEL"
                    } else if (cn_info$state == "CN2") {
                      loh_subtype <- "LOH_CN"
                    }
                  }
                  final_label <- loh_subtype
                  if (identical(final_label, "LOH_DEL")) final_label <- "LOH"
                  if (identical(final_label, "LOH_CN")) final_label <- "CN LOH"
                }
                if (!loh_flag && !subclonal_flag) return()
                if (subclonal_fallback) {
                  final_label <- support_label(support)
                  short_var_label <- paste0(short_var, "*")
                }
                line <- paste(gene, short_var_label, ":", final_label)
                detail_rows[[length(detail_rows) + 1]] <<- data.frame(
                  variant_id = vid,
                  category = category,
                  gene = gene,
                  short_variant = short_var_label,
                  genotype = NA_character_,
                  final_label = final_label,
                  cn_state = cn_info$state,
                  cn_conf = cn_info$conf,
                  cn_n = cn_info$n_obs,
                  het_in_cn1 = FALSE,
                  region_id = region_id,
                  alt_loss_evidence = alt_loss,
                  loh_marker_conflict = FALSE,
                  support_cells = as.integer(support$n_support),
                  support_evaluable_cells = as.integer(support$n_evaluable),
                  support_threshold = as.integer(min_cells_group),
                  is_subclonal = subclonal_fallback,
                  mixture_kind = "",
                  stringsAsFactors = FALSE
                )
                loh_lines <<- c(loh_lines, line)
                return()
              }
              idx <- analysis_index[vid]
              if (length(idx) == 0 || is.na(idx) || idx > length(gvec)) return()
              g <- gvec[idx]
              # Multiallelic site: a clone HOM for one allele is WT for the others,
              # so a missing call there is shown as WT, not MISSING.
              if (is.na(g) || g == 3L) {
                site <- sub("^([^:]+:[^:]+):.*$", "\\1", vid)
                sib <- setdiff(names(analysis_index)[sub("^([^:]+:[^:]+):.*$", "\\1", names(analysis_index)) == site], vid)
                sib_idx <- analysis_index[sib]
                sib_idx <- sib_idx[!is.na(sib_idx) & sib_idx <= length(gvec)]
                if (length(sib_idx) && any(gvec[sib_idx] == 2L, na.rm = TRUE)) g <- 0L
              }
              cn_info <- compute_cn_state(vid, cell_ids)
              cn_state <- cn_info$state
              final_label <- final_label_for_variant(g, cn_state)
              # One copy cannot carry a heterozygous call: if the clone is HET for another
              # variant in the same gene, the CN1 estimate at this amplicon is noise, so WT stays WT.
              if (identical(final_label, "DEL")) {
                same_gene <- setdiff(names(analysis_index)[vapply(names(analysis_index), function(v) identical(get_gene_label(v), get_gene_label(vid)), logical(1))], vid)
                gi <- analysis_index[same_gene]; gi <- gi[!is.na(gi) & gi <= length(gvec)]
                if (length(gi) && any(gvec[gi] == 1L, na.rm = TRUE)) final_label <- "WT"
              }
              mix <- clone_mixture_check(vid, g, cell_ids)
              if (isTRUE(mix$flag)) final_label <- "MIXED"
              if (vid %in% names(clone_fit_rows_plot) && !isTRUE(clone_fit_rows_plot[[vid]])) short_var <- paste0(short_var, " [p]")
              support <- support_in_clone(vid, cell_ids)
              subclonal_flag <- is.finite(support$n_support) && support$n_support >= min_cells_group
              subclonal_fallback <- !isTRUE(joint_inference) && final_label %in% c("WT", "MISSING") && subclonal_flag
              if (subclonal_fallback) {
                final_label <- support_label(support)
              }
              short_var_label <- if (subclonal_fallback) paste0(short_var, "*") else short_var
              line <- paste(gene, short_var_label, ":", final_label)
              het_in_cn1 <- cn_state == "CN1" && g == 1L
              loh_conflict <- final_label == "LOH" && alt_loss
              detail_rows[[length(detail_rows) + 1]] <<- data.frame(
                variant_id = vid,
                category = category,
                gene = gene,
                short_variant = short_var_label,
                genotype = genotype_label(g),
                final_label = final_label,
                cn_state = cn_state,
                cn_conf = cn_info$conf,
                cn_n = cn_info$n_obs,
                het_in_cn1 = het_in_cn1,
                region_id = region_id,
                alt_loss_evidence = alt_loss,
                loh_marker_conflict = loh_conflict,
                support_cells = as.integer(support$n_support),
                support_evaluable_cells = as.integer(support$n_evaluable),
                support_threshold = as.integer(min_cells_group),
                is_subclonal = subclonal_fallback,
                mixture_kind = if (isTRUE(mix$flag)) mix$kind else "",
                stringsAsFactors = FALSE
              )
              if (final_label != "WT" && final_label != "MISSING") {
                somatic_lines <<- c(somatic_lines, line)
              }
            }

            for (vid in somatic_variant_ids) add_variant(vid, "Somatic")
            if (length(loh_variant_ids) > 0) {
              for (vid in loh_variant_ids) add_variant(vid, "LOH")
            }
            lines <- c(somatic_lines, loh_lines)
            if (!length(lines)) lines <- "WT"
            detail_df <- if (length(detail_rows) > 0) do.call(rbind, detail_rows) else data.frame()
            list(lines = lines, detail = detail_df)
          }

          build_label <- function(key, n_cells, arm_cn_all, cell_ids) {
            info <- build_variant_lines(key, cell_ids)
            cn_line <- cn_arm_summary(arm_cn_all, loss_thr = cn_loh_max, gain_thr = cn_amp_min)
            label <- paste(c(info$lines, cn_line, paste0("n=", n_cells)), collapse = "\n")
            list(label = label, detail = info$detail)
          }

          build_snv_diff_lines <- function(child_key, parent_key) {
            if (is.na(child_key) || is.na(parent_key)) return(character(0))
            g_child <- as.integer(strsplit(child_key, "\\|", fixed = FALSE)[[1]])
            g_parent <- as.integer(strsplit(parent_key, "\\|", fixed = FALSE)[[1]])
            if (length(g_child) == 0 || length(g_parent) == 0) return(character(0))
            lines <- character(0)
            for (vid in somatic_variant_ids) {
              idx <- analysis_index[vid]
              if (length(idx) == 0 || is.na(idx) || idx > length(g_child) || idx > length(g_parent)) next
              gc <- g_child[idx]
              gp <- g_parent[idx]
              if (is.na(gc) || is.na(gp) || gc == 3L || gp == 3L) next
              if (gc != gp) {
                gene <- get_gene_label(vid)
                if (is.na(gene) || gene == "") next
                short_var <- get_short_variant(vid)
                line <- paste(gene, short_var, ":", genotype_label(gc))
                lines <- c(lines, line)
              }
            }
            lines
          }

          build_child_genotype <- function(child_key, parent_key) {
            diff_lines <- build_snv_diff_lines(child_key, parent_key)
            if (!length(diff_lines)) return("WT")
            paste(diff_lines, collapse = "; ")
          }

          group_labels <- rep(NA_character_, nrow(group_tbl))
          group_arm_cn <- vector("list", nrow(group_tbl))
          for (i in seq_len(nrow(group_tbl))) {
            gid <- group_tbl$group_id_step5[i]
            key <- group_tbl$key[i]
            group_cells <- as.character(assign_tbl$cell_id[which(assign_tbl$group_id_step5 %in% gid)])
            group_cells <- intersect(group_cells, colnames(arm_cn_plot))
            arm_cn_all <- rep(NA_real_, nrow(arm_cn_plot))
            if (length(group_cells) > 0) {
              arm_cn_all <- apply(arm_cn_plot[, group_cells, drop = FALSE], 1, median, na.rm = TRUE)
            }
            group_arm_cn[[i]] <- arm_cn_all
            label_info <- build_label(key, group_tbl$n_cells[i], arm_cn_all, group_cells)
            group_labels[i] <- label_info$label
          }
          group_tbl$label <- group_labels

          clone_size <- setNames(clone_summary$n_cells, clone_summary$clone_id_final)
          clone_key <- setNames(clone_summary$genotype_key, clone_summary$clone_id_final)

          clone_arm_cn <- list()
          clone_ids <- unique(assign_tbl$clone_id_final)
          clone_ids <- clone_ids[clone_ids != "unassigned_low_quality"]
          clone_labels <- setNames(rep(NA_character_, length(clone_ids)), clone_ids)
          clone_detail_rows <- list()
          for (cid in clone_ids) {
            clone_cells <- as.character(assign_tbl$cell_id[assign_tbl$clone_id_final == cid])
            clone_cells <- intersect(clone_cells, colnames(arm_cn_plot))
            arm_cn_all <- rep(NA_real_, nrow(arm_cn_plot))
            if (length(clone_cells) > 0) {
              arm_cn_all <- apply(arm_cn_plot[, clone_cells, drop = FALSE], 1, median, na.rm = TRUE)
            }
            clone_arm_cn[[cid]] <- arm_cn_all
            key <- clone_key[[cid]]
            if (!is.null(key) && !is.na(key)) {
              label_info <- build_label(key, clone_size[[cid]], arm_cn_all, clone_cells)
              clone_labels[[cid]] <- label_info$label
              if (nrow(label_info$detail) > 0) {
                detail <- label_info$detail
                detail$clone_id_final <- cid
                detail$n_cells <- clone_size[[cid]]
                detail$sample <- sample_tag
                clone_detail_rows[[length(clone_detail_rows) + 1]] <- detail
              }
            }
          }

          clone_detail <- NULL
          if (length(clone_detail_rows) > 0) {
            clone_detail <- do.call(rbind, clone_detail_rows)
          }

          true_groups$clone_n <- clone_size[true_groups$clone_id_final]
          true_groups$clone_key <- clone_key[true_groups$clone_id_final]
          true_groups$clone_num <- as.character(seq_len(nrow(true_groups)))
          clone_num_map <- setNames(true_groups$clone_num, true_groups$clone_id_final)
          # Optional: options(cellsync.clone_plot.hide_candidates = TRUE) draws resolved clones only.
          # Candidate subclones stay in every saved table, the audit object and the SCE; only the
          # plot omits them, and clone numbers then count the drawn clones.
          plot_hidden_ids <- character(0)
          if (isTRUE(getOption("cellsync.clone_plot.hide_candidates", FALSE))) {
            plot_hidden_ids <- intersect(true_groups$clone_id_final,
              clone_summary$clone_id_final[!(clone_summary$is_resolved %in% TRUE)])
            if (length(plot_hidden_ids) >= nrow(true_groups)) plot_hidden_ids <- character(0)
            plot_shown <- !(true_groups$clone_id_final %in% plot_hidden_ids)
            true_groups$clone_num <- ""
            true_groups$clone_num[plot_shown] <- as.character(seq_len(sum(plot_shown)))
            clone_num_map <- setNames(true_groups$clone_num, true_groups$clone_id_final)
          }
          clone_protein_z <- NULL
          protein_is_zscore <- isTRUE(protein_zscore)
          protein_markers <- c("BCMA", "GPRC5D", "CD38")
          find_protein_feature <- function(features, patterns) {
            if (!length(features) || !length(patterns)) return(NA_integer_)
            feats <- as.character(features)
            feats[is.na(feats)] <- ""
            for (pat in patterns) {
              hits <- grep(pat, feats, ignore.case = TRUE, perl = TRUE)
              if (length(hits)) return(hits[1])
            }
            NA_integer_
          }
          marker_patterns <- list(
            BCMA = c("^BCMA$", "TNFRSF17", "CD269", "BCMA"),
            GPRC5D = c("^GPRC5D$", "GPRC5D"),
            CD38 = c("^CD38($|\\b|\\()", "CD38")
          )
          protein_feature_idx <- setNames(rep(NA_integer_, length(protein_markers)), protein_markers)
          protein_mat_plot <- NULL
          if (isTRUE(protein) && nrow(true_groups) > 0) {

            protein_name_plot <- .resolve_altExp_name(sce_s, c("Protein", "protein"), error_if_missing = FALSE)
            if (is.null(protein_name_plot)) {
              warning("infer_clones: protein=TRUE but Protein altExp missing for ", sample_tag, ".", call. = FALSE)
            } else {
              protein_sce_plot <- SingleCellExperiment::altExp(sce_s, protein_name_plot)
              protein_assays_plot <- if (isTRUE(protein_is_zscore)) {
                c("clr", "CLR")
              } else {
                c("clr", "CLR", "dsb", "DSB")
              }
              protein_assay_plot <- .resolve_assay_name(protein_sce_plot, protein_assays_plot, error_if_missing = FALSE)
              protein_mat <- NULL
              if (!is.null(protein_assay_plot)) {
                protein_mat <- SummarizedExperiment::assay(protein_sce_plot, protein_assay_plot, withDimnames = TRUE)
              } else {
                counts_assay_plot <- .resolve_assay_name(
                  protein_sce_plot,
                  c("Protein", "counts", "ADT", "adt", "read_counts"),
                  error_if_missing = FALSE
                )
                if (is.null(counts_assay_plot)) {
                  warning(
                    "infer_clones: protein=TRUE but no usable normalized or raw protein assay found for ",
                    sample_tag, ".",
                    call. = FALSE
                  )
                } else {
                  raw_mat <- SummarizedExperiment::assay(protein_sce_plot, counts_assay_plot, withDimnames = TRUE)
                  log_mat <- log1p(raw_mat)
                  if (is(log_mat, "Matrix")) {
                    protein_mat <- sweep(log_mat, 2, Matrix::colMeans(log_mat), FUN = "-")
                  } else {
                    protein_mat <- sweep(log_mat, 2, colMeans(log_mat), FUN = "-")
                  }
                }
              }

              if (!is.null(protein_mat)) {
                protein_mat_plot <- protein_mat
                for (mk in protein_markers) {
                  protein_feature_idx[[mk]] <- find_protein_feature(rownames(protein_mat), marker_patterns[[mk]])
                  if (is.na(protein_feature_idx[[mk]])) {
                    warning("infer_clones: ", mk, " marker not found in protein features for ", sample_tag, ".", call. = FALSE)
                  }
                }

                clone_ids_prot <- true_groups$clone_id_final
                protein_expr <- matrix(
                  NA_real_,
                  nrow = length(clone_ids_prot),
                  ncol = length(protein_markers),
                  dimnames = list(clone_ids_prot, protein_markers)
                )
                for (cid in clone_ids_prot) {
                  clone_cells <- as.character(assign_tbl$cell_id[assign_tbl$clone_id_final == cid])
                  clone_cells <- intersect(clone_cells, colnames(protein_mat))
                  if (!length(clone_cells)) next
                  for (mk in protein_markers) {
                    idx <- protein_feature_idx[[mk]]
                    if (is.na(idx)) next
                    vals <- suppressWarnings(as.numeric(protein_mat[idx, clone_cells, drop = TRUE]))
                    vals <- vals[is.finite(vals)]
                    if (length(vals)) protein_expr[cid, mk] <- stats::median(vals)
                  }
                }

                clone_protein_z <- protein_expr
                if (isTRUE(protein_is_zscore)) {
                  for (mk in colnames(clone_protein_z)) {
                    vals <- clone_protein_z[, mk]
                    finite_idx <- which(is.finite(vals))
                    zvals <- rep(NA_real_, length(vals))
                    if (length(finite_idx) >= 2 && isTRUE(stats::sd(vals[finite_idx]) > 0)) {
                      zvals[finite_idx] <- as.numeric(scale(vals[finite_idx]))
                    } else if (length(finite_idx) >= 1) {
                      zvals[finite_idx] <- 0
                    }
                    clone_protein_z[, mk] <- zvals
                  }
                }
              }
            }
          }

          x_span <- diff(range(c(true_groups$x - true_groups$r, true_groups$x + true_groups$r), na.rm = TRUE))
          if (!isTRUE(is.finite(x_span)) || x_span <= 0) x_span <- 1
          true_groups$x <- true_groups$x - 0.12 * x_span

          circles <- data.frame(
            x = true_groups$x,
            y = true_groups$y,
            r = true_groups$r,
            fill = grDevices::adjustcolor(true_groups$color, alpha.f = 0.20),
            border = vapply(true_groups$color, darken_color, character(1), factor = 0.70),
            line = 1.5,
            is_parent = TRUE,
            label = as.character(true_groups$clone_num),
            dot_state = rep(NA_character_, nrow(true_groups)),
            stringsAsFactors = FALSE
          )

          if (length(plot_hidden_ids)) {
            circles <- circles[!(true_groups$clone_id_final %in% plot_hidden_ids), , drop = FALSE]
          }

          for (i in seq_len(nrow(true_groups))) {
            parent_id <- true_groups$clone_id_final[i]
            if (parent_id %in% plot_hidden_ids) next
            parent_x <- true_groups$x[i]
            parent_y <- true_groups$y[i]
            parent_r <- true_groups$r[i]
            clone_cells <- as.character(assign_tbl$cell_id[assign_tbl$clone_id_final == parent_id])
            clone_cells <- unique(clone_cells[!is.na(clone_cells) & nzchar(clone_cells)])
            n_clone_cells <- length(clone_cells)
            n_dots <- max(1L, as.integer(round(n_clone_cells / dot_divisor)))
            cell_states <- classify_clone_cells_for_dots(parent_id, clone_cells)
            state_counts <- table(factor(cell_states, levels = c("WT", "HET", "HOM")))
            dot_counts <- allocate_dot_counts(state_counts, n_dots)
            dot_states <- interleave_dot_states(dot_counts)
            if (!length(dot_states)) next

            dot_r <- parent_r * sqrt(0.62 / length(dot_states))
            dot_r <- max(min_child_radius, min(dot_r, parent_r * 0.18))
            packed_child <- pack_equal_within_parent(
              n_dots = length(dot_states),
              parent_r = parent_r * 0.98,
              dot_r = dot_r,
              min_dot_r = min_child_radius * 0.6
            )
            n_place <- min(nrow(packed_child), length(dot_states))
            if (n_place <= 0) next
            dot_states <- dot_states[seq_len(n_place)]
            packed_child <- packed_child[seq_len(n_place), , drop = FALSE]

            for (j in seq_len(n_place)) {
              st <- dot_states[j]
              if (is.na(st) || !nzchar(st)) st <- "WT"
              fill_col <- NA_character_
              border_col <- darken_color(true_groups$color[i], factor = 0.70)
              line_w <- 0.65
              if (st == "HET") {
                fill_col <- grDevices::adjustcolor(true_groups$color[i], alpha.f = 0.85)
                border_col <- darken_color(true_groups$color[i], factor = 0.72)
              } else if (st == "HOM") {
                fill_col <- darken_color(true_groups$color[i], factor = 0.45)
                border_col <- darken_color(true_groups$color[i], factor = 0.30)
              }
              circles <- rbind(circles, data.frame(
                x = parent_x + packed_child$x[j],
                y = parent_y + packed_child$y[j],
                r = packed_child$r[j],
                fill = fill_col,
                border = border_col,
                line = line_w,
                is_parent = FALSE,
                label = "",
                dot_state = st,
                stringsAsFactors = FALSE
              ))
            }
          }

          circle_scale <- suppressWarnings(as.numeric(getOption("cellsync.clone_plot.circle_scale", 1.18))[1])
          if (!isTRUE(is.finite(circle_scale)) || circle_scale <= 0) circle_scale <- 1
          if (!isTRUE(all(is.finite(circles$r)))) {
            circles$r[!is.finite(circles$r)] <- 0
          }
          circles$r <- circles$r * circle_scale

          if (length(clone_detail_rows) > 0 && isTRUE(write_outputs)) {
            detail_cols <- c(
              "sample", "clone_id_final", "n_cells", "variant_id", "category", "gene", "short_variant",
              "genotype", "final_label", "cn_state", "cn_conf", "cn_n",
              "het_in_cn1", "region_id", "alt_loss_evidence", "loh_marker_conflict",
              "support_cells", "support_evaluable_cells", "support_threshold", "is_subclonal",
              "mixture_kind"
            )
            detail_cols <- detail_cols[detail_cols %in% colnames(clone_detail)]
            clone_detail <- clone_detail[, detail_cols, drop = FALSE]
            detail_path <- file.path(out_dir, paste0("step6_clone_variant_labels_", sample_tag, ".csv"))
            utils::write.csv(clone_detail, detail_path, row.names = FALSE)
          }

          pdf_path <- file.path(out_dir, paste0("step6_circle_plot_", sample_tag, ".pdf"))
          png_path <- file.path(out_dir, paste0("step6_circle_plot_", sample_tag, ".png"))

          chart_data <- NULL
          if (nrow(true_groups) > 0) {
            clone_ids_order <- true_groups$clone_id_final
            clone_nums <- clone_num_map[clone_ids_order]

            mut_order <- character(0)
            mut_keys <- character(0)
            detail_df <- NULL
            if (!is.null(clone_detail) && nrow(clone_detail) > 0) {
              detail_df <- as.data.frame(clone_detail, stringsAsFactors = FALSE)
              needed_cols <- c("clone_id_final", "category", "gene", "short_variant", "final_label", "variant_id")
              missing_cols <- setdiff(needed_cols, colnames(detail_df))
              if (length(missing_cols)) detail_df <- NULL
            }
            if (!is.null(detail_df) && nrow(detail_df) > 0) {
              gene_label <- detail_df$gene
              gene_label[is.na(gene_label) | gene_label == ""] <- detail_df$short_variant[is.na(gene_label) | gene_label == ""]
              gene_label[is.na(gene_label) | gene_label == ""] <- detail_df$variant_id[is.na(gene_label) | gene_label == ""]
              short_label <- detail_df$short_variant
              short_label[is.na(short_label) | short_label == ""] <- detail_df$variant_id[is.na(short_label) | short_label == ""]
              short_label_display <- short_label
              subclonal_rows <- rep(FALSE, nrow(detail_df))
              if ("is_subclonal" %in% colnames(detail_df)) {
                subclonal_rows <- as.logical(detail_df$is_subclonal)
                subclonal_rows[is.na(subclonal_rows)] <- FALSE
              }
              short_label_display[subclonal_rows] <- sub("\\*$", "", short_label_display[subclonal_rows])
              mut_label <- ifelse(
                grepl("^LOH", toupper(detail_df$category)),
                paste0(gene_label, "\nLOH"),
                paste0(gene_label, "\n", short_label_display)
              )
              detail_df$mut_label <- mut_label
              category_key <- toupper(as.character(detail_df$category))
              category_key[is.na(category_key) | !nzchar(category_key)] <- "VARIANT"
              variant_key <- as.character(detail_df$variant_id)
              missing_variant_key <- is.na(variant_key) | !nzchar(variant_key)
              variant_key[missing_variant_key] <- detail_df$mut_label[missing_variant_key]
              detail_df$mut_key <- paste(category_key, variant_key, sep = "::")

              mutated_rows <- grepl("^LOH", toupper(detail_df$category)) |
                (!is.na(detail_df$final_label) & !detail_df$final_label %in% c("WT", "MISSING"))
              detail_df <- detail_df[mutated_rows, , drop = FALSE]
              if (nrow(detail_df)) {
                detail_df <- detail_df[detail_df$clone_id_final %in% clone_ids_order, , drop = FALSE]
              }
              if (nrow(detail_df)) {
                mut_keys <- unique(detail_df$mut_key)
                mut_order <- vapply(mut_keys, function(k) {
                  labels_k <- detail_df$mut_label[detail_df$mut_key == k]
                  labels_k <- labels_k[!is.na(labels_k) & nzchar(labels_k)]
                  if (length(labels_k)) labels_k[1] else k
                }, character(1))
              }
            }

            geno_mat <- matrix(
              "MISSING",
              nrow = length(clone_ids_order),
              ncol = length(mut_keys),
              dimnames = list(as.character(clone_nums), mut_keys)
            )
            # WT requires an observed reference genotype; absence of an annotation
            # is not evidence of reference reads.
            for (r in seq_along(clone_ids_order)) {
              cid <- clone_ids_order[r]
              g <- suppressWarnings(as.integer(strsplit(clone_key[[cid]], "|", fixed = TRUE)[[1]]))
              for (j in seq_along(mut_keys)) {
                vid <- sub("^[^:]+::", "", mut_keys[j])
                vi <- match(vid, analysis_variants)
                support <- support_in_clone(vid, assign_tbl$cell_id[assign_tbl$clone_id_final == cid])
                if (!is.na(vi) && vi <= length(g) && g[vi] %in% 4L) {
                  geno_mat[r, j] <- "HOMDEL"
                } else if (!is.na(vi) && vi <= length(g) && support$n_evaluable > 0 && g[vi] %in% 0:2) {
                  geno_mat[r, j] <- c("WT", "HET", "HOM")[g[vi] + 1L]
                } else if (!is.na(vi) && vi <= length(g)) {
                  # Multiallelic site: cells HOM for another allele are not callable for this
                  # one, but the clone is WT for it by construction.
                  site_v <- sub("^([^:]+:[^:]+):.*$", "\\1", analysis_variants)
                  sib <- setdiff(which(site_v == site_v[vi]), vi)
                  sib <- sib[sib <= length(g)]
                  if (length(sib) && any(g[sib] == 2L, na.rm = TRUE)) geno_mat[r, j] <- "WT"
                }
              }
            }
            if (!is.null(detail_df) && nrow(detail_df) > 0 && length(mut_keys)) {
              for (i in seq_len(nrow(detail_df))) {
                rid <- detail_df$mut_key[i]
                cid <- detail_df$clone_id_final[i]
                if (is.na(rid) || rid == "" || is.na(cid) || cid == "") next
                rpos <- match(cid, clone_ids_order)
                cpos <- match(rid, mut_keys)
                if (!is.na(rpos) && !is.na(cpos)) {
                  if (geno_mat[rpos, cpos] == "MISSING" && !identical(detail_df$final_label[i], "HOMDEL")) next
                  lbl <- detail_df$final_label[i]
                  if (is.na(lbl) || lbl == "") lbl <- "MISSING"
                  if (grepl("^LOH", toupper(detail_df$category[i]))) {
                    lbl <- paste(lbl, geno_mat[rpos, cpos], sep = "\n")
                  }
                  geno_mat[rpos, cpos] <- lbl
                }
              }
              if (length(mut_order) == ncol(geno_mat)) {
                colnames(geno_mat) <- mut_order
              }
            }

            protein_mat <- NULL
            protein_labels <- character(0)
            if (isTRUE(protein) && !is.null(clone_protein_z) && ncol(clone_protein_z) > 0) {
              protein_mat <- clone_protein_z[clone_ids_order, , drop = FALSE]
              protein_labels <- colnames(protein_mat)
              protein_labels <- gsub("(?i)\\s*\\(?z[- ]?score\\)?", "", protein_labels, perl = TRUE)
              protein_labels <- trimws(protein_labels)
            }

            cn_arm_order <- rownames(arm_cn_plot)
            cn_centered <- NULL
            if (length(cn_arm_order) > 0) {
              cn_centered <- vapply(
                clone_ids_order,
                function(cid) build_cn_centered_strip(clone_arm_cn[[cid]], arm_order = cn_arm_order),
                numeric(length(cn_arm_order))
              )
              cn_centered <- t(cn_centered)
              rownames(cn_centered) <- as.character(clone_nums)
              colnames(cn_centered) <- cn_arm_order
            }

            chart_data <- list(
              geno = geno_mat,
              protein_z = protein_mat,
              protein_is_zscore = protein_is_zscore,
              protein_labels = protein_labels,
              row_labels = as.character(clone_nums),
              row_candidates = !clone_summary$is_resolved[match(clone_ids_order, clone_summary$clone_id_final)],
              has_subclonal_labels = !is.null(detail_df) && "is_subclonal" %in% names(detail_df) && any(detail_df$is_subclonal, na.rm = TRUE),
              row_colors = as.character(true_groups$color),
              col_labels = mut_order,
              cn_centered = cn_centered,
              cn_label = "CN segments"
            )
            plot_audit <- list(clone_ids = clone_ids_order, row_labels = clone_nums,
              genotype = geno_mat, cn_centered = cn_centered,
              missing_color = "#E0E0E0", neutral_cn_color = "#FFFFFF")
            stopifnot(!anyNA(clone_ids_order), !anyDuplicated(clone_ids_order),
                      setequal(clone_ids_order, clone_summary$clone_id_final))
            if (length(plot_hidden_ids)) {
              keep_rows <- !(clone_ids_order %in% plot_hidden_ids)
              chart_data$geno <- chart_data$geno[keep_rows, , drop = FALSE]
              if (!is.null(chart_data$protein_z)) chart_data$protein_z <- chart_data$protein_z[keep_rows, , drop = FALSE]
              if (!is.null(chart_data$cn_centered)) chart_data$cn_centered <- chart_data$cn_centered[keep_rows, , drop = FALSE]
              chart_data$row_labels <- chart_data$row_labels[keep_rows]
              chart_data$row_candidates <- chart_data$row_candidates[keep_rows]
              chart_data$row_colors <- chart_data$row_colors[keep_rows]
            }
          }

          umap_panel_data <- NULL
          if (isTRUE(getOption("cellsync.clone_plot.include_umap", FALSE)) && nrow(true_groups) > 0) {
            tumor_cells_umap <- unique(as.character(assign_tbl$cell_id))
            tumor_cells_umap <- tumor_cells_umap[!is.na(tumor_cells_umap) & nzchar(tumor_cells_umap)]
            tumor_idx_umap <- match(tumor_cells_umap, colnames(sce))
            keep_idx <- is.finite(tumor_idx_umap)
            tumor_cells_umap <- tumor_cells_umap[keep_idx]
            tumor_idx_umap <- as.integer(tumor_idx_umap[keep_idx])
            if (length(tumor_idx_umap) >= 3L) {
              cfg_umap <- if (exists("default_cell_classification_config", mode = "function")) {
                tryCatch(default_cell_classification_config(), error = function(e) list())
              } else {
                list()
              }
              cfg_umap$vaf_assay <- vaf_assay
              cfg_umap$dp_assay <- dp_assay
              cfg_umap$vaf_threshold <- 0
              cfg_umap$dp_threshold <- 0
              cfg_umap$cluster_min_features <- cfg_umap$cluster_min_features %||% 1L
              cfg_umap$cluster_max_features <- cfg_umap$cluster_max_features %||% 200L
              umap_n_neighbors_default <- min(15L, max(2L, length(tumor_idx_umap) - 1L))
              umap_n_neighbors_max <- max(2L, length(tumor_idx_umap) - 1L)
              umap_n_neighbors_opt <- getOption("cellsync.clone_plot.umap_n_neighbors", NULL)
              if (!is.null(umap_n_neighbors_opt)) {
                umap_n_neighbors_opt <- suppressWarnings(as.integer(round(as.numeric(umap_n_neighbors_opt)[1])))
              }
              if (!is.null(umap_n_neighbors_opt) && isTRUE(is.finite(umap_n_neighbors_opt))) {
                cfg_umap$umap_n_neighbors <- max(2L, min(umap_n_neighbors_opt, umap_n_neighbors_max))
              } else {
                cfg_umap$umap_n_neighbors <- umap_n_neighbors_default
              }
              umap_min_dist_opt <- getOption("cellsync.clone_plot.umap_min_dist", NULL)
              if (!is.null(umap_min_dist_opt)) {
                umap_min_dist_opt <- suppressWarnings(as.numeric(umap_min_dist_opt)[1])
              }
              if (!is.null(umap_min_dist_opt) && isTRUE(is.finite(umap_min_dist_opt))) {
                cfg_umap$umap_min_dist <- max(0, min(1, umap_min_dist_opt))
              } else {
                cfg_umap$umap_min_dist <- cfg_umap$umap_min_dist %||% 0.20
              }
              cfg_umap$umap_metric <- cfg_umap$umap_metric %||% "euclidean"
              cfg_umap$seed <- cfg_umap$seed %||% 123L
              coords_umap <- tryCatch({
                if (!exists("compute_umap_from_vaf", mode = "function")) {
                  stop("compute_umap_from_vaf not available.")
                }
                compute_umap_from_vaf(
                  sce = sce,
                  cells = tumor_idx_umap,
                  cfg = cfg_umap,
                  sample_id = sample_tag,
                  verbose = verbose
                )
              }, error = function(e) {
                warning("infer_clones: tumor-only UMAP failed for ", sample_tag, ": ", e$message, call. = FALSE)
                NULL
              })
              if (!is.null(coords_umap) && nrow(coords_umap) == length(tumor_cells_umap)) {
                leiden_resolution <- suppressWarnings(as.numeric(S4Vectors::metadata(sce)$cell_classification_leiden_resolution %||% 0.1))
                if (!isTRUE(is.finite(leiden_resolution)) || leiden_resolution <= 0) leiden_resolution <- 0.1
                leiden_k <- min(30L, max(2L, nrow(coords_umap) - 1L))
                leiden_clusters <- tryCatch({
                  if (!exists("cluster_using_leiden", mode = "function")) stop("cluster_using_leiden not available.")
                  cluster_using_leiden(coords_umap, k = leiden_k, resolution = leiden_resolution)
                }, error = function(e) {
                  warning("infer_clones: Leiden reclustering failed for ", sample_tag, ": ", e$message, call. = FALSE)
                  rep(1L, nrow(coords_umap))
                })
                marker_z <- matrix(
                  NA_real_,
                  nrow = length(tumor_cells_umap),
                  ncol = length(protein_markers),
                  dimnames = list(tumor_cells_umap, protein_markers)
                )
                if (!is.null(protein_mat_plot) && ncol(protein_mat_plot) > 0) {
                  prot_cell_idx <- match(tumor_cells_umap, colnames(protein_mat_plot))
                  valid_cells <- is.finite(prot_cell_idx)
                  for (mk in protein_markers) {
                    feat_idx <- protein_feature_idx[[mk]]
                    if (is.na(feat_idx)) next
                    vals <- rep(NA_real_, length(tumor_cells_umap))
                    vals[valid_cells] <- suppressWarnings(
                      as.numeric(protein_mat_plot[feat_idx, prot_cell_idx[valid_cells], drop = TRUE])
                    )
                    finite_idx <- which(is.finite(vals))
                    if (length(finite_idx) >= 2 && isTRUE(stats::sd(vals[finite_idx]) > 0)) {
                      marker_z[finite_idx, mk] <- as.numeric(scale(vals[finite_idx]))
                    } else if (length(finite_idx) >= 1) {
                      marker_z[finite_idx, mk] <- 0
                    }
                  }
                }
                umap_panel_data <- data.frame(
                  cell_id = tumor_cells_umap,
                  UMAP1 = coords_umap[, 1],
                  UMAP2 = coords_umap[, 2],
                  BCMA_z = marker_z[, "BCMA"],
                  GPRC5D_z = marker_z[, "GPRC5D"],
                  CD38_z = marker_z[, "CD38"],
                  leiden_cluster = suppressWarnings(as.integer(leiden_clusters)),
                  leiden_k = rep(leiden_k, length(tumor_cells_umap)),
                  leiden_resolution = rep(leiden_resolution, length(tumor_cells_umap)),
                  stringsAsFactors = FALSE
                )
              }
            }
          }
          # Figure-panel mode: options(cellsync.clone_plot.figure = list(dims = c(w, h), ...))
          # renders one panel at its final printed size with fixed margins in inches, so
          # text is not shrunk when panels are assembled into a multi-panel figure.
          fig_opts <- getOption("cellsync.clone_plot.figure", NULL)
          text_scale <- fig_opts$text_scale %||% 1.2
          gap_scale <- 0.2
          bottom_col_label_scale <- fig_opts$col_label_scale %||% 1.8
          bottom_title_scale <- 1.8
          clone_number_scale <- fig_opts$clone_number_scale %||% 1.6

          draw_genotype_chart <- function(chart) {
            if (is.null(chart) || is.null(chart$geno)) return(invisible(NULL))
            mat <- chart$geno
            n_row <- nrow(mat)
            n_col <- ncol(mat)
            prot_z <- chart$protein_z
            if (!is.null(prot_z)) {
              prot_z <- as.matrix(prot_z)
              if (nrow(prot_z) != n_row) prot_z <- NULL
            }
            n_protein_cols <- if (!is.null(prot_z)) ncol(prot_z) else 0L
            if (!n_row) return(invisible(NULL))
            row_cols <- chart$row_colors
            if (is.null(row_cols) || length(row_cols) != n_row) {
              row_cols <- rep("grey70", n_row)
            }
            row_highlight_alpha <- 0.5

            label_levels <- c("WT", "HET", "HOM", "SUBCLONAL", "LOH", "CN LOH", "LOH_DEL", "LOH_CN", "LOH_REF", "DEL", "HOMDEL", "MIXED", "MISSING")
            label_colors <- c(
              WT = "white",
              HET = "#FDD49E",
              HOM = "#FC8D59",
              SUBCLONAL = "#FEE391",
              LOH = "#9ECAE1",
              `CN LOH` = "#9ECAE1",
              LOH_DEL = "#6BAED6",
              LOH_CN = "#9ECAE1",
              LOH_REF = "#C6DBEF",
              DEL = "#3182BD",
              HOMDEL = "#08519C",
              MIXED = "#BCBDDC",
              MISSING = "#E0E0E0"
            )
            configured_label_colors <- getOption("cellsync.clone_plot.genotype_colors", NULL)
            if (is.character(configured_label_colors) && !is.null(names(configured_label_colors))) {
              use <- intersect(names(configured_label_colors), names(label_colors))
              label_colors[use] <- configured_label_colors[use]
            }

            cn_strip <- chart$cn_centered
            if (!is.null(cn_strip)) {
              cn_strip <- as.matrix(cn_strip)
              if (nrow(cn_strip) != n_row) cn_strip <- NULL
            }
            has_cn <- !is.null(cn_strip) && ncol(cn_strip) > 0
            n_col_total <- n_col + n_protein_cols + if (has_cn) 1 else 0
            if (!n_col_total) return(invisible(NULL))
            protein_pal <- if (n_protein_cols > 0) {
              grDevices::colorRampPalette(c(getOption("cellsync.clone_plot.low", "#2166AC"), "#BDBDBD", getOption("cellsync.clone_plot.high", "#B2182B")))(201)
            } else {
              NULL
            }
            cn_pal <- if (has_cn) grDevices::colorRampPalette(c(getOption("cellsync.clone_plot.low", "#2166AC"), "#F7F7F7", getOption("cellsync.clone_plot.high", "#B2182B")))(201) else NULL
            protein_is_zscore <- isTRUE(chart$protein_is_zscore)
            protein_col_ranges <- vector("list", n_protein_cols)
            if (n_protein_cols > 0 && !isTRUE(protein_is_zscore) && !is.null(prot_z)) {
              for (p_idx in seq_len(n_protein_cols)) {
                vals <- suppressWarnings(as.numeric(prot_z[, p_idx]))
                vals <- vals[is.finite(vals)]
                if (!length(vals)) next
                vmin <- min(vals)
                vmax <- max(vals)
                protein_col_ranges[[p_idx]] <- list(min = vmin, span = (vmax - vmin))
              }
            }
            col_widths <- rep(1, n_col_total)
            if (has_cn && n_col_total >= 1) {
              col_widths[n_col_total] <- fig_opts$cn_col_width %||% 3.5
            }
            cn_chr_labels <- character(0)
            cn_chr_centers <- numeric(0)
            if (has_cn && ncol(cn_strip) > 0) {
              cn_names <- colnames(cn_strip)
              if (!is.null(cn_names) && length(cn_names)) {
                cn_chr <- gsub("^chr", "", as.character(cn_names), ignore.case = TRUE)
                cn_chr <- sub("([0-9]+).*", "\\1", cn_chr, perl = TRUE)
                cn_chr_num <- suppressWarnings(as.integer(cn_chr))
                for (cc in 1:22) {
                  idx <- which(cn_chr_num == cc)
                  if (!length(idx)) next
                  cn_chr_labels <- c(cn_chr_labels, as.character(cc))
                  cn_chr_centers <- c(cn_chr_centers, (min(idx) + max(idx)) / 2)
                }
              }
            }
            x_edges <- c(0, cumsum(col_widths))
            x_centers <- x_edges[-length(x_edges)] + col_widths / 2
            xlim <- c(0, sum(col_widths))
            ylim <- c(0.5, n_row + 0.5)
            plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "")

            for (i in seq_len(n_row)) {
              y_bottom <- n_row - i + 0.5
              y_top <- n_row - i + 1.5
              rect(
                0, y_bottom, sum(col_widths), y_top,
                col = grDevices::adjustcolor(row_cols[i], alpha.f = row_highlight_alpha),
                border = NA
              )
              for (j in seq_len(n_col_total)) {
                x_left <- x_edges[j]
                x_right <- x_edges[j + 1]
                x_mid <- x_centers[j]
                if (j <= n_col) {
                  val <- as.character(mat[i, j])
                  color_key <- sub("\n.*$", "", val)
                  if (is.na(val) || !nzchar(val) || !(color_key %in% names(label_colors))) val <- color_key <- "MISSING"
                  rect(x_left, y_bottom, x_right, y_top,
                       col = label_colors[[color_key]], border = "grey70", lwd = 0.4)
                  text(x_mid, n_row - i + 1, val, cex = 0.55 * text_scale, font = 2)
                } else if (j <= (n_col + n_protein_cols)) {
                  p_idx <- j - n_col
                  z_val <- suppressWarnings(as.numeric(prot_z[i, p_idx]))
                  col_fill <- "#E0E0E0"
                  if (is.finite(z_val)) {
                    if (isTRUE(protein_is_zscore)) {
                      z_clip <- max(-2, min(2, z_val))
                      col_idx <- round((z_clip + 2) / 4 * 200) + 1
                      if (is.finite(col_idx) && col_idx >= 1 && col_idx <= 201) {
                        col_fill <- protein_pal[col_idx]
                      }
                    } else {
                      range_info <- protein_col_ranges[[p_idx]]
                      if (!is.null(range_info)) {
                        if (!is.finite(range_info$span) || range_info$span <= 0) {
                          col_idx <- 101
                        } else {
                          col_idx <- round((z_val - range_info$min) / range_info$span * 200) + 1
                        }
                        col_idx <- max(1, min(201, col_idx))
                        col_fill <- protein_pal[col_idx]
                      }
                    }
                  }
                  rect(x_left, y_bottom, x_right, y_top,
                       col = col_fill, border = "grey70", lwd = 0.4)
                } else if (has_cn && j == n_col_total) {
                  vals <- suppressWarnings(as.numeric(cn_strip[i, ]))
                  n_seg <- length(vals)
                  rect(x_left, y_bottom, x_right, y_top, col = "white", border = "grey70", lwd = 0.4)
                  if (n_seg > 0) {
                    seg_edges <- seq(x_left, x_right, length.out = n_seg + 1L)
                    y_inset <- 0.12
                    for (k in seq_len(n_seg)) {
                      v <- vals[k]
                      col_fill <- "#EBEBEB"
                      if (is.finite(v)) {
                        v_clip <- max(-2, min(2, v))
                        col_idx <- round((v_clip + 2) / 4 * 200) + 1
                        col_idx <- max(1, min(201, col_idx))
                        col_fill <- cn_pal[col_idx]
                      }
                      rect(
                        seg_edges[k], y_bottom + y_inset, seg_edges[k + 1L], y_top - y_inset,
                        col = col_fill, border = NA
                      )
                    }
                    segments(x_mid, y_bottom + y_inset, x_mid, y_top - y_inset,
                             col = grDevices::adjustcolor("grey35", alpha.f = 0.35), lwd = 0.4)
                  }
                }
              }
              rect(0, y_bottom, sum(col_widths), y_top,
                   col = NA,
                   border = grDevices::adjustcolor(row_cols[i], alpha.f = 0.7),
                   lwd = 3.9,
                   lty = if (!is.null(chart$row_candidates) && isTRUE(chart$row_candidates[i])) 2 else 1)
            }

            axis(2, at = seq_len(n_row), labels = FALSE, las = 2, cex.axis = 0.7, tick = FALSE)
            y_at <- seq_len(n_row)
            label_cols_rev <- rev(row_cols)
            text(
              x = par("usr")[1] + 0.002 * diff(par("usr")[1:2]),
              y = y_at,
              labels = rev(chart$row_labels),
              adj = c(1, 0.5),
              col = "black",
              cex = 0.75 * text_scale,
              font = 2,
              xpd = NA
            )
            col_labels <- c(chart$col_labels, chart$protein_labels %||% character(0))
            if (has_cn) col_labels <- c(col_labels, chart$cn_label %||% "CN segments")
            col_labels <- trimws(as.character(col_labels))
            col_labels[is.na(col_labels) | !nzchar(col_labels)] <- "Variant"
            # Draw labels manually so base axis overlap-pruning does not drop columns.
            axis(1, at = x_centers, labels = FALSE, tick = FALSE)
            wrap_width <- max(8L, min(24L, as.integer(floor(70 / max(n_col_total, 1L)))))
            wrapped_labels <- vapply(col_labels, function(lbl) {
              lbl_parts <- strsplit(lbl, "\n", fixed = TRUE)[[1]]
              wrapped_parts <- unlist(lapply(lbl_parts, function(part) {
                # strwrap does not split long genomic-coordinate tokens.
                words <- strsplit(part, " ", fixed = TRUE)[[1]]
                words <- vapply(words, function(word) {
                  if (nchar(word) <= wrap_width) return(word)
                  ii <- seq.int(1L, nchar(word), by = wrap_width)
                  paste(substring(word, ii, pmin(ii + wrap_width - 1L, nchar(word))), collapse = "\n")
                }, character(1))
                part <- paste(words, collapse = " ")
                sp <- strwrap(part, width = wrap_width)
                if (!length(sp)) "" else sp
              }), use.names = FALSE)
              paste(wrapped_parts, collapse = "\n")
            }, character(1))
            if (has_cn && n_col_total >= 1L) {
              wrapped_labels[n_col_total] <- ""
            }
            usr <- par("usr")
            label_y <- usr[3] - (0.06 * gap_scale) * diff(usr[3:4])
            labels_main <- wrapped_labels
            if (has_cn && n_col_total >= 1L) labels_main[n_col_total] <- ""
            label_cex <- 0.45 * text_scale * bottom_col_label_scale
            label_width <- vapply(strsplit(labels_main, "\n", fixed = TRUE), function(lines) {
              if (!length(lines)) return(0)
              max(strwidth(lines, cex = label_cex, font = 2), na.rm = TRUE)
            }, numeric(1))
            fit_ratio <- ((fig_opts$label_fill %||% 0.88) * col_widths) / pmax(label_width, 1e-8)
            label_cex <- label_cex * min(1, fit_ratio)
            text(
              x = x_centers,
              y = label_y,
              labels = labels_main,
              adj = c(0.5, 1),
              xpd = NA,
              cex = label_cex,
              font = 2
            )
            if (has_cn && n_col_total >= 1L) {
              # CN strip stays visible; suppress the explicit "CN segments" text label.
            }
            if (has_cn && length(cn_chr_centers) > 0) {
              cn_col_idx <- n_col_total
              cn_left <- x_edges[cn_col_idx]
              cn_right <- x_edges[cn_col_idx + 1L]
              x_chr <- cn_left + ((cn_chr_centers - 0.5) / ncol(cn_strip)) * (cn_right - cn_left)
              chr_label_y <- usr[3] - (0.029 * gap_scale) * diff(usr[3:4])
              chr_cex <- 0.32 * text_scale * bottom_col_label_scale
              if (!is.null(fig_opts$chr_cex)) {
                # Fixed legible size; keep only labels that fit without overlap.
                chr_cex <- fig_opts$chr_cex
                w_chr <- strwidth(cn_chr_labels, cex = chr_cex, font = 2)
                keep <- logical(length(x_chr))
                # Start after the right edge of the last variant label so the two cannot touch.
                last <- cn_left
                if (n_col_total >= 2L) {
                  prev <- strsplit(labels_main[n_col_total - 1L], "\n", fixed = TRUE)[[1]]
                  if (length(prev)) last <- max(last, x_centers[n_col_total - 1L] + max(strwidth(prev, cex = label_cex, font = 2)) / 2)
                }
                if (!is.null(fig_opts$chr_set)) {
                  pref <- cn_chr_labels %in% as.character(fig_opts$chr_set)
                  x_chr <- x_chr[pref]; cn_chr_labels <- cn_chr_labels[pref]; w_chr <- w_chr[pref]
                  keep <- keep[pref]
                }
                for (q in seq_along(x_chr)) {
                  if (x_chr[q] - w_chr[q] / 2 > last + 0.25 * w_chr[q]) { keep[q] <- TRUE; last <- x_chr[q] + w_chr[q] / 2 }
                }
                x_chr <- x_chr[keep]; cn_chr_labels <- cn_chr_labels[keep]
              } else if (length(x_chr) > 1L) {
                chr_cex <- chr_cex * min(1, 0.85 * min(diff(x_chr)) /
                  max(strwidth(cn_chr_labels, cex = chr_cex, font = 2)))
              }
              text(
                x = x_chr,
                y = chr_label_y,
                labels = cn_chr_labels,
                adj = c(0.5, 1),
                xpd = NA,
                cex = chr_cex,
                font = 2
              )
            }
            max_label_lines <- max(vapply(strsplit(wrapped_labels, "\n", fixed = TRUE), length, integer(1)), 1L)
            # A stop-codon '*' is not a subclonal annotation.
            has_subclonal <- isTRUE(chart$has_subclonal_labels)
            if (isTRUE(has_subclonal)) {
              mtext("* = subclonal variant", side = 3, line = 0.2, adj = 1, cex = 0.55 * text_scale, font = 2)
            }
            if (any(chart$row_candidates %in% TRUE)) {
              mtext("Dashed outline = candidate clone", side = 3,
                    line = if (has_subclonal) 1 else 0.2, adj = 1,
                    cex = 0.55 * text_scale, font = 2, col = "black")
            }
            if (any(grepl("[p]", chart$col_labels, fixed = TRUE))) {
              mtext("[p] = passenger, not used to define clones", side = 3, line = 0.2, adj = 0,
                    cex = 0.55 * text_scale, font = 2, col = "black")
            }
            mtext("Clone ID", side = 2, line = fig_opts$clone_id_line %||% 3, cex = 0.7 * text_scale, font = 2)
          }

          draw_child_table <- function(tbl) {
            par(mar = c(0.5, 0.5, 0.5, 0.5))
            plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
            if (is.null(tbl) || !nrow(tbl)) {
              text(0.5, 0.5, "No child ADO clones", cex = 0.65 * text_scale, font = 2)
              return(invisible(NULL))
            }

            headers <- c("Clone #", "Parent clone", "Genotype", "n cells")
            col_left <- c(0.02, 0.20, 0.40, 0.86)
            col_right <- c(0.20, 0.40, 0.86, 0.98)
            n_row <- nrow(tbl)
            row_h <- 1 / (n_row + 1.4)
            header_y <- 1 - row_h / 2
            bottom <- 1 - row_h * (n_row + 1)

            rect(0, 1 - row_h, 1, 1, col = "grey90", border = "grey70")
            text(col_left, header_y, headers, adj = c(0, 0.5), cex = 0.6 * text_scale, font = 2)

            for (i in seq_len(n_row)) {
              y <- 1 - row_h * (i + 0.5)
              geno <- tbl$genotype[i]
              if (!is.na(geno) && nchar(geno) > 60) geno <- paste0(substr(geno, 1, 57), "...")
              text(col_left[1], y, tbl$clone[i], adj = c(0, 0.5), cex = 0.56 * text_scale, font = 2)
              text(col_left[2], y, tbl$parent_clone[i], adj = c(0, 0.5), cex = 0.56 * text_scale, font = 2)
              text(col_left[3], y, geno, adj = c(0, 0.5), cex = 0.56 * text_scale, font = 2)
              text(col_left[4], y, tbl$n_cells[i], adj = c(0, 0.5), cex = 0.56 * text_scale, font = 2)
            }

            for (i in 0:(n_row + 1)) {
              y <- 1 - row_h * i
              segments(0, y, 1, y, col = "grey85", lwd = 0.5)
            }
            for (x in c(0, col_right)) {
              segments(x, 1, x, bottom, col = "grey85", lwd = 0.5)
            }
          }

          draw_umap_panel <- function(umap_df, marker) {
            old_mar <- par("mar")
            old_pty <- par("pty")
            on.exit(par(mar = old_mar, pty = old_pty), add = TRUE)
            par(mar = c(0.24, 0.24, 0.40, 0.24) * gap_scale, pty = "s")
            if (is.null(umap_df) || !nrow(umap_df)) {
              plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", ann = FALSE)
              box(col = "black", lwd = 0.8)
              text(0.5, 0.55, "Tumor-only VAF UMAP unavailable", cex = 0.72 * text_scale, font = 2)
              text(0.5, 0.42, marker, cex = 0.65 * text_scale, font = 2)
              return(invisible(NULL))
            }
            x <- suppressWarnings(as.numeric(umap_df$UMAP1))
            y <- suppressWarnings(as.numeric(umap_df$UMAP2))
            z_col <- paste0(marker, "_z")
            z_vals <- suppressWarnings(as.numeric(umap_df[[z_col]]))
            ok <- is.finite(x) & is.finite(y) & is.finite(z_vals)
            if (sum(ok) < 2) {
              plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", ann = FALSE)
              box(col = "black", lwd = 0.8)
              text(0.5, 0.56, paste0(marker, " unavailable"), cex = 0.70 * text_scale, font = 2)
              text(0.5, 0.44, "insufficient protein values", cex = 0.58 * text_scale, font = 2)
              return(invisible(NULL))
            }
            x_ok <- x[ok]
            y_ok <- y[ok]
            z_ok <- z_vals[ok]
            x_rng <- range(x_ok, na.rm = TRUE)
            y_rng <- range(y_ok, na.rm = TRUE)
            x_pad <- diff(x_rng) * 0.06
            y_pad <- diff(y_rng) * 0.06
            if (!isTRUE(is.finite(x_pad)) || x_pad <= 0) x_pad <- 0.5
            if (!isTRUE(is.finite(y_pad)) || y_pad <= 0) y_pad <- 0.5
            z_pal <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(201)
            z_clip <- pmax(-2, pmin(2, z_ok))
            z_idx <- round((z_clip + 2) / 4 * 200) + 1
            z_idx <- pmax(1, pmin(201, z_idx))
            plot(
              x_ok, y_ok,
              col = z_pal[z_idx],
              pch = 16,
              cex = 1.00,
              asp = 1,
              xlim = c(x_rng[1] - x_pad, x_rng[2] + x_pad),
              ylim = c(y_rng[1] - y_pad, y_rng[2] + y_pad),
              xlab = "",
              ylab = "",
              axes = FALSE,
              ann = FALSE
            )
            box(col = "black", lwd = 0.8)
            mtext(marker, side = 3, line = 0.02, cex = 0.68 * text_scale, font = 2)
          }

          plot_circles <- function(file, width, height, type = c("pdf", "png")) {
            type <- match.arg(type)
            has_chart <- !is.null(chart_data)
            has_umap <- isTRUE(getOption("cellsync.clone_plot.include_umap", FALSE)) && !is.null(umap_panel_data) && nrow(umap_panel_data) > 0
            n_chart_rows <- if (isTRUE(has_chart) && !is.null(chart_data$geno)) nrow(chart_data$geno) else 0L
            n_chart_rows <- suppressWarnings(as.integer(n_chart_rows))
            if (!isTRUE(is.finite(n_chart_rows)) || n_chart_rows < 0L) n_chart_rows <- 0L
            n_variant_cols <- if (isTRUE(has_chart) && !is.null(chart_data$geno)) ncol(chart_data$geno) else 0L
            n_variant_cols <- suppressWarnings(as.integer(n_variant_cols))
            if (!isTRUE(is.finite(n_variant_cols)) || n_variant_cols < 0L) n_variant_cols <- 0L
            n_protein_cols <- if (isTRUE(has_chart) && !is.null(chart_data$protein_z)) ncol(chart_data$protein_z) else 0L
            n_protein_cols <- suppressWarnings(as.integer(n_protein_cols))
            if (!isTRUE(is.finite(n_protein_cols)) || n_protein_cols < 0L) n_protein_cols <- 0L
            n_display_cols <- n_variant_cols + n_protein_cols
            has_cn_col <- isTRUE(has_chart) &&
              !is.null(chart_data$cn_centered) &&
              nrow(as.matrix(chart_data$cn_centered)) == n_chart_rows &&
              ncol(as.matrix(chart_data$cn_centered)) > 0

            # Auto-widen for many variant columns to reduce x-label overlap.
            # Keep the baseline around width=6 for <=5 variants and expand progressively.
            if (n_display_cols > 5L) {
              extra_variant_cols <- n_display_cols - 5L
              cn_bonus <- if (has_cn_col) 2.0 else 0
              width <- max(width, 6 + 0.85 * extra_variant_cols + cn_bonus)
            }
            if (isTRUE(has_umap)) {
              width <- max(width, 12)
            }

            n_label_lines <- 1L
            if (isTRUE(has_chart) && !is.null(chart_data$col_labels)) {
              label_vec <- c(as.character(chart_data$col_labels), as.character(chart_data$protein_labels %||% character(0)))
              if (has_cn_col) {
                label_vec <- c(label_vec, chart_data$cn_label %||% "CN segments")
              }
              label_vec <- trimws(label_vec)
              label_vec[is.na(label_vec) | !nzchar(label_vec)] <- "Variant"
              wrap_width <- max(8L, min(24L, as.integer(floor(70 / max(length(label_vec), 1L)))))
              n_label_lines <- max(vapply(label_vec, function(lbl) {
                parts <- strwrap(lbl, width = wrap_width)
                max(length(parts), 1L)
              }, integer(1)), 1L)
            }

            # Keep a near-fixed physical row height for the lower chart/table.
            circle_panel_height_in <- 1.8
            chart_header_height_in <- 0.9
            chart_row_height_in <- 0.50
            chart_label_height_in <- 0.22 * n_label_lines
            chart_panel_height_in <- chart_header_height_in +
              chart_row_height_in * max(n_chart_rows, 1L) +
              chart_label_height_in

            if (isTRUE(has_chart)) {
              height <- max(height, circle_panel_height_in + chart_panel_height_in)
            }

            # Optional page cap, e.g. options(cellsync.clone_plot.max_dims = c(9, 6)).
            max_dims <- getOption("cellsync.clone_plot.max_dims", c(16, 20))
            dims <- .cap_plot_dims(width, height, max_width = max_dims[1], max_height = max_dims[2])
            width <- dims$width
            height <- dims$height
            if (!is.null(fig_opts$dims)) { width <- fig_opts$dims[1]; height <- fig_opts$dims[2] }
            if (type == "pdf") {
              grDevices::pdf(file, width = width, height = height)
            } else {
              grDevices::png(file, width = width * 200, height = height * 200, res = 200)
            }

            draw_circle_panel <- function() {
              x_min <- min(circles$x - circles$r, na.rm = TRUE)
              x_max <- max(circles$x + circles$r, na.rm = TRUE)
              y_min <- min(circles$y - circles$r, na.rm = TRUE)
              y_max <- max(circles$y + circles$r, na.rm = TRUE)
              x_span <- x_max - x_min
              y_span <- y_max - y_min
              if (!isTRUE(is.finite(x_span)) || x_span <= 0) x_span <- 1
              if (!isTRUE(is.finite(y_span)) || y_span <= 0) y_span <- 1
              xlim_use <- if (is.null(fig_opts)) c(x_min - 0.05 * x_span, x_max + 0.35 * x_span) else c(x_min - 0.02 * x_span, x_max + 0.02 * x_span)
              ylim_use <- if (is.null(fig_opts)) c(y_min, y_max + 0.10 * y_span) else c(y_min - 0.02 * y_span, y_max + 0.02 * y_span)
              plot(NA, xlim = xlim_use, ylim = ylim_use, asp = 1, axes = FALSE, xlab = "", ylab = "")
              for (i in seq_len(nrow(circles))) {
                candidate_plot_ids <- as.character(clone_num_map[clone_summary$clone_id_final[!clone_summary$is_resolved]])
                symbols(circles$x[i], circles$y[i], circles$r[i], inches = FALSE,
                        add = TRUE,
                        bg = circles$fill[i],
                        fg = circles$border[i] %||% "black",
                        lwd = circles$line[i],
                        lty = if (isTRUE(circles$is_parent[i]) && circles$label[i] %in% candidate_plot_ids) 2 else 1)
              }
              parent_idx <- which(circles$is_parent & !is.na(circles$label) & nzchar(circles$label))
              if (length(parent_idx)) {
                txt_col <- "black"
                r_parent <- circles$r[parent_idx]
                r_scale <- r_parent / max(r_parent, na.rm = TRUE)
                label_cex <- pmax(0.75, pmin(1.20, 0.75 + 0.55 * r_scale))
                text(circles$x[parent_idx], circles$y[parent_idx], labels = circles$label[parent_idx],
                     cex = label_cex * text_scale * clone_number_scale, font = 2, col = txt_col)
              }
            }

            if (has_chart) {
              # Horizontal wrapped labels need a small line-based margin.
              # The former 8+ line margin exceeded the whole chart panel for
              # two-clone samples and left excessive blank space for others.
              chart_bottom_mar <- 1 + 1.2 * n_label_lines
              chart_mar <- c(chart_bottom_mar, 4, 1.5, 1)
              if (height < (circle_panel_height_in + chart_panel_height_in)) {
                scale <- height / (circle_panel_height_in + chart_panel_height_in)
                circle_h <- circle_panel_height_in * scale
                chart_h <- chart_panel_height_in * scale
              } else {
                circle_h <- circle_panel_height_in
                chart_h <- chart_panel_height_in
              }
              if (isTRUE(has_umap)) {
                layout(
                  matrix(c(1, 2, 3, 4, 5, 5, 5, 5), nrow = 2, byrow = TRUE),
                  heights = c(circle_h, chart_h),
                  widths = c(0.58, 0.14, 0.14, 0.14)
                )
                par(mar = c(0, 1, 1, 1) * gap_scale)
                draw_circle_panel()
                draw_umap_panel(umap_panel_data, "BCMA")
                draw_umap_panel(umap_panel_data, "GPRC5D")
                draw_umap_panel(umap_panel_data, "CD38")
                par(mar = chart_mar)
                draw_genotype_chart(chart_data)
              } else if (!is.null(fig_opts)) {
                circle_h <- height * (fig_opts$circle_frac %||% 0.4)
                layout(matrix(c(1, 2), nrow = 2, byrow = TRUE), heights = c(circle_h, height - circle_h))
                par(mai = fig_opts$circle_mai %||% c(0, 0.05, 0.05, 0.05))
                draw_circle_panel()
                if (!is.null(fig_opts$title)) {
                  text(grconvertX(0.004, "ndc", "user"), grconvertY(0.985, "ndc", "user"), fig_opts$title,
                       adj = c(0, 1), xpd = NA, font = 2, cex = fig_opts$title_cex %||% 1)
                }
                par(mai = fig_opts$chart_mai %||% c(0.42, 0.42, 0.16, 0.05))
                draw_genotype_chart(chart_data)
              } else {
                layout(matrix(c(1, 2), nrow = 2, byrow = TRUE), heights = c(circle_h, chart_h))
                par(mar = c(0, 1, 1, 1) * gap_scale)
                draw_circle_panel()
                par(mar = chart_mar)
                draw_genotype_chart(chart_data)
              }
            } else if (isTRUE(has_umap)) {
              layout(matrix(c(1, 2, 3, 4), nrow = 1, byrow = TRUE), widths = c(0.58, 0.14, 0.14, 0.14))
              par(mar = c(0, 1, 1, 1) * gap_scale)
              draw_circle_panel()
              draw_umap_panel(umap_panel_data, "BCMA")
              draw_umap_panel(umap_panel_data, "GPRC5D")
              draw_umap_panel(umap_panel_data, "CD38")
            } else {
              par(mar = c(1, 1, 1, 1) * gap_scale)
              draw_circle_panel()
            }

            grDevices::dev.off()
          }

          plot_circles(pdf_path, 8, 4, "pdf")
          plot_circles(png_path, 8, 4, "png")
        }, error = function(e) {
          call_txt <- ""
          e_call <- conditionCall(e)
          if (!is.null(e_call)) {
            call_txt <- paste(deparse(e_call), collapse = " ")
          }
          if (nzchar(call_txt)) {
            warning("infer_clones: circle plot failed for ", sample_tag, ": ", e$message,
                    " [call: ", call_txt, "]", call. = FALSE)
          } else {
            warning("infer_clones: circle plot failed for ", sample_tag, ": ", e$message, call. = FALSE)
          }
        })
      }
    }

    # Map clone ids to sample-specific IDs
    if (nrow(clone_summary)) {
      clone_summary$clone_id_final <- paste0(sample_tag, "_", clone_summary$clone_id_final)
    }
    if (nrow(split_evidence)) split_evidence$clone_id_final <- paste0(sample_tag, "_", split_evidence$clone_id_final)
    if (!is.null(plot_audit)) plot_audit$clone_ids <- paste0(sample_tag, "_", plot_audit$clone_ids)
    cell_to_group$clone_id_final <- ifelse(
      cell_to_group$clone_id_final == "unassigned_low_quality",
      "unassigned_low_quality",
      paste0(sample_tag, "_", cell_to_group$clone_id_final)
    )

    # Build clone genotypes matrix
    geno_mat <- NULL
    if (nrow(clone_summary)) {
      geno_mat <- matrix(NA_integer_, nrow = length(analysis_variants), ncol = nrow(clone_summary),
                         dimnames = list(analysis_variants, clone_summary$clone_id_final))
      for (i in seq_len(nrow(clone_summary))) {
        key <- clone_summary$genotype_key[i]
        if (!is.na(key) && nzchar(key)) {
          geno_vec <- as.integer(strsplit(key, "\\|", fixed = FALSE)[[1]])
          if (length(geno_vec) == length(analysis_variants)) {
            geno_mat[, i] <- geno_vec
          }
        }
      }
    }

    # Update global outputs
    cell2clone[colnames(sce)[cell_idx][tumor_idx]] <- ifelse(
      cell_to_group$clone_id_final == "unassigned_low_quality",
      "Unassigned",
      cell_to_group$clone_id_final
    )

    all_variants <- union(all_variants, analysis_variants)
    if (!is.null(geno_mat) && ncol(geno_mat)) {
      all_clone_genotypes[[sample_tag]] <- geno_mat
      all_clone_ids <- c(all_clone_ids, colnames(geno_mat))
    }

    by_sample[[sample_tag]] <- list(
      analysis_variants = analysis_variants,
      calibration_variants = calibration_variants,
      ado_calibrated = ado_calibrated,
      ado_mu_default = mu_default,
      calibration_source = calibration_source,
      analysis_df = analysis_df,
      calibration_df = cal_df,
      analysis_counts = analysis_counts,
      calibration_counts = calibration_counts,
      mu_tbl = mu_tbl,
      posteriors = list(post0 = post0, post1 = post1, post2 = post2, MAP = MAP, conf = conf,
                        DP = DP_mat, AD = AD_mat),
      groups_step5 = groups_step5,
      cell_to_group = cell_to_group,
      clone_summary = clone_summary,
      merge_log = merge_log,
      n_clones = nrow(clone_summary),
      n_resolved_subclones = sum(clone_summary$is_resolved),
      resolution_status = resolution_status,
      inference_source = inference_source,
      error_model = error_model,
      calibration_directional = cal_direction,
      split_evidence = split_evidence,
      cn_split_evidence = cn_split_evidence,
      joint_model = if (isTRUE(joint_inference)) anchor_free_model else NULL,
      doublet_audit = doublet_audit,
      locus_loss_audit = if (!is.null(locus_depth)) locus_depth$audit else NULL,
      clone_defining_variants = analysis_variants[clone_fit_rows],
      read_count_source = if (is.null(ad_name)) "rounded_VAF_times_DP" else ad_name,
      plot_audit = plot_audit,
      evidence_units = if (length(amp_col)) amp_col[1] else "variant_no_amplicon_metadata",
      anchor_free_model_selection = if (!is.null(anchor_free_model)) anchor_free_model$fit_table else NULL,
      cn_fallback_informative_arms = if (!is.null(cn_fallback_result)) {
        cn_fallback_result$informative_arms
      } else {
        character(0)
      }
    )
  }

  # Combine clone genotypes across samples (union of variants)
  clone_genotypes <- NULL
  if (length(all_clone_genotypes)) {
    all_variants <- unique(all_variants)
    mats <- lapply(all_clone_genotypes, function(mat) {
      out <- matrix(NA_integer_, nrow = length(all_variants), ncol = ncol(mat),
                    dimnames = list(all_variants, colnames(mat)))
      out[rownames(mat), ] <- mat
      out
    })
    clone_genotypes <- do.call(cbind, mats)
  }

  # Clone fractions (per sample)
  clone_fractions <- NULL
  if (length(by_sample)) {
    sample_tags <- names(by_sample)
    clone_ids <- unique(unlist(lapply(by_sample, function(x) x$clone_summary$clone_id_final)))
    clone_fractions <- matrix(0, nrow = length(clone_ids), ncol = length(sample_tags),
                              dimnames = list(clone_ids, sample_tags))
    for (st in sample_tags) {
      cs <- by_sample[[st]]$clone_summary
      if (!is.null(cs) && nrow(cs)) {
        total_cells <- sum(cs$n_cells, na.rm = TRUE)
        if (total_cells > 0) {
          clone_fractions[cs$clone_id_final, st] <- cs$n_cells / total_cells
        }
      }
    }
  }

  SummarizedExperiment::colData(sce)$clone_id <- cell2clone[colnames(sce)]

  clone_summary_all <- data.frame(
    clone_id_final = character(0),
    n_cells = integer(0),
    genotype_key = character(0),
    n_ado_children = integer(0),
    CN_conflict_flag = logical(0),
    is_resolved = logical(0),
    inference_source = character(0),
    resolution_status = character(0),
    sample = character(0),
    stringsAsFactors = FALSE
  )
  if (length(by_sample)) {
    clone_summary_parts <- lapply(names(by_sample), function(st) {
      cs <- by_sample[[st]]$clone_summary
      if (is.null(cs) || !nrow(cs)) return(NULL)
      cs$sample <- rep(st, nrow(cs))
      cs
    })
    clone_summary_parts <- Filter(Negate(is.null), clone_summary_parts)
    if (length(clone_summary_parts)) {
      clone_summary_all <- do.call(rbind, clone_summary_parts)
    }
  }

  resolution_summary <- if (length(by_sample)) {
    do.call(rbind, lapply(names(by_sample), function(st) {
      data.frame(
        sample = st,
        n_clones = by_sample[[st]]$n_clones,
        n_resolved_subclones = by_sample[[st]]$n_resolved_subclones,
        resolution_status = by_sample[[st]]$resolution_status,
        inference_source = by_sample[[st]]$inference_source,
        stringsAsFactors = FALSE
      )
    }))
  } else {
    data.frame(
      sample = character(0), n_clones = integer(0),
      n_resolved_subclones = integer(0), resolution_status = character(0),
      inference_source = character(0), stringsAsFactors = FALSE
    )
  }

  list(
    sce = sce,
    clone_info = list(
      method = "ado",
      cell2clone = cell2clone,
      clone_fractions = clone_fractions,
      clone_genotypes = clone_genotypes,
      clone_summary = clone_summary_all,
      resolution_summary = resolution_summary,
      by_sample = by_sample
    )
  )
}

#' @title Merge low-fraction ADO clones
#'
#' @description
#'
#' Drop clones whose mean fraction across samples is below a threshold.
#'
#' @param clone_info list; clone information from `infer_clones()` (ADO method).
#' @param min_clone_frac numeric(1); minimum mean clone fraction to keep.
#' @param verbose logical(1); whether to emit progress messages.
#' @return clone_info list with filtered `clone_fractions` and `clone_genotypes`.
#' @examples
#' clone_info <- list(
#'   clone_fractions = matrix(c(0.01, 0.5), nrow = 2, dimnames = list(c("C1", "C2"), "S1")),
#'   clone_genotypes = matrix(1, nrow = 1, ncol = 2, dimnames = list("v1", c("C1", "C2")))
#' )
#' merge_ado_clones(clone_info, min_clone_frac = 0.05)
#' @export
merge_ado_clones <- function(clone_info, min_clone_frac = 0.02, verbose = TRUE) {
  .validate_numeric_scalar(min_clone_frac, "min_clone_frac", min = 0, max = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Merging ADO clones...")
  if (is.null(clone_info)) return(NULL)
  if (!is.list(clone_info)) stop("clone_info must be a list.", call. = FALSE)
  if (is.null(clone_info$clone_fractions)) return(clone_info)

  frac_mat <- clone_info$clone_fractions
  tiny <- which(rowMeans(frac_mat) < min_clone_frac)
  if (!length(tiny)) return(clone_info)

  keep <- setdiff(seq_len(nrow(frac_mat)), tiny)
  clone_info$clone_fractions <- frac_mat[keep, , drop = FALSE]
  if (!is.null(clone_info$clone_genotypes)) {
    clone_info$clone_genotypes <- clone_info$clone_genotypes[, keep, drop = FALSE]
  }
  .vmsg(verbose, "Clone merge complete.")
  clone_info
}
