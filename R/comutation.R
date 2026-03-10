#' @title Compute co-mutation statistics
#'
#' @description
#'
#' Calculate pairwise co-occurrence metrics across events in a binary matrix.
#'
#' @param event_matrix matrix-like; rows are cells and columns are events (must
#'   have column names). Non-zero values are treated as presence.
#' @param min_freq numeric(1); minimum event frequency to include (0-1).
#' @param verbose logical(1); whether to emit progress messages.
#' @return data.frame of event pairs with counts, Jaccard index, and Fisher tests.
#' @examples
#' mat <- matrix(c(1, 0, 1, 1, 0, 1), nrow = 3)
#' colnames(mat) <- c("A", "B")
#' comutation_table(mat)
#' @export
comutation_table <- function(event_matrix, min_freq = 0.05, verbose = TRUE) {
  .validate_matrixlike(event_matrix, "event_matrix", allow_empty = TRUE)
  .validate_numeric_scalar(min_freq, "min_freq", min = 0, max = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Computing comutation table...")
  if (is.data.frame(event_matrix)) event_matrix <- as.matrix(event_matrix)
  if (!is.matrix(event_matrix)) stop("event_matrix must be a matrix or data.frame.")
  if (nrow(event_matrix) == 0 || ncol(event_matrix) == 0) {
    warning("event_matrix is empty; returning empty table.", call. = FALSE)
    return(data.frame())
  }
  if (is.null(colnames(event_matrix))) {
    stop("event_matrix must have column names.", call. = FALSE)
  }

  # binary presence
  X <- event_matrix > 0
  X[is.na(X)] <- FALSE

  freq <- colMeans(X)
  keep <- which(freq >= min_freq)
  if (length(keep) < 2) {
    warning("Not enough events pass min_freq; returning empty table.", call. = FALSE)
    return(data.frame())
  }

  X <- X[, keep, drop = FALSE]
  events <- colnames(X)
  n_cells <- nrow(X)

  comb <- utils::combn(seq_len(ncol(X)), 2)
  out <- data.frame(
    event_1 = events[comb[1, ]],
    event_2 = events[comb[2, ]],
    n_both = integer(ncol(comb)),
    n_event_1 = integer(ncol(comb)),
    n_event_2 = integer(ncol(comb)),
    jaccard = numeric(ncol(comb)),
    fisher_or = numeric(ncol(comb)),
    fisher_p = numeric(ncol(comb)),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(ncol(comb))) {
    a <- X[, comb[1, i]]
    b <- X[, comb[2, i]]
    n1 <- sum(a)
    n2 <- sum(b)
    nb <- sum(a & b)
    out$n_event_1[i] <- n1
    out$n_event_2[i] <- n2
    out$n_both[i] <- nb
    denom <- (n1 + n2 - nb)
    out$jaccard[i] <- if (denom > 0) nb / denom else NA_real_

    b <- n1 - nb
    c <- n2 - nb
    d <- n_cells - (nb + b + c)
    ft <- tryCatch(
      stats::fisher.test(matrix(c(nb, b, c, d), 2, 2), alternative = "greater"),
      error = function(e) NULL
    )
    if (is.null(ft)) {
      out$fisher_or[i] <- NA_real_
      out$fisher_p[i] <- NA_real_
    } else {
      out$fisher_or[i] <- unname(ft$estimate)
      out$fisher_p[i] <- ft$p.value
    }
  }

  if (any(!is.na(out$fisher_p))) {
    out$fisher_q <- stats::p.adjust(out$fisher_p, method = "BH")
  } else {
    out$fisher_q <- NA_real_
  }

  .vmsg(verbose, "Comutation table complete.")
  out[order(out$jaccard, decreasing = TRUE), , drop = FALSE]
}

#' @title Compute co-mutation statistics with missing-value handling
#'
#' @description
#'
#' Calculate pairwise co-occurrence metrics across events in a binary matrix
#' using pairwise-complete observations per event pair. NAs are treated as
#' unknown and are removed per pair; event frequencies are computed ignoring NA.
#'
#' @param event_matrix matrix-like; rows are cells and columns are events (should
#'   have column names). Non-zero values are treated as presence; NA indicates
#'   unknown.
#' @param min_freq numeric(1); minimum event frequency to include (0-1), computed
#'   with NA values removed.
#' @return data.frame of event pairs with counts, Jaccard index, Fisher tests, and
#'   the number of observations used per pair.
#' @examples
#' mat <- matrix(c(1, 0, NA, 1, 0, 1), nrow = 3)
#' colnames(mat) <- c("A", "B")
#' comutation_table_clone(mat)
#' @export
comutation_table_clone <- function(event_matrix, min_freq = 0.05) {
  .validate_numeric_scalar(min_freq, "min_freq", min = 0, max = 1)
  if (is.data.frame(event_matrix)) event_matrix <- as.matrix(event_matrix)
  if (!is.matrix(event_matrix)) stop("event_matrix must be a matrix or data.frame.")

  # Convert to logical presence, keep NA as NA (unknown)
  X <- event_matrix > 0
  storage.mode(X) <- "logical"

  # Event frequency across observations (rows), ignoring NA
  freq <- colMeans(X, na.rm = TRUE)
  keep <- which(freq >= min_freq)

  if (length(keep) < 2) {
    warning("Not enough events pass min_freq; returning empty table.", call. = FALSE)
    return(data.frame())
  }

  X <- X[, keep, drop = FALSE]
  events <- colnames(X)

  comb <- utils::combn(seq_len(ncol(X)), 2)
  out <- data.frame(
    event_1 = events[comb[1, ]],
    event_2 = events[comb[2, ]],
    n_both = integer(ncol(comb)),
    n_event_1 = integer(ncol(comb)),
    n_event_2 = integer(ncol(comb)),
    jaccard = numeric(ncol(comb)),
    fisher_or = numeric(ncol(comb)),
    fisher_p = numeric(ncol(comb)),
    n_used = integer(ncol(comb)),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(ncol(comb))) {
    a <- X[, comb[1, i]]
    b <- X[, comb[2, i]]

    # Pairwise-complete observations: drop rows where either is NA
    ok <- !(is.na(a) | is.na(b))
    a <- a[ok]
    b <- b[ok]

    n <- length(a)
    out$n_used[i] <- n

    # If too few observations remain, skip (leave NAs / zeros)
    if (n < 3) {
      out$n_both[i] <- NA_integer_
      out$n_event_1[i] <- NA_integer_
      out$n_event_2[i] <- NA_integer_
      out$jaccard[i] <- NA_real_
      out$fisher_or[i] <- NA_real_
      out$fisher_p[i] <- NA_real_
      next
    }

    n1 <- sum(a)
    n2 <- sum(b)
    nb <- sum(a & b)

    out$n_event_1[i] <- n1
    out$n_event_2[i] <- n2
    out$n_both[i] <- nb

    denom <- (n1 + n2 - nb)
    out$jaccard[i] <- if (denom > 0) nb / denom else NA_real_

    # 2x2 table:
    #          b=1   b=0
    # a=1      nb    n1-nb
    # a=0      n2-nb  n - (nb + (n1-nb) + (n2-nb))
    b1 <- n1 - nb
    c1 <- n2 - nb
    d1 <- n - (nb + b1 + c1)

    ft <- tryCatch(
      stats::fisher.test(matrix(c(nb, b1, c1, d1), 2, 2), alternative = "greater"),
      error = function(e) NULL
    )

    if (is.null(ft)) {
      out$fisher_or[i] <- NA_real_
      out$fisher_p[i] <- NA_real_
    } else {
      out$fisher_or[i] <- unname(ft$estimate)
      out$fisher_p[i] <- ft$p.value
    }
  }

  out$fisher_q <- stats::p.adjust(out$fisher_p, method = "BH")
  out
}

#' @title Plot co-mutation statistics
#'
#' @description
#'
#' Visualize pairwise event statistics as a scatter plot.
#'
#' @param comutation_df data.frame; output from `comutation_table()`.
#' @param metric character(1); column used for point color.
#' @param out_path character(1) or NULL; file path to save the plot.
#' @param verbose logical(1); whether to emit progress messages.
#' @return ggplot object, or NULL if input is empty.
#' @details Writes a plot file when `out_path` is provided.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   mat <- matrix(c(1, 0, 1, 1, 0, 1), nrow = 3)
#'   colnames(mat) <- c("A", "B")
#'   df <- comutation_table(mat)
#'   comutation_plot(df)
#' }
#' @export
comutation_plot <- function(comutation_df, metric = c("fisher_q", "jaccard", "n_both"), out_path = NULL, verbose = TRUE) {
  .require_pkgs(c("ggplot2"), attach = TRUE)

  .validate_data_frame(comutation_df, "comutation_df", allow_empty = TRUE)
  if (!is.null(out_path)) .validate_character_scalar(out_path, "out_path", allow_null = TRUE)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Generating comutation plot...")

  metric <- match.arg(metric)
  if (!nrow(comutation_df)) {
    warning("comutation_df is empty; no plot created.", call. = FALSE)
    return(NULL)
  }

  df <- comutation_df
  if (!metric %in% colnames(df)) {
    warning(sprintf("Metric '%s' not found; defaulting to 'jaccard'.", metric), call. = FALSE)
    metric <- "jaccard"
  }
  if (!"fisher_or" %in% colnames(df)) {
    warning("fisher_or not found; point sizes will be uniform.", call. = FALSE)
    df$fisher_or <- NA_real_
  }

  p <- ggplot2::ggplot(df, ggplot2::aes_string(x = "event_1", y = "event_2")) +
    ggplot2::geom_point(
      ggplot2::aes_string(color = metric, size = "fisher_or"),
      alpha = 0.85
    ) +
    ggplot2::scale_color_viridis_c(
      option = "magma",
      direction = -1,
      na.value = "#bdbdbd"
    ) +
    ggplot2::scale_size_continuous(range = c(1.5, 7)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
          panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(title = "Comutation", x = NULL, y = NULL, color = metric, size = "Fisher OR")

  if (!is.null(out_path)) {
    ggplot2::ggsave(out_path, p, width = 8, height = 6, dpi = 300)
  }

  .vmsg(verbose, "Comutation plot complete.")
  p
}
