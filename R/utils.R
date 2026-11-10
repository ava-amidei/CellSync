#' @title Null-coalescing helper
#'
#' @description
#'
#' Return `a` if it is not NULL; otherwise return `b`.
#'
#' @name cellsync-null-coalesce
#' @aliases %||%
#'
#' @param a any R object (any length); primary value.
#' @param b any R object (any length); fallback value used when `a` is NULL.
#' @return The value of `a` if not NULL, otherwise `b`.
#' @examples
#' NULL %||% 1
#' 0 %||% 1
#' @export
`%||%` <- function(a, b) if (!is.null(a)) a else b

#' @title Resolve verbosity flag
#'
#' @description
#'
#' Interpret a verbosity flag, falling back to an option if `verbose` is NULL.
#'
#' @param verbose logical(1) or NULL; user-supplied verbosity flag.
#' @param default logical(1); value to return if no option is set.
#' @return logical(1) indicating whether to emit verbose messages.
#' @examples
#' .get_verbose(NULL)
#' .get_verbose(TRUE)
#' @export
.get_verbose <- function(verbose, default = TRUE) {
  if (is.null(verbose)) {
    opt <- getOption("scGenomicsAnalysis.verbose", NULL)
    if (is.null(opt)) return(default)
    return(isTRUE(opt))
  }
  isTRUE(verbose)
}

# Internal: default results directory outside the package root.
.default_results_dir <- function() {
  getOption("cellsync.results_dir", file.path(tempdir(), "cellsync_results"))
}

# Internal: seed the RNG for the duration of the current CellSync call.
#
# Functions in a package should not leave the user's random number stream in a
# different state from the one they found: a bare seed call inside a function
# silently resets the sequence the user gets for everything they do afterwards.
# This helper seeds the generator and schedules the user's original state to be
# restored when the outermost CellSync function on the call stack returns.
#
# Restoring at the outermost CellSync frame, rather than at the function that
# asked for the seed, is deliberate. Several steps are seeded by one helper and
# then consumed by the next (for example a UMAP is seeded, and the clustering
# that follows draws from the stream the UMAP left behind). Scoping the seed to
# the whole call keeps those results identical to earlier versions of the
# package while still handing the user's RNG back untouched.
.local_pkg_seed <- function(seed) {
  seed <- suppressWarnings(as.integer(seed))[1]
  if (is.na(seed)) return(invisible(FALSE))
  ns <- topenv(environment())
  frames <- sys.frames()
  target <- parent.frame()
  for (i in seq_along(frames)) {
    fn_env <- environment(sys.function(i))
    if (!is.null(fn_env) && identical(topenv(fn_env), ns)) {
      target <- frames[[i]]
      break
    }
  }
  genv <- globalenv()
  had_seed <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old_state <- if (had_seed) get(".Random.seed", envir = genv, inherits = FALSE) else NULL
  withr::defer({
    if (had_seed) {
      assign(".Random.seed", old_state, envir = genv)
    } else if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
      rm(".Random.seed", envir = genv)
    }
  }, envir = target)
  # The generator state a fresh seed produces, installed as the current state.
  seeded_state <- withr::with_seed(seed, get(".Random.seed", envir = genv, inherits = FALSE))
  assign(".Random.seed", seeded_state, envir = genv)
  invisible(TRUE)
}

# Internal: draw a sorted sample without disturbing the caller's RNG stream.
#
# The draw is reproducible for a given seed and leaves .Random.seed exactly as
# it was (including absent, if it had never been initialised). Sorted because
# HDF5 hyperslab reads require increasing indices.
.sample_preserving_rng <- function(x, size, seed) {
  withr::with_seed(seed, sort(sample(x, size = size)))
}

# Internal: read one H5 layer either densely or as a lazy HDF5Array.
#
# `col_idx` selects cells. The dense path goes through the open handle; the
# delayed path must use the file path, because HDF5Array manages its own.
.h5_read_layer <- function(file_path, h5_obj, path, col_idx = NULL, delayed = FALSE) {
  if (isTRUE(delayed)) {
    # rhdf5 warns whenever a second handle to the same file is opened, which is
    # unavoidable here: the caller holds a read-only handle for the metadata
    # reads while HDF5Array opens its own. Nothing writes to the file, so this
    # specific warning is expected. Matched narrowly so every other warning
    # still reaches the user.
    out <- withCallingHandlers(
      HDF5Array::HDF5Array(file_path, path),
      warning = function(w) {
        if (grepl("open HDF5 file handle exists", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
    if (!is.null(col_idx)) out <- out[, col_idx, drop = FALSE]
    return(out)
  }
  rhdf5::h5read(h5_obj, path, index = list(NULL, col_idx))
}

# Internal: turn NA into FALSE in a logical matrix, lazily.
#
# The direct form `x[is.na(x)] <- FALSE` needs logical-matrix subassignment,
# which a DelayedMatrix does not support. `x & !is.na(x)` is equivalent for
# every element - NA & FALSE is FALSE in R, so NAs collapse to FALSE - and stays
# a lazy operation, so it works on both dense and delayed input.
.na_false <- function(x) x & !is.na(x)

# Internal: matrix reductions that also accept a DelayedMatrix.
#
# DelayedArray supplies these as S4 methods that only mask the base functions
# once the package is attached, so code that merely loads the namespace falls
# through to base::colSums() and fails with "must be an array of at least two
# dimensions". Dispatching explicitly keeps the delayed path working regardless
# of the search path. Non-delayed input takes the original code path unchanged,
# so dense and sparse behaviour is untouched.
.col_sums <- function(x, na.rm = FALSE) {
  if (methods::is(x, "DelayedArray")) return(DelayedArray::colSums(x, na.rm = na.rm))
  colSums(x, na.rm = na.rm)
}

.row_sums <- function(x, na.rm = FALSE) {
  if (methods::is(x, "DelayedArray")) return(DelayedArray::rowSums(x, na.rm = na.rm))
  rowSums(x, na.rm = na.rm)
}

.row_means <- function(x, na.rm = FALSE) {
  if (methods::is(x, "DelayedArray")) return(DelayedArray::rowMeans(x, na.rm = na.rm))
  rowMeans(x, na.rm = na.rm)
}

# Internal: column medians for dense or DelayedMatrix input.
#
# matrixStats rejects a DelayedMatrix outright ("must be an array of at least
# two dimensions"), so dispatch to DelayedMatrixStats when the input is delayed.
# If that package is not installed, fall back to realizing the matrix: slower and
# memory-hungry, but correct rather than an error.
.col_medians <- function(x, na.rm = TRUE) {
  if (methods::is(x, "DelayedMatrix")) {
    if (requireNamespace("DelayedMatrixStats", quietly = TRUE)) {
      return(DelayedMatrixStats::colMedians(x, na.rm = na.rm))
    }
    x <- as.matrix(x)
  }
  matrixStats::colMedians(x, na.rm = na.rm)
}

# Internal: coerce to character, taking the first element of any list entry.
#
# AnnotationDbi::mapIds() returns a *list* rather than a vector as soon as one
# key is NA or unmapped, and plain as.character() renders those NULL elements as
# the literal four-character string "NULL". That string then passes both
# is.na() and nzchar(), so it survives every downstream filter and shows up as a
# phantom gene. Anything list-like is reduced here to its first element, with a
# real NA when the entry is empty.
.first_chr <- function(x) {
  if (is.null(x)) return(character(0))
  if (is.atomic(x)) return(as.character(x))
  unname(vapply(
    as.list(x),
    function(z) if (length(z)) as.character(z)[[1L]] else NA_character_,
    character(1)
  ))
}

# Internal: map a free-text genome build label onto a canonical UCSC build name.
# Accepts the spellings that appear in Mission Bio H5 metadata and in common use
# (e.g. "hg19", "GRCh37", "ucsc_hg19.fa", "GRCh38"). Returns NA_character_ when
# the label is absent, empty, or not recognisable, so callers can distinguish
# "unknown build" from "known but different build".
.normalize_genome_build <- function(x) {
  if (is.null(x) || !length(x)) return(NA_character_)
  x <- as.character(x)[1L]
  if (is.na(x)) return(NA_character_)
  x <- tolower(trimws(x))
  if (!nzchar(x)) return(NA_character_)
  if (grepl("hg38|grch38|hs38|b38", x)) return("hg38")
  if (grepl("hg19|grch37|hs37|b37", x)) return("hg19")
  NA_character_
}

# Internal: canonical genome build recorded on an SCE, or NA when not recorded.
.get_sce_genome_build <- function(sce) {
  md <- tryCatch(S4Vectors::metadata(sce), error = function(e) NULL)
  if (is.null(md) || !length(md)) return(NA_character_)
  .normalize_genome_build(md$genome_build)
}

# Internal: stop when the build recorded on `sce` conflicts with `required`.
#
# Deliberately permissive when the build is unknown: an object built by hand, or
# imported from an H5 that carries no genome_version, has nothing to check
# against, and erroring there would break every workflow that does not start at
# create_sce_from_h5(). Only a *known* conflict is an error.
.assert_genome_build <- function(sce, required, fn, what) {
  required_norm <- .normalize_genome_build(required)
  found <- .get_sce_genome_build(sce)
  if (is.na(found) || is.na(required_norm) || identical(found, required_norm)) {
    return(invisible(found))
  }
  raw <- tryCatch(S4Vectors::metadata(sce)$genome_build_raw, error = function(e) NULL)
  raw_txt <- if (!is.null(raw) && length(raw) && !is.na(raw[1L])) {
    sprintf(" (recorded in the source file as '%s')", as.character(raw)[1L])
  } else {
    ""
  }
  stop(sprintf(
    paste0(
      "%s: genome build mismatch.\n",
      "  Variant coordinates in this object are %s%s, but %s is %s.\n",
      "  Annotating across builds does not fail loudly - it returns plausible-looking\n",
      "  but incorrect genes, protein changes, and arm-level calls.\n",
      "  To fix, lift the coordinates over first:\n",
      "    sce <- standardize_sce_variants_to_hg38(sce, chain_path = \"hg19ToHg38.over.chain\")\n",
      "  If the recorded build is wrong, correct it with:\n",
      "    S4Vectors::metadata(sce)$genome_build <- \"%s\""
    ),
    fn, found, raw_txt, what, required_norm, required_norm
  ), call. = FALSE)
}

#' @title Emit a message conditionally
#'
#' @description
#'
#' Call `message()` only when `verbose` is TRUE.
#'
#' @param verbose logical(1); whether to emit a message.
#' @param ... any R objects (any length); passed to `message()`.
#' @return Invisible NULL.
#' @examples
#' .vmsg(TRUE, "hello")
#' @export
.vmsg <- function(verbose, ...) {
  if (isTRUE(verbose)) message(...)
  invisible(NULL)
}

#' @title Test whether a string is an http(s) URL
#'
#' @description
#' Test whether a string is an http(s) URL
#'
#' @param x character(1); string to test.
#' @return logical(1) indicating whether `x` is a URL starting with http:// or https://.
#' @examples
#' .is_url("https://example.org")
#' .is_url("not-a-url")
#' @export
.is_url <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && grepl("^https?://", x)
}

#' @title Resolve a liftover chain source
#'
#' @description
#'
#' Prefer `chain_url` over `chain_path`, otherwise build a UCSC URL from
#' `genome_from` and `genome_to`.
#'
#' @param chain_path character(1) or NULL; local path or URL to a chain file.
#' @param chain_url character(1) or NULL; explicit URL to a chain file.
#' @param genome_from character(1); source genome build (e.g. "hg19").
#' @param genome_to character(1); target genome build (e.g. "hg38").
#' @return character(1) path or URL to a chain file.
#' @examples
#' .resolve_chain_source(chain_path = "chain.over", genome_from = "hg19", genome_to = "hg38")
#' @export
.resolve_chain_source <- function(chain_path = NULL,
                                  chain_url = NULL,
                                  genome_from = "hg19",
                                  genome_to = "hg38") {
  if (!is.null(chain_url)) {
    if (!.is_url(chain_url)) stop("chain_url must be an http(s) URL.", call. = FALSE)
    return(chain_url)
  }
  if (!is.null(chain_path)) {
    if (.is_url(chain_path)) return(chain_path)
    return(chain_path)
  }
  if (is.null(genome_from) || is.null(genome_to)) {
    stop("Provide chain_path, chain_url, or genome_from/genome_to.", call. = FALSE)
  }
  # UCSC capitalises the TARGET build in the filename: hg19ToHg38.over.chain.gz, not
  # hg19Tohg38. Pasting genome_to verbatim produced a 404, so the auto-download path had
  # never worked -- every Run script happens to pass chain_path explicitly, which is why
  # this went unnoticed.
  genome_to_cap <- paste0(toupper(substring(genome_to, 1, 1)), substring(genome_to, 2))
  paste0("https://hgdownload.soe.ucsc.edu/goldenPath/",
         genome_from, "/liftOver/",
         genome_from, "To", genome_to_cap, ".over.chain.gz")
}

#' @title Download and/or decompress a chain file if needed
#'
#' @description
#'
#' If `chain_src` is a URL, download it to a temporary file and gunzip when
#' the filename ends with `.gz`.
#'
#' @param chain_src character(1); local path or http(s) URL.
#' @return character(1) path to a local file.
#' @details This function writes temporary files when `chain_src` is a URL.
#' @examples
#' tmp <- tempfile(fileext = ".chain")
#' file.create(tmp)
#' .download_chain_if_needed(tmp)
#' @export
.download_chain_if_needed <- function(chain_src) {
  if (!.is_url(chain_src)) return(chain_src)
  tmp <- tempfile(fileext = basename(chain_src))
  utils::download.file(chain_src, tmp, mode = "wb", quiet = TRUE)
  if (grepl("\\.gz$", tmp)) {
    out <- sub("\\.gz$", "", tmp)
    if (requireNamespace("R.utils", quietly = TRUE)) {
      R.utils::gunzip(tmp, destname = out, overwrite = TRUE, remove = FALSE)
    } else {
      con_in <- gzfile(tmp, "rb")
      con_out <- file(out, "wb")
      on.exit({close(con_in); close(con_out)}, add = TRUE)
      writeBin(readBin(con_in, what = "raw", n = 1e7), con_out)
    }
    return(out)
  }
  tmp
}

#' @title Require packages
#'
#' @description
#'
#' Ensure packages are installed and optionally attach them.
#'
#' @param pkgs character vector; package names.
#' @param attach logical(1); whether to attach packages to the search path.
#' @return Invisible TRUE when all packages are available.
#' @examples
#' .require_pkgs("stats")
#' @export
.require_pkgs <- function(pkgs, attach = FALSE) {
  missing <- pkgs[!vapply(pkgs, function(p) suppressWarnings(requireNamespace(p, quietly = TRUE)), logical(1))]
  if (length(missing)) {
    stop("Missing required packages: ", paste(missing, collapse = ", "))
  }
  if (isTRUE(attach)) {
    for (pkg in pkgs) {
      if (!paste0("package:", pkg) %in% search()) {
        suppressMessages(suppressWarnings(suppressPackageStartupMessages(library(pkg, character.only = TRUE))))
      }
    }
  }
  invisible(TRUE)
}

#' @title Resolve assay name from candidates
#'
#' @description
#'
#' Match a list of candidate assay names against a `SummarizedExperiment`,
#' using case-insensitive comparison as a fallback.
#'
#' @param sce SummarizedExperiment; object containing assays.
#' @param candidates character vector; candidate assay names to match.
#' @param error_if_missing logical(1); whether to error if no match is found.
#' @return character(1) assay name or NULL if not found and `error_if_missing` is FALSE.
#' @examples
#' if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
#'   se <- SummarizedExperiment::SummarizedExperiment(assays = list(A = matrix(1, 2, 2)))
#'   .resolve_assay_name(se, c("A", "B"))
#' }
#' @export
.resolve_assay_name <- function(sce, candidates, error_if_missing = TRUE) {
  if (!inherits(sce, "SummarizedExperiment")) {
    stop("sce must be a SummarizedExperiment.", call. = FALSE)
  }
  an <- SummarizedExperiment::assayNames(sce)
  if (is.null(candidates) || !length(candidates)) {
    if (error_if_missing) stop("No assay candidates provided.")
    return(NULL)
  }
  for (cand in candidates) {
    if (!nzchar(cand)) next
    if (cand %in% an) return(cand)
    hit <- an[tolower(an) == tolower(cand)]
    if (length(hit)) return(hit[1])
  }
  if (isTRUE(error_if_missing)) {
    stop("None of the candidate assays found: ", paste(candidates, collapse = ", "))
  }
  NULL
}

#' @title Resolve altExp name from candidates
#'
#' @description
#'
#' Match a list of candidate altExp names against a `SingleCellExperiment`,
#' using case-insensitive comparison as a fallback.
#'
#' @param sce SingleCellExperiment; object containing altExps.
#' @param candidates character vector; candidate altExp names to match.
#' @param error_if_missing logical(1); whether to error if no match is found.
#' @return character(1) altExp name or NULL if not found and `error_if_missing` is FALSE.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 2, 2)))
#'   SingleCellExperiment::altExp(sce, "Protein") <- sce
#'   .resolve_altExp_name(sce, c("Protein"))
#' }
#' @export
.resolve_altExp_name <- function(sce, candidates, error_if_missing = TRUE) {
  if (!inherits(sce, "SingleCellExperiment")) {
    stop("sce must be a SingleCellExperiment.", call. = FALSE)
  }
  an <- SingleCellExperiment::altExpNames(sce)
  if (is.null(candidates) || !length(candidates)) {
    if (error_if_missing) stop("No altExp candidates provided.")
    return(NULL)
  }
  for (cand in candidates) {
    if (!nzchar(cand)) next
    if (cand %in% an) return(cand)
    hit <- an[tolower(an) == tolower(cand)]
    if (length(hit)) return(hit[1])
  }
  if (isTRUE(error_if_missing)) {
    stop("None of the candidate altExp names found: ", paste(candidates, collapse = ", "))
  }
  NULL
}

#' @title Resolve column name from candidates
#'
#' @description
#'
#' Match a list of candidate column names against a data.frame or DataFrame,
#' using case-insensitive comparison as a fallback.
#'
#' @param df data.frame or S4Vectors::DataFrame; table to inspect.
#' @param candidates character vector; candidate column names to match.
#' @param error_if_missing logical(1); whether to error if no match is found.
#' @return character(1) column name or NULL if not found and `error_if_missing` is FALSE.
#' @examples
#' df <- data.frame(a = 1, b = 2)
#' .resolve_colname(df, c("B", "b"))
#' @export
.resolve_colname <- function(df, candidates, error_if_missing = TRUE) {
  if (!is.data.frame(df) && !inherits(df, "DataFrame")) {
    stop("df must be a data.frame/DataFrame.", call. = FALSE)
  }
  cn <- colnames(df)
  if (is.null(candidates) || !length(candidates)) {
    if (error_if_missing) stop("No column candidates provided.")
    return(NULL)
  }
  for (cand in candidates) {
    if (!nzchar(cand)) next
    if (cand %in% cn) return(cand)
    hit <- cn[tolower(cn) == tolower(cand)]
    if (length(hit)) return(hit[1])
  }
  if (isTRUE(error_if_missing)) {
    stop("None of the candidate columns found: ", paste(candidates, collapse = ", "))
  }
  NULL
}

#' @title Ensure output directory exists
#'
#' @description
#'
#' Create a directory path (recursively) if it does not already exist.
#'
#' @param path character(1) or NULL; directory path.
#' @return character(1) input path, invisibly.
#' @details This function creates directories on disk when `path` is non-empty.
#' @examples
#' tmp <- tempfile()
#' .ensure_out_dir(tmp)
#' dir.exists(tmp)
#' @export
.ensure_out_dir <- function(path) {
  if (is.null(path) || !nzchar(path)) return(path)
  .validate_character_scalar(path, "path")
  if (!is.null(path) && nzchar(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  path
}

#' @title Slugify strings
#'
#' @description
#'
#' Replace non-alphanumeric characters with a separator and collapse runs.
#'
#' @param x character vector (any length); values to slugify.
#' @param replacement character(1); replacement string for non-alphanumerics.
#' @return character vector of slugified values.
#' @examples
#' .slugify(c("A sample", "B/C"))
#' @export
.slugify <- function(x, replacement = "_") {
  if (is.null(x)) stop("x must be provided.", call. = FALSE)
  .validate_character_vec(as.character(x), "x", allow_empty = TRUE)
  x <- gsub("[^A-Za-z0-9]+", replacement, x)
  x <- gsub(sprintf("%s+", replacement), replacement, x)
  x <- gsub(sprintf("^%s|%s$", replacement, replacement), "", x)
  ifelse(nzchar(x), x, "sample")
}

#' @title Normalize sample identifiers for filenames
#'
#' @description
#'
#' Extract a TAP-#### token from a sample identifier when present.
#'
#' @param x character vector; sample identifiers.
#' @return character vector with TAP-#### tokens where available.
#' @keywords internal
.short_sample_id <- function(x) {
  if (is.null(x)) return(x)
  .validate_character_vec(as.character(x), "x", allow_empty = TRUE)
  vapply(as.character(x), function(val) {
    if (is.na(val) || !nzchar(val)) return(val)
    m <- regexpr("TAP-[0-9]+", val)
    if (!is.na(m) && m > 0) {
      len <- attr(m, "match.length")
      return(substr(val, m, m + len - 1))
    }
    val
  }, character(1))
}

#' @title Cap plot dimensions
#'
#' @description
#'
#' Clamp plot width/height to a maximum size.
#'
#' @param width numeric(1); plot width in inches.
#' @param height numeric(1); plot height in inches.
#' @param max_width numeric(1); maximum width in inches.
#' @param max_height numeric(1); maximum height in inches.
#' @return list with `width` and `height`.
#' @keywords internal
.cap_plot_dims <- function(width, height, max_width = 8, max_height = 10) {
  width <- suppressWarnings(as.numeric(width))
  height <- suppressWarnings(as.numeric(height))
  if (!is.finite(width) || width <= 0) width <- max_width
  if (!is.finite(height) || height <= 0) height <- max_height
  list(width = min(width, max_width), height = min(height, max_height))
}

#' @title Coerce a list argument
#'
#' @description
#'
#' Ensure an input is a list, returning an empty list for NULL.
#'
#' @param x list or NULL; input to coerce.
#' @param name character(1); name used in error messages.
#' @return list (possibly empty).
#' @examples
#' .coerce_list_arg(NULL)
#' .coerce_list_arg(list(a = 1))
#' @export
.coerce_list_arg <- function(x, name = "args") {
  if (is.null(x)) return(list())
  if (is.data.frame(x)) {
    stop(name, " must be a list; data.frame configs are not supported.", call. = FALSE)
  }
  if (!is.list(x)) {
    stop(name, " must be a list.", call. = FALSE)
  }
  x
}

#' @title Merge argument lists
#'
#' @description
#'
#' Combine a base list with override values using `modifyList()`.
#'
#' @param base list or NULL; base argument list.
#' @param overrides list or NULL; values to override in `base`.
#' @param name character(1); name used in error messages.
#' @return list of merged arguments.
#' @examples
#' .merge_arg_lists(list(a = 1, b = 2), list(b = 3))
#' @export
.merge_arg_lists <- function(base, overrides, name = "args") {
  base <- .coerce_list_arg(base, name)
  overrides <- .coerce_list_arg(overrides, paste0(name, "_overrides"))
  if (!length(base)) return(overrides)
  if (!length(overrides)) return(base)
  modifyList(base, overrides)
}

#' @title Collect prefixed arguments from dots
#'
#' @description
#'
#' Extract named arguments whose names start with a prefix and strip that prefix.
#'
#' @param dots list; typically `list(...)`.
#' @param prefix character(1); prefix to match.
#' @return list of extracted arguments with prefix removed.
#' @examples
#' .collect_prefixed_args(list(qc_alpha = 1, beta = 2), "qc_")
#' @export
.collect_prefixed_args <- function(dots, prefix) {
  if (!length(dots)) return(list())
  nms <- names(dots)
  if (is.null(nms)) return(list())
  idx <- startsWith(nms, prefix)
  out <- dots[idx]
  if (!length(out)) return(list())
  names(out) <- sub(paste0("^", prefix), "", names(out))
  out
}

#' @title Extract prefixed arguments from dots
#'
#' @description
#'
#' Split `dots` into prefixed arguments and remaining arguments.
#'
#' @param dots list; typically `list(...)`.
#' @param prefix character(1); prefix to match.
#' @return list with elements `args` (extracted list) and `remaining` (unmatched list).
#' @examples
#' .extract_prefixed_args(list(qc_alpha = 1, beta = 2), "qc_")
#' @export
.extract_prefixed_args <- function(dots, prefix) {
  if (!length(dots)) return(list(args = list(), remaining = dots))
  nms <- names(dots)
  if (is.null(nms)) return(list(args = list(), remaining = dots))
  idx <- startsWith(nms, prefix)
  args <- dots[idx]
  if (length(args)) {
    names(args) <- sub(paste0("^", prefix), "", names(args))
  }
  list(args = args, remaining = dots[!idx])
}

#' @title Warn about unused dots
#'
#' @description
#'
#' Emit a warning if `dots` contains names that do not match any prefix.
#'
#' @param dots list; typically `list(...)`.
#' @param prefixes character vector; prefixes considered "used".
#' @param fn_name character(1); function name used in warnings.
#' @return Invisible NULL.
#' @examples
#' .check_unused_dots(list(foo = 1, bar = 2), prefixes = "foo_", fn_name = "demo")
#' @export
.check_unused_dots <- function(dots, prefixes, fn_name = "function") {
  if (!length(dots)) return(invisible(NULL))
  nms <- names(dots)
  if (is.null(nms)) {
    warning(fn_name, " received unnamed extra arguments; ignored.", call. = FALSE)
    return(invisible(NULL))
  }
  used <- rep(FALSE, length(nms))
  for (p in prefixes) {
    used <- used | startsWith(nms, p)
  }
  empty <- is.na(nms) | nms == ""
  unused <- nms[(!used) | empty]
  if (length(unused)) {
    warning(fn_name, " received unused arguments: ", paste(unused, collapse = ", "), call. = FALSE)
  }
  invisible(NULL)
}

#' @title Validate SingleCellExperiment input
#'
#' @description
#'
#' Check that `sce` is a non-empty SingleCellExperiment unless `allow_empty` is TRUE.
#'
#' @param sce SingleCellExperiment; object to validate.
#' @param fn_name character(1); function name used in error messages.
#' @param allow_empty logical(1); whether to allow zero-row/zero-column objects.
#' @return Invisible TRUE if validation passes.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 1, 1)))
#'   .validate_sce(sce, "demo")
#' }
#' @export
.validate_sce <- function(sce, fn_name = "function", allow_empty = FALSE) {
  if (is.null(sce) || !inherits(sce, "SingleCellExperiment")) {
    stop(fn_name, " requires a SingleCellExperiment.", call. = FALSE)
  }
  if (!allow_empty && (nrow(sce) == 0 || ncol(sce) == 0)) {
    stop(fn_name, " requires a non-empty SingleCellExperiment.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @title Validate data.frame input
#'
#' @description
#'
#' Ensure `x` is a data.frame and optionally non-empty.
#'
#' @param x data.frame; object to validate.
#' @param name character(1); name used in error messages.
#' @param allow_empty logical(1); whether to allow zero rows.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_data_frame(data.frame(a = 1), "df")
#' @export
.validate_data_frame <- function(x, name = "data", allow_empty = FALSE) {
  if (!is.data.frame(x)) stop(name, " must be a data.frame.", call. = FALSE)
  if (!allow_empty && nrow(x) == 0) stop(name, " must have at least one row.", call. = FALSE)
  invisible(TRUE)
}

#' @title Validate matrix-like input
#'
#' @description
#'
#' Accept a matrix, data.frame, or Matrix::Matrix.
#'
#' @param x matrix, data.frame, or Matrix; object to validate.
#' @param name character(1); name used in error messages.
#' @param allow_empty logical(1); whether to allow zero rows/cols.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_matrixlike(matrix(1, 1, 1), "mat")
#' @export
.validate_matrixlike <- function(x, name = "matrix", allow_empty = FALSE) {
  if (!(is.matrix(x) || is.data.frame(x) || inherits(x, "Matrix"))) {
    stop(name, " must be a matrix-like object.", call. = FALSE)
  }
  if (!allow_empty) {
    dims <- dim(x)
    if (length(dims) == 2 && (dims[1] == 0 || dims[2] == 0)) {
      stop(name, " must be non-empty.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' @title Validate logical scalar
#'
#' @description
#'
#' Ensure a logical(1) value (optionally allowing NULL).
#'
#' @param x logical(1) or NULL; value to validate.
#' @param name character(1); name used in error messages.
#' @param allow_null logical(1); whether to allow NULL.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_logical_scalar(TRUE, "flag")
#' @export
.validate_logical_scalar <- function(x, name, allow_null = FALSE) {
  if (is.null(x)) {
    if (allow_null) return(invisible(TRUE))
    stop(name, " must be TRUE/FALSE.", call. = FALSE)
  }
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop(name, " must be a single TRUE/FALSE.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @title Validate numeric scalar
#'
#' @description
#'
#' Ensure a numeric(1) value with optional bounds.
#'
#' @param x numeric(1) or NULL; value to validate.
#' @param name character(1); name used in error messages.
#' @param allow_null logical(1); whether to allow NULL.
#' @param finite logical(1); whether to require finite values.
#' @param min numeric(1) or NULL; minimum allowed value.
#' @param max numeric(1) or NULL; maximum allowed value.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_numeric_scalar(1, "x", min = 0)
#' @export
.validate_numeric_scalar <- function(x, name, allow_null = FALSE, finite = TRUE, min = NULL, max = NULL) {
  if (is.null(x)) {
    if (allow_null) return(invisible(TRUE))
    stop(name, " must be a numeric scalar.", call. = FALSE)
  }
  if (!is.numeric(x) || length(x) != 1) {
    stop(name, " must be a numeric scalar.", call. = FALSE)
  }
  if (finite && !is.finite(x)) stop(name, " must be finite.", call. = FALSE)
  if (!is.null(min) && is.finite(x) && x < min) stop(name, " must be >= ", min, ".", call. = FALSE)
  if (!is.null(max) && is.finite(x) && x > max) stop(name, " must be <= ", max, ".", call. = FALSE)
  invisible(TRUE)
}

#' @title Validate integer-like scalar
#'
#' @description
#'
#' Ensure a numeric scalar represents an integer, with optional bounds.
#'
#' @param x numeric(1) or NULL; value to validate.
#' @param name character(1); name used in error messages.
#' @param allow_null logical(1); whether to allow NULL.
#' @param min numeric(1) or NULL; minimum allowed value.
#' @param max numeric(1) or NULL; maximum allowed value.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_integer_scalar(2, "n", min = 1)
#' @export
.validate_integer_scalar <- function(x, name, allow_null = FALSE, min = NULL, max = NULL) {
  .validate_numeric_scalar(x, name, allow_null = allow_null, finite = TRUE)
  if (!is.null(x) && (is.na(x) || x != as.integer(x))) {
    stop(name, " must be an integer.", call. = FALSE)
  }
  if (!is.null(min) && is.finite(x) && x < min) stop(name, " must be >= ", min, ".", call. = FALSE)
  if (!is.null(max) && is.finite(x) && x > max) stop(name, " must be <= ", max, ".", call. = FALSE)
  invisible(TRUE)
}

#' @title Validate character scalar
#'
#' @description
#'
#' Ensure a character(1) value, optionally allowing NULL or empty strings.
#'
#' @param x character(1) or NULL; value to validate.
#' @param name character(1); name used in error messages.
#' @param allow_null logical(1); whether to allow NULL.
#' @param allow_empty logical(1); whether to allow empty strings.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_character_scalar("x", "name")
#' @export
.validate_character_scalar <- function(x, name, allow_null = FALSE, allow_empty = FALSE) {
  if (is.null(x)) {
    if (allow_null) return(invisible(TRUE))
    stop(name, " must be a character string.", call. = FALSE)
  }
  if (!is.character(x) || length(x) != 1) {
    stop(name, " must be a single character string.", call. = FALSE)
  }
  if (!allow_empty && !nzchar(x)) stop(name, " must be non-empty.", call. = FALSE)
  invisible(TRUE)
}

#' @title Validate character vector
#'
#' @description
#'
#' Ensure a character vector, optionally allowing NULL or empty vectors.
#'
#' @param x character vector or NULL; value to validate.
#' @param name character(1); name used in error messages.
#' @param allow_null logical(1); whether to allow NULL.
#' @param allow_empty logical(1); whether to allow length-0 vectors.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_character_vec(c("a", "b"), "chars")
#' @export
.validate_character_vec <- function(x, name, allow_null = FALSE, allow_empty = FALSE) {
  if (is.null(x)) {
    if (allow_null) return(invisible(TRUE))
    stop(name, " must be a character vector.", call. = FALSE)
  }
  if (!is.character(x)) stop(name, " must be a character vector.", call. = FALSE)
  if (!allow_empty && length(x) == 0) stop(name, " must be non-empty.", call. = FALSE)
  invisible(TRUE)
}

#' @title Validate file existence
#'
#' @description
#'
#' Ensure a path is provided and exists on disk.
#'
#' @param path character(1) or NULL; file path to validate.
#' @param name character(1); name used in error messages.
#' @param allow_null logical(1); whether to allow NULL.
#' @return Invisible TRUE if validation passes.
#' @examples
#' tmp <- tempfile()
#' file.create(tmp)
#' .validate_file_exists(tmp, "tmp")
#' @export
.validate_file_exists <- function(path, name, allow_null = FALSE) {
  if (is.null(path)) {
    if (allow_null) return(invisible(TRUE))
    stop(name, " must be provided.", call. = FALSE)
  }
  .validate_character_scalar(path, name, allow_null = FALSE, allow_empty = FALSE)
  if (!file.exists(path)) stop(name, " not found: ", path, call. = FALSE)
  invisible(TRUE)
}

#' @title Validate required columns
#'
#' @description
#'
#' Ensure all required columns are present in a data.frame/DataFrame.
#'
#' @param df data.frame or S4Vectors::DataFrame; table to validate.
#' @param cols character vector; required column names.
#' @param name character(1); name used in error messages.
#' @return Invisible TRUE if validation passes.
#' @examples
#' .validate_cols_exist(data.frame(a = 1, b = 2), c("a"))
#' @export
.validate_cols_exist <- function(df, cols, name = "data") {
  if (!length(cols)) return(invisible(TRUE))
  missing <- setdiff(cols, colnames(df))
  if (length(missing)) stop(name, " missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}
