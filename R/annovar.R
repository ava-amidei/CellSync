######################################################################
# ANNOVAR helpers
######################################################################

# ---- helpers ----

#' @title Parse variant IDs into fields
#'
#' @description
#'
#' Split variant identifiers of the form `"chr:POS:REF/ALT"` into components.
#'
#' @param variant_id_vec character vector (any length); variant IDs in the form
#'   `"chr:POS:REF/ALT"`.
#' @return A tibble with columns `variant_id`, `chr`, `pos`, `ref`, and `alt`.
#' @examples
#' parse_variant_id(c("chr1:10:A/T", "chr2:20:G/-"))
#' @export
parse_variant_id <- function(variant_id_vec) {
  .validate_character_vec(variant_id_vec, "variant_id_vec")
  parts <- stringr::str_split(variant_id_vec, ":", simplify = TRUE)
  if (ncol(parts) < 3) stop("variant_id must look like 'chr#:POS:REF/ALT'.")

  chr <- parts[, 1]
  pos <- suppressWarnings(as.integer(parts[, 2]))
  refalt <- parts[, 3]

  ra <- stringr::str_split(refalt, "/", simplify = TRUE)
  if (ncol(ra) < 2) ra <- cbind(ra[, 1], NA_character_)

  tibble::tibble(
    variant_id = variant_id_vec,
    chr = as.character(chr),
    pos = pos,
    ref = as.character(ra[, 1]),
    alt = as.character(ra[, 2])
  )
}

#' @title Convert variant fields to ANNOVAR-style coordinates
#'
#' @description
#'
#' Compute start/end/ref/alt values for ANNOVAR input, adjusting for indels and
#' symbolic alleles.
#'
#' @param chr character vector (any length); chromosome names.
#' @param pos numeric vector (same length as `chr`); 1-based positions.
#' @param ref character vector (same length as `chr`); reference alleles.
#' @param alt character vector (same length as `chr`); alternate alleles.
#' @return A list with elements `start`, `end`, `ref`, and `alt` (all vectors).
#' @examples
#' to_annovar_fields(c("chr1", "chr1"), c(10, 11), c("A", "AT"), c("T", "A"))
#' @export
to_annovar_fields <- function(chr, pos, ref, alt) {
  .validate_character_vec(chr, "chr")
  if (!is.numeric(pos)) stop("pos must be numeric.", call. = FALSE)
  if (!is.character(ref)) stop("ref must be character.", call. = FALSE)
  if (!is.character(alt)) stop("alt must be character.", call. = FALSE)
  if (!(length(chr) == length(pos) && length(pos) == length(ref) && length(ref) == length(alt))) {
    stop("chr/pos/ref/alt must have identical lengths.", call. = FALSE)
  }
  start <- pos
  end   <- pos + nchar(ref) - 1

  deletion  <- nchar(ref) > nchar(alt) & !is.na(alt) & alt != "*"
  insertion <- nchar(ref) < nchar(alt) & !is.na(alt) & alt != "*"
  star_alt  <- !is.na(alt) & alt == "*"

  out_ref <- ref
  out_alt <- alt
  out_end <- end

  # deletions
  out_alt[deletion] <- "-"
  out_end[deletion] <- start[deletion] + nchar(ref[deletion]) - 1

  # insertions
  out_ref[insertion] <- "-"
  out_end[insertion] <- start[insertion]

  # symbolic
  out_alt[star_alt] <- "-"

  list(start = start, end = out_end, ref = out_ref, alt = out_alt)
}

# ---- main ----

#' @title Liftover SCE variant coordinates to hg38
#'
#' @description
#'
#' Lift hg19 variant coordinates stored in `rowData(sce)` to hg38 using a chain
#' file, updating canonical CHROM/POS/REF/ALT fields and `variant_id`.
#'
#' @param sce SingleCellExperiment; must have `rowData(sce)$variant_id` or
#'   `rownames(sce)` in `"chr:POS:REF/ALT"` format. CNV liftover is applied to
#'   `altExp(sce, cnv_altExp)` when present.
#' @param chain_path character(1) or NULL; local chain file path.
#' @param chain_url character(1) or NULL; URL to chain file (http/https).
#' @param genome_from character(1); source genome build (default "hg19").
#' @param genome_to character(1); target genome build (default "hg38").
#' @param keep_failed logical(1); keep variants with liftover failures.
#' @param cnv_liftover logical(1); whether to liftover CNV altExp rowData.
#' @param cnv_altExp character vector; candidate altExp names for CNV data.
#' @param cnv_chr_col character vector; CNV rowData chromosome column candidates.
#' @param cnv_start_col character vector; CNV rowData start column candidates.
#' @param cnv_end_col character vector; CNV rowData end column candidates.
#' @param cnv_keep_failed logical(1); keep CNV rows with liftover failures.
#' @param verbose logical(1); whether to emit progress messages.
#' @return SingleCellExperiment with updated `rowData` and (optionally) CNV altExp.
#' @details Adds/updates `rowData(sce)` columns: `variant_id_hg19`,
#'   `liftover_status`, `CHROM`, `POS`, `REF`, `ALT`, `variant_id`. Updates
#'   `rownames(sce)` to hg38 `variant_id` when available and sets metadata
#'   `genome_build` and `genome_build_source`. When CNV liftover is enabled,
#'   adds `CNV_CHROM_hg19`, `CNV_START_hg19`, `CNV_END_hg19`, and
#'   `cnv_liftover_status` to CNV rowData.
#' @examples
#' \dontrun{
#' # Requires a liftover chain file and Bioconductor genomes.
#' sce_hg19 <- sce_obj
#' sce_hg38 <- standardize_sce_variants_to_hg38(sce_hg19, chain_path = "hg19ToHg38.over.chain")
#' }
#' @export
standardize_sce_variants_to_hg38 <- function(
    sce,
    chain_path = NULL,
    chain_url = NULL,
    genome_from = "hg19",
    genome_to = "hg38",
    keep_failed = TRUE,
    cnv_liftover = TRUE,
    cnv_altExp = c("CNV", "cnv"),
    cnv_chr_col = c("CHROM", "chr", "chrom"),
    cnv_start_col = c("START", "startPos", "start", "start_pos"),
    cnv_end_col = c("END", "endPos", "end", "end_pos"),
    cnv_keep_failed = TRUE,
    verbose = TRUE
) {
  .require_pkgs(c(
    "SingleCellExperiment", "SummarizedExperiment", "S4Vectors",
    "GenomicRanges", "IRanges", "rtracklayer", "BSgenome.Hsapiens.UCSC.hg38",
    "GenomeInfoDb", "stringr", "tibble", "dplyr"
  ), attach = TRUE)

  .validate_sce(sce, "standardize_sce_variants_to_hg38")
  .validate_character_scalar(chain_path, "chain_path", allow_null = TRUE)
  .validate_character_scalar(chain_url, "chain_url", allow_null = TRUE)
  .validate_character_scalar(genome_from, "genome_from")
  .validate_character_scalar(genome_to, "genome_to")
  .validate_logical_scalar(keep_failed, "keep_failed")
  .validate_logical_scalar(cnv_liftover, "cnv_liftover")
  .validate_character_vec(cnv_altExp, "cnv_altExp", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(cnv_chr_col, "cnv_chr_col", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(cnv_start_col, "cnv_start_col", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(cnv_end_col, "cnv_end_col", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(cnv_keep_failed, "cnv_keep_failed")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Standardizing variant coordinates to hg38 ...")

  chain_src <- .resolve_chain_source(
    chain_path = chain_path,
    chain_url = chain_url,
    genome_from = genome_from,
    genome_to = genome_to
  )
  if (!.is_url(chain_src)) .validate_file_exists(chain_src, "chain_path")
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))

  if (!"variant_id" %in% colnames(rd) && is.null(rownames(sce))) {
    stop("Need rowData(sce)$variant_id or rownames(sce).")
  }

  # 0) establish hg19 provenance id
  if ("variant_id" %in% colnames(rd)) {
    vid_hg19 <- rd$variant_id
  } else {
    vid_hg19 <- rownames(sce)
    rd$variant_id <- vid_hg19
  }
  rd$variant_id_hg19 <- vid_hg19

  v <- parse_variant_id(vid_hg19)
  if (any(is.na(v$pos))) stop("Some variant_id_hg19 positions could not be parsed.")
  if (any(!stringr::str_detect(v$chr, "^chr"))) {
    v$chr <- ifelse(stringr::str_detect(v$chr, "^chr"), v$chr, paste0("chr", v$chr))
  }

  # build hg19 annovar-style interval (for liftOver)
  ann_f <- to_annovar_fields(v$chr, v$pos, v$ref, v$alt)

  gr_hg19 <- GenomicRanges::GRanges(
    seqnames = v$chr,
    ranges   = IRanges::IRanges(start = ann_f$start, end = ann_f$end),
    ref_hg19 = ann_f$ref,
    alt_hg19 = ann_f$alt,
    variant_id_hg19 = v$variant_id
  )

  chain_local <- .download_chain_if_needed(chain_src)
  chain <- rtracklayer::import.chain(chain_local)
  lifted <- rtracklayer::liftOver(gr_hg19, chain)

  lift_n <- lengths(lifted)
  status <- ifelse(lift_n == 1, "ok",
                   ifelse(lift_n == 0, "unmapped", "multi_mapped"))

  # initialize hg38 fields as NA
  rd$liftover_status <- status
  rd$CHROM <- NA_character_
  rd$POS   <- NA_integer_
  rd$REF   <- NA_character_
  rd$ALT   <- NA_character_
  rd$variant_id <- NA_character_

  # only those that map uniquely
  ok_idx <- which(lift_n == 1)
  if (length(ok_idx) > 0) {
    lifted_gr <- unlist(lifted[ok_idx], use.names = FALSE)

    chr38 <- as.character(GenomicRanges::seqnames(lifted_gr))
    start38 <- GenomicRanges::start(lifted_gr)
    end38 <- GenomicRanges::end(lifted_gr)

    # validate REF against hg38 for non-insertions (REF != "-")
    ref38_seq <- BSgenome::getSeq(
      BSgenome.Hsapiens.UCSC.hg38,
      GenomicRanges::GRanges(seqnames = chr38, ranges = IRanges::IRanges(start = start38, end = end38))
    )
    ref38_seq <- as.character(ref38_seq)

    ref_hg19 <- S4Vectors::mcols(lifted_gr)$ref_hg19
    alt_hg19 <- S4Vectors::mcols(lifted_gr)$alt_hg19
    needs_check <- !is.na(ref_hg19) & ref_hg19 != "-"
    ref_match <- rep(TRUE, length(ok_idx))
    ref_match[needs_check] <- (ref_hg19[needs_check] == ref38_seq[needs_check])

    # set those with mismatch to failed_mismatch
    mismatch_local <- ok_idx[!ref_match]
    if (length(mismatch_local) > 0) {
      rd$liftover_status[mismatch_local] <- "hg38_ref_mismatch"
    }

    good_local <- ok_idx[ref_match]
    if (length(good_local) > 0) {
      # Fill canonical hg38 coordinates into standard columns
      rd$CHROM[good_local] <- chr38[ref_match]
      rd$POS[good_local]   <- start38[ref_match]
      rd$REF[good_local]   <- ref38_seq[ref_match]   # canonical ref in hg38
      rd$ALT[good_local]   <- alt_hg19[ref_match]    # carried over (works for simple indels)
      rd$variant_id[good_local] <- paste0(
        "chr", stringr::str_replace(rd$CHROM[good_local], "^chr", ""), ":",
        rd$POS[good_local], ":",
        rd$REF[good_local], "/",
        rd$ALT[good_local]
      )
    }
  }

  # Fill Start/End coordinates from POS when missing (useful for downstream tools).
  if (!"Start" %in% colnames(rd)) rd$Start <- rd$POS
  if (!"End" %in% colnames(rd)) {
    ref_len <- nchar(as.character(rd$REF))
    rd$End <- ifelse(is.na(rd$POS), NA_integer_, rd$POS + ref_len - 1L)
  } else {
    ref_len <- nchar(as.character(rd$REF))
    fill_start <- is.na(rd$Start) & !is.na(rd$POS)
    if (any(fill_start)) rd$Start[fill_start] <- rd$POS[fill_start]
    fill_end <- is.na(rd$End) & !is.na(rd$POS)
    if (any(fill_end)) rd$End[fill_end] <- rd$POS[fill_end] + ref_len[fill_end] - 1L
  }

  # finalize
  SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(rd)

  # enforce rownames = variant_id (hg38) where available, else keep hg19 rowname
  rn <- rownames(sce)
  new_rn <- rd$variant_id
  # keep existing rownames for failed ones
  new_rn[is.na(new_rn)] <- rn[is.na(new_rn)]
  rownames(sce) <- new_rn

  if (isTRUE(cnv_liftover)) {
    cnv_name <- .resolve_altExp_name(sce, cnv_altExp, error_if_missing = FALSE)
    if (!is.null(cnv_name)) {
      cnv_sce <- SingleCellExperiment::altExp(sce, cnv_name)
      cnv_rd <- as.data.frame(SummarizedExperiment::rowData(cnv_sce))
      chr_col <- .resolve_colname(cnv_rd, cnv_chr_col, error_if_missing = FALSE)
      start_col <- .resolve_colname(cnv_rd, cnv_start_col, error_if_missing = FALSE)
      end_col <- .resolve_colname(cnv_rd, cnv_end_col, error_if_missing = FALSE)
      if (is.null(chr_col) || is.null(start_col) || is.null(end_col)) {
        warning("CNV rowData missing CHROM/START/END columns; skipping CNV liftover.", call. = FALSE)
      } else {
        if (!"CNV_CHROM_hg19" %in% colnames(cnv_rd)) cnv_rd$CNV_CHROM_hg19 <- cnv_rd[[chr_col]]
        if (!"CNV_START_hg19" %in% colnames(cnv_rd)) cnv_rd$CNV_START_hg19 <- cnv_rd[[start_col]]
        if (!"CNV_END_hg19" %in% colnames(cnv_rd)) cnv_rd$CNV_END_hg19 <- cnv_rd[[end_col]]

        chr <- as.character(cnv_rd[[chr_col]])
        chr <- ifelse(stringr::str_detect(chr, "^chr"), chr, paste0("chr", chr))
        start <- as.numeric(gsub(",", "", as.character(cnv_rd[[start_col]])))
        end <- as.numeric(gsub(",", "", as.character(cnv_rd[[end_col]])))

        gr_cnv <- GenomicRanges::GRanges(
          seqnames = chr,
          ranges = IRanges::IRanges(start = start, end = end),
          cnv_row_id = seq_len(nrow(cnv_rd))
        )

        lifted_cnv <- rtracklayer::liftOver(gr_cnv, chain)
        lift_n <- lengths(lifted_cnv)
        cnv_status <- ifelse(lift_n == 1, "ok",
                             ifelse(lift_n == 0, "unmapped", "multi_mapped"))
        cnv_rd$cnv_liftover_status <- cnv_status

        ok_idx <- which(lift_n == 1)
        if (length(ok_idx) > 0) {
          lifted_gr <- unlist(lifted_cnv[ok_idx], use.names = FALSE)
          cnv_rd[[chr_col]][ok_idx] <- as.character(GenomicRanges::seqnames(lifted_gr))
          cnv_rd[[start_col]][ok_idx] <- GenomicRanges::start(lifted_gr)
          cnv_rd[[end_col]][ok_idx] <- GenomicRanges::end(lifted_gr)
        }

        if (!isTRUE(cnv_keep_failed)) {
          keep_cnv <- cnv_status == "ok"
          cnv_rd <- cnv_rd[keep_cnv, , drop = FALSE]
          cnv_sce <- cnv_sce[keep_cnv, ]
        }

        SummarizedExperiment::rowData(cnv_sce) <- S4Vectors::DataFrame(cnv_rd)
        SingleCellExperiment::altExp(sce, cnv_name) <- cnv_sce
        if ("cnv_liftover_status" %in% colnames(cnv_rd)) {
          cnv_total <- length(cnv_rd$cnv_liftover_status)
          cnv_ok <- sum(cnv_rd$cnv_liftover_status == "ok", na.rm = TRUE)
          cnv_unmapped <- sum(cnv_rd$cnv_liftover_status == "unmapped", na.rm = TRUE)
          cnv_multi <- sum(cnv_rd$cnv_liftover_status == "multi_mapped", na.rm = TRUE)
          .vmsg(verbose, sprintf(
            "Liftover summary (CNV bins): %d/%d ok (unmapped=%d, multi_mapped=%d).",
            cnv_ok, cnv_total, cnv_unmapped, cnv_multi
          ))
        }
      }
    } else {
      .vmsg(verbose, "No CNV altExp found; skipping CNV liftover.")
    }
  }

  sce@metadata$genome_build <- "hg38"
  sce@metadata$genome_build_source <- "hg19_liftover_to_hg38"

  if ("liftover_status" %in% colnames(rd)) {
    total_variants <- length(rd$liftover_status)
    ok_variants <- sum(rd$liftover_status == "ok", na.rm = TRUE)
    unmapped <- sum(rd$liftover_status == "unmapped", na.rm = TRUE)
    multi <- sum(rd$liftover_status == "multi_mapped", na.rm = TRUE)
    mismatch <- sum(rd$liftover_status == "hg38_ref_mismatch", na.rm = TRUE)
    .vmsg(verbose, sprintf(
      "Liftover summary (variants): %d/%d ok (unmapped=%d, multi_mapped=%d, hg38_ref_mismatch=%d).",
      ok_variants, total_variants, unmapped, multi, mismatch
    ))
  }

  if (!keep_failed) {
    keep <- rd$liftover_status == "ok"
    sce <- sce[keep, ]
  }

  .vmsg(verbose, "Variant standardization complete.")
  sce
}

#' @title Write ANNOVAR input from a SingleCellExperiment
#'
#' @description
#'
#' Create an ANNOVAR input file from `rowData(sce)` fields.
#'
#' @param sce SingleCellExperiment; must contain rowData columns `CHROM`, `POS`,
#'   `REF`, `ALT`, and `variant_id`.
#' @param out_path character(1); file path to write.
#' @param drop_invalid_alleles logical(1); whether to drop rows with REF/ALT
#'   encodings that ANNOVAR cannot parse (for example containing `+`).
#' @param invalid_out_path character(1) or NULL; optional path to write dropped
#'   rows as a TSV. When `NULL`, defaults to `paste0(out_path,
#'   ".unsupported_alleles.tsv")`.
#' @param verbose logical(1); whether to emit progress messages.
#' @return character(1) path to the written file.
#' @details Writes a tab-delimited file with columns: Chr, Start, End, Ref, Alt, ID.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = matrix(0, nrow = 1, ncol = 1)),
#'     rowData = S4Vectors::DataFrame(
#'       CHROM = "chr1",
#'       POS = 1L,
#'       REF = "A",
#'       ALT = "T",
#'       variant_id = "chr1:1:A/T"
#'     )
#'   )
#'   tmp <- tempfile(fileext = ".txt")
#'   write_annovar_input(sce, out_path = tmp)
#' }
#' @export
write_annovar_input <- function(
    sce,
    out_path = "Annovar_input.txt",
    drop_invalid_alleles = TRUE,
    invalid_out_path = NULL,
    verbose = TRUE
) {
  .require_pkgs(c("stringr"), attach = TRUE)
  .validate_sce(sce, "write_annovar_input")
  .validate_character_scalar(out_path, "out_path")
  .validate_logical_scalar(drop_invalid_alleles, "drop_invalid_alleles")
  .validate_character_scalar(invalid_out_path, "invalid_out_path", allow_null = TRUE)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  req <- c("CHROM","POS","REF","ALT","variant_id")
  miss <- setdiff(req, colnames(rd))
  if (length(miss) > 0) stop("Missing required rowData columns: ", paste(miss, collapse=", "))
  if (!"liftover_status" %in% colnames(rd)) {
    warning("rowData$liftover_status missing; proceeding without liftover filtering.", call. = FALSE)
  }

  # only variants with valid hg38 coordinates
  good <- which(!is.na(rd$CHROM) & !is.na(rd$POS) & !is.na(rd$REF) & !is.na(rd$ALT))

  if (length(good) == 0) stop("No variants have hg38 coordinates to write ANNOVAR input.")

  # build Start/End in ANNOVAR style
  start <- as.integer(rd$POS[good])
  end   <- start + nchar(rd$REF[good]) - 1

  # adjust insertions/deletions for ANNOVAR conventions
  ref <- rd$REF[good]
  alt <- rd$ALT[good]

  deletion  <- nchar(ref) > nchar(alt) & alt != "*" & !is.na(alt)
  insertion <- nchar(ref) < nchar(alt) & alt != "*" & !is.na(alt)

  alt[deletion] <- "-"
  end[deletion] <- start[deletion] + nchar(ref[deletion]) - 1

  ref[insertion] <- "-"
  end[insertion] <- start[insertion]

  alt[alt == "*"] <- "-"

  ann <- data.frame(
    Chr   = stringr::str_replace(as.character(rd$CHROM[good]), "^chr", ""),
    Start = start,
    End   = end,
    Ref   = ref,
    Alt   = alt,
    ID    = rd$variant_id[good],
    stringsAsFactors = FALSE
  )

  if (isTRUE(drop_invalid_alleles)) {
    valid_re <- "^-$|^[ACGTURYKMSWBDHVN]+$"
    valid_ref <- !is.na(ann$Ref) & nzchar(ann$Ref) & grepl(valid_re, ann$Ref, ignore.case = TRUE)
    valid_alt <- !is.na(ann$Alt) & nzchar(ann$Alt) & grepl(valid_re, ann$Alt, ignore.case = TRUE)
    keep <- valid_ref & valid_alt
    n_drop <- sum(!keep)
    if (n_drop > 0) {
      dropped <- ann[!keep, , drop = FALSE]
      if (is.null(invalid_out_path)) {
        invalid_out_path <- paste0(out_path, ".unsupported_alleles.tsv")
      }
      write.table(
        dropped,
        file = invalid_out_path,
        quote = FALSE,
        row.names = FALSE,
        col.names = TRUE,
        sep = "\t"
      )
      .vmsg(
        verbose,
        sprintf(
          "Dropped %d variants with unsupported ANNOVAR alleles; details written to %s",
          n_drop, invalid_out_path
        )
      )
      ann <- ann[keep, , drop = FALSE]
    }
  }

  if (!nrow(ann)) stop("No variants remain after ANNOVAR allele filtering.", call. = FALSE)

  .vmsg(verbose, "Writing ANNOVAR input: ", out_path)
  write.table(ann, file = out_path, quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
  .vmsg(verbose, "ANNOVAR input written.")
  out_path
}

#' @title Construct an ANNOVAR command
#'
#' @description
#'
#' Build a `table_annovar.pl` command string from inputs.
#'
#' @param input character(1); path to ANNOVAR input file.
#' @param humandb character(1); path to ANNOVAR humandb directory.
#' @param out_prefix character(1); output prefix for ANNOVAR results.
#' @param protocols character vector; ANNOVAR protocol names.
#' @param operations character vector; ANNOVAR operation codes.
#' @param buildver character(1); genome build (default "hg38").
#' @param annovar_bin character(1); command or path to `table_annovar.pl`.
#' @param other_args character(1); additional arguments string.
#' @param verbose logical(1); whether to emit progress messages.
#' @return character(1) command string.
#' @examples
#' in_file <- tempfile()
#' file.create(in_file)
#' db_dir <- tempfile()
#' dir.create(db_dir)
#' annovar_command(
#'   input = in_file,
#'   humandb = db_dir,
#'   out_prefix = tempfile(),
#'   protocols = "refGene",
#'   operations = "g"
#' )
#' @export
annovar_command <- function(
  input,
  humandb,
  out_prefix,
  protocols,
  operations,
  buildver = "hg38",
  annovar_bin = "table_annovar.pl",
  other_args = "-remove -nastring . -csvout",
  verbose = TRUE
) {
  .validate_file_exists(input, "input")
  .validate_file_exists(humandb, "humandb")
  .validate_character_scalar(out_prefix, "out_prefix")
  .validate_character_vec(protocols, "protocols")
  .validate_character_vec(operations, "operations")
  .validate_character_scalar(buildver, "buildver")
  .validate_character_scalar(annovar_bin, "annovar_bin")
  .validate_character_scalar(other_args, "other_args", allow_empty = TRUE)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  if (length(protocols) != length(operations)) {
    stop("protocols and operations must be the same length.")
  }
  proto <- paste(protocols, collapse = ",")
  ops <- paste(operations, collapse = ",")
  cmd <- sprintf(
    "%s %s %s -buildver %s -out %s -protocol %s -operation %s %s",
    annovar_bin,
    shQuote(input),
    shQuote(humandb),
    buildver,
    shQuote(out_prefix),
    proto,
    ops,
    other_args
  )
  .vmsg(verbose, "Constructed ANNOVAR command.")
  cmd
}

# ---- annotations ----

#' @title Parse SCE variant IDs for ANNOVAR joins
#'
#' @description
#'
#' Convert `"chr:POS:REF/ALT"` variant IDs into a coordinate table with
#' ANNOVAR-style columns.
#'
#' @param variant_id_vec character vector (any length); variant IDs.
#' @return A tibble with `sce_variant_id`, `Chr`, `Start`, `End`, `Ref`, and `Alt`.
#' @examples
#' parse_sce_variant_id(c("chr1:10:A/T", "1:20:G/C"))
#' @export
parse_sce_variant_id <- function(variant_id_vec) {
  .validate_character_vec(variant_id_vec, "variant_id_vec")
  # Expected: chr:pos:ref/alt
  parts <- stringr::str_split(variant_id_vec, ":", simplify = TRUE)
  if (ncol(parts) < 3) {
    stop("Unexpected variant_id format. Expected 'CHR:POS:REF/ALT'.")
  }

  chr <- parts[, 1]
  pos <- suppressWarnings(as.integer(parts[, 2]))
  refalt <- parts[, 3]

  ra <- stringr::str_split(refalt, "/", simplify = TRUE)
  if (ncol(ra) < 2) {
    # If it isn't ref/alt, leave NA and still return (lossless)
    ra <- cbind(ra[, 1], NA_character_)
  }

  out <- tibble::tibble(
    sce_variant_id = variant_id_vec,
    Chr  = as.character(chr),
    Start = pos,
    End   = pos,
    Ref  = as.character(ra[, 1]),
    Alt  = as.character(ra[, 2])
  )

  # normalize chromosome: ANNOVAR often uses "1" not "chr1"
  out <- out |>
    dplyr::mutate(
      Chr = stringr::str_replace(Chr, "^chr", "")
    )

  out
}

#' @title Clean ANNOVAR character fields
#'
#' @description
#'
#' Convert "." and empty strings to NA in character columns.
#'
#' @param df data.frame (any rows); ANNOVAR table.
#' @return data.frame with cleaned character columns.
#' @examples
#' clean_annovar_table(data.frame(a = c(".", "x"), b = c("", "y")))
#' @export
clean_annovar_table <- function(df) {
  .validate_data_frame(df, "df", allow_empty = TRUE)
  df |>
    dplyr::mutate(dplyr::across(dplyr::where(is.character), ~ dplyr::na_if(.x, "."))) |>
    dplyr::mutate(dplyr::across(dplyr::where(is.character), ~ dplyr::na_if(.x, "")))
}

#' @title Classify alpha-missense scores
#'
#' @description
#'
#' Map numeric scores into likely benign, ambiguous, or likely pathogenic bins.
#'
#' @param x numeric vector (any length); alpha-missense scores.
#' @return character vector with classes: "likely_benign", "ambiguous",
#'   or "likely_pathogenic".
#' @examples
#' alpha_class(c(0.2, 0.4, 0.8))
#' @export
alpha_class <- function(x) {
  if (!is.numeric(x)) stop("x must be numeric.", call. = FALSE)
  # x numeric vector
  out <- rep(NA_character_, length(x))
  out[!is.na(x) & x < 0.34] <- "likely_benign"
  out[!is.na(x) & x > 0.564] <- "likely_pathogenic"
  out[!is.na(x) & x >= 0.34 & x <= 0.564] <- "ambiguous"
  out
}

#' @title Add ANNOVAR annotations to a SingleCellExperiment
#'
#' @description
#'
#' Join ANNOVAR multianno outputs onto SCE `rowData` using variant IDs.
#'
#' @param sce SingleCellExperiment; must contain `rowData(sce)[[sce_variant_id_col]]`
#'   in `"chr:POS:REF/ALT"` format.
#' @param annovar_input_path character(1); path to ANNOVAR input file.
#' @param annovar_multianno_path character(1); path to ANNOVAR multianno file.
#' @param annovar_sep character(1); field separator in multianno file.
#' @param annovar_csv_robust logical(1); robust parsing for CSV multianno files.
#' @param sce_variant_id_col character(1); rowData column containing variant IDs.
#' @param columns_to_keep character vector; annotation columns to keep (if present).
#' @param store_raw_in_metadata logical(1); store raw multianno table in metadata.
#' @param verbose logical(1); whether to emit progress messages.
#' @return SingleCellExperiment with additional rowData columns.
#' @details Adds annotation columns to `rowData(sce)` and records file paths in
#'   `metadata(sce)$annovar_paths`. May overwrite existing columns that share
#'   names with incoming annotations.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE) &&
#'     requireNamespace("data.table", quietly = TRUE) &&
#'     requireNamespace("dplyr", quietly = TRUE) &&
#'     requireNamespace("tidyr", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = matrix(0, nrow = 1, ncol = 1)),
#'     rowData = S4Vectors::DataFrame(variant_id = "chr1:1:A/T")
#'   )
#'   ann_in <- tempfile(fileext = ".txt")
#'   ann_out <- tempfile(fileext = ".txt")
#'   write.table(
#'     data.frame(Chr = "1", Start = 1, End = 1, Ref = "A", Alt = "T", ID = "chr1:1:A/T"),
#'     ann_in, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t"
#'   )
#'   writeLines(
#'     "Chr\tStart\tEnd\tRef\tAlt\tFunc.refGene\n1\t1\t1\tA\tT\texonic",
#'     ann_out
#'   )
#'   add_annovar_annotations(
#'     sce,
#'     annovar_input_path = ann_in,
#'     annovar_multianno_path = ann_out,
#'     annovar_sep = "\t",
#'     columns_to_keep = c("Func.refGene")
#'   )
#' }
.prefer_mane_aachange <- function(ann_out, canonical_col = "Canonical_AAChange", aa_col = "AAChange.refGene", verbose = TRUE) {
  if (!(canonical_col %in% colnames(ann_out))) {
    return(ann_out)
  }

  canonical_vals <- trimws(as.character(ann_out[[canonical_col]]))
  has_canonical <- !is.na(canonical_vals) & nzchar(canonical_vals) & canonical_vals != "."

  if (!(aa_col %in% colnames(ann_out))) {
    ann_out[[aa_col]] <- NA_character_
  } else {
    ann_out[[aa_col]] <- as.character(ann_out[[aa_col]])
  }

  ann_out[[aa_col]][has_canonical] <- canonical_vals[has_canonical]
  .vmsg(verbose, "Using ", canonical_col, " as ", aa_col, " for ", sum(has_canonical), " variants.")
  ann_out
}

#' @export
add_annovar_annotations <- function(
    sce,
    annovar_input_path,
    annovar_multianno_path,
    annovar_sep = "\t",
    annovar_csv_robust = TRUE,
    # Column in rowData(sce) that stores "chr:pos:ref/alt"
    sce_variant_id_col = "variant_id",
    # Which annotation columns you’d like to keep (will auto-intersect with available)
    columns_to_keep = c(
      "Chr","Start","End","Ref","Alt",
      "Func.refGene","Gene.refGene","ExonicFunc.refGene","AAChange.refGene",
      "cytoBand","avsnp150","ExAC_ALL","MetaSVM_pred","MetaSVM_score",
      "CLNSIG","CLNDISDB","commpassIA18","COSMIC99","alpha_missense"
    ),
    # Store the full raw annovar output in metadata? (can be huge)
    store_raw_in_metadata = FALSE,
    verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "S4Vectors",
                 "data.table", "dplyr", "tidyr", "stringr", "tibble"), attach = TRUE)

  .validate_sce(sce, "add_annovar_annotations")
  .validate_file_exists(annovar_input_path, "annovar_input_path")
  .validate_file_exists(annovar_multianno_path, "annovar_multianno_path")
  .validate_character_scalar(annovar_sep, "annovar_sep")
  .validate_logical_scalar(annovar_csv_robust, "annovar_csv_robust")
  .validate_character_scalar(sce_variant_id_col, "sce_variant_id_col")
  .validate_character_vec(columns_to_keep, "columns_to_keep", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  if (!(sce_variant_id_col %in% colnames(rd))) {
    stop(sprintf("rowData(sce)$%s not found.", sce_variant_id_col))
  }

  .vmsg(verbose, "Reading ANNOVAR input: ", annovar_input_path)
  ann_in <- data.table::fread(annovar_input_path, data.table = FALSE)
  # Expect: Chr Start End Ref Alt ID (common pattern)
  # If unnamed, force names:
  if (ncol(ann_in) >= 6 && !all(c("Chr","Start","End","Ref","Alt","ID") %in% colnames(ann_in))) {
    colnames(ann_in)[1:6] <- c("Chr","Start","End","Ref","Alt","ID")
  }

  .vmsg(verbose, "Reading ANNOVAR multianno: ", annovar_multianno_path)
  header_line <- readLines(annovar_multianno_path, n = 1)
  expected_cols <- strsplit(header_line, annovar_sep, fixed = TRUE)[[1]]
  expected_ncol <- length(expected_cols)
  fill_val <- TRUE
  if (annovar_sep == "," && isTRUE(annovar_csv_robust)) {
    fill_val <- Inf
  }
  ann_out <- data.table::fread(
    annovar_multianno_path,
    sep = annovar_sep,
    fill = fill_val,
    data.table = FALSE
  )
  if (annovar_sep == "," && isTRUE(annovar_csv_robust) && ncol(ann_out) > expected_ncol) {
    ann_out <- ann_out[, seq_len(expected_ncol), drop = FALSE]
    colnames(ann_out) <- expected_cols
  }

  # Make column names syntactically valid + unique
  colnames(ann_out) <- make.names(colnames(ann_out), unique = TRUE)

  # Clean "." / "" to NA on character columns
  ann_out <- clean_annovar_table(ann_out)
  ann_out <- .prefer_mane_aachange(ann_out, verbose = verbose)

  # If ANNOVAR output repeats Chr/Start/End/Ref/Alt on the first line and leaves
  # subsequent lines blank, fill down.
  needed_coord <- intersect(c("Chr","Start","End","Ref","Alt"), colnames(ann_out))
  if (length(needed_coord) == 5) {
    ann_out <- ann_out |>
      tidyr::fill(dplyr::all_of(needed_coord), .direction = "down")
  } else {
    warning("ANNOVAR output is missing one or more of Chr/Start/End/Ref/Alt; coordinate fill-down skipped.")
  }

  # Normalize Chr like the SCE helper: strip leading "chr"
  if ("Chr" %in% colnames(ann_out)) {
    ann_out$Chr <- as.character(ann_out$Chr)
    ann_out$Chr <- stringr::str_replace(ann_out$Chr, "^chr", "")
  }

  # Ensure Start/End are integers when present
  if ("Start" %in% colnames(ann_out)) ann_out$Start <- suppressWarnings(as.integer(ann_out$Start))
  if ("End"   %in% colnames(ann_out)) ann_out$End   <- suppressWarnings(as.integer(ann_out$End))

  # Build a robust coordinate key for annovar output
  if (all(c("Chr","Start","End","Ref","Alt") %in% colnames(ann_out))) {
    ann_out <- ann_out |>
      dplyr::mutate(annovar_key = paste(Chr, Start, End, Ref, Alt, sep = "_"))
  } else {
    ann_out$annovar_key <- NA_character_
  }

  # If annovar input provides ID mapping, merge it in (optional but helpful)
  if (all(c("Chr","Start","End","Ref","Alt","ID") %in% colnames(ann_in))) {
    ann_in <- ann_in |>
      dplyr::mutate(
        Chr = stringr::str_replace(as.character(Chr), "^chr", ""),
        Start = suppressWarnings(as.integer(Start)),
        End   = suppressWarnings(as.integer(End)),
        annovar_key = paste(Chr, Start, End, Ref, Alt, sep = "_")) |>
      dplyr::select(ID, annovar_key)
  } else {
    ann_in <- NULL
  }

  # If ann_out has no ID but ann_in does, attach ID by key
  if (!is.null(ann_in) && !("ID" %in% colnames(ann_out)) && "annovar_key" %in% colnames(ann_out)) {
    ann_out <- ann_out |> dplyr::left_join(ann_in, by = "annovar_key")
  }

  # Deduplicate: keep first row per annovar_key (canonical), but record counts
  dup_stats <- NULL
  if ("annovar_key" %in% colnames(ann_out)) {
    dup_stats <- ann_out |>
      dplyr::count(annovar_key, name = "n_multianno_rows") |>
      dplyr::arrange(dplyr::desc(n_multianno_rows))

    ann_out_canon <- ann_out |>
      dplyr::group_by(annovar_key) |>
      dplyr::slice(1) |>
      dplyr::ungroup()
  } else {
    ann_out_canon <- ann_out
  }

  # Parse SCE variant_id into coordinates
  sce_map <- parse_sce_variant_id(rd[[sce_variant_id_col]]) |>
    dplyr::mutate(annovar_key = paste(Chr, Start, End, Ref, Alt, sep = "_"))

  # Join canonical annovar annotations onto SCE variants (LOSSLESS)
  .vmsg(verbose, "Joining annotations onto SCE (lossless left-join)...")
  joined <- sce_map |>
    dplyr::left_join(ann_out_canon, by = "annovar_key")

  # Alpha classification if alpha_missense exists
  if ("alpha_missense" %in% colnames(joined)) {
    alpha_num <- suppressWarnings(as.numeric(joined$alpha_missense))
    joined$alpha_mutation_class <- alpha_class(alpha_num)
  }

  # Pick requested columns (only those that exist)
  existing_keep <- intersect(columns_to_keep, colnames(joined))
  # Always keep these bookkeeping cols:
  base_keep <- intersect(c("sce_variant_id","annovar_key","ID","alpha_mutation_class"), colnames(joined))
  final_keep <- unique(c("sce_variant_id", base_keep, existing_keep))

  ann_for_rd <- joined |>
    dplyr::select(dplyr::all_of(final_keep))

  # Ensure row order matches SCE exactly
  ann_for_rd <- ann_for_rd[match(rd[[sce_variant_id_col]], ann_for_rd$sce_variant_id), , drop = FALSE]

  # Sanity checks
  if (nrow(ann_for_rd) != nrow(sce)) stop("Annotation row count does not match SCE.")
  if (!identical(ann_for_rd$sce_variant_id, rd[[sce_variant_id_col]])) {
    warning("Order check failed: annotation variant IDs do not perfectly match SCE variant_id order.")
  }

  # Append onto existing rowData; overwrite on name collisions (no _annovar suffixes)
  existing_names <- colnames(rd)
  new_names <- setdiff(colnames(ann_for_rd), "sce_variant_id")
  collisions <- intersect(existing_names, new_names)
  if (length(collisions) > 0) {
    .vmsg(verbose, "Name collisions detected in rowData: ", paste(collisions, collapse = ", "))
    .vmsg(verbose, "Overwriting existing columns with ANNOVAR values (no suffix).")
  }

  # Drop legacy *_annovar columns if we are now writing the base name
  legacy_annovar <- grep("_annovar$", existing_names, value = TRUE)
  if (length(legacy_annovar)) {
    legacy_base <- sub("_annovar$", "", legacy_annovar)
    drop_idx <- legacy_annovar[legacy_base %in% new_names]
    if (length(drop_idx)) {
      rd <- rd[, setdiff(existing_names, drop_idx), drop = FALSE]
      .vmsg(verbose, "Removed legacy *_annovar columns: ", paste(drop_idx, collapse = ", "))
    }
  }

  rd_out <- rd
  for (nm in new_names) {
    rd_out[[nm]] <- ann_for_rd[[nm]]
  }

  SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(rd_out)

  # Optional metadata storage
  sce@metadata$annovar_paths <- list(
    annovar_input = annovar_input_path,
    annovar_multianno = annovar_multianno_path
  )
  if (!is.null(dup_stats)) sce@metadata$annovar_multianno_row_counts <- dup_stats
  if (isTRUE(store_raw_in_metadata)) {
    sce@metadata$annovar_raw_multianno <- ann_out
  }

  .vmsg(verbose, "Done. rowData(sce) now contains original fields + ANNOVAR annotations.")
  return(sce)
}

#' @title Basic in-R variant annotation
#'
#' @description
#'
#' Annotate variants using TxDb/OrgDb/BSgenome to add gene and coding effect
#' fields to `rowData(sce)`.
#'
#' @param sce SingleCellExperiment; requires rowData columns `CHROM`, `POS`,
#'   `REF`, and `ALT`, or a `variant_id` column/rownames in `"chr:POS:REF/ALT"`
#'   format. Adds annotation columns to rowData.
#' @param genome_build character(1); genome build label stored in metadata.
#' @param txdb TxDb object or NULL; transcript database to use.
#' @param orgdb OrgDb object or NULL; gene annotation database.
#' @param bsgenome BSgenome object or NULL; genome for sequence context.
#' @param overwrite logical(1); whether to overwrite existing annotation columns.
#' @param verbose logical(1); whether to emit progress messages.
#' @return SingleCellExperiment with added rowData annotation columns.
#' @details Adds `gene_id`, `gene_name`, `region`, `aa_change`, `aa_short`,
#'   `is_exonic`, and `mutation_label` to `rowData(sce)`, and sets metadata
#'   `variant_annotation` and `variant_annotation_genome`.
#' @examples
#' \dontrun{
#' # Requires Bioconductor annotation packages and a SCE with CHROM/POS/REF/ALT.
#' sce_annotated <- annotate_variants_basic(sce)
#' }
#' @export
annotate_variants_basic <- function(
    sce,
    genome_build = "hg38",
    txdb = NULL,
    orgdb = NULL,
    bsgenome = NULL,
    overwrite = FALSE,
    verbose = TRUE
) {
  .require_pkgs(c(
    "SingleCellExperiment", "SummarizedExperiment", "S4Vectors",
    "GenomicRanges", "IRanges", "VariantAnnotation", "GenomeInfoDb",
    "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db",
    "BSgenome.Hsapiens.UCSC.hg38", "AnnotationDbi", "stringr"
  ), attach = FALSE)

  .validate_sce(sce, "annotate_variants_basic")
  .validate_character_scalar(genome_build, "genome_build")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  if (is.null(txdb)) {
    ns <- tryCatch(suppressWarnings(suppressMessages(asNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene"))), error = function(e) NULL)
    if (is.null(ns)) stop("TxDb.Hsapiens.UCSC.hg38.knownGene not installed.", call. = FALSE)
    txdb <- get("TxDb.Hsapiens.UCSC.hg38.knownGene", envir = ns)
  }
  if (is.null(orgdb)) {
    ns <- tryCatch(suppressWarnings(suppressMessages(asNamespace("org.Hs.eg.db"))), error = function(e) NULL)
    if (is.null(ns)) stop("org.Hs.eg.db not installed.", call. = FALSE)
    orgdb <- get("org.Hs.eg.db", envir = ns)
  }
  if (is.null(bsgenome)) {
    ns <- tryCatch(suppressWarnings(suppressMessages(asNamespace("BSgenome.Hsapiens.UCSC.hg38"))), error = function(e) NULL)
    if (is.null(ns)) stop("BSgenome.Hsapiens.UCSC.hg38 not installed.", call. = FALSE)
    bsgenome <- get("BSgenome.Hsapiens.UCSC.hg38", envir = ns)
  }
  if (!inherits(txdb, "TxDb")) stop("txdb must be a TxDb object.", call. = FALSE)
  if (!inherits(orgdb, "OrgDb")) stop("orgdb must be an OrgDb object.", call. = FALSE)
  if (!inherits(bsgenome, "BSgenome")) stop("bsgenome must be a BSgenome object.", call. = FALSE)

  handler_warn <- function(w) {
    msg <- conditionMessage(w)
    if (grepl("select\\(\\) returned", msg) ||
        grepl("out-of-bound ranges", msg) ||
        grepl("missing 'varAllele'", msg)) {
      invokeRestart("muffleWarning")
    }
  }
  handler_msg <- function(m) {
    if (grepl("select\\(\\) returned", conditionMessage(m))) invokeRestart("muffleMessage")
  }

  out <- suppressMessages(withCallingHandlers({
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  if (!all(c("CHROM", "POS", "REF", "ALT") %in% colnames(rd))) {
    if ("variant_id" %in% colnames(rd) || !is.null(rownames(sce))) {
      vid <- if ("variant_id" %in% colnames(rd)) rd$variant_id else rownames(sce)
      v <- parse_variant_id(vid)
      rd$CHROM <- v$chr
      rd$POS <- v$pos
      rd$REF <- v$ref
      rd$ALT <- v$alt
    } else {
      stop("Missing CHROM/POS/REF/ALT and no variant_id to parse.", call. = FALSE)
    }
  }

  if (!any(stringr::str_detect(rd$CHROM, "^chr"))) {
    rd$CHROM <- paste0("chr", rd$CHROM)
  }
  rd$CHROM <- as.character(rd$CHROM)

  idx_all <- seq_len(nrow(rd))
  idx_keep <- which(!is.na(rd$POS) & nzchar(rd$REF) & nzchar(rd$ALT))
  if (length(idx_keep) == 0) {
    warning("No variants with valid CHROM/POS/REF/ALT; skipping annotation.", call. = FALSE)
    rd$gene_id <- NA_character_
    rd$gene_name <- NA_character_
    rd$region <- NA_character_
    rd$aa_change <- NA_character_
    rd$aa_short <- NA_character_
    rd$is_exonic <- FALSE
    rd$mutation_label <- NA_character_
    SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(rd)
    return(sce)
  }

  # Drop variants with invalid REF/ALT (e.g., ALT="*" spanning deletions)
  valid_re <- "^[ACGTURYKMSWBDHVN]+$"
  valid_ref <- grepl(valid_re, rd$REF[idx_keep], ignore.case = TRUE)
  valid_alt <- grepl(valid_re, rd$ALT[idx_keep], ignore.case = TRUE)
  valid_keep <- valid_ref & valid_alt
  if (!all(valid_keep)) {
    .vmsg(verbose, sprintf(
      "Skipping %d variants with invalid REF/ALT (non-IUPAC bases).",
      sum(!valid_keep)
    ))
    idx_keep <- idx_keep[valid_keep]
  }
  if (!length(idx_keep)) {
    warning("No variants with valid REF/ALT after filtering; skipping annotation.", call. = FALSE)
    rd$gene_id <- NA_character_
    rd$gene_name <- NA_character_
    rd$region <- NA_character_
    rd$aa_change <- NA_character_
    rd$aa_short <- NA_character_
    rd$is_exonic <- FALSE
    rd$mutation_label <- NA_character_
    SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(rd)
    return(sce)
  }

  gr <- GenomicRanges::GRanges(
    seqnames = rd$CHROM[idx_keep],
    ranges = IRanges::IRanges(start = as.integer(rd$POS[idx_keep]), end = as.integer(rd$POS[idx_keep])),
    ref = as.character(rd$REF[idx_keep]),
    alt = as.character(rd$ALT[idx_keep])
  )
  # Avoid seqlevelsStyle() to prevent seqinfo method issues in some Bioc installs
  seqs <- as.character(GenomicRanges::seqnames(gr))
  map <- tryCatch(GenomeInfoDb::mapSeqlevels(unique(seqs), style = "UCSC"), error = function(e) NULL)
  if (!is.null(map)) {
    names(map) <- unique(seqs)
    hit <- seqs %in% names(map)
    seqs[hit] <- map[seqs[hit]]
    gr@seqnames <- S4Vectors::Rle(factor(seqs, levels = unique(seqs)))
  }

  # Drop out-of-range/alt contigs without seqinfo<- to avoid method issues
  si <- tryCatch(BSgenome::seqinfo(bsgenome), error = function(e) NULL)
  if (!is.null(si)) {
    sl <- as.numeric(GenomeInfoDb::seqlengths(si))
    names(sl) <- names(GenomeInfoDb::seqlengths(si))
    seqs_now <- as.character(GenomicRanges::seqnames(gr))
    std <- paste0("chr", c(1:22, "X", "Y", "M"))
    keep <- seqs_now %in% std & seqs_now %in% names(sl)
    if (!all(keep)) gr <- gr[keep]
    if (length(gr)) {
      seqs_now <- as.character(GenomicRanges::seqnames(gr))
      lens <- sl[seqs_now]
      bad_start <- GenomicRanges::start(gr) > lens
      if (any(bad_start)) gr <- gr[!bad_start]
      if (length(gr)) {
        seqs_now <- as.character(GenomicRanges::seqnames(gr))
        lens <- sl[seqs_now]
        end_vals <- GenomicRanges::end(gr)
        end_vals[end_vals > lens] <- lens[end_vals > lens]
        GenomicRanges::end(gr) <- end_vals
      }
    }
  }

  .vmsg(verbose, "Annotating variants in R (basic gene + coding effect)...")
  old_opt <- options(AnnotationDbi.warn.select = FALSE, AnnotationDbi.warn.mapIds = FALSE)
  on.exit(options(old_opt), add = TRUE)
  .suppress_select_msgs <- function(expr) {
    withCallingHandlers(
      expr,
      warning = function(w) {
        if (grepl("select\\(\\) returned", conditionMessage(w))) invokeRestart("muffleWarning")
      },
      message = function(m) {
        if (grepl("select\\(\\) returned", conditionMessage(m))) invokeRestart("muffleMessage")
      }
    )
  }

  vr <- VariantAnnotation::VRanges(
    seqnames = GenomicRanges::seqnames(gr),
    ranges = GenomicRanges::ranges(gr),
    ref = Biostrings::DNAStringSet(as.character(S4Vectors::mcols(gr)$ref)),
    alt = Biostrings::DNAStringSet(as.character(S4Vectors::mcols(gr)$alt))
  )

  loc <- .suppress_select_msgs(VariantAnnotation::locateVariants(vr, txdb, VariantAnnotation::AllVariants()))
  if (length(loc)) {
    loc_df <- as.data.frame(loc)
    loc_df <- loc_df[!duplicated(loc_df$QUERYID), ]
    gene_ids <- as.character(loc_df$GENEID)
    sym_map <- .suppress_select_msgs(AnnotationDbi::mapIds(
      orgdb,
      keys = unique(gene_ids),
      keytype = "ENTREZID",
      column = "SYMBOL",
      multiVals = "first"
    ))
    gene_name <- sym_map[gene_ids]
    loc_df$gene_name <- gene_name
  } else {
    loc_df <- data.frame(QUERYID = integer(0))
  }

  pc <- .suppress_select_msgs(VariantAnnotation::predictCoding(vr, txdb, seqSource = bsgenome))
  pc_df <- if (length(pc)) as.data.frame(pc) else data.frame(QUERYID = integer(0))
  if (nrow(pc_df)) {
    pc_df <- pc_df[!duplicated(pc_df$QUERYID), ]
    pc_df$aa_change <- paste0("p.", pc_df$REFAA, pc_df$PROTEINLOC, pc_df$VARAA)
    pc_df$aa_short <- paste0(pc_df$REFAA, pc_df$PROTEINLOC, pc_df$VARAA)
  }

  n <- nrow(rd)
  gene_id <- rep(NA_character_, n)
  gene_name <- rep(NA_character_, n)
  region <- rep(NA_character_, n)
  aa_change <- rep(NA_character_, n)
  aa_short <- rep(NA_character_, n)

  if (nrow(loc_df)) {
    idx <- idx_keep[loc_df$QUERYID]
    gene_id[idx] <- as.character(loc_df$GENEID)
    gene_name[idx] <- as.character(loc_df$gene_name)
    region[idx] <- as.character(loc_df$LOCATION)
  }
  if (nrow(pc_df)) {
    idx <- idx_keep[pc_df$QUERYID]
    aa_change[idx] <- as.character(pc_df$aa_change)
    aa_short[idx] <- as.character(pc_df$aa_short)
  }

  is_exonic <- region == "coding"
  mutation_label <- ifelse(!is.na(gene_name) & !is.na(aa_short),
                           paste0(gene_name, " ", aa_short),
                           gene_name)

  n_total <- nrow(rd)
  n_valid <- length(idx_keep)
  n_gene <- sum(!is.na(gene_name) & nzchar(gene_name))
  n_aa <- sum(!is.na(aa_change) & nzchar(aa_change))
  n_any <- sum((!is.na(gene_name) & nzchar(gene_name)) |
                 (!is.na(region) & nzchar(region)) |
                 (!is.na(aa_change) & nzchar(aa_change)) |
                 (!is.na(aa_short) & nzchar(aa_short)))
  .vmsg(verbose, sprintf(
    "Variant annotation summary: %d/%d annotated (valid coords: %d). Genes: %d; AA changes: %d.",
    n_any, n_total, n_valid, n_gene, n_aa
  ))

  target_cols <- c("gene_id", "gene_name", "region", "aa_change", "aa_short", "is_exonic", "mutation_label")
  if (!overwrite && any(target_cols %in% colnames(rd))) {
    stop("Annotation columns already present. Use overwrite=TRUE to replace.", call. = FALSE)
  }

  rd$gene_id <- gene_id
  rd$gene_name <- gene_name
  rd$region <- region
  rd$aa_change <- aa_change
  rd$aa_short <- aa_short
  rd$is_exonic <- is_exonic
  rd$mutation_label <- mutation_label

  SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(rd)
  sce@metadata$variant_annotation <- "basic_r"
  sce@metadata$variant_annotation_genome <- genome_build

  sce
  }, warning = handler_warn, message = handler_msg))
  out
}
