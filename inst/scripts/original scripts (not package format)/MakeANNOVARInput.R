######################################################################
# MakeANNOVARInput.R
#
# Purpose:
#   - SCE variant coordinates are hg19
#   - Standardize to hg38 in-place:
#       rowData(sce)$CHROM/POS/REF/ALT/variant_id become hg38
#       rowData(sce)$variant_id_hg19 stores original hg19 ID (provenance)
#   - Write ANNOVAR hg38 input file (Chr Start End Ref Alt ID)
#
#   - we keep variants but set hg38 coords to NA and flag liftover_status so nothing is silently lost.
######################################################################

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(GenomicRanges)
  library(IRanges)
  library(rtracklayer)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(GenomeInfoDb)
  library(stringr)
  library(dplyr)
  library(tibble)
})

# ---- helpers ----

parse_variant_id <- function(variant_id_vec) {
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

to_annovar_fields <- function(chr, pos, ref, alt) {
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

standardize_sce_variants_to_hg38 <- function(
    sce,
    chain_path,
    keep_failed = TRUE
) {
  stopifnot(inherits(sce, "SingleCellExperiment"))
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

  chain <- rtracklayer::import.chain(chain_path)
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

    chr38 <- as.character(GenomeInfoDb::seqnames(lifted_gr))
    start38 <- IRanges::start(lifted_gr)
    end38 <- IRanges::end(lifted_gr)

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

  # finalize
  SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(rd)

  # enforce rownames = variant_id (hg38) where available, else keep hg19 rowname
  rn <- rownames(sce)
  new_rn <- rd$variant_id
  # keep existing rownames for failed ones
  new_rn[is.na(new_rn)] <- rn[is.na(new_rn)]
  rownames(sce) <- new_rn

  sce@metadata$genome_build <- "hg38"
  sce@metadata$genome_build_source <- "hg19_liftover_to_hg38"

  if (!keep_failed) {
    keep <- rd$liftover_status == "ok"
    sce <- sce[keep, ]
  }

  sce
}

write_annovar_input_from_sce_hg38 <- function(
    sce,
    out_path = "Annovar_input.txt"
) {
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  req <- c("CHROM","POS","REF","ALT","variant_id","liftover_status")
  miss <- setdiff(req, colnames(rd))
  if (length(miss) > 0) stop("Missing required rowData columns: ", paste(miss, collapse=", "))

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

  write.table(ann, file = out_path, quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
  out_path
}

# ---- example usage ----
 sce <- standardize_sce_variants_to_hg38(
   sce = sce,
   chain_path = file.path("path", "to", "hg19ToHg38.over.chain")
 )


ann_in_path <- write_annovar_input_from_sce_hg38(sce, "Annovar_input_0017.txt")
