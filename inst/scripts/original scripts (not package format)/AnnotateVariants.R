######################################################################
# AnnotateVariants.R
# Purpose: Add ANNOVAR multianno annotations to an existing SCE *without*
#          dropping any variants (lossless merge).
#

######################################################################

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

## ---------------------------
## Helpers
## ---------------------------

# Convert SCE variant_id like "chr1:881476:G/A" (or "1:881476:G/A") to a key
# matching ANNOVAR coordinates: Chr, Start, End, Ref, Alt
parse_sce_variant_id <- function(variant_id_vec) {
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

# Clean annovar cells: "." and "" -> NA (applied only to character columns)
clean_annovar_table <- function(df) {
  df |>
    dplyr::mutate(dplyr::across(dplyr::where(is.character), ~ dplyr::na_if(.x, "."))) |>
    dplyr::mutate(dplyr::across(dplyr::where(is.character), ~ dplyr::na_if(.x, "")))
}

# Optional: alpha missense classification
alpha_class <- function(x) {
  # x numeric vector
  out <- rep(NA_character_, length(x))
  out[!is.na(x) & x < 0.34] <- "likely_benign"
  out[!is.na(x) & x > 0.564] <- "likely_pathogenic"
  out[!is.na(x) & x >= 0.34 & x <= 0.564] <- "ambiguous"
  out
}

## ---------------------------
## Main function
## ---------------------------

add_annovar_annotations <- function(
    sce,
    annovar_input_path,
    annovar_multianno_path,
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
    store_raw_in_metadata = FALSE
) {
  stopifnot(inherits(sce, "SingleCellExperiment"))

  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  if (!(sce_variant_id_col %in% colnames(rd))) {
    stop(sprintf("rowData(sce)$%s not found.", sce_variant_id_col))
  }

  message("Reading ANNOVAR input: ", annovar_input_path)
  ann_in <- data.table::fread(annovar_input_path, data.table = FALSE)
  # Expect: Chr Start End Ref Alt ID (common pattern)
  # If unnamed, force names:
  if (ncol(ann_in) >= 6 && !all(c("Chr","Start","End","Ref","Alt","ID") %in% colnames(ann_in))) {
    colnames(ann_in)[1:6] <- c("Chr","Start","End","Ref","Alt","ID")
  }

  message("Reading ANNOVAR multianno: ", annovar_multianno_path)
  ann_out <- data.table::fread(
    annovar_multianno_path,
    sep = "\t",
    fill = TRUE,
    data.table = FALSE
  )

  # Make column names syntactically valid + unique
  colnames(ann_out) <- make.names(colnames(ann_out), unique = TRUE)

  # Clean "." / "" to NA on character columns
  ann_out <- clean_annovar_table(ann_out)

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
        annovar_key = paste(Chr, Start, End, Ref, Alt, sep = "_")
      ) |>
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
  message("Joining annotations onto SCE (lossless left-join)...")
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

  # Append onto existing rowData, don’t overwrite existing fields unless name collision
  # If collisions exist, suffix new columns with "_annovar"
  existing_names <- colnames(rd)
  new_names <- setdiff(colnames(ann_for_rd), "sce_variant_id")

  collisions <- intersect(existing_names, new_names)
  if (length(collisions) > 0) {
    message("Name collisions detected in rowData: ", paste(collisions, collapse = ", "))
    message("Suffixing incoming ANNOVAR columns with '_annovar'.")
    for (nm in collisions) {
      ann_for_rd[[paste0(nm, "_annovar")]] <- ann_for_rd[[nm]]
      ann_for_rd[[nm]] <- NULL
    }
    new_names <- setdiff(colnames(ann_for_rd), "sce_variant_id")
  }

  # Bind by row (safe because we matched order above)
  rd_out <- dplyr::bind_cols(rd, ann_for_rd |> dplyr::select(-sce_variant_id))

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

  message("Done. rowData(sce) now contains original fields + ANNOVAR annotations.")
  return(sce)
}

## ---------------------------
## Example usage
## ---------------------------
# load("/path/to/SCE_Cohort2.Rda")  # loads object named `sce` (adjust if different)
#
# sce <- add_annovar_annotations(
#   sce = sce,
#   annovar_input_path    = "/path/to/Annovar_input.txt",
#   annovar_multianno_path= "/path/to/Annovar_Analysis_Output.hg38_multianno.txt",
#   sce_variant_id_col = "variant_id",
#   store_raw_in_metadata = FALSE
# )
#
# save(sce, file = "SCE_Cohort2_Annotated.Rda")
