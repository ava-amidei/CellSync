args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript score_silhouette.R <path_to_umap_embeddings.rds> [output_dir]")
}

umap_path <- args[[1]]
output_dir <- if (length(args) >= 2) args[[2]] else dirname(umap_path)

# Load package API from source
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg) else NULL
script_dir <- if (!is.null(script_path)) dirname(normalizePath(script_path)) else getwd()
package_root <- normalizePath(file.path(script_dir, "..", ".."))

if (requireNamespace("devtools", quietly = TRUE)) {
  devtools::load_all(package_root)
} else {
  r_files <- list.files(file.path(package_root, "R"), pattern = "\\.R$", full.names = TRUE)
  for (f in r_files) source(f)
}

score_silhouette_from_rds(umap_path, output_dir = output_dir, write_plots = TRUE)
cat("Silhouette outputs written to:", output_dir, "\n")
