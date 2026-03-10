args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript run_pipeline.R <h5_dir_or_file> <out_dir>")
}

h5_input <- args[[1]]
out_dir <- args[[2]]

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

res <- run_mm_pipeline(
  h5_dir = h5_input,
  out_dir = out_dir,
  run_annovar = FALSE,
  run_clones = FALSE
)

saveRDS(res$sce, file = file.path(out_dir, "sce_final.rds"))
cat("Pipeline complete. Output written to:", out_dir, "\n")
