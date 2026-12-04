# Run protein processing for a cohort

Run \`process_protein()\` for each sample and save the updated SCE.

## Usage

``` r
cohort_process_protein(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_protein"),
  overwrite = FALSE,
  verbose = TRUE,
  protein_args = list(),
  ...
)
```

## Arguments

- qc_dir:

  character(1); directory with QC \`.rds\` files.

- out_dir:

  character(1); output directory for protein-processed \`.rds\` files.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- protein_args:

  list; extra arguments passed to \`process_protein()\`.

- ...:

  optional overrides forwarded to \`process_protein()\`. You can also
  prefix arguments with \`protein\_\` to avoid name collisions.

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.

## Examples

``` r
base <- tempfile("cellsync_")
qc_dir <- file.path(base, "02_qc")
dir.create(qc_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(qc_dir, "TAP-0000.qc.rds")))
res <- cohort_process_protein(qc_dir = qc_dir,
                              out_dir = file.path(base, "02_protein"),
                              verbose = FALSE)
#> Using raw protein counts assay: 'Protein'
#> Running DSB normalization...
#> [1] "Not running dsb step II (removal of cell to cell technical noise) Setting use.isotype.control and isotype.control.name.vec to FALSE and NULL"
#> [1] "correcting ambient protein background noise"
#> [1] "proteins below have low background log norm sd < 0.05 check raw and normalized distributions.  protein stats can be returned with return.stats = TRUE"
#>  [1] "CD117(c-kit)"      "CD138(Syndecan-1)" "CD19"             
#>  [4] "CD200(OX2)"        "CD22"              "CD269(BCMA)"      
#>  [7] "CD28"              "CD3"               "CD307e(FcRL5)"    
#> [10] "CD33"              "CD38"              "CD45"             
#> [13] "CD47"              "CD56(NCAM)"        "CD7"              
#> [16] "CD81(TAPA-1)"      "CD83"              "GPRC5D"           
#> [19] "HLA-DR"            "mmIgG"            
#> Protein altExp updated. Assays now: Protein, dsb
#> Computing UMAP (n_neighbors=30, min_dist=0.25) ...
#> Saved protein UMAP panel: /tmp/RtmpBiRUzh/cellsync_1c5a14f1b4dd/02_protein/protein_umap_TAP-0000.png
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
```
