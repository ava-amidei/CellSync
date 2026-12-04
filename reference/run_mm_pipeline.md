# Run end-to-end MM analysis pipeline

Orchestrate import, QC, annotation, protein/VDJ processing, CNV, somatic
calls, and clone inference.

## Usage

``` r
run_mm_pipeline(
  sce = NULL,
  h5_dir = NULL,
  out_dir = NULL,
  run_qc = TRUE,
  run_basic_annotation = TRUE,
  run_annovar = FALSE,
  run_vdj = TRUE,
  run_protein = TRUE,
  run_cell_types = TRUE,
  run_cnv = TRUE,
  run_somatic = TRUE,
  run_clones = FALSE,
  chain_path = NULL,
  chain_url = NULL,
  genome_from = "hg19",
  genome_to = "hg38",
  annovar_db_path = NULL,
  annovar_protocols = NULL,
  annovar_operations = NULL,
  annovar_multianno_path = NULL,
  qc_args = list(),
  qc_plot_args = list(),
  annovar_args = list(),
  basic_annotation_args = list(),
  vdj_args = list(),
  protein_args = list(),
  cell_type_args = list(),
  gc_args = list(),
  cnv_args = list(),
  somatic_args = list(),
  clone_args = list(),
  run_cn_subclones = TRUE,
  cn_subclone_args = list(),
  verbose = TRUE,
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment or NULL; input object (if NULL, \`h5_dir\` is
  used).

- h5_dir:

  character(1) or NULL; directory or file path to Mission Bio H5.

- out_dir:

  character(1) or NULL; output directory for results.

- run_qc:

  logical(1); run QC metrics and plots.

- run_basic_annotation:

  logical(1); run in-R variant annotation.

- run_annovar:

  logical(1); run ANNOVAR-based annotation.

- run_vdj:

  logical(1); add VDJ-derived clonotypes.

- run_protein:

  logical(1); normalize Protein altExp.

- run_cell_types:

  logical(1); infer cell types.

- run_cnv:

  logical(1); run CNV processing.

- run_somatic:

  logical(1); run somatic classification.

- run_clones:

  logical(1); run clone inference.

- chain_path:

  character(1) or NULL; liftover chain file path.

- chain_url:

  character(1) or NULL; liftover chain file URL.

- genome_from:

  character(1); source build for liftover.

- genome_to:

  character(1); target build for liftover.

- annovar_db_path:

  character(1) or NULL; ANNOVAR humandb path.

- annovar_protocols:

  character vector or NULL; ANNOVAR protocols.

- annovar_operations:

  character vector or NULL; ANNOVAR operations.

- annovar_multianno_path:

  character(1) or NULL; precomputed multianno file.

- qc_args:

  list; arguments for \`qc_compute()\`.

- qc_plot_args:

  list; arguments for \`qc_plot()\`.

- annovar_args:

  list; arguments for \`add_annovar_annotations()\`.

- basic_annotation_args:

  list; arguments for \`annotate_variants_basic()\`.

- vdj_args:

  list; arguments for \`add_vdj_to_coldata()\`.

- protein_args:

  list; arguments for \`process_protein()\`.

- cell_type_args:

  list; arguments for \`infer_cell_types()\`.

- gc_args:

  list; arguments for \`add_gc_content_to_cnv()\`.

- cnv_args:

  list; arguments for \`calculate_SC_CN_PaperMethod_Centered()\`.

- somatic_args:

  list; arguments for \`classify_variants_and_collect()\`.

- clone_args:

  list; arguments for \`infer_clones()\`.

- run_cn_subclones:

  logical(1); when clones are inferred, also split SNV clones by
  subclonal copy-number losses/LOH with \`add_cn_subclones()\` (default
  TRUE).

- cn_subclone_args:

  list; arguments for \`add_cn_subclones()\`.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  prefixed arguments forwarded to sub-steps (e.g., \`qc\_\`,
  \`annovar\_\`).

## Value

list containing the updated \`sce\`, \`paths\`, and step-specific
outputs.

## Details

Writes outputs under \`out_dir\` and may modify \`sce\` by adding
assays, rowData/colData fields, and metadata from each step.

## Examples

``` r
# \donttest{
h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
res <- run_mm_pipeline(h5_dir = h5, out_dir = tempfile(),
                       run_basic_annotation = FALSE, run_cnv = FALSE,
                       verbose = FALSE)
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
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
#> Computing UMAP (n_neighbors=30, min_dist=0.25) ...
#> Saved protein UMAP panel: /tmp/RtmpxXv4ls/file1d2d3703fb07/protein/protein_umap_facets.png
#> Warning: No finite marker expression values found for Biology QC plot; skipping marker panel.
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
#> Warning: Sample TAP-0000: amplification artifact filter enabled but CNV overlap/copy-number data unavailable; skipping artifact demotion.
#> Warning: Removed 15 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).
table(res$sce$cell_classification)
#> 
#>     tumor reference ambiguous 
#>       130        70         0 
# }
```
