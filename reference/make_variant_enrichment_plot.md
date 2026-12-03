# Make a variant enrichment plot

Plot tumor vs reference mutation proportions with optional labels. If
\`plot.df\` includes \`SomaticCall\`/\`LOHCall\` (from
\`classify_variants_and_collect()\`), those flags drive highlighting and
labels.

## Usage

``` r
make_variant_enrichment_plot(
  plot.df,
  somatic_ratio_threshold = 3,
  label_somatic = TRUE,
  label_loh = TRUE,
  facet_ncol = 6,
  label_cols = c("mutation_label", "gene_name", "Gene.refGene", "ID.hg38"),
  label_prefer_gene_aachange = TRUE,
  outline_somatic = TRUE,
  label_max_overlaps = Inf,
  loh_panel = NULL,
  panel_config_path = NULL,
  germline_barrier = NULL,
  verbose = TRUE
)
```

## Arguments

- plot.df:

  data.frame; output from \`classify_variants_and_collect()\`.

- somatic_ratio_threshold:

  numeric(1); tumor/reference proportion threshold.

- label_somatic:

  logical(1); label somatic variants.

- label_loh:

  logical(1); label LOH variants.

- facet_ncol:

  integer(1); number of facet columns.

- label_cols:

  character vector; fallback label columns to use.

- label_prefer_gene_aachange:

  logical(1); prefer gene+AAChange labels.

- outline_somatic:

  logical(1); outline somatic points.

- label_max_overlaps:

  integer(1) or Inf; ggrepel max overlaps.

- loh_panel:

  character vector or NULL; ignored (kept for backwards compatibility).

- panel_config_path:

  character(1) or NULL; ignored (no external panels used).

- germline_barrier:

  numeric(1) or NULL; half-width of the germline band around the Y = X
  line. If NULL, uses \`plot.df\$germline_barrier\` when available,
  otherwise defaults to 0.05.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`plot\` (ggplot object) and \`data\` (augmented data.frame).

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE) &&
    requireNamespace("ggrepel", quietly = TRUE) &&
    requireNamespace("scales", quietly = TRUE)) {
  df <- data.frame(
    malignant_proportion = c(0.5, 0.1),
    non_malignant_proportion = c(0.01, 0.05),
    LFC = c(2, -1),
    Sample = c("S1", "S1"),
    Gene.refGene = c("TP53", "RB1"),
    row.names = c("v1", "v2")
  )
  make_variant_enrichment_plot(df)
}
#> Generating variant enrichment plot...
#> Variant enrichment plot complete.
#> $plot

#> 
#> $data
#>    malignant_proportion non_malignant_proportion LFC Sample Gene.refGene
#> v1                  0.5                     0.01   2     S1         TP53
#> v2                  0.1                     0.05  -1     S1          RB1
#>    neglog10p pct_tumor pct_ref SomaticFlag Label LOHFlag VUSFlag
#> v1         0        50       1        TRUE  TP53   FALSE   FALSE
#> v2         0        10       5       FALSE   RB1   FALSE   FALSE
#> 
```
