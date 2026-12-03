# Flag tumour-only candidates that recur across unrelated patients

The strongest germline/artifact filter available when gnomAD is not
annotated, and it costs nothing: a somatic variant is private to one
patient. The same chromosome-position-allele turning up in several
unrelated patients is a common polymorphism or a systematic panel
artifact, whatever COSMIC says about the site.

Run this on the pooled \`calls\` tables from
\`call_variants_tumor_only()\` across a cohort. It found, on four
samples, RB1 \`chr13:48459808:T/C\` sitting at 94-97% of cells with
median VAF ~49 in three unrelated patients – a textbook germline
heterozygote that \`hotspot_truncal\` had promoted in every one of them
because the site is COSMIC-listed.

## Usage

``` r
flag_recurrent_candidates(
  calls,
  min_samples = 3L,
  germline_frac = 0.8,
  verbose = TRUE
)
```

## Arguments

- calls:

  data.frame; pooled \`calls\` from \`call_variants_tumor_only()\`, or
  the \`tumor_only_calls.csv\` written by the cohort runner.

- min_samples:

  integer(1); number of distinct samples that makes a variant recurrent.

- germline_frac:

  numeric(1); carrier fraction at or above which a recurrent variant is
  called germline-like rather than artifact-like.

- verbose:

  logical(1); print the recurrent variants.

## Value

\`calls\` with \`n_samples_seen\`, \`recurrent_germline_like\` and
\`recurrent_artifact_like\` columns added.

## Details

Two flags, because they mean different things:

- \`recurrent_germline_like\`:

  Seen in \`min_samples\`+ patients at a carrier fraction at or above
  \`germline_frac\`. Almost certainly a germline polymorphism.

- \`recurrent_artifact_like\`:

  Seen in \`min_samples\`+ patients at a low carrier fraction. Almost
  certainly a recurrent technical artifact.

Neither is removed. In a cohort enriched for one disease a genuine
recurrent hotspot (NRAS Q61, KRAS G12) can legitimately appear in
several patients – but it will differ in carrier fraction between them,
whereas a germline SNP sits near 50% VAF in nearly every cell of every
carrier. Inspect before discarding.

## Examples

``` r
if (FALSE) { # \dontrun{
calls <- read.csv("CellSync_results2.0/tumor_only_calls.csv")
calls <- flag_recurrent_candidates(calls)
subset(calls, !recurrent_germline_like & !recurrent_artifact_like)
} # }
```
