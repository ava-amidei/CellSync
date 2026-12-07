# Construct an ANNOVAR command

Build a \`table_annovar.pl\` command string from inputs.

## Usage

``` r
annovar_command(
  input,
  humandb,
  out_prefix,
  protocols,
  operations,
  buildver = "hg38",
  annovar_bin = "table_annovar.pl",
  other_args = "-remove -nastring . -csvout",
  verbose = TRUE
)
```

## Arguments

- input:

  character(1); path to ANNOVAR input file.

- humandb:

  character(1); path to ANNOVAR humandb directory.

- out_prefix:

  character(1); output prefix for ANNOVAR results.

- protocols:

  character vector; ANNOVAR protocol names.

- operations:

  character vector; ANNOVAR operation codes.

- buildver:

  character(1); genome build (default "hg38").

- annovar_bin:

  character(1); command or path to \`table_annovar.pl\`.

- other_args:

  character(1); additional arguments string.

- verbose:

  logical(1); whether to emit progress messages.

## Value

character(1) command string.

## Examples

``` r
in_file <- tempfile()
file.create(in_file)
#> [1] TRUE
db_dir <- tempfile()
dir.create(db_dir)
annovar_command(
  input = in_file,
  humandb = db_dir,
  out_prefix = tempfile(),
  protocols = "refGene",
  operations = "g"
)
#> Constructed ANNOVAR command.
#> [1] "table_annovar.pl '/tmp/RtmpwGRsEK/file1c823007f67a' '/tmp/RtmpwGRsEK/file1c8242d9151c' -buildver hg38 -out '/tmp/RtmpwGRsEK/file1c822c306f77' -protocol refGene -operation g -remove -nastring . -csvout"
```
