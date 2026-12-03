# Read genotype dosage matrix

Read a genotype matrix in dosage format (0/1/2, NA for missing). Rows
are individuals, columns are SNP markers.

## Usage

``` r
read_genotype(file, sep = ",", header = TRUE, strict = FALSE)
```

## Arguments

- file:

  Path to a CSV/TSV file. First column is individual ID, remaining
  columns are SNP dosage values (0, 1, 2, or NA).

- sep:

  Field separator (default: comma).

- header:

  Logical; does the file contain a header row? Default TRUE.

- strict:

  Scalar logical. If `TRUE`, reject invalid original genotype strings
  and malformed input. If `FALSE` (default), warn and replace invalid
  values with missing values, retaining legacy numeric-text acceptance.

## Value

An integer dosage matrix with rownames = individual IDs and colnames =
marker names. Values are `0L`, `1L`, `2L`, or `NA_integer_`.

## Details

Both modes accept uppercase `NA` and empty or whitespace-only genotype
fields as missing. Surrounding genotype whitespace is allowed. The
default mode also accepts numeric text such as `1.0` or `1e0`;
nonmissing text such as `AA`, logical `TRUE`/`FALSE`, fractional
dosages, and out-of-range values produce a bounded warning that
identifies original values and their individual/marker positions.
Logical values are never recoded as 1/0 dosage; the default mode stores
them as missing after the warning, and strict mode rejects them.

Strict mode accepts only the literal dosage strings `0`, `1`, and `2`,
plus the missing forms above. It supports ordinary uncompressed CSV/TSV
files with `sep = ","` or `sep = "\t"`, quoted fields, CRLF, and no
final newline. An initial UTF-8 byte-order mark is recognized as
encoding metadata. The first column's header can have any label.

Sample and marker identifiers are preserved as text in both modes. The
default reader does not trim surrounding whitespace from identifiers and
does not generate `V2`, `V3`, ... names for blank header fields. Blank
identifiers, a literal header/ID `NA`, and duplicate identifiers are
errors in both modes. With `header = FALSE`, marker names retain the
generated `V2`, `V3`, ... convention. Both modes remove outer quote
pairs from header fields. The default reader preserves doubled quote
escapes, while strict mode decodes them. Reconstruction preserves matrix
IDs as supplied without decoding them again. This does not harmonize
other table readers. An empty file and a header without any sample row
are errors in both modes. Malformed quoting, ragged records, embedded
NUL bytes and parser repair/truncation warnings are strict-mode errors.

Strict record checking uses the compiled byte validator when the build
provides it and an equivalent pure R validator otherwise. Set
`options(sibswift.strict_validator = "r")` to force the pure R route for
diagnosis, or `"compiled"` to require the compiled route. A native
validation error aborts the read; it is not retried in R.

All-missing rows or markers and single-sample files may be read;
downstream eligibility is a separate check. Strict reading cannot
recover original text already lost by an earlier import. Non-ASCII
identifiers are normalized to UTF-8; byte sequences that are not valid
UTF-8 are treated as Latin-1, so legacy files remain readable. Legacy
formats remain available with `strict = FALSE`.

## See also

Other data-io:
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md),
[`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md),
[`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md),
[`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)

## Examples

``` r
# Create a temporary genotype file
tmp <- tempfile(fileext = ".csv")
geno_data <- data.frame(
  id = c("IND1", "IND2"),
  SNP1 = c(0, 1),
  SNP2 = c(2, 1)
)
write.csv(geno_data, tmp, row.names = FALSE)
geno <- read_genotype(tmp)
#> ℹ Reading genotype file: /tmp/RtmpGI6ntJ/file1bf8683c03e1.csv
#> ✔ Read 2 individuals x 2 markers
unlink(tmp)
```
