# Validate candidate genotype marker column names

Marker column names must be present, unique, non-missing and non-empty:
a missing name forces positional alignment (silently wrong when the
column order differs), while a duplicated or empty name makes the
by-name alignment in `.align_optional_genotype()` silently pick the
first match. The criterion matches
[`.validate_genotype_matrix()`](https://luansheng.github.io/sibswift/reference/dot-validate_genotype_matrix.md).

## Usage

``` r
.validate_marker_column_names(marker_names)
```

## Arguments

- marker_names:

  Character vector of column names, or `NULL`.

## Value

The input, invisibly.
