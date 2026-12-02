# Validate candidate parents object contract

Check that a candidate parents catalog has required columns, stable IDs,
legal roles, and an aligned genotype matrix in
`attr(candidates, "geno")`.

## Usage

``` r
.validate_candidate_parents(candidates, n_markers = NULL, marker_ids = NULL)
```

## Arguments

- candidates:

  An `sibswift_candidate_parents` object.

- n_markers:

  Optional expected marker count for the genotype attribute.

- marker_ids:

  Optional expected marker IDs, in order. When supplied, the genotype
  attribute's columns must match exactly; equal values on a reordered or
  renamed axis are not the same source.

## Value

The input object, invisibly.
