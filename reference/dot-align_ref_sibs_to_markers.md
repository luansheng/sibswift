# Align reference-sibling genotype matrix to genotype markers

Reorder the reference-sibling genotype submatrix to the supplied marker
order after checking that all required reference-sibling IDs and marker
IDs are present.

## Usage

``` r
.align_ref_sibs_to_markers(ref_sibs, marker_ids)
```

## Arguments

- ref_sibs:

  An `sibswift_ref_sibs` object.

- marker_ids:

  Character vector of marker IDs defining the target order.

## Value

A reference-sibling object aligned to `marker_ids`.
