# Validate reference-sibling object contract

Check that a reference-sibling object has required columns, stable IDs,
and an aligned genotype matrix in `attr(ref_sibs, "geno")`.

## Usage

``` r
.validate_ref_sibs_object(ref_sibs, family_ids = NULL)
```

## Arguments

- ref_sibs:

  An `sibswift_ref_sibs` object.

- family_ids:

  Optional candidate family IDs used to validate reference-sibling
  family membership.

## Value

The input reference-sibling object, invisibly.
