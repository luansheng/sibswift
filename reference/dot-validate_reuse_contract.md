# Verify that a supplied frozen ref_check matches the materials of this call

Called only when
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
receives both `reference_check` and `candidate_parents`. Every item in
the reference check's versioned source record is compared with the
materials supplied here before any scoring: marker axis, frozen
reference genotypes, registered parents, reference siblings, the full
candidate roster, background/frequency, error rate and ref_check
conditions, plus the integrity of the frozen conclusions. A mismatch
aborts and names the field, individual and marker. Nothing is
re-checked, dropped, or replaced by a different frequency.

## Usage

``` r
.validate_reuse_contract(
  reference_check,
  genotype,
  parents,
  ref_sibs,
  candidate_parents,
  population_af,
  error_rate,
  error_rate_supplied,
  ref_sib_contamination,
  contamination_supplied
)
```

## Arguments

- reference_check:

  A furnished `sibswift_reference_check` object.

- genotype:

  The genotype matrix supplied to
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- parents:

  The registered parents supplied to
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- ref_sibs:

  The reference siblings supplied to
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- candidate_parents:

  The candidate catalog supplied to
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- population_af:

  The caller's `population_af`, or `NULL`.

- error_rate:

  The caller's `error_rate`.

- error_rate_supplied:

  Whether `error_rate` was supplied explicitly.

- ref_sib_contamination:

  The caller's `ref_sib_contamination`.

- contamination_supplied:

  Whether it was supplied explicitly.

## Value

The input ref_check, invisibly.
