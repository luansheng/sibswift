# Summary method for sibswift_parent_pair_discovery

Summary method for sibswift_parent_pair_discovery

## Usage

``` r
# S3 method for class 'sibswift_parent_pair_discovery'
summary(object, ...)

# S3 method for class 'sibswift_discovery_summary'
print(x, ...)
```

## Arguments

- object:

  A `sibswift_parent_pair_discovery` object.

- ...:

  Additional arguments (ignored).

- x:

  A `sibswift_discovery_summary` object.

## Value

A `sibswift_discovery_summary` object. The method itself does not write
to the console; use `print.sibswift_discovery_summary()` for display.

## Details

`n_candidate` counts clean test-individual candidates without a conflict
review flag, `n_flagged_candidate` counts `CANDIDATE` rows retained for
review, and `n_uncertain` counts those with `UNCERTAIN`. None of these
counts is an assignment, pedigree registration or independent
confirmation. `rejection_counts` covers only `UNCERTAIN` rows and is not
mutually exclusive: one individual can carry several semicolon-separated
reasons. The numeric summaries count non-finite values as missing, which
matters for an error-free likelihood model where a diagnostic gap can be
`-Inf`, `Inf` or `NA`.

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md),
[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md),
[`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md),
[`print.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md),
[`print.sibswift_reference_check()`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md),
[`print.sibswift_result()`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md),
[`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md),
[`summary.sibswift_result()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)
