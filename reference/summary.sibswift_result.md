# Summary method for sibswift_result

Summary method for sibswift_result

## Usage

``` r
# S3 method for class 'sibswift_result'
summary(object, ...)

# S3 method for class 'sibswift_assignment_summary'
print(x, ...)
```

## Arguments

- object:

  An `sibswift_result` object.

- ...:

  Additional arguments (ignored).

- x:

  A `sibswift_assignment_summary` object.

## Value

A `sibswift_assignment_summary` object. The method itself does not write
to the console; use `print.sibswift_assignment_summary()` for display.

## Details

`n_rejected` counts test individuals with status `REJECT`. It includes
UNKNOWN controls and individuals whose evidence did not meet the
assignment criteria; it is not an error rate, an exclusion count or
proof of unrelatedness. `n_scored_families` counts candidate family
columns in `score_matrix`, including registered families, `VIRTUAL:`
candidate crosses and `LATENT:` nodes; it is not a registered-family
count. The print method shows compact `n`, missing/non-finite, quantile
and range lines for the numeric evidence fields instead of printing raw
summary lists.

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
[`summary.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md)
