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

## Reference checks

`reference_audit` is `NULL` without a reference check. Otherwise it
reports the reference-sibling convergence flag (`converged`), the number
of checked families (`n_checked`), the count with status `PASS`
(`n_passed`), the count with `assignment_ready` at the check (`n_ready`)
and the count present in the score matrix (`n_scored`). Only IDs in the
original check are counted. `n_passed_unscored` and
`n_scored_without_ready` describe discrepancies. The `families` table
retains the original check status, readiness and exclusion fields and
adds `scored`. A provisional family can enter scoring before formal
confirmation. If the check did not converge, inspect the reference
records before interpreting a batch with no scored families. The summary
never changes eligibility, scores or assignments.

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

## Examples

``` r
sim <- simulate_sibship_data(n_families = 3, n_snps = 100, seed = 1)
#> ℹ Simulating data: 3 families, 100 SNPs
#> ✔ Simulated 47 individuals x 100 markers
fit <- assign_families(sim$genotype, sim$parents, sim$ref_sibs)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 30 assigned, 5 not assigned (REJECT)
summary(fit)$reference_audit$n_ready
#> [1] 3
```
