# Classify assignment evidence mode for candidate families

Classify each candidate family into the strongest assignment mode
supported by the available parents and reference siblings.

## Usage

``` r
classify_assignment_mode(genotype = NULL, parents = NULL, ref_sibs = NULL)
```

## Arguments

- genotype:

  Optional numeric genotype matrix with individuals in rows and markers
  in columns.

- parents:

  Optional parent table or parent list. A data frame must contain
  `family_id` and may contain `sire_id` and `dam_id`; single-parent
  families can use `NA` or empty IDs for the missing parent.

- ref_sibs:

  Optional `sibswift_ref_sibs` object or compatible data frame with
  `individual_id` and `family_id`. Reference siblings require a weight
  above `.Machine$double.eps` and, when genotypes are available, at
  least one observed marker to count as effective evidence.

## Value

A data frame with one row per family and columns describing known parent
availability, the effective reference-sibling count `n_ref_sibs`, and
selected `mode`.

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md),
[`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md),
[`print.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md),
[`print.sibswift_reference_check()`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md),
[`print.sibswift_result()`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md),
[`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md),
[`summary.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md),
[`summary.sibswift_result()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 2, n_snps = 50)
#> ℹ Simulating data: 2 families, 50 SNPs
#> ✔ Simulated 33 individuals x 50 markers
mode <- classify_assignment_mode(sim$genotype, sim$parents, sim$ref_sibs)
mode$mode
#> [1] "trio_ref_sib" "trio_ref_sib"
```
