# Compute known-vs-unknown likelihood-ratio diagnostics

Convert a family score matrix into top-candidate and
known-versus-unknown diagnostics. Higher input scores must indicate
better support.

## Usage

``` r
assignment_diagnostics(score_mat, background = 0)
```

## Arguments

- score_mat:

  Numeric matrix with individuals in rows and families in columns.

- background:

  Numeric unknown/background score. Supply either one value shared by
  all individuals or one value per row of `score_mat`. When `score_mat`
  already contains known-family log Bayes factors relative to the
  unknown model, use the default value zero.

## Value

Data frame with top-1/top-2 families, score gap, background score, and
known-vs-unknown log-likelihood ratio.

## Details

Top-k ranking follows `options(sibswift.score_backend = )`. `"cpp"` (the
default) requires the compiled top-k kernel; `"R"` selects the pure-R
ranking. A missing symbol or unsafe build stops instead of falling back
to R.

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md),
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
scores <- matrix(
  c(5.2, 2.1, 1.4, 3.3),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(c("T1", "T2"), c("FAM1", "FAM2"))
)
assignment_diagnostics(scores, background = 0)
#>   individual_id top1_family top1_score top2_family top2_score score_gap
#> 1            T1        FAM1        5.2        FAM2        2.1       3.1
#> 2            T2        FAM2        3.3        FAM1        1.4       1.9
#>   background_score known_vs_unknown_llr
#> 1                0                  5.2
#> 2                0                  3.3
```
