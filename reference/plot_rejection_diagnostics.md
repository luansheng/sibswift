# Plot non-assignment diagnostics

Visualize the relationship between log Bayes factor, family gap, and
conflict rate, with non-assignment threshold lines. The conflict axis is
a Mendelian conflict proportion, not a genotyping error rate.

## Usage

``` r
plot_rejection_diagnostics(result)
```

## Arguments

- result:

  An `sibswift_result` object.

## Value

A ggplot2 object (if ggplot2 is available); otherwise a base R plot is
drawn and `NULL` is returned invisibly.

## Details

The vertical axis uses the `family_gap_log_score` column of the
assignment table, which is the top-1 minus top-2 score gap (a log
Bayes-factor gap, or a decision-score gap when a family prior was
supplied). It is a separation score, not a probability or a confidence
level.

## See also

Other visualization:
[`plot_score_distribution()`](https://luansheng.github.io/sibswift/reference/plot_score_distribution.md),
[`plot_topk()`](https://luansheng.github.io/sibswift/reference/plot_topk.md)

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 80, n_offspring_per_family = 3,
  n_ref_sibs_per_family = 2, n_unknown = 1, seed = 33
)
#> ℹ Simulating data: 2 families, 80 SNPs
#> ✔ Simulated 15 individuals x 80 markers
test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
fit <- assign_families(
  sim$genotype, sim$parents, sim$ref_sibs, test_ids = test_ids,
  error_rate = 0, backend = "R", n_cores = 1L
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 6 assigned, 1 not assigned (REJECT)
plot_rejection_diagnostics(fit)
#> Warning: Use of `plot_data$log_bf` is discouraged.
#> ℹ Use `log_bf` instead.
#> Warning: Use of `plot_data$family_gap_log_score` is discouraged.
#> ℹ Use `family_gap_log_score` instead.
#> Warning: Use of `plot_data$status` is discouraged.
#> ℹ Use `status` instead.
#> Warning: Use of `plot_data$conflict` is discouraged.
#> ℹ Use `conflict` instead.
```
