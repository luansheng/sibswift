# Plot top-k candidates for an individual

Show the top-k candidate families and their scores for a specific test
individual, useful for diagnosing ambiguous or not-assigned (REJECT)
cases.

## Usage

``` r
plot_topk(result, individual_id)
```

## Arguments

- result:

  An `sibswift_result` object.

- individual_id:

  Character; the ID of the individual to plot.

## Value

A ggplot2 object (if ggplot2 is available); otherwise a base R plot is
drawn and `NULL` is returned invisibly.

## See also

Other visualization:
[`plot_rejection_diagnostics()`](https://luansheng.github.io/sibswift/reference/plot_rejection_diagnostics.md),
[`plot_score_distribution()`](https://luansheng.github.io/sibswift/reference/plot_score_distribution.md)

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 80, n_offspring_per_family = 3,
  n_ref_sibs_per_family = 2, n_unknown = 1, seed = 32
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
#> ✔ Assignment finished: 5 assigned, 2 not assigned (REJECT)
plot_topk(fit, test_ids[[1L]])
#> Warning: Use of `topk$score` is discouraged.
#> ℹ Use `score` instead.
#> Warning: Use of `topk$family_id` is discouraged.
#> ℹ Use `family_id` instead.
#> Warning: Use of `topk$conflict_label` is discouraged.
#> ℹ Use `conflict_label` instead.
#> Warning: Use of `topk$score` is discouraged.
#> ℹ Use `score` instead.
#> Warning: Use of `topk$family_id` is discouraged.
#> ℹ Use `family_id` instead.
```
