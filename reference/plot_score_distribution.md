# Plot score distribution

Visualize the selected family's conditional known-family versus unknown
log Bayes factor (natural-log units) for assigned and not-assigned
(REJECT) individuals. The groups are assignment outcomes, not an error
rate.

## Usage

``` r
plot_score_distribution(result, type = "histogram")
```

## Arguments

- result:

  An `sibswift_result` object.

- type:

  One of `"histogram"` or `"density"`. Default: `"histogram"`.

## Value

A ggplot2 object (if ggplot2 is available), otherwise a base R plot is
produced and NULL is returned invisibly.

## See also

Other visualization:
[`plot_rejection_diagnostics()`](https://luansheng.github.io/sibswift/reference/plot_rejection_diagnostics.md),
[`plot_topk()`](https://luansheng.github.io/sibswift/reference/plot_topk.md)

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 80, n_offspring_per_family = 3,
  n_ref_sibs_per_family = 2, n_unknown = 1, seed = 31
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
plot_score_distribution(fit)
#> Warning: Use of `plot_data[[score_col]]` is discouraged.
#> ℹ Use `.data[[score_col]]` instead.
#> Warning: Use of `plot_data[[status_col]]` is discouraged.
#> ℹ Use `.data[[status_col]]` instead.
#> Warning: Removed 1 row containing non-finite outside the scale range (`stat_bin()`).
```
