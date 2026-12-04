# Compute error-aware parentage log-likelihoods

Compute per-individual log-likelihoods under each candidate family using
available parental genotypes. Families with both parents use trio
likelihood; families with one parent use duo likelihood by marginalising
the missing parent through population allele frequencies.

## Usage

``` r
parentage_log_likelihood(
  genotype,
  parents,
  test_ids = NULL,
  error_rate = 0.01,
  population_af = NULL,
  backend = c("cpp", "R")
)
```

## Arguments

- genotype:

  Numeric matrix with dosage encoding `0/1/2/NA`.

- parents:

  Parent table or parent list. Single-parent families are supported when
  one parent ID or genotype is missing.

- test_ids:

  Character vector of individuals to score. If `NULL`, all non-parent
  individuals in `genotype` are used.

- error_rate:

  Scalar or marker-length vector of genotyping error rates. Defaults to
  `0.01` when omitted; an explicit value is used unchanged.

- population_af:

  Optional named numeric vector of dosage-allele frequencies (the allele
  counted by dosage `2`), one value per marker in `[0, 1]`. Named values
  are aligned by marker ID; unnamed values follow marker column order.
  This is not the `reference_allele` or folded minor-allele frequency.
  An unnamed scalar is broadcast to every marker; a named scalar is not
  broadcast and must name every marker or the call errors. If `NULL`,
  frequencies are estimated from genotype records **not** listed in
  `test_ids`; if no such reference record exists, the call stops and
  requires `population_af`. Supplying `population_af` is preferred when
  the reference sample is small or related. After QC, subset by retained
  marker names.

- backend:

  Computation backend. `"cpp"` (the default) requires the compiled
  kernel and stops with a toolchain-oriented error when the required
  symbol is not loaded, the package was compiled with relaxed
  floating-point settings (for example `-ffast-math`), or the native
  build is otherwise unavailable. `"R"` selects the pure-R numerical
  reference.

## Value

A numeric matrix of log-likelihoods. Attributes `effective_marker_count`
and `parent_mode` store the number of markers used and the family-level
mode.

## See also

Other scoring:
[`mendelian_conflict()`](https://luansheng.github.io/sibswift/reference/mendelian_conflict.md),
[`ref_sib_ibs()`](https://luansheng.github.io/sibswift/reference/ref_sib_ibs.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 2, n_snps = 50, error_rate = 0)
#> ℹ Simulating data: 2 families, 50 SNPs
#> ✔ Simulated 33 individuals x 50 markers
ll <- parentage_log_likelihood(sim$genotype, sim$parents)
dim(ll)
#> [1] 29  2
```
