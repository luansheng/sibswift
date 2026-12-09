# Compute Mendelian conflict rate

For each test individual and each candidate family, calculate the
proportion of loci where the individual's genotype is incompatible with
the expected offspring genotypes given the parental cross.

## Usage

``` r
mendelian_conflict(genotype, parents, test_ids = NULL, backend = c("cpp", "R"))
```

## Arguments

- genotype:

  Numeric matrix (individuals x SNPs), dosage 0/1/2/NA.

- parents:

  An `sibswift_parents` object (from
  [`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md)
  or a named list of families with `sire_geno` and `dam_geno`).

- test_ids:

  Character vector of individual IDs to test. If NULL, all non-parent
  individuals in genotype are used. Supplied IDs must be non-missing and
  unique.

- backend:

  Computation backend. `"cpp"` (the default) requires the compiled
  kernel and stops with a toolchain-oriented error when the required
  symbol is not loaded, the package was compiled with relaxed
  floating-point settings (for example `-ffast-math`), or the native
  build is otherwise unavailable. `"R"` selects the pure-R numerical
  reference.

## Value

A numeric matrix of dimension (n_test x n_families) with Mendelian
conflict rates in `[0, 1]`. Attribute `effective_marker_count` records
the number of comparable trio markers.

## See also

Other scoring:
[`parentage_log_likelihood()`](https://luansheng.github.io/sibswift/reference/parentage_log_likelihood.md),
[`ref_sib_ibs()`](https://luansheng.github.io/sibswift/reference/ref_sib_ibs.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 3, n_snps = 100)
#> ℹ Simulating data: 3 families, 100 SNPs
#> ✔ Simulated 47 individuals x 100 markers
tmp <- tempfile(fileext = ".csv")
write.csv(sim$parents, tmp, row.names = FALSE)
parents <- read_parents(tmp, genotype_matrix = sim$genotype)
#> ℹ Reading parents file: /tmp/Rtmp6hwqWL/file1cdd1e365f8a.csv
#> ✔ Read 3 candidate families
cm <- mendelian_conflict(sim$genotype, parents)
unlink(tmp)
```
