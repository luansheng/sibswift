# Compute reference-sibling IBS similarity

For each test individual and each candidate family, compute a mean
identity-by-state (IBS) similarity with the family's reference siblings.
The similarity for one test/reference pair is
`1 - mean(abs(dosage difference)) / 2` over markers observed in both
individuals, so it lies in `[0, 1]`. For each family, the `top_r`
best-matching reference siblings are averaged with their weights. This
is an IBS similarity, not a kinship coefficient and not a probability of
relationship.

## Usage

``` r
ref_sib_ibs(
  genotype,
  ref_sibs,
  test_ids,
  method = "ibs",
  top_r = 3L,
  backend = c("cpp", "R")
)
```

## Arguments

- genotype:

  Numeric matrix (individuals x SNPs).

- ref_sibs:

  An `sibswift_ref_sibs` object (from
  [`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md)).

- test_ids:

  Character vector of test individual IDs. IDs must be non-missing and
  unique.

- method:

  Similarity method. Currently only `"ibs"` is supported.

- top_r:

  Number of best-matching reference siblings to aggregate per family.
  Defaults to 3 and is automatically capped at the number of available
  reference siblings.

- backend:

  Computation backend. `"cpp"` (the default) requires the compiled
  kernel and stops with a toolchain-oriented error when the required
  symbol is not loaded, the package was compiled with relaxed
  floating-point settings (for example `-ffast-math`), or the native
  build is otherwise unavailable. `"R"` selects the pure-R numerical
  reference.

## Value

A numeric matrix (n_test x n_families) of IBS similarities in `[0, 1]`.
Rows are named by `test_ids`; columns by family ID.

## See also

Other scoring:
[`mendelian_conflict()`](https://luansheng.github.io/sibswift/reference/mendelian_conflict.md),
[`parentage_log_likelihood()`](https://luansheng.github.io/sibswift/reference/parentage_log_likelihood.md)

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 40, n_offspring_per_family = 4,
  n_ref_sibs_per_family = 2, seed = 42
)
#> ℹ Simulating data: 2 families, 40 SNPs
#> ✔ Simulated 21 individuals x 40 markers
tmp <- tempfile(fileext = ".csv")
write.csv(sim$ref_sibs, tmp, row.names = FALSE)
ref_sibs <- read_ref_sibs(tmp, sim$genotype)
#> ℹ Reading reference-sibling file: /tmp/RtmpsMbroH/file1ccb4a84b4fd.csv
#> ✔ Read 4 reference siblings from 2 families
test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
ibs <- ref_sib_ibs(sim$genotype, ref_sibs, test_ids[1:2], backend = "R")
dim(ibs)
#> [1] 2 2
ibs
#>                FAM001    FAM002
#> FAM001_OFF1 0.8076923 0.6687500
#> FAM001_OFF2 0.8445946 0.6776316
unlink(tmp)
```
