# Simulate sibswift example data

Generate a small simulated dataset for testing and demonstration.

## Usage

``` r
simulate_sibship_data(
  n_families = 10,
  n_snps = 500,
  n_offspring_per_family = 10,
  n_ref_sibs_per_family = 2,
  n_unknown = 5,
  n_unknown_families = 1,
  n_shared_sire_families = 0,
  n_shared_dam_families = 0,
  n_duplicate_pairs = 0,
  ref_sib_mislabel_rate = 0,
  parent_error_rate = 0,
  ld_block_size = 1L,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)
```

## Arguments

- n_families:

  Number of candidate families (default: 10).

- n_snps:

  Number of SNP markers (default: 500).

- n_offspring_per_family:

  Number of offspring per family (default: 10).

- n_ref_sibs_per_family:

  Number of reference siblings per family (default: 2).

- n_unknown:

  Number of unknown-family test individuals (default: 5).

- n_unknown_families:

  Number of complete held-out families that generate the unknown test
  individuals (default: 1). This must not exceed `n_unknown` when
  unknown individuals are requested.

- n_shared_sire_families:

  Number of candidate families, after the first, that reuse the first
  family's sire.

- n_shared_dam_families:

  Number of candidate families, after the shared sire families, that
  reuse the first family's dam.

- n_duplicate_pairs:

  Number of candidate families, after the first, that reuse both parents
  of the first family and are therefore genetically non-identifiable by
  autosomal markers.

- ref_sib_mislabel_rate:

  Fraction of reference-sibling individuals whose recorded family label
  is changed after genotype generation.

- parent_error_rate:

  Fraction of candidate families whose recorded sire ID is cyclically
  swapped after genotype generation.

- ld_block_size:

  Number of adjacent SNP columns copied from each latent independent
  marker. Values greater than one create controlled perfect-LD blocks
  for evidence-inflation tests.

- missing_rate:

  Proportion of missing genotypes (default: 0.01).

- error_rate:

  Genotyping error rate (default: 0.001).

- seed:

  Random seed for reproducibility.

## Value

A list with components: `genotype` (matrix), `parents` (data.frame),
`ref_sibs` (data.frame), `true_labels` (named character vector),
`unknown_family_labels` (the hidden held-out family of each unknown test
individual), `true_parents`, `true_ref_sib_labels`, and named
`marker_blocks`.

## See also

Other data-io:
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md),
[`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md),
[`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md),
[`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 3, n_snps = 100)
#> ℹ Simulating data: 3 families, 100 SNPs
#> ✔ Simulated 47 individuals x 100 markers
str(sim, max.level = 1)
#> List of 8
#>  $ genotype             : int [1:47, 1:100] 1 2 1 1 2 2 1 2 2 1 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ parents              :'data.frame':   3 obs. of  3 variables:
#>  $ ref_sibs             :'data.frame':   6 obs. of  3 variables:
#>  $ true_labels          : Named chr [1:41] "FAM001" "FAM001" "FAM001" "FAM001" ...
#>   ..- attr(*, "names")= chr [1:41] "FAM001_ANC1" "FAM001_ANC2" "FAM001_OFF1" "FAM001_OFF2" ...
#>  $ unknown_family_labels: Named chr [1:5] "HELDOUT001" "HELDOUT001" "HELDOUT001" "HELDOUT001" ...
#>   ..- attr(*, "names")= chr [1:5] "UNKNOWN001" "UNKNOWN002" "UNKNOWN003" "UNKNOWN004" ...
#>  $ true_parents         :'data.frame':   3 obs. of  3 variables:
#>  $ true_ref_sib_labels  : Named chr [1:6] "FAM001" "FAM001" "FAM002" "FAM002" ...
#>   ..- attr(*, "names")= chr [1:6] "FAM001_ANC1" "FAM001_ANC2" "FAM002_ANC1" "FAM002_ANC2" ...
#>  $ marker_blocks        : Named chr [1:100] "BLOCK00001" "BLOCK00002" "BLOCK00003" "BLOCK00004" ...
#>   ..- attr(*, "names")= chr [1:100] "SNP1" "SNP2" "SNP3" "SNP4" ...
```
