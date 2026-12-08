# Read parents table

Read a table of candidate families with parent genotypes.

## Usage

``` r
read_parents(file, genotype_matrix, sep = ",")
```

## Arguments

- file:

  Path to a CSV/TSV file with columns: family_id, sire_id, dam_id. A
  missing sire or dam ID denotes an unavailable parent.

- genotype_matrix:

  A genotype matrix (from
  [`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md))
  that includes every available sire and dam genotype.

- sep:

  Field separator (default: comma).

## Value

A list of class `sibswift_parents`, where each element is a list with
`family_id`, `sire_id`, `dam_id`, `sire_geno`, `dam_geno`. An
unavailable parent has an `NA` ID and a marker-named all-`NA` genotype
vector.

## See also

Other data-io:
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md),
[`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md),
[`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md),
[`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)

## Examples

``` r
tmp <- tempfile(fileext = ".csv")
geno <- matrix(
  c(0, 1, 2, 1),
  nrow = 2,
  dimnames = list(c("SIRE1", "DAM1"), c("SNP1", "SNP2"))
)
write.csv(
  data.frame(family_id = "FAM1", sire_id = "SIRE1", dam_id = "DAM1"),
  tmp,
  row.names = FALSE
)
parents <- read_parents(tmp, geno)
#> ℹ Reading parents file: /tmp/RtmpTk5K5Z/file1c092a13b938.csv
#> ✔ Read 1 candidate family
parents$FAM1$sire_id
#> [1] "SIRE1"
parents$FAM1$dam_geno
#> SNP1 SNP2 
#>    1    1 
unlink(tmp)
```
