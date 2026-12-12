# Read reference-sibling table

Read a table of reference-sibling individuals with known family
assignments.

## Usage

``` r
read_ref_sibs(file, genotype_matrix, sep = ",")
```

## Arguments

- file:

  Path to a CSV/TSV file with columns: individual_id, family_id, and
  optionally weight.

- genotype_matrix:

  A genotype matrix that includes reference-sibling genotypes.

- sep:

  Field separator (default: comma).

## Value

A data.frame of class `sibswift_ref_sibs` with columns: individual_id,
family_id, weight, and a `geno` attribute containing the
reference-sibling genotype sub-matrix.

## See also

Other data-io:
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md),
[`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md),
[`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md),
[`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)

## Examples

``` r
tmp <- tempfile(fileext = ".csv")
geno <- matrix(
  c(0, 1, 2, 1, 0, 2, 2, 1, 0),
  nrow = 3,
  dimnames = list(c("OFF1", "OFF2", "OTHER"), c("SNP1", "SNP2", "SNP3"))
)
write.csv(
  data.frame(
    individual_id = c("OFF1", "OFF2"),
    family_id = c("FAM1", "FAM1"),
    weight = c(1, 1)
  ),
  tmp,
  row.names = FALSE
)
ref_sibs <- read_ref_sibs(tmp, geno)
#> ℹ Reading reference-sibling file: /tmp/Rtmp8M6izX/file1bec7731f269.csv
#> ✔ Read 2 reference siblings from 1 families
ref_sibs
#>   individual_id family_id weight
#> 1          OFF1      FAM1      1
#> 2          OFF2      FAM1      1
attr(ref_sibs, "geno")
#>      SNP1 SNP2 SNP3
#> OFF1    0    1    2
#> OFF2    1    0    1
unlink(tmp)
```
