# Read candidate parents catalog

Read a role table and build the catalog of all genotyped,
role-compatible candidate parents, including individuals that do not
appear in any registered cross.

## Usage

``` r
read_candidate_parents(
  file,
  genotype_matrix,
  roles = c("SIRE", "DAM"),
  sep = ","
)
```

## Arguments

- file:

  Path to a CSV/TSV file with an individual ID column (`sample_id`,
  `individual_id`, or `id`) and a `role` column.

- genotype_matrix:

  A genotype matrix (from
  [`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md))
  that includes candidate parent genotypes.

- roles:

  Roles eligible as candidate parents (default: both SIRE and DAM).

- sep:

  Field separator (default: comma).

## Value

A data.frame of class `sibswift_candidate_parents` with columns
`parent_id` and `role`, and a `geno` attribute containing the candidate
parent genotype sub-matrix aligned to `parent_id`.

## See also

Other data-io:
[`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md),
[`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md),
[`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md),
[`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)

## Examples

``` r
tmp <- tempfile(fileext = ".csv")
geno <- matrix(
  c(0, 1, 2, 1, 0, 2),
  nrow = 3,
  dimnames = list(c("SIRE1", "DAM1", "D00714804"), c("SNP1", "SNP2"))
)
write.csv(
  data.frame(
    sample_id = c("SIRE1", "DAM1", "D00714804"),
    role = c("SIRE", "DAM", "SIRE")
  ),
  tmp,
  row.names = FALSE
)
candidates <- read_candidate_parents(tmp, geno)
#> ℹ Reading candidate parents file: /tmp/RtmpB8fVmP/file1cc568dabb03.csv
#> ✔ Read 3 candidate parents
unlink(tmp)
```
