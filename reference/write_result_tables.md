# Write sibswift results to CSV

Write the public tables of an assignment result, an offspring-only
reconstruction result, a candidate parent-pair discovery result or an
individual pedigree to a directory of CSV files. The result is validated
before any file is written.

## Usage

``` r
write_result_tables(x, directory, overwrite = FALSE)
```

## Arguments

- x:

  A `sibswift_result`, `sibswift_fs_reconstruction`,
  `sibswift_parent_pair_discovery` or `sibswift_pedigree` object.

- directory:

  A new or existing directory. The directory is created when it does not
  exist; its parent must exist.

- overwrite:

  Logical. If `FALSE` (default), any existing target file stops the
  write before a file is changed.

## Value

A named character vector of written file paths, invisibly. Names are the
CSV file names.

## Details

Assignment results write `assignments.csv`, `top_candidates.csv`,
`reference_families.csv`, `rejection_reasons.csv` and `run_summary.csv`.
Reconstruction results write `membership.csv`, `full_sib_groups.csv`,
`shared_parent_groups.csv`, `family_partition.csv`, `pairs.csv` (when
pairs are present) and `run_summary.csv`. A no-pairs reconstruction
never writes `pairs.csv`; a stale `pairs.csv` in the target directory is
treated as an existing target when `overwrite = FALSE` and removed when
`overwrite = TRUE`. Discovery results write `discovery.csv`,
`top_candidates.csv`, `candidate_pairs.csv`, `rejection_reasons.csv` and
`run_summary.csv`; the candidate-pair export flattens
`supporting_individual_ids` from the result object's list column to a
semicolon-separated character column. Pedigree results write only
`individual_pedigree.csv`. Their two parent ID columns use `0` for
missing parents in CSV, while other missing fields keep the standard
empty CSV representation. The R pedigree object continues to use `NA`.
This export does not add founder rows, reorder individuals or infer
parental sex. All export tables are checked for a common flat-table
contract before any file is written; a table-level failure therefore
leaves no earlier CSV behind. Empty tables are written with their header
so a script can read every expected file. Matrices and nested
diagnostics stay in the R object; they are not expanded into wide CSV
tables.

## See also

Other result-contract:
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md),
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md),
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 60, n_offspring_per_family = 3,
  n_ref_sibs_per_family = 2, n_unknown = 1, seed = 7
)
#> ℹ Simulating data: 2 families, 60 SNPs
#> ✔ Simulated 15 individuals x 60 markers
fit <- assign_families(
  sim$genotype, sim$parents, sim$ref_sibs,
  backend = "R", n_cores = 1L
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 6 assigned, 1 not assigned (REJECT)
out <- tempfile("sibswift-")
files <- write_result_tables(fit, out)
names(files)
#> [1] "assignments.csv"        "top_candidates.csv"     "reference_families.csv"
#> [4] "rejection_reasons.csv"  "run_summary.csv"       
unlink(out, recursive = TRUE)
```
