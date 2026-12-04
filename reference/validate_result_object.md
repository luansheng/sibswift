# Validate a sibswift result

Check the structure, identifiers, dimensions and status columns of an
assignment result, an offspring-only reconstruction result, a candidate
parent-pair discovery result or an individual pedigree.
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
and
[`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
call this validator before returning, so an inconsistent assignment or
reconstruction result is reported at the source.
[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
does not call it automatically; validate a discovery result by calling
`validate_result_object()` explicitly.

## Usage

``` r
validate_result_object(x)
```

## Arguments

- x:

  An object returned by
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
  [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md),
  [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
  or
  [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md).

## Value

`x`, invisibly, when the result is valid. An invalid result stops with
an error that names the failed component.

## Details

The validator checks the output contract, not the genetic model. It does
not re-score candidates or re-run an assignment decision rule. A valid
result may still carry `NA` in a numeric evidence column, and an empty
candidate set is valid when the corresponding matrix has zero columns.
For a reconstruction, every pair label is cross-checked against the
membership FS/HS status and group IDs used by the public relation table.
For a discovery result, clean-candidate status is cross-checked against
the candidate catalog and the top-k tables must name the same test
individuals in the same order. `CANDIDATE` is not an assignment or
pedigree confirmation, and `UNCERTAIN` is not proof that the pair is
absent. For an individual pedigree, the validator also checks parent
roles, reserved missing-parent encodings, self-parenting, duplicate
parent slots and the source-specific evidence contract.

## See also

Other result-contract:
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md),
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md),
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)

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
validate_result_object(fit)
```
