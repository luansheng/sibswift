# Check reference-sibling family-label trust with leave-one-out evidence

Return the reference-sibling-level view of
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md).
Each reference sibling is excluded from the family model used to score
it, and its recorded family, competing families, and the unknown
background are normalized jointly.

## Usage

``` r
ref_sib_evidence(
  genotype,
  ref_sibs,
  parents = NULL,
  error_rate = 0.01,
  population_af = NULL,
  ref_sib_mislabel_prior = 0.05,
  min_effective_markers = 20L,
  n_cores = 1L
)
```

## Arguments

- genotype:

  Numeric genotype matrix.

- ref_sibs:

  `sibswift_ref_sibs` object or compatible reference-sibling data frame.

- parents:

  Optional parent table or parent list used for parent likelihood
  consistency.

- error_rate:

  Scalar or marker-length vector of genotyping error rates. Defaults to
  `0.01` when omitted; an explicit value is used unchanged.

- population_af:

  Optional named numeric vector of dosage-allele frequencies (the allele
  counted by dosage `2`), one value per marker, in `[0, 1]`. An unnamed
  scalar is broadcast to every marker; a named scalar is not broadcast
  and must name every marker or the call errors. This is not the
  `reference_allele` and not the folded minor-allele frequency. When
  `NULL`, frequencies come from the supplied parent and
  reference-sibling records. After QC, subset by retained marker names.

- ref_sib_mislabel_prior:

  Prior probability that a reference sibling's whole family label is
  wrong or unknown.

- min_effective_markers:

  Minimum effective markers for a decisive ref_check.

- n_cores:

  Number of lanes to compute in, passed through to
  [`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md).
  `1L` (the default) runs the serial path; the reference check's own
  `params$n_cores` and `params$n_cores_requested` record the run. As in
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
  `"auto"` uses forked workers on Unix except macOS and uses a socket
  cluster on macOS and Windows. The backend can be named with
  `options(sibswift.parallel_backend = )`. The ref_check refuses nested
  parallelism and does not detect outer parallelism; see
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
  for the full note.

## Value

Data frame with leave-one-out family Bayes factors, posterior
probabilities, suggested labels, responsibilities, and ref_check
statuses.

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md),
[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md),
[`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md),
[`print.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md),
[`print.sibswift_reference_check()`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md),
[`print.sibswift_result()`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md),
[`summary.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md),
[`summary.sibswift_result()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 80, n_offspring_per_family = 4,
  n_ref_sibs_per_family = 2, seed = 23
)
#> ℹ Simulating data: 2 families, 80 SNPs
#> ✔ Simulated 21 individuals x 80 markers
trust <- ref_sib_evidence(sim$genotype, sim$ref_sibs, sim$parents)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
head(trust)
#>   individual_id recorded_family original_weight    status
#> 1   FAM001_ANC1          FAM001               1 CONFIRMED
#> 2   FAM001_ANC2          FAM001               1 CONFIRMED
#> 3   FAM002_ANC1          FAM002               1 CONFIRMED
#> 4   FAM002_ANC2          FAM002               1 CONFIRMED
#>   recorded_family_log_bf recorded_family_posterior best_hypothesis best_log_bf
#> 1               16.83756                         1          FAM001    16.83756
#> 2               26.09770                         1          FAM001    26.09770
#> 3               19.69017                         1          FAM002    19.69017
#> 4               14.83182                         1          FAM002    14.83182
#>   best_posterior best_alternative best_alternative_log_bf
#> 1              1          UNKNOWN                       0
#> 2              1          UNKNOWN                       0
#> 3              1          UNKNOWN                       0
#> 4              1          UNKNOWN                       0
#>   own_vs_alternative_gap_log_bf unknown_posterior suggested_family
#> 1                      20.47514      1.281616e-09             <NA>
#> 2                      29.73528      1.219358e-13             <NA>
#> 3                      23.32776      7.394051e-11             <NA>
#> 4                      18.46940      9.524441e-09             <NA>
#>   effective_marker_count best_effective_marker_count peer_ref_sib_count
#> 1                     73                          73                  1
#> 2                     73                          73                  1
#> 3                     72                          72                  1
#> 4                     73                          73                  1
#>   known_parent_count responsibility loo_converged parent_conditioned_status
#> 1                  2              1          TRUE                 CONFIRMED
#> 2                  2              1          TRUE                 CONFIRMED
#> 3                  2              1          TRUE                 CONFIRMED
#> 4                  2              1          TRUE                 CONFIRMED
#>   parent_conditioned_suggested_family parent_conditioned_best_hypothesis
#> 1                                <NA>                             FAM001
#> 2                                <NA>                             FAM001
#> 3                                <NA>                             FAM002
#> 4                                <NA>                             FAM002
#>   parent_conditioned_recorded_family_posterior
#> 1                                            1
#> 2                                            1
#> 3                                            1
#> 4                                            1
```
