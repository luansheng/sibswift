# Check family-level parent record repair candidates

Compare the recorded parent pair of each family against role-compatible
alternatives and an unsampled-parent background. This function reports
suggestions and never modifies the supplied parent records.

## Usage

``` r
parent_repair_candidates(
  genotype,
  parents,
  family_members,
  error_rate = 0.01,
  max_parent_pairs = 10000,
  population_af = NULL,
  min_parent_support = 2L,
  min_effective_markers = 20L,
  tau_parent_bf = log(100)
)
```

## Arguments

- genotype:

  Numeric genotype matrix.

- parents:

  Complete or partial parent table/list.

- family_members:

  Independently selected, high-confidence offspring as a data frame with
  `individual_id` and `family_id`, or a named list mapping families to
  member IDs. Do not select these members with the parent pair being
  checked.

- error_rate:

  Scalar or marker-length vector of genotyping error rates. Defaults to
  `0.01` when omitted; an explicit value is used unchanged.

- max_parent_pairs:

  Maximum number of alternative pairs to evaluate. A truncated
  comparison cannot confirm the recorded pair.

- population_af:

  Optional named numeric vector of dosage-allele frequencies (the allele
  counted by dosage `2`), one value per marker, in `[0, 1]`. An unnamed
  scalar is broadcast to every marker; a named scalar is not broadcast
  and must name every marker or the call errors. This is not the
  `reference_allele` and not the folded minor-allele frequency. When
  `NULL`, frequencies come from the supplied parent and
  reference-sibling records. After QC, subset by retained marker names.

- min_parent_support:

  Minimum number of usable family members required for a decisive parent
  ref_check.

- min_effective_markers:

  Minimum effective markers required for each supporting family member.

- tau_parent_bf:

  Minimum alternative-versus-recorded log-likelihood gain required to
  flag a possible parent error.

## Value

Data frame with recorded and alternative parent-pair evidence.

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md),
[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md),
[`print.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md),
[`print.sibswift_reference_check()`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md),
[`print.sibswift_result()`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md),
[`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md),
[`summary.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md),
[`summary.sibswift_result()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 80, n_offspring_per_family = 4,
  n_ref_sibs_per_family = 2, seed = 29
)
#> ℹ Simulating data: 2 families, 80 SNPs
#> ✔ Simulated 21 individuals x 80 markers
offspring <- grep("_OFF", rownames(sim$genotype), value = TRUE)
members <- split(offspring, sim$true_labels[offspring])
repair <- parent_repair_candidates(sim$genotype, sim$parents, members)
head(repair)
#>   family_id recorded_sire_id recorded_dam_id    status recorded_loglik
#> 1    FAM001          SIRE001          DAM001 SUPPORTED       -160.5937
#> 2    FAM002          SIRE002          DAM002 SUPPORTED       -174.0759
#>   recorded_posterior best_alternative_type best_alternative_sire
#> 1                  1 half_sib_missing_sire                  <NA>
#> 2                  1 half_sib_missing_sire                  <NA>
#>   best_alternative_dam best_alternative_loglik best_alternative_posterior
#> 1               DAM001               -204.7150               1.160243e-22
#> 2               DAM002               -222.6691               1.325785e-24
#>   delta_loglik support_n required_support_n effective_ref_sib_n
#> 1    -44.12136         4                  2                   4
#> 2    -48.59316         4                  2                   4
#>   min_marker_count support_weight loo_support_weight bundle_log_bf
#> 1               78              4                  4      71.45803
#> 2               79              4                  4      71.68243
#>   bundle_gap_log_bf unsampled_gap_log_bf bundle_effective_marker_count
#> 1          71.45803             44.12136                            80
#> 2          71.68243             48.59316                            80
#>   reference_composition state_count state_space_exceeded candidate_count
#> 1                 2P+4O           1                FALSE               7
#> 2                 2P+4O           1                FALSE               7
#>   candidate_truncated possible_parent_error possible_relationship_mixture
#> 1               FALSE                 FALSE                         FALSE
#> 2               FALSE                 FALSE                         FALSE
#>   best_alternative_sire_families best_alternative_dam_families
#> 1                           <NA>                        FAM001
#> 2                           <NA>                        FAM002
#>   best_alternative_pair_families
#> 1                           <NA>
#> 2                           <NA>
```
