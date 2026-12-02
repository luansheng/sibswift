# Discover candidate parent pairs without registered families

Enumerate role-compatible sire and dam pairs and score every pair
against every test individual with the same posterior-predictive
Bayes-factor kernel used by the assignment pipeline. This entry point
requires no registered families or reference siblings. It reports
candidate discovery and uncertainty diagnostics; it does not register a
registered family, assign a `family_id`, or independently confirm a
final parent pair.

## Usage

``` r
discover_parent_pairs(
  genotype,
  candidate_parents,
  test_ids = NULL,
  population_af = NULL,
  error_rate = 0.001,
  top_k = 5L,
  tau_known_bf = log(100),
  tau_gap_bf = log(10),
  tau_relation_bf = log(10),
  max_conflict = NULL,
  min_effective_markers = 20L,
  backend = c("cpp", "R"),
  n_cores = 1L,
  store_full_matrices = FALSE,
  cross_multiplicity_correction = c("log_n", "none"),
  cross_block_bytes = NULL
)
```

## Arguments

- genotype:

  Numeric matrix with individuals in rows and markers in columns, using
  dosage encoding `0/1/2/NA`. It must contain every candidate parent and
  test individual.

- candidate_parents:

  An `sibswift_candidate_parents` catalog from
  [`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md),
  with unique parent IDs, `SIRE`/`DAM` roles, and an aligned genotype
  matrix in `attr(candidate_parents, "geno")`.

- test_ids:

  Character vector of test individual IDs. If `NULL`, all genotype rows
  not listed as candidate parents are used.

- population_af:

  Optional named numeric vector of dosage-allele frequencies (the allele
  counted by dosage `2`), one value per marker, in `[0, 1]`. This is not
  the `reference_allele` and not the folded minor-allele frequency.
  Named values are aligned by marker ID; an unnamed vector must follow
  marker column order. An unnamed scalar is broadcast to every marker; a
  named scalar is not broadcast and must name every marker or the call
  errors. If `NULL`, frequencies are estimated only from
  candidate-parent rows; test individuals and other genotype rows are
  excluded. The candidate roster is then an unvalidated and potentially
  unrepresentative frequency reference. After QC, subset by retained
  marker names.

- error_rate:

  Scalar or marker-length vector of genotyping error rates in `[0, 1]`.
  `0` requests an error-free likelihood model. In that mode an observed
  genotype that is impossible under every candidate can make a log
  likelihood or Bayes factor `-Inf`. A gap can then be `-Inf` or `Inf`,
  while `-Inf - (-Inf)` is `NA`. These are arithmetic boundary
  indicators, not posterior probabilities or evidence that the search
  failed. The call emits a warning when any supplied rate is zero. Use a
  positive rate or marker-error estimates for finite diagnostics.

- top_k:

  Number of candidate pairs to retain per test individual.

- tau_known_bf:

  Minimum candidate-pair-versus-unknown log Bayes factor.

- tau_gap_bf:

  Minimum raw and multiplicity-corrected log Bayes-factor gap between
  the best two candidate pairs.

- tau_relation_bf:

  Minimum full-sib-versus-relationship-alternative log likelihood-ratio
  gap. The alternative set now includes the unsampled population
  background, one-parent-unsampled hypotheses, and IBD-marginalized
  first- and second-degree relative hypotheses.

- max_conflict:

  Maximum allowable Mendelian conflict rate when enough informative
  markers are available. `NULL` (the default) derives the limit from
  `error_rate` and the robust cohort distribution of best-pair conflict
  rates. A numeric value overrides the calibration. The derived limit is
  a discovery check, not a calibrated false-positive probability.

- min_effective_markers:

  Minimum number of informative markers required for a clean candidate.

- backend:

  Computation backend. `"cpp"` (the default) requires the compiled
  kernel and stops with a toolchain-oriented error when the required
  symbol is not loaded, the package was compiled with relaxed
  floating-point settings (for example `-ffast-math`), or the native
  build is otherwise unavailable. `"R"` selects the pure-R numerical
  reference. The candidate-parent kernel and score options retain their
  own controls; for a fully pure-R comparison, set them together:
  `options(sibswift.candidate_kernel = "R", sibswift.score_backend = "R", sibswift.h3_family_model = "r")`.

- n_cores:

  Number of candidate-block and decision lanes. `1L` runs the serial
  path. Parallel dispatch preserves candidate order, ties, and decision
  outputs and follows the same nesting and backend rules as
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- store_full_matrices:

  Logical. `FALSE` uses bounded aggregation and does not retain
  test-by-candidate matrices. `TRUE` retains the full matrices. Both
  layouts examine the same complete candidate set and return the same
  discovery, top-k, and candidate summaries.

- cross_multiplicity_correction:

  `"log_n"` subtracts `log(n_examined)` from the winning pair gap;
  `"none"` disables that correction for controlled comparisons. This is
  a conservative search-size adjustment, not a calibrated false-positive
  probability.

- cross_block_bytes:

  Optional positive candidate-block memory budget in bytes. The default
  follows `options(sibswift.cross_block_bytes = )`. Blocking limits
  working storage; it does not reduce the complete search's
  `O(N_test * N_pair * N_marker)` scoring work.

## Value

An object of class `sibswift_parent_pair_discovery`, containing:

- schema_version:

  Integer output-structure version (`1L`).

- package_version:

  Package version that produced the result.

- discovery:

  One row per test individual, with `candidate_id`, `sire_id`, `dam_id`,
  `discovery_status`, evidence gaps, conflict and marker diagnostics,
  and descriptive cohort support. `CANDIDATE` means every evidence check
  passed. `UNCERTAIN` retains the leading pair, when available, but
  reports the failed checks in `reject_reason`. Neither status is an
  assignment or independent confirmation.

- topk:

  A named list of per-individual candidate-pair data frames.

- candidates:

  The complete examined pair catalog and descriptive clean-candidate
  support counts. `candidate_id` is an internal, stable computational
  key, not a registered `family_id`.

- background_loglik:

  Per-test unsampled-population log likelihoods.

- score_matrix:

  Conditional log Bayes-factor matrix when `store_full_matrices = TRUE`,
  otherwise `NULL`.

- predictive_loglik_matrix:

  Candidate-pair log-likelihood matrix when full matrices are requested,
  otherwise `NULL`.

- conflict_matrix:

  Mendelian conflict-rate matrix when full matrices are requested,
  otherwise `NULL`.

- effective_marker_count:

  Informative-marker counts for the top pairs are always in `discovery`
  and `topk`; the complete matrix is retained only when full matrices
  are requested.

- params:

  Input frequencies and their reference metadata, thresholds, candidate
  and block counts, backend, parallel run record, complete search
  status, and the `conflict_calibration` record describing how the
  conflict limit was derived.

## Details

Sparse parental coverage is not evidence that a pair is clean. The
one-parent-unsampled and relative alternatives are evaluated even when a
parent has only a few observed calls; such a pair normally stays
`UNCERTAIN` because the alternatives are nearly as likely as the pair. A
clean candidate and its effective-marker count still do not establish
sufficient independent evidence for each parent individually; inspect
parental genotype coverage and validate proposed pairs independently
before pedigree registration. When only one pair can be scored, an
infinite pair gap means that no second-place competitor exists; it is
not infinite identity certainty.

Each candidate pair is compared with the strongest of the unsampled
background, a one-parent-unsampled hypothesis, and IBD-marginalized
first- and second-degree relative hypotheses. This reduces false
`CANDIDATE` labels when the true parent is absent and a close relative
is present, but it does not make an absent parent identifiable. If a
candidate is genetically indistinguishable from the true parent at the
observed markers (for example, an identical on-roster genotype copy),
genotype-only inference cannot detect the substitution; such a pair may
still pass as `CANDIDATE`. Verify parent identity and roster uniqueness
with external records.

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md),
[`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md),
[`print.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md),
[`print.sibswift_reference_check()`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md),
[`print.sibswift_result()`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md),
[`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md),
[`summary.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md),
[`summary.sibswift_result()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 2, n_snps = 100, seed = 1)
#> ℹ Simulating data: 2 families, 100 SNPs
#> ✔ Simulated 33 individuals x 100 markers
parent_ids <- c(sim$parents$sire_id, sim$parents$dam_id)
candidates <- structure(
  data.frame(
    parent_id = parent_ids,
    role = rep(c("SIRE", "DAM"), each = nrow(sim$parents)),
    stringsAsFactors = FALSE
  ),
  class = c("sibswift_candidate_parents", "data.frame"),
  geno = sim$genotype[parent_ids, , drop = FALSE]
)
pairs <- discover_parent_pairs(
  sim$genotype,
  candidates,
  test_ids = sim$ref_sibs$individual_id[1],
  population_af = rep(0.5, ncol(sim$genotype)),
  min_effective_markers = 10
)
pairs$discovery
#>   individual_id           candidate_id sire_id dam_id discovery_status
#> 1   FAM001_ANC1 VIRTUAL:SIRE001xDAM001 SIRE001 DAM001        CANDIDATE
#>   clean_new_mating_candidate candidate_reference_class cross_vs_unknown_log_bf
#> 1                       TRUE                UNVERIFIED                62.90445
#>   pair_gap_log_bf pair_gap_corrected_log_bf relation_gap_log_bf
#> 1        111.1587                  109.7724            13.49304
#>   top_alternative_relationship conflict_rate effective_marker_count
#> 1           DAM_RELATIVE_PO_FS             0                     87
#>   relationship_effective_marker_count n_candidate_support cohort_supported
#> 1                                  87                   1            FALSE
#>           reject_reason search_status
#> 1 new_mating_candidate;      COMPLETE
pairs$topk[[1]]
#>   rank           candidate_id sire_id dam_id     log_bf conflict_rate
#> 1    1 VIRTUAL:SIRE001xDAM001 SIRE001 DAM001   62.90445     0.0000000
#> 2    2 VIRTUAL:SIRE001xDAM002 SIRE001 DAM002  -48.25422     0.2043011
#> 3    3 VIRTUAL:SIRE002xDAM001 SIRE002 DAM001  -59.10995     0.2000000
#> 4    4 VIRTUAL:SIRE002xDAM002 SIRE002 DAM002 -122.67420     0.3085106
#>   effective_marker_count relation_gap_log_bf
#> 1                     87            13.49304
#> 2                     81           -81.67780
#> 3                     81           -87.54303
#> 4                     79          -122.67420
#>   relationship_effective_marker_count top_alternative_relationship
#> 1                                  87           DAM_RELATIVE_PO_FS
#> 2                                  81   DAM_RELATIVE_SECOND_DEGREE
#> 3                                  81  SIRE_RELATIVE_SECOND_DEGREE
#> 4                                  79                            U
```
