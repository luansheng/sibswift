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
  error_rate = 0.01,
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
  cross_block_bytes = NULL,
  parent_role = c("pair", "dam", "sire"),
  conflict_action = "flag"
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
  errors. For pair discovery with `NULL`, frequencies are estimated only
  from candidate-parent rows. The roster can be an unrepresentative
  frequency reference. Single-parent discovery requires supplied
  frequencies from the relevant breeding population. After QC, subset by
  retained marker names.

- error_rate:

  Scalar or marker-length vector of genotyping error rates in `[0, 1]`.
  Defaults to `0.01` when omitted for both `parent_role = "pair"` and
  `"dam"`/`"sire"`; an explicit value is used unchanged. `0` requests an
  error-free likelihood model. In that mode an observed genotype that is
  impossible under every candidate can make a log likelihood or Bayes
  factor `-Inf`. A gap can then be `-Inf` or `Inf`, while
  `-Inf - (-Inf)` is `NA`. These are arithmetic boundary indicators, not
  posterior probabilities or evidence that the search failed. The call
  emits a warning when any supplied rate is zero. Use a positive rate or
  marker-error estimates for finite diagnostics.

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

  Optional numeric conflict-rate ceiling in `[0, 1]`. The default `NULL`
  leaves conflict handling to `conflict_action`. A numeric ceiling uses
  fixed rejection and replaces the marker-specific check.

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

- parent_role:

  Candidate unit of the search. `"pair"` (the default) scores every
  role-compatible sire-dam pair. `"dam"` or `"sire"` runs single-parent
  discovery: each usable candidate of that role is one candidate, the
  other parent is treated as unsampled and drawn from the population
  frequencies, and the catalog needs no candidate of the other role.
  Single parents are ranked by their raw log Bayes factors. The leader
  must pass the evidence checks to be proposed, and the `log_n`
  correction applies to the gap between the two highest-scoring
  candidates. The relative alternatives are a first- or second-degree
  relative of the true parent and a full sib of the test individual.
  They are evaluated for every retained candidate. The conflict check
  uses parent-offspring opposite homozygotes. With fewer informative
  markers, a correct parent is more often left `UNCERTAIN`.
  Single-parent discovery requires `population_af` from the relevant
  breeding population. Aim for at least 500 informative markers. Use
  [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  to distinguish full sibs from half sibs sharing the candidate parent.

- conflict_action:

  `"flag"` (default when the ceiling is omitted), `"reject"`, or
  `"off"`. For the leading candidate, the trio check uses a Poisson
  upper tail at 0.001 with the exact per-marker Mendelian conflict
  expectations. The duo check uses the opposite-homozygote error bound
  at 0.01. Both use only markers typed for all members of the
  comparison. The trio error rates can increase for this check if the
  median observed to expected conflict count exceeds one across at least
  20 candidates that pass the other evidence checks. The likelihood uses
  the supplied `error_rate`. Tail probabilities assume independent
  markers. `"reject"` makes a flagged candidate `UNCERTAIN`. `"off"`
  skips the check.

## Value

An object of class `sibswift_parent_pair_discovery`, containing:

- schema_version:

  Integer output-structure version (`1L`).

- package_version:

  Package version that produced the result.

- discovery:

  One row per test individual, with `candidate_id`, `sire_id`, `dam_id`,
  `discovery_status`, evidence gaps, conflict and marker diagnostics,
  and descriptive cohort support. The conflict check returns
  `conflict_expected` (an upper bound for a duo), `conflict_tail_p`,
  `conflict_flag` and `review_reason`. A flagged `CANDIDATE` retains its
  rank and has `clean_new_mating_candidate = FALSE`; it contributes no
  support. `UNCERTAIN` reports failed checks in `reject_reason`.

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
  status, the searched `parent_role`, and the `conflict_calibration`
  record. The marker-specific check records the diagnostic
  `error_rate_estimated` vector, its scaling factor, the number of
  eligible calibration trios, and both tail thresholds.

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
genotype-only inference cannot detect the substitution. Excess Mendelian
conflicts flag the leading candidate for review by default. Review the
genotype calls and pedigree records before using a flagged candidate as
an inferred parent.

With `parent_role = "dam"` or `"sire"`, the same engine searches single
parents instead of pairs (for example a genotyped dam roster with no
genotyped sires). A candidate's ID is `DAM:<dam_id>` or
`SIRE:<sire_id>`, and the unsearched side's `sire_id` or `dam_id` is
`NA`. The pair-named output columns (`pair_gap_log_bf`, `n_pool_sire`,
...) keep their names and then refer to single-parent candidates; the
unsearched role's pool count is `0`.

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
#> 1                       TRUE                UNVERIFIED                 61.3623
#>   pair_gap_log_bf pair_gap_corrected_log_bf relation_gap_log_bf
#> 1        67.47459                  66.08829            13.23981
#>   top_alternative_relationship conflict_rate conflict_expected conflict_tail_p
#> 1           DAM_RELATIVE_PO_FS             0           1.16446               1
#>   conflict_flag review_reason effective_marker_count
#> 1         FALSE          <NA>                     87
#>   relationship_effective_marker_count n_candidate_support cohort_supported
#> 1                                  87                   1            FALSE
#>           reject_reason search_status
#> 1 new_mating_candidate;      COMPLETE
pairs$topk[[1]]
#>   rank           candidate_id sire_id dam_id     log_bf conflict_rate
#> 1    1 VIRTUAL:SIRE001xDAM001 SIRE001 DAM001  61.362298     0.0000000
#> 2    2 VIRTUAL:SIRE001xDAM002 SIRE001 DAM002  -6.112291     0.2043011
#> 3    3 VIRTUAL:SIRE002xDAM001 SIRE002 DAM001 -16.711208     0.2000000
#> 4    4 VIRTUAL:SIRE002xDAM002 SIRE002 DAM002 -57.113720     0.3085106
#>   effective_marker_count relation_gap_log_bf
#> 1                     87            13.23981
#> 2                     81           -38.74082
#> 3                     81           -44.47100
#> 4                     79           -57.11372
#>   relationship_effective_marker_count top_alternative_relationship
#> 1                                  87           DAM_RELATIVE_PO_FS
#> 2                                  81   DAM_RELATIVE_SECOND_DEGREE
#> 3                                  81  SIRE_RELATIVE_SECOND_DEGREE
#> 4                                  79                            U

# Single-parent discovery from a dam-only roster.
dams <- candidates[candidates$role == "DAM", , drop = FALSE]
attr(dams, "geno") <- sim$genotype[dams$parent_id, , drop = FALSE]
dam_hits <- discover_parent_pairs(
  sim$genotype,
  dams,
  test_ids = sim$ref_sibs$individual_id[1],
  population_af = rep(0.5, ncol(sim$genotype)),
  min_effective_markers = 10,
  parent_role = "dam"
)
dam_hits$discovery
#>   individual_id candidate_id sire_id dam_id discovery_status
#> 1   FAM001_ANC1   DAM:DAM001    <NA> DAM001        CANDIDATE
#>   clean_new_mating_candidate candidate_reference_class cross_vs_unknown_log_bf
#> 1                       TRUE                UNVERIFIED                26.92992
#>   pair_gap_log_bf pair_gap_corrected_log_bf relation_gap_log_bf
#> 1        37.72462                  37.03147            2.706681
#>   top_alternative_relationship conflict_rate conflict_expected conflict_tail_p
#> 1    DAM_FULL_SIB_OF_OFFSPRING             0            1.8905               1
#>   conflict_flag review_reason effective_marker_count
#> 1         FALSE          <NA>                     58
#>   relationship_effective_marker_count n_candidate_support cohort_supported
#> 1                                  58                   1            FALSE
#>           reject_reason search_status
#> 1 new_mating_candidate;      COMPLETE
```
