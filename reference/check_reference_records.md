# Check sibswift parent and offspring reference-sibling references

Check registered parents and offspring reference siblings before
assigning test individuals. Complete QC-passed family bundles are
compared before any leave-one-reference-sibling-out localisation.
Conditional LOO diagnostics then identify possible outliers or label
errors without screening the main bundle input. Parent records are
compared with role-compatible alternatives, and reference-sibling-only
bundles compare exact full-sib, half-sib, split, and unrelated
hypotheses. The original labels are retained; the function only freezes
usable records and suggests records for review. A recorded pair
decisively beaten by a single-side unsampled candidate is marked
`CONTRADICTED`: only the contradicted side is isolated and the family is
downgraded to the remaining one-parent or reference-sibling-only
configuration. The isolation is a hard conclusion, but when the
downgrade lands on `1P+1O` the residual configuration is
evidence-limited rather than disproven, so the family is kept as
provisional (`INSUFFICIENT_INFORMATION`) and remains usable through the
static provisional scoring channel instead of failing outright. Records
with insufficient or ambiguous evidence are not errors; they are kept as
provisional parent records instead of being cleared. A `1P` record whose
missing side is named by a `completion` candidate keeps its recorded
side as well: every completion candidate holds the recorded parent
fixed, so it evidences that the missing side is identifiable rather than
that the recorded side is wrong (design §6.2/§6.3).

## Usage

``` r
check_reference_records(
  genotype,
  parents = NULL,
  ref_sibs = NULL,
  error_rate = 0.01,
  population_af = NULL,
  ref_sib_contamination = 0.01,
  ref_sib_mislabel_prior = 0.05,
  parent_error_prior = 0.01,
  tau_ref_sib_bf = log(100),
  tau_ref_sib_gap_bf = log(10),
  min_ref_sib_posterior = 0.95,
  tau_parent_bf = log(100),
  tau_bundle_bf = log(100),
  tau_unsampled_bf = log(10),
  min_parent_posterior = 0.95,
  min_effective_markers = 20L,
  min_ref_sib_peers = 2L,
  min_parent_support = 2L,
  allow_unverified_parents = FALSE,
  max_parent_pairs = 10000L,
  max_bundle_states = 4096L,
  max_iter = 50L,
  tol = 1e-04,
  candidate_parents = NULL,
  apply_permutation = FALSE,
  n_cores = 1L
)
```

## Arguments

- genotype:

  Numeric matrix with individuals in rows, markers in columns, and
  dosage encoding `0/1/2/NA`.

- parents:

  Optional parent information accepted by
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- ref_sibs:

  Optional reference-sibling information accepted by
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- error_rate:

  Scalar or marker-length vector of genotype error rates in `[0, 1]`.
  Defaults to `0.01` when omitted; an explicit value is used unchanged.
  `0` requests an error-free likelihood model. Zero-probability
  observations can make a log likelihood or Bayes factor `-Inf`; a
  difference can be `-Inf` or `Inf`, and `-Inf - (-Inf)` is `NA`. These
  are boundary diagnostics, not posterior probabilities.

- population_af:

  Optional named numeric vector of dosage-allele frequencies: the
  frequency of the allele counted by dosage `2`. This is not the
  `reference_allele` and not the folded minor-allele frequency. Names
  must match the marker IDs; an unnamed vector must have one value per
  marker in column order; values must lie in `[0, 1]`. An unnamed scalar
  is broadcast to every marker; a named scalar is not broadcast and must
  name every marker or the call errors. If `NULL`, frequencies are
  estimated from the supplied parent and reference-sibling records and
  marked as unvalidated. After QC, subset the vector by the retained
  marker names.

- ref_sib_contamination:

  Per-marker observation-contamination probability. This is distinct
  from the whole-individual `ref_sib_mislabel_prior`.

- ref_sib_mislabel_prior:

  Prior probability that a reference sibling's entire family label is
  wrong or that the reference sibling comes from the unknown background.

- parent_error_prior:

  Prior probability that a recorded parent pair is wrong when evaluated
  against the controlled candidate pool.

- tau_ref_sib_bf:

  Minimum leave-one-out log Bayes factor for confirming a reference
  sibling or suggesting an alternative family.

- tau_ref_sib_gap_bf:

  Minimum log-score gap between the leading reference sibling hypothesis
  and its runner-up.

- min_ref_sib_posterior:

  Minimum posterior probability for a decisive reference-sibling status.

- tau_parent_bf:

  Minimum log-likelihood gain required to flag a recorded parent pair in
  favour of a controlled alternative.

- tau_bundle_bf:

  Minimum log Bayes factor required for a coherent reference bundle to
  beat its strongest relationship or unrelated alternative.

- tau_unsampled_bf:

  Minimum log Bayes factor by which a recorded two-parent configuration
  must beat its strongest single-side unsampled candidate
  (`half_sib_missing_sire` or `half_sib_missing_dam`) before it can be
  frozen as `SUPPORTED`; a recorded pair that only wins the relative
  posterior is capped at `AMBIGUOUS`. The default `log(10)` is a
  development placeholder that has not been calibrated against the
  research plan (section 10.2.3); do not describe it as a validated
  production threshold. Set to `-Inf` to disable the floor and recover
  the previous behaviour.

- min_parent_posterior:

  Minimum posterior probability required to freeze a recorded parent
  configuration.

- min_effective_markers:

  Minimum effective markers required for a reference sibling ref_check
  decision.

- min_ref_sib_peers:

  Minimum number of other reference siblings confirmed by this check
  required for a reference-sibling-only family to be assignment-ready.

- min_parent_support:

  Conservative minimum number of bundle-supported reference siblings for
  incomplete-parent configurations. A complete `2P+1O` trio is evaluated
  jointly and does not require a second offspring.

- allow_unverified_parents:

  Logical. If `FALSE` (the default), a parent record with too little
  independent offspring evidence is reported but is not frozen for
  strict assignment. Set to `TRUE` only when those records have been
  validated outside sibswift.

- max_parent_pairs:

  Maximum number of role-compatible parent pairs to evaluate per family.
  A truncated comparison cannot return `SUPPORTED`.

- max_bundle_states:

  Maximum number of whole-individual reference-sibling-validity states
  to enumerate for one family. Families exceeding the limit are reported
  as information-limited rather than approximated silently: they are
  flagged in the `state_space_exceeded` column of `$bundles` and
  `$parents`, and the reference check warns so the downgrade is not read
  as weak evidence.

- max_iter:

  Maximum leave-one-out responsibility iterations.

- tol:

  Convergence tolerance for reference-sibling responsibilities.

- candidate_parents:

  Optional `sibswift_candidate_parents` catalog (from
  [`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
  or
  [`.build_candidate_parents()`](https://luansheng.github.io/sibswift/reference/dot-build_candidate_parents.md))
  with genotyped, role-compatible candidate parents. When supplied, the
  parent candidate pool for the parent-record ref_check is the union of
  the registered parents and the catalog individuals of each role;
  catalog individuals that conflict with registered roles or genotypes
  abort. The catalog is archived in the returned object's source record,
  which is what allows the reference check to be reused together with
  that same catalog in
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).
  `NULL` (the default) restricts the pool to registered records, and
  such a reference check cannot later be paired with a catalog.

- apply_permutation:

  Logical. If `TRUE`, an unambiguous cross-family
  reference-sibling-label permutation is applied to a copy of the
  reference-sibling records: the swap must involve exactly two families,
  cover every reference sibling of both families with a complete
  bidirectional mapping, and must not close a component-ambiguity loop
  with a parent-record alternative. The ref_check is then rerun with the
  permuted labels and the returned object carries
  `permutation_applied = TRUE`, the `permutation_map` with its evidence
  columns, and the unmodified pre-permutation `ref_sibs_original`. The
  default `FALSE` only reports the suggested repair and never rewrites
  labels. The recompute the permutation runs is always serial, whatever
  `n_cores` this call used.

- n_cores:

  Number of lanes to compute in. `1L` (the default) runs the same serial
  path the function has always run. The value is resolved at this entry
  and recorded as `params$n_cores` beside `params$n_cores_requested`. As
  in
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
  `"auto"` uses forked workers on Unix except macOS and uses a socket
  cluster on macOS and Windows; only when neither supported backend can
  start does the call continue serially, with one warning. An assignment
  call that computed this ref_check inside itself summarizes both stages
  in its own record, reporting the wider of the two. The parameter
  enters no threshold, status or ordering: the reference check tables,
  Bayes factors, evidence counts, responsibilities, iteration counts,
  damping and convergence trace are the same at every value. Nested
  parallelism is refused: called with `n_cores > 1L` from inside an
  sibswift worker, the call aborts. Outer parallelism is not detected
  and not claimed to be – do not stack this on another parallel
  framework, a multi-threaded BLAS or a batch scheduler; see
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
  for the full note.

## Value

An object of class `sibswift_reference_check`. It contains
reference-sibling, parent, reference-bundle, and family ref_check
tables; frozen `checked_ref_sibs` and `checked_parents`; cross-family
component-ambiguity diagnostics; parent-conditioned reference-sibling
results and alternative-parent source families; reference-sibling score
matrices; background metadata; convergence diagnostics;
`error_rate_mode`, the shape of `error_rate` as this call received it
(`"scalar"` or `"marker_vector"`), captured before a scalar is expanded
to one value per marker; reference-sibling-only relationship status,
split-partition diagnostics, and bounded-enumeration metadata; and the
versioned source record required for reuse by
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).
That record (`contract`, version `"sibswift-reference-contract-v2"`)
keeps the ordered marker axis, the frozen reference genotypes, the
registered parent and reference-sibling maps (original and, under
permutation, effective), background/frequency provenance, the error rate
and its input shape, every ref_check condition, the frozen conclusions,
and — when this call was given `candidate_parents` — the full catalog
(IDs, roles, order, class, columns and genotype attributes). An
ref_check built with a catalog can be handed back to
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
together with that same catalog; the record is checked against the
call's materials before scoring, and any mismatch aborts naming the
item. An ref_check built without one cannot be paired with a catalog
afterwards. When an reference-sibling-label permutation has been
applied, the object additionally carries `permutation_applied`,
`permutation_map`, and `ref_sibs_original` (all `NULL`/`FALSE`
otherwise). The `provisional_parent_pairs` table reports, for every
`0P+kO` family, the best shared parent pair found over the
role-compatible candidate pool (typed sire x dam grid plus single-side
and double-unsampled candidates) with
`status = "PROVISIONAL_PARENT_PAIR"`, the best-vs-second log Bayes
factor, its `log(n_examined)` multiplicity penalty, the corrected
difference, the Mendelian conflict rate, `n_examined`, and
`candidate_truncated`; `0P+1O` families are not searched (a single
offspring cannot separate a true parent from a close relative) and are
marked `"INSUFFICIENT_INFORMATION"`. The table is a read-only
diagnostic: it never rewrites parent records, never changes family
status, and never enters the shared-parent structure. The `families`
table carries one row per registered family with its composition,
ref_check status, label evidence scope, `assignment_ready` verdict, and
the design §3.3.1 qualification tier: `qualification_tier` (`FORMAL`,
`RESEARCH_CANDIDATE`, `PARENT_OFFSPRING_EVIDENCE`, `EXCLUDED`) with
`exclusion_reason` and `exclusion_basis` filled for an excluded family.
The tier normally follows the reference composition. A single-parent
record with no safe, positive-weight reference sibling carrying an
observed genotype is also `PARENT_OFFSPRING_EVIDENCE`, even when
reference rows remain in its recorded composition. A `2P+0O` record can
remain `RESEARCH_CANDIDATE` when external trust makes it
assignment-ready: the tier records what the genotype evidence says, not
what the run was allowed to do. `assignment_ready` is that separate
verdict, and it holds two conditions at once: the reference authorised
the record (its own verdict, or the caller's explicit external trust
under `allow_unverified_parents = TRUE`) *and* the record can
structurally carry a label. A `1P+0O` family fails the second condition
whatever the authorisation: with one parent and no offspring evidence of
its own, its full-sib model and the corresponding half-sib model are the
same by construction (design §4.6 / §4.9). It is scored and diagnosed
and keeps competing for the family ranking, but no reference verdict
lets it write a `family_id`; when the assignment path scores it, the
non-assignment reason is `single_parent_without_offspring_evidence` (a
strict run with no eligible reference instead reports
`no_eligible_reference`). Supply the missing parent or at least one
reference sibling to make the record bindable. `external_authorised`
records the first condition on its own, so a record the structural
condition then held back still shows that the reference was willing to
clear it, and on which basis.

Read the reference status fields by their decision role.
`status = "NOT_CHECKED"` means the family was not examined under this
run's strategy; it is not a failed check. `EXCLUDED` is the
qualification tier for a family not used under this run's rules; it is
not proof of non-parentage or unrelatedness. `assignment_ready` is
structural eligibility to carry a label, not genetic validation or a
probability. `external_authorised` records caller-selected external
trust under `allow_unverified_parents = TRUE`, not approval by an
external authority and not an independent genetic result. `parent-only`
is ambiguous between `2P+0O` and `1P+0O`; read `reference_composition`
(P = genotyped parent, O = genotyped offspring reference sibling).

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md),
[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md),
[`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md),
[`print.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md),
[`print.sibswift_reference_check()`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md),
[`print.sibswift_result()`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md),
[`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md),
[`summary.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md),
[`summary.sibswift_result()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 3, n_snps = 100, seed = 1)
#> ℹ Simulating data: 3 families, 100 SNPs
#> ✔ Simulated 47 individuals x 100 markers
ref_check <- check_reference_records(
  sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  min_effective_markers = 10
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
ref_check$families[, c("family_id", "status", "assignment_ready")]
#>   family_id status assignment_ready
#> 1    FAM001   PASS             TRUE
#> 2    FAM002   PASS             TRUE
#> 3    FAM003   PASS             TRUE
```
