# Changes in version 0.4.0.9000 (development version)

## Breaking changes

1. **Assignment controls**: Decision thresholds, special-evidence switches,
   sparse-family checks, and matrix storage are now supplied through the
   validated `control` list in `sibswift_assign()`. The experimental
   `refinement`, `composite_score()`, and `sibswift_prototype_score()`
   interfaces were removed without compatibility aliases.

2. **Reconstruction interface**: `sibswift_reconstruct_sibs()` replaces the
   earlier experimental reconstruction interface. The old mating-system
   declaration, `"confirmed"` pair mode, and closure-policy controls were
   removed before release.

## New features

1. **Offspring-only reconstruction**: Added
   `sibswift_reconstruct_sibs()` for anonymous full-sib and direction-independent,
   block-inferred shared-parent groups. Results include individual membership,
   FS and HS group tables, diagnostics, and optional FS, FS/HS, all-pair, or no
   pair tables.

2. **Result access and export**: Assignment and reconstruction results have a
   versioned structure and package-version record. Typed `summary()` methods,
   `validate_sibswift_result()`, UTF-8 CSV export, and
   `sibswift_output_dictionary()` support inspection and reporting.

3. **Strict genotype reading**: `read_genotype(strict = TRUE)` preserves
   identifiers and rejects malformed records instead of converting invalid
   values to missing genotypes. The legacy mode now warns before masking
   invalid dosages; both modes handle UTF-8 and legacy Latin-1 identifiers.

## Improvements

1. **IBS terminology**: Reference-sibling similarity is exposed as
   `ref_sib_ibs()` and stored in `ibs_matrix`. The values are IBS similarity,
   not kinship coefficients; their numerical meaning is unchanged.

2. **Native backend selection**: Automatic mode uses native acceleration only
   when platform and numerical checks pass and otherwise uses an R reference
   path. An explicit `"cpp"` request stops when the required native path is
   unavailable rather than silently changing the requested computation.

3. **Reconstruction controls**: `control$split_exact_max` separately bounds
   exhaustive binary splitting during family refinement, while
   `control$exact_max` retains its distinct family-partition limit.

## Bug fixes

1. **Single-parent records without offspring evidence**: A scored `1P+0O`
   record now receives the specific `single_parent_without_offspring_evidence`
   rejection reason. A strict run without eligible references can instead
   report `no_eligible_reference`; neither case identifies a full-sib family.

2. **Frequency backgrounds**: `sibswift_parent_likelihood()` no longer uses
   test individuals to estimate a missing population-frequency background.
   It now requires external frequencies when no non-test records are available.

3. **Native reliability**: Native entry points now translate C++ exceptions and
   allocation failures into controlled R errors, validate array and index
   inputs, and handle interrupts without attempting a late duplicate R
   computation. Public results and model formulas are unchanged.

## Performance

1. **Larger offspring-only analyses**: Reconstruction accepts up to 9,999
   individuals when individual, working-memory, and requested-output checks
   pass. Output-size checks occur before large public pair tables are
   allocated, and large temporary matrices are released earlier.

2. **Screened search**: `control$search = "screened"` provides a reduced
   candidate search using the same scores and confirmation rules. The default
   `"unscreened"` path remains available; neither setting guarantees
   enumeration of every possible pedigree.

3. **Reduced redundant computation**: Stage 1 reuses unchanged scores and
   maintains active edges efficiently, while coordinate search reuses
   independent calculations only within a fixed candidate state. Optional
   native acceleration and bounded worker requests are also available.

## Documentation

1. **User documentation**: Rewrote the README and aligned `DESCRIPTION` with
   the three current workflows. Tutorials cover data preparation, reference
   checking, candidate-parent discovery, offspring-only reconstruction,
   performance, and result export.

2. **Interpretation limits**: Documentation now states explicitly that FS
   groups are model-accepted rather than independently confirmed pedigrees,
   and that HS groups and pair rows are block-inferred rather than independent
   pair-level half-sib tests. Input assumptions and unresolved states are also
   explained.

## License

1. **GPL-3**: Changed the package license from MIT to GPL-3, matching
   `visPedigree`. The full license text is in `LICENSE.md`.

# Changes in version 0.4.0

## Breaking changes

The concept formerly called a sibling anchor is now a **reference sibling**
(`ref_sib`), a genotyped offspring with a trusted registered family label used
as a reference for its family. This is a clean break: the old names are
removed, and no backward-compatible aliases are provided.

| Old | New |
|---|---|
| `read_anchors()` | `read_ref_sibs()` |
| `anchor_kinship()` | `ref_sib_ibs()` |
| `sibswift_anchor_trust()` | `sibswift_ref_sib_trust()` |
| argument `anchors` | argument `ref_sibs` |
| `simulate_sibswift_data(n_anchors_per_family = )` | `simulate_sibswift_data(n_ref_sibs_per_family = )` |
| `simulate_sibswift_data(anchor_mislabel_rate = )` | `simulate_sibswift_data(ref_sib_mislabel_rate = )` |
| result element `sim$anchors` | result element `sim$ref_sibs` |
| result element `sim$true_anchor_labels` | result element `sim$true_ref_sib_labels` |
| result element `check$anchors` | result element `check$ref_sibs` |
| `anchor_contamination` | `ref_sib_contamination` |
| `anchor_mislabel_prior` | `ref_sib_mislabel_prior` |
| `tau_anchor_bf` | `tau_ref_sib_bf` |
| `tau_anchor_gap_bf` | `tau_ref_sib_gap_bf` |
| `min_anchor_posterior` | `min_ref_sib_posterior` |
| `min_anchor_peers` | `min_ref_sib_peers` |
| field `anchors` | field `ref_sibs` |
| `scoring_anchors` | `scoring_ref_sibs` |
| `raw_anchors` | `raw_ref_sibs` |
| `checked_anchors` | `checked_ref_sibs` |
| `anchor_log_bf_matrix` | `ref_sib_log_bf_matrix` |
| `anchor_effective_marker_count` | `ref_sib_effective_marker_count` |
| `n_confirmed_anchors` | `n_confirmed_ref_sibs` |
| `n_flagged_anchors` | `n_flagged_ref_sibs` |
| S3 class `sibswift_anchors` | S3 class `sibswift_ref_sibs` |
| mode `trio_anchor` | mode `trio_ref_sib` |
| mode `duo_anchor` | mode `duo_ref_sib` |
| mode `sibling_anchor` | mode `ref_sib_only` |
| mode `trio_no_anchor` | mode `trio_no_ref_sib` |
| mode `duo_no_anchor` | mode `duo_no_ref_sib` |
| display `trio+anchor` | display `trio+ref_sib` |
| display `duo+anchor` | display `duo+ref_sib` |
| display `sibling-anchor` | display `ref_sib-only` |

# Changes in version 0.3.0

## Breaking changes

* The package is renamed from `aapa` to `sibswift`. Exported functions use the
  `sibswift_` prefix (`aapa_assign()` is now `sibswift_assign()`), and
  `simulate_aapa_data()` is now `simulate_sibswift_data()`.
* Public result and condition classes use the `sibswift_` prefix, for example
  `sibswift_result`, `sibswift_candidate_parents`, and
  `sibswift_parent_pairs_exceeded`.
* Option names move from `aapa.*` to `sibswift.*`, for example
  `aapa.parallel_backend` is now `sibswift.parallel_backend`.
* The persisted proof-record format tokens and the `AAPA_*` benchmark
  environment variables keep their historical spelling. They are evidence
  interfaces, not package identifiers.
* The reference-check entry point is now `sibswift_check_references()`
  (formerly `aapa_audit_references()`), and its result class is now
  `sibswift_reference_check`. The `reference_audit` argument and result field
  are now `reference_check`.

## New features

* New `sibswift_discover_parent_pairs()` exposes the existing sibswift-X candidate-pair
  kernel when only a genotyped candidate-parent roster and test offspring are
  available. It requires neither registered families nor anchors and leaves the
  zero-registration error and default X behavior of `sibswift_assign()` unchanged.
* The new `sibswift_parent_pair_discovery` result reports concrete sire and dam
  IDs, complete-search top-k, pair and relationship evidence, Mendelian
  conflict, descriptive cohort support, and `CANDIDATE` or `UNCERTAIN` status.
  It never creates a registered `family_id` or claims independent confirmation.
* Full and bounded layouts use the same candidate generation, scoring, blocking,
  and decision code. The bounded layout retains all decision-bearing summaries
  without the full test-by-candidate matrices. The public entry point always
  performs a complete search and has no `screened` mode.
* When `population_af = NULL`, frequencies are estimated only from candidate
  parents, never from test offspring or unrelated genotype rows. Small or
  incompletely observed frequency references produce explicit warnings.
* `log(n_examined)` remains a conservative pair-gap correction, not calibrated
  false-proposal control. Clean discovery does not independently validate each
  parent or replace a calibrated final parent-pair assignment.

## Improvements

* X proposals in `sibswift_assign()` and zero-registration discovery now share a
  conflict limit calibrated from `error_rate` and the robust cohort distribution
  of best-pair conflict rates. `sibswift_discover_parent_pairs()` defaults
  `max_conflict = NULL`; a numeric value overrides the calibration.
* Candidate pairs are compared with the unsampled background,
  one-parent-unsampled alternatives, and IBD-marginalized first- and
  second-degree relative alternatives. A close relative of an off-roster true
  parent is now reported as `UNCERTAIN` / non-clean instead of a clean
  `CANDIDATE` or `new_mating_candidate`.
* Relative and one-parent alternatives are evaluated even when a parent has
  only a few observed calls. Sparse parental coverage no longer suppresses the
  alternatives and cannot produce a clean `CANDIDATE`; such pairs stay
  `UNCERTAIN`. Conflict calibration excludes markers that cannot contribute to
  a test-parent conflict statistic.
* Threshold-constrained selection chooses the best pair that passes the absolute
  evidence, coverage, conflict, and relationship checks. If no pair passes, the
  raw leader is retained for inspection and the result stays non-clean.
* On large scans, relative likelihoods are evaluated only for candidate-test
  cells that pass the cheap absolute gates; small candidate sets retain
  complete diagnostics. Registered-family decisions and serial defaults are
  unchanged.
* Remaining limitation: a candidate that is genetically indistinguishable from
  the absent true parent at the observed markers (for example, an identical
  on-roster genotype copy) can still pass as `CANDIDATE`; genotype-only
  inference cannot detect the substitution. Verify parent identity and roster
  uniqueness independently.

# Changes in version 0.2.0 (historical package name: aapa)

This release note covers the stable registered-family workflow. The
development branch keeps the complete history of experimental work; that
history is not repeated here.

## Input and API hardening

* File readers preserve IDs as character strings, including leading zeros.
  Non-integer or out-of-range dosages are converted to `NA` with a warning
  before integer storage; they are never silently truncated.
* `read_parents()` accepts missing parents using `NA` IDs and marker-named
  all-`NA` genotype vectors. Candidate catalogs exclude unavailable parents,
  and default test selection excludes the candidate-parent roster.
* Public genotype entry points apply consistent ID, marker, and dosage checks.
* `composite_score()` aligns matrices by individual and family IDs even when
  their dimensions already match.
* Parent-pair keys distinguish reserved characters and missing IDs, and use
  locale-independent ordering so distinct matings cannot merge across systems.
* Package tests use ASCII-only fixture IDs.

## Stable release scope

* `aapa_assign()` provides the Static registered-family assignment path. The
  public decision is made from frozen parent and anchor evidence, and every
  test individual receives an explicit `ASSIGNED` or `REJECT` result.
* `aapa_audit_references()` audits parent records, anchor labels, and family
  identifiability before assignment. `aapa_preflight()`,
  `aapa_estimate_marker_error()`, and `qc_filter()` cover input checks,
  marker-error estimation, and quality control.
* The evidence model covers complete-parent, single-parent, sibling-anchor,
  and parent-only family records. Full-sib assignments are compared with
  paternal-half-sib, maternal-half-sib, and unsampled-family alternatives.
* A candidate-parent catalog may be supplied through `read_candidate_parents()`
  and `aapa_assign(candidate_parents = ...)`. Unregistered sire-by-dam
  combinations are reported as new-cross (X) diagnostics; they never become
  registered family labels.
* A zero-parent family with exactly one typed candidate parent can produce a
  latent-parent (L) diagnostic node. The node stays bound to the existing
  zero-parent family and does not create a new registered label.
* `cluster_self_only = TRUE` supports zero-parent, single-anchor families with
  cluster-self-only evidence. `single_parent_cluster_check = TRUE` supports
  one-parent, one-anchor families whose assigned tests must co-cluster.
* The result object keeps candidate-level evidence in `topk`, assignment
  decisions in `assignment`, and candidate summaries in
  `new_mating_candidates` and `latent_parent_nodes`.

## Migration from the development branch

* Use `refinement = "none"` for all stable analyses. Raw Joint refinement is a
  development-branch feature and is not part of this release. Calls with
  `refinement = "joint"` or a non-`NULL` `refinement_control` stop with an
  error that identifies `develop/joint-and-reconstruction`; they never fall
  back to Static assignment silently.
* The offspring-only discovery entry point (`aapa_reconstruct()`) is not part
  of this release. Stable assignment requires registered parents, sibling
  anchors, or both.
* Audits built with a candidate catalog must be reused with that same catalog.
  Passing the audit without `candidate_parents`, or pairing it with a
  different catalog, is refused before scoring.
* Audits built without a candidate catalog can still be reused across
  batches. Audits produced by older package versions keep their previous
  value comparison; rebuild an audit with a candidate catalog in this version
  to obtain the versioned source record.
* `cluster_self_only` and `single_parent_cluster_check` require the complete
  target cohort in one call. They cannot be split across independently
  finalized batches.
* `store_full_matrices = FALSE` is the default. It removes temporary X and L
  columns from the stored score matrices after decisions are made. Decisions
  and the candidate-level summary tables are unchanged; set it to `TRUE` only
  when the full matrix layout is required.
* For deterministic batch comparisons, align rows by `individual_id` and
  reset data-frame row names before calling `identical()` on decision columns
  that are invariant across batches. X support counts, cohort-support flags,
  candidate summaries, and cluster-based decisions are cohort-dependent; do
  not assume that complete result tables are identical after batching.

## Frozen audit reuse

* A frozen audit records its marker axis, reference genotypes, registered
  parent and anchor records, candidate roster, population frequencies, error
  rate, audit conditions, and per-family conclusions.
* Reuse checks compare the supplied materials with that record before any
  scoring. A mismatch stops the call and names the field, individual, or
  marker that differs. The audit is never silently re-run or switched to a
  different frequency.
* An audit built with a candidate catalog refuses reuse without the catalog,
  because dropping it would switch the X competition off.
* Reusing one frozen audit avoids rebuilding unchanged reference evidence.
  It does not make cohort-dependent X support fields or cluster-based
  decisions equivalent across different batch boundaries.

## Known limitations

* Genotypes are hard dosage calls (`0`, `1`, `2`, `NA`); genotype likelihoods
  are not supported.
* Marker evidence is conditionally independent. Linked markers or amplicon
  blocks require explicit block-aware handling.
* Unknown-family rejection depends on the supplied population-frequency
  background and on thresholds calibrated for the target population.
* Two-parent-only records require external trust because no offspring
  independently validates the mating record.
* One-parent-only records cannot identify a specific full-sib mating family.
* Families with identical parental pairs may be genetically indistinguishable
  even when their registered labels differ.
* Candidate-parent scans increase the number of comparisons. The multiplicity
  correction and the cohort-support fields must be interpreted together.
* Sparse-family labels, new-cross proposals, and latent-parent nodes carry
  weaker evidence than an independently confirmed two-parent family.
* The stable release does not include experimental joint refinement or
  offspring-only family discovery.

## Validation status

* The package includes simulation examples, numerical comparisons between the
  pure R and compiled backends, and a regression test suite covering input
  validation, scoring, decision rules, and failure paths.
* Fixed known-truth simulation conditions support the registered-family
  workflow: registered offspring are assigned or conservatively rejected, and
  held-out-family offspring are rejected rather than forced into a registered
  family.
* Field and cross-batch analyses support workflow feasibility and expose
  failure modes, but their comparison labels are not an independent biological
  gold standard.
* Independent blind controlled-mating validation and testing in a second
  species or breeding system are still required before claiming universal
  production accuracy.
