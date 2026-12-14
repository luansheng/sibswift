# sibswift family assignment

Perform reference-sibling-assisted parentage assignment for test
individuals. The main workflow first loads or creates a frozen
parent/reference-sibling reference check, then builds
posterior-predictive genotype distributions and ranks families using
each test individual's conditional Bayes factor and optional
pre-specified sampling priors. Frozen family-record Bayes factors remain
available as reference-check diagnostics but do not affect assignment
ranking. Mendelian conflict and reference-sibling IBS similarity remains
a diagnostic.

## Usage

``` r
assign_families(
  genotype,
  parents = NULL,
  ref_sibs = NULL,
  test_ids = NULL,
  reference_check = NULL,
  reference_policy = c("strict", "none"),
  candidate_parents = NULL,
  mating_system = NULL,
  population_af = NULL,
  error_rate = 0.01,
  family_prior = NULL,
  unknown_prior = NULL,
  top_k = 5,
  control = list(),
  backend = c("cpp", "R"),
  n_cores = 1L
)
```

## Arguments

- genotype:

  Numeric matrix (individuals x SNPs) with dosage encoding 0/1/2/NA.
  `NA` is the missing call; `NaN` is rejected.

- parents:

  Optional parent information. Supports the existing `sibswift_parents`
  object, a compatible named list, or a data frame with `family_id` plus
  available `sire_id`/`dam_id` columns.

- ref_sibs:

  Optional reference-sibling information. Supports an
  `sibswift_ref_sibs` object or a compatible data frame with
  `individual_id` and `family_id`.

- test_ids:

  Character vector of individual IDs to assign. If `NULL`, all
  individuals not in parents, reference siblings, or `candidate_parents`
  are used on the frozen path.

- reference_check:

  Optional frozen object returned by
  [`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md).
  Reuse it across test batches to keep the reference family definition
  fixed. It may be supplied together with `candidate_parents` when that
  catalog is the one the reference check was built with; the reference
  check's versioned source record is then checked item by item before
  scoring. A check built with a catalog must be reused with that same
  catalog: supplying the check alone would switch the candidate-cross
  competition off, so it is refused. When the supplied check applied a
  reference-sibling-label permutation (`permutation_applied = TRUE`),
  scoring consumes the permuted checked labels while the frozen contract
  keeps validating the original labels; this is recorded as
  `permutation_applied_scoring` in `params`.

- reference_policy:

  Reference handling policy. `"strict"` runs or reuses the reference
  check, quarantines records flagged as dangerous, and permits unflagged
  but information-limited offspring reference siblings as frozen-trust
  provisional references. `"none"` is an explicit unchecked baseline; it
  still requires at least one parent family or reference-sibling family,
  and a zero-row parent table stops with that requirement rather than a
  low-level error. A record with one genotyped parent and no reference
  sibling (`1P+0O`) is scored and diagnosed but is not assignment-ready.
  When it is scored under `"none"` or an external-trust strict check, it
  is rejected with `single_parent_without_offspring_evidence`; under a
  strict check with no eligible reference the run reports
  `no_eligible_reference`. Supply the missing parent or at least one
  reference sibling to bind such a family.

- candidate_parents:

  Optional `sibswift_candidate_parents` catalog built by
  [`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md).
  Candidate crosses compete as X nodes under the checked reference path.
  Registered families and reference siblings are still required for the
  frozen reference check.

- mating_system:

  Optional named list declaring `allow_sire_reuse` and `allow_dam_reuse`
  (both default to `FALSE`). Set a side to `TRUE` whenever registered
  sires or dams may have additional mates (registered or unregistered)
  in the cohort. See the *Mating system and single-parent resolution*
  section below.

- population_af:

  Optional named numeric vector of dosage-allele frequencies: the
  frequency of the allele counted by dosage `2`. This is not the
  `reference_allele` and not the folded minor-allele frequency. Names
  must match the marker IDs; an unnamed vector must have one value per
  marker in column order; values must lie in `[0, 1]`. An unnamed scalar
  is broadcast to every marker; a named scalar is not broadcast and must
  name every marker or the call errors. When `NULL`, frequencies are
  estimated from non-test genotype records and marked as an unvalidated
  background. After QC, subset the vector by the retained marker names.

- error_rate:

  Scalar or marker-length vector of genotype error rates in `[0, 1]`.
  Defaults to `0.01` when omitted; an explicit value, including `0.001`,
  is used unchanged. `0` requests an error-free likelihood model, not a
  missing value. With zero error an observed genotype can be impossible
  under every candidate, so a log likelihood or Bayes factor can be
  `-Inf`; a gap can be `-Inf` or `Inf`, and `-Inf - (-Inf)` is `NA`.
  These are arithmetic boundary values, not posterior probabilities. Use
  a positive rate or marker-error estimates for finite diagnostics.

- family_prior:

  Optional named probabilities for the candidate families. It must be
  supplied together with `unknown_prior`, cover the scored family IDs
  exactly, and sum with `unknown_prior` to one. One exception: on the
  `research_candidates = "exclude"` control run the vector may also name
  the records that run takes out, so that one prior written for the full
  run can be handed to both runs unchanged. Those names are accepted and
  dropped from use instead of being refused as not scored; the total is
  still read over the vector exactly as written, and the families that
  remain keep their supplied values, so a probability is never quietly
  rescaled.

- unknown_prior:

  Optional prior probability of the unsampled-family hypothesis. See
  `family_prior`.

- top_k:

  Number of top candidate families to retain (default: 5).

- control:

  Named list of validated assignment controls. Unknown, unnamed,
  duplicated, empty or misspelled entries are errors. Entries:

  - `tau_known_bf`: minimum conditional known-family versus unknown log
    Bayes factor across all candidates. Default `log(100)`. It affects
    the acceptance rule.

  - `tau_gap_bf`: minimum ranking-score gap between the leading and
    second genetically distinct families. Default `log(10)`. It affects
    the acceptance rule; with family priors it is a posterior log-score
    gap.

  - `tau_relation_bf`: minimum gap between the leading family and the
    strongest PHS, MHS or unsampled alternative. Default `log(10)`. It
    affects the relationship rejection rule.

  - `tau_resolution_bf`: minimum gap for resolving a shared-parent
    ambiguity. Default `NULL`, which uses `tau_relation_bf`. It affects
    the shared-parent rejection annotation.

  - `conflict_action`: `"flag"` (default), `"reject"` or `"off"`. The
    marker-specific upper-tail check in
    [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
    applies to the reported candidate cross or registered family with
    observed parents. Registered families and candidate crosses use
    separately estimated diagnostic error rates. `"flag"` retains the
    assignment and marks the result for review. `"reject"` refuses the
    selected family or candidate cross if its conflict count is
    excessive.

  - `max_conflict`: optional numeric conflict-rate ceiling in `[0, 1]`
    for both registered families and candidate crosses. The default
    `NULL` leaves conflict handling to `conflict_action`. A numeric
    ceiling uses fixed rejection and replaces the marker-specific check.

  - `min_effective_markers`: minimum number of non-missing markers with
    family-specific evidence. Default `20L`. It affects rejection.

  - `ref_sib_contamination`: per-marker mixture probability that a
    reference sibling observation comes from the population background
    rather than its recorded family. Default `0.01`. It changes the
    reference likelihood and therefore the evidence, not the rejection
    rule itself.

  - `research_candidates`: `"include"` (default) or `"exclude"`. It
    controls whether the zero-reference-sibling `2P+0O` and `1P+0O`
    research candidates compete. `"exclude"` is the ablation control.

  - `cross_multiplicity_correction`: `"log_n"` (default) or `"none"`. It
    adjusts the candidate-cross rejection evidence for the number of
    searched pairs. It affects candidate-cross rejection.

  - `error_consistency`: `"summary"` (default), `"marker"` or `"none"`.
    It adds the read-only post-assignment error diagnostic; it never
    changes an assignment or rejection.

  - `cluster_self_only`: logical, default `TRUE`. It enables the
    conservative cluster-self-only tier for zero-parent,
    single-reference-sibling families. It can turn an otherwise rejected
    test into an assignment with an explicit evidence scope.

  - `cluster_min_tests`: positive integer, default `3L`. Minimum number
    of test members other than the reference sibling required by the
    cluster evidence checks.

  - `single_parent_cluster_check`: logical, default `TRUE`. It requires
    tests assigned to a provisional one-parent, one-reference-sibling
    family to co-cluster with that reference sibling. Tests that fail
    this check are demoted to `REJECT` with
    `single_parent_cluster_below_threshold;`.

  - `store_full_matrices`: logical, default `FALSE`. Registered-family
    `conflict_matrix` columns are always retained; `TRUE` additionally
    keeps the full new-cross and latent-parent matrix columns. It
    changes storage, not any decision.

- backend:

  Computation backend. `"cpp"` (the default) requires the compiled
  kernel and stops with a toolchain-oriented error when the required
  symbol is not loaded, the package was compiled with relaxed
  floating-point settings (for example `-ffast-math`), or the native
  build is otherwise unavailable. `"R"` selects the pure-R numerical
  reference. Component kernels such as the candidate and H3 options
  retain their own controls; for a fully pure-R comparison, set them
  together:
  `options(sibswift.candidate_kernel = "R", sibswift.score_backend = "R", sibswift.h3_family_model = "r")`.

- n_cores:

  Number of lanes to compute in. `1L` (the default) runs the same serial
  path the function has always run; a larger value splits the stages
  that can be split into that many worker processes. Two backends can
  carry a worker: forking, where the platform has it, and a socket
  cluster, which is a set of fresh R sessions.
  `options(sibswift.parallel_backend = )` chooses between them –
  `"auto"` (the default) uses fork on Unix except macOS, and uses the
  socket cluster on macOS and Windows. `"fork"` and `"psock"` name one,
  and `"serial"` dispatches nothing. Fork is unavailable on macOS
  because a forked R process can crash when Accelerate starts worker
  threads in the child. Asking for `"fork"` where the package does not
  support it is an error, not a silent reroute. When neither backend can
  start, the call continues serially with one warning;
  `params$n_cores_requested` keeps what was asked for either way. The
  parameter is a run record: the assignment, `topk`, ties and rejection
  reasons are the same at every value, and it enters no threshold,
  ranking or rejection rule.

  sibswift checks only its own nesting. Do not stack `n_cores > 1L` on
  another parallel framework, on a multi-threaded BLAS, or on a batch
  scheduler that already runs several copies of the call: the function
  cannot detect an outer layer. Forked workers share the parent's memory
  until a page is written, and a socket worker holds its own full copy
  of everything it is sent.

## Value

An object of class `sibswift_result`, a list containing:

- schema_version:

  Integer output-structure version (`1L`).

- package_version:

  Package version that produced the result.

- assignment:

  One row per test individual. It carries the leading and second
  candidate, their conditional log Bayes factors and ranking scores,
  `family_gap_log_score` (a separation score, not a probability), parent
  and reference-sibling evidence counts, conflict and relationship
  diagnostics, and the assignment decision. Every conflict mode includes
  `conflict_expected`, `conflict_tail_p`, `conflict_flag`, and
  `review_reason`; unevaluated entries are `NA`. A fixed ceiling sets
  the flag from the observed rate without computing a tail probability.
  `assigned_family` is a label, not always a registered family ID: it
  can be a registered family ID, a `VIRTUAL:` candidate-cross label, a
  `LATENT:` latent-parent node label, or the sentinel `REJECT`. `REJECT`
  is not a family ID; read `assigned_node_type` with `assigned_family`.
  `status` is `ASSIGNED` when one candidate family carries the required
  known-family evidence and separation; `REJECT` means no candidate
  passed every applicable rule. REJECT means evidence insufficient to
  assign; UNKNOWN controls are included, and it is not an error rate or
  proof of unrelatedness. `reject_reason` names the failed rule. A
  scored `1P+0O` top family is rejected with
  `single_parent_without_offspring_evidence`; the record can be scored
  but cannot carry a family label without the missing parent or at least
  one reference sibling. `top1_log_bf`, `top1_score`,
  `family_gap_log_score`, `relation_gap_log_bf` and likelihood fields
  are natural-log units (nats), not probabilities. `conflict` is a
  Mendelian conflict proportion, not a genotyping error rate.
  `top_alternative_family` may equal the candidate family for a
  within-family PHS/MHS/FS alternative. Duplicate conditional-score,
  score, confidence and support columns are not published.

- topk:

  A named list of per-individual candidate tables with `rank`,
  `family_id`, `score`, `log_bf`, conflict, marker counts and
  relationship diagnostics. `log_bf`, `score`, `record_log_bf` and
  `family_log_prior_odds` are natural-log units (nats); `conflict` is a
  Mendelian conflict proportion, not a genotyping error rate. The
  duplicate `conditional_log_bf` column is not published.

- score_matrix, conditional_score_matrix, conflict_matrix, ibs_matrix:

  Individual-by-family matrices aligned to `individual_id` and the
  scored family axis.

- reference_family_table, reference_check, preflight,
  unknown_diagnostics, mode_table, background_metadata:

  Reference, preflight and diagnostic records used by the decision.

- params:

  Model, frequency source, frozen thresholds and actual run conditions
  (`max_conflict` records the fixed ceiling when used;
  `conflict_calibration` describes the registered-family check, and
  `cross_conflict_calibration` is recorded when candidate crosses are
  evaluated). It does not duplicate `schema_version` or
  `package_version`.

[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)
checks this structure.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a
`sibswift_assignment_summary` object, and
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
writes the public tables to CSV. The published tables remain data frames
with columns documented by
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md);
the typed summary objects are a display and inspection layer, not a
comprehensive typed accessor API for every field.

## Details

Most users only need the basic arguments: `genotype`, `parents`,
`ref_sibs`, `test_ids`, `top_k`, `error_rate`, `population_af`, the
Bayes-factor thresholds, `min_effective_markers`, `backend` and
`n_cores`. The advanced arguments change candidate sets, diagnostics or
specialized evidence and can stay at their defaults for a first
registered-family analysis.

## Study-design arguments

`genotype`, `parents`, `ref_sibs`, `test_ids`, `reference_check`,
`reference_policy`, `candidate_parents`, `mating_system`,
`population_af`, `error_rate`, `family_prior` and `unknown_prior`
describe the breeding records and the statistical model. `top_k` selects
output width; `control` holds validated decision thresholds and
diagnostics; `backend` and `n_cores` are run conditions.

## Pre-release positional-argument change

This development interface is not yet released. The argument order after
`test_ids` was intentionally changed: it is no longer the old positional
`top_k`/threshold sequence. Rewrite old positional calls with named
arguments. `top_k` remains a named argument, and decision thresholds,
special-evidence switches and storage controls belong in `control`.
There is no positional compatibility layer or deprecation wrapper in
this unreleased version.

## Mating system and single-parent resolution

Set `mating_system` to reflect the mating design. Both parent roles
default to a single mating. If a sire or dam could also have mated with
another registered or unregistered partner, set
`allow_sire_reuse = TRUE` or `allow_dam_reuse = TRUE` for that role.

A single-parent family needs at least one usable reference sibling to
support a family label. A sibling needs a weight greater than
`.Machine$double.eps` and at least one observed genotype. Reference
checking can also exclude a sibling. Without usable siblings (`1P+0O`),
the full-sib and same-side half-sib predictions coincide. A family in
this state can contribute to diagnostics and competition. If it ranks
first, the result includes `single_parent_without_offspring_evidence;`
and the test individual remains unassigned.

Reference siblings can change the predicted transmission from the
untyped mate. Even several siblings may leave it unchanged, for example
when the test individual has no observed markers in common with them.
The primary relationship contrast (`relation_gap_log_bf`) omits the
family's own same-side half-sib model under both reuse settings
(`relation_gate_scope = "SINGLE_PARENT_DEGENERATE_EXEMPT"`). With reuse
disabled, an assignment can therefore depend on the single-mating
assumption.

With reuse enabled, declared cross-family half-sib links are omitted
from the primary contrast. For an eligible leading single-parent family,
`resolution_gap_log_bf` compares that family with its own same-side
half-sib alternative and candidates sharing that parent. Failure gives
`shared_parent_unresolved;`. This reason alone cannot confirm parentage.
Offspring of a close relative of the registered parent may also receive
it. The half-sib model assumes an unrelated mate in Hardy-Weinberg
equilibrium. When the two mates are full siblings, three-quarter
siblings can receive enough support for the registered family to pass
the comparison.

## See also

Other assignment:
[`.error_consistency()`](https://luansheng.github.io/sibswift/reference/dot-error_consistency.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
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
# Simulate data and run the full pipeline
sim <- simulate_sibship_data(n_families = 3, n_snps = 100, seed = 1)
#> ℹ Simulating data: 3 families, 100 SNPs
#> ✔ Simulated 47 individuals x 100 markers

# Write temp files for reading functions
tmp_parents <- tempfile(fileext = ".csv")
write.csv(sim$parents, tmp_parents, row.names = FALSE)
parents <- read_parents(tmp_parents, sim$genotype)
#> ℹ Reading parents file: /tmp/Rtmpx9wiNy/file1f69198fe244.csv
#> ✔ Read 3 candidate families

tmp_ref_sibs <- tempfile(fileext = ".csv")
write.csv(sim$ref_sibs, tmp_ref_sibs, row.names = FALSE)
ref_sibs <- read_ref_sibs(tmp_ref_sibs, sim$genotype)
#> ℹ Reading reference-sibling file: /tmp/Rtmpx9wiNy/file1f691d879572.csv
#> ✔ Read 6 reference siblings from 3 families

result <- assign_families(sim$genotype, parents, ref_sibs)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 30 assigned, 5 not assigned (REJECT)
print(result)
#> 
#> ── sibswift Assignment Result ──────────────────────────────────────────────────
#> Total individuals: 35
#> Assigned: 30 (85.7%)
#> Not assigned (REJECT): 5 (14.3%)
#> Scored family columns: 3 (candidate columns, not registered-family count)
#> Not assigned includes UNKNOWN controls and records whose evidence did not meet
#> the assignment criteria; it is not an error rate or proof of unrelatedness.
#> Model: reference_checked_relation_predictive_v2 (cpp);
#> background=reference_records_unvalidated; top_k=5; min_log_BF=4.605;
#> min_gap=2.303

unlink(c(tmp_parents, tmp_ref_sibs))
```
