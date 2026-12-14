# ============================================================================
# assign.R — Main assignment pipeline for sibswift
# ============================================================================

#' sibswift family assignment
#'
#' Perform reference-sibling-assisted parentage assignment for test individuals. The main
#' workflow first loads or creates a frozen parent/reference-sibling reference check, then
#' builds posterior-predictive genotype distributions and ranks families using
#' each test individual's conditional Bayes factor and optional pre-specified
#' sampling priors. Frozen family-record Bayes factors remain available as
#' reference-check diagnostics but do not affect assignment ranking.
#' Mendelian conflict and reference-sibling IBS similarity remains a diagnostic.
#'
#' Most users only need the basic arguments: `genotype`, `parents`, `ref_sibs`,
#' `test_ids`, `top_k`, `error_rate`, `population_af`, the Bayes-factor
#' thresholds, `min_effective_markers`, `backend` and `n_cores`. The advanced
#' arguments change candidate sets, diagnostics or specialized evidence and can
#' stay at their defaults for a first registered-family analysis.
#'
#' @section Study-design arguments:
#'   `genotype`, `parents`, `ref_sibs`, `test_ids`, `reference_check`,
#'   `reference_policy`, `candidate_parents`, `mating_system`, `population_af`,
#'   `error_rate`, `family_prior` and `unknown_prior` describe the breeding
#'   records and the statistical model. `top_k` selects output width;
#'   `control` holds validated decision thresholds and diagnostics; `backend`
#'   and `n_cores` are run conditions.
#'
#' @section Pre-release positional-argument change:
#'   This development interface is not yet released. The argument order after
#'   `test_ids` was intentionally changed: it is no longer the old positional
#'   `top_k`/threshold sequence. Rewrite old positional calls with named
#'   arguments. `top_k` remains a named argument, and decision thresholds,
#'   special-evidence switches and storage controls belong in `control`.
#'   There is no positional compatibility layer or deprecation wrapper in this
#'   unreleased version.
#'
#' @param genotype Numeric matrix (individuals x SNPs) with dosage
#'   encoding 0/1/2/NA. `NA` is the missing call; `NaN` is rejected.
#'
#' @param parents Optional parent information. Supports the existing
#'   \code{sibswift_parents} object, a compatible named list, or a data frame with
#'   \code{family_id} plus available \code{sire_id}/\code{dam_id} columns.
#'
#' @param ref_sibs Optional reference-sibling information. Supports an
#'   \code{sibswift_ref_sibs} object or a compatible data frame with
#'   \code{individual_id} and \code{family_id}.
#'
#' @param test_ids Character vector of individual IDs to assign. If `NULL`,
#'   all individuals not in parents, reference siblings, or `candidate_parents`
#'   are used on the frozen path.
#'
#' @param reference_check Optional frozen object returned by
#'   [check_reference_records()]. Reuse it across test batches to keep the
#'   reference family definition fixed. It may be supplied together with
#'   `candidate_parents` when that catalog is the one the reference check was
#'   built with; the reference check's versioned source record is then checked
#'   item by item before scoring. A check built with a catalog must be reused
#'   with that same catalog: supplying the check alone would switch the
#'   candidate-cross competition off, so it is refused. When the supplied check
#'   applied a reference-sibling-label permutation (`permutation_applied =
#'   TRUE`), scoring consumes the permuted checked labels while the frozen
#'   contract keeps validating the original labels; this is recorded as
#'   `permutation_applied_scoring` in `params`.
#'
#' @param reference_policy Reference handling policy. `"strict"` runs or reuses
#'   the reference check, quarantines records flagged as dangerous, and permits
#'   unflagged but information-limited offspring reference siblings as
#'   frozen-trust provisional references. `"none"` is an explicit unchecked
#'   baseline; it still requires at least one parent family or reference-sibling
#'   family, and a zero-row parent table stops with that requirement rather than
#'   a low-level error. A record with one genotyped parent and no reference sibling
#'   (`1P+0O`) is scored and diagnosed but is not assignment-ready. When it is
#'   scored under `"none"` or an external-trust strict check, it is rejected
#'   with `single_parent_without_offspring_evidence`; under a strict check with
#'   no eligible reference the run reports `no_eligible_reference`. Supply the
#'   missing parent or at least one reference sibling to bind such a family.
#'
#' @param candidate_parents Optional `sibswift_candidate_parents` catalog built
#'   by [read_candidate_parents()]. Candidate crosses compete as X nodes under
#'   the checked reference path. Registered families and reference siblings are
#'   still required for the frozen reference check.
#'
#' @param mating_system Optional named list declaring `allow_sire_reuse` and
#'   `allow_dam_reuse` (both default to `FALSE`). Set a side to `TRUE` whenever
#'   registered sires or dams may have additional mates (registered or
#'   unregistered) in the cohort. See the *Mating system and single-parent
#'   resolution* section below.
#'
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies: the frequency of the allele counted by dosage `2`. This is
#'   not the `reference_allele` and not the folded minor-allele frequency.
#'   Names must match the marker IDs; an unnamed vector must have one value per
#'   marker in column order; values must lie in `[0, 1]`. An unnamed scalar is
#'   broadcast to every marker; a named scalar is not broadcast and must name
#'   every marker or the call errors. When `NULL`, frequencies are estimated
#'   from non-test genotype records and marked as an unvalidated background.
#'   After QC, subset the vector by the retained marker names.
#'
#' @param error_rate Scalar or marker-length vector of genotype error rates in
#'   `[0, 1]`. Defaults to `0.01` when omitted; an explicit value, including
#'   `0.001`, is used unchanged. `0` requests an error-free likelihood model,
#'   not a missing value.
#'   With zero error an observed genotype can be impossible under every
#'   candidate, so a log likelihood or Bayes factor can be `-Inf`; a gap can be
#'   `-Inf` or `Inf`, and `-Inf - (-Inf)` is `NA`. These are arithmetic boundary values,
#'   not posterior probabilities. Use a positive rate or marker-error estimates
#'   for finite diagnostics.
#'
#' @param family_prior Optional named probabilities for the candidate families.
#'   It must be supplied together with `unknown_prior`, cover the scored family
#'   IDs exactly, and sum with `unknown_prior` to one. One exception: on the
#'   `research_candidates = "exclude"` control run the vector may also name the
#'   records that run takes out, so that one prior written for the full run can
#'   be handed to both runs unchanged. Those names are accepted and dropped from
#'   use instead of being refused as not scored; the total is still read over
#'   the vector exactly as written, and the families that remain keep their
#'   supplied values, so a probability is never quietly rescaled.
#'
#' @param unknown_prior Optional prior probability of the unsampled-family
#'   hypothesis. See `family_prior`.
#'
#' @param top_k Number of top candidate families to retain (default: 5).
#'
#' @param control Named list of validated assignment controls. Unknown, unnamed,
#'   duplicated, empty or misspelled entries are errors. Entries:
#'   * `tau_known_bf`: minimum conditional known-family versus unknown log Bayes
#'     factor across all candidates. Default `log(100)`. It affects the
#'     acceptance rule.
#'   * `tau_gap_bf`: minimum ranking-score gap between the leading and second
#'     genetically distinct families. Default `log(10)`. It affects the
#'     acceptance rule; with family priors it is a posterior log-score gap.
#'   * `tau_relation_bf`: minimum gap between the leading family and the
#'     strongest PHS, MHS or unsampled alternative. Default `log(10)`. It
#'     affects the relationship rejection rule.
#'   * `tau_resolution_bf`: minimum gap for resolving a shared-parent
#'     ambiguity. Default `NULL`, which uses `tau_relation_bf`. It affects the
#'     shared-parent rejection annotation.
#'   * `conflict_action`: `"flag"` (default), `"reject"` or `"off"`.
#'     The marker-specific upper-tail check in [discover_parent_pairs()]
#'     applies to the reported candidate cross or registered family with
#'     observed parents. Registered families and candidate crosses use
#'     separately estimated diagnostic error rates. `"flag"` retains the
#'     assignment and marks the result for review. `"reject"` refuses the
#'     selected family or candidate cross if its conflict count is excessive.
#'   * `max_conflict`: optional numeric conflict-rate ceiling in `[0, 1]`
#'     for both registered families and candidate crosses. The default
#'     `NULL` leaves conflict handling to `conflict_action`. A numeric
#'     ceiling uses fixed rejection and replaces the marker-specific check.
#'   * `min_effective_markers`: minimum number of non-missing markers with
#'     family-specific evidence. Default `20L`. It affects rejection.
#'   * `ref_sib_contamination`: per-marker mixture probability that a reference
#'     sibling observation comes from the population background rather than its
#'     recorded family. Default `0.01`. It changes the reference likelihood and
#'     therefore the evidence, not the rejection rule itself.
#'   * `research_candidates`: `"include"` (default) or `"exclude"`. It controls
#'     whether the zero-reference-sibling `2P+0O` and `1P+0O` research
#'     candidates compete. `"exclude"` is the ablation control.
#'   * `cross_multiplicity_correction`: `"log_n"` (default) or `"none"`.
#'     It adjusts the candidate-cross rejection evidence for the number of
#'     searched pairs. It affects candidate-cross rejection.
#'   * `error_consistency`: `"summary"` (default), `"marker"` or `"none"`.
#'     It adds the read-only post-assignment error diagnostic; it never changes
#'     an assignment or rejection.
#'   * `cluster_self_only`: logical, default `TRUE`. It enables the conservative
#'     cluster-self-only tier for zero-parent, single-reference-sibling
#'     families. It can turn an otherwise rejected test into an assignment with
#'     an explicit evidence scope.
#'   * `cluster_min_tests`: positive integer, default `3L`. Minimum number of
#'     test members other than the reference sibling required by the cluster
#'     evidence checks.
#'   * `single_parent_cluster_check`: logical, default `TRUE`. It requires tests
#'     assigned to a provisional one-parent, one-reference-sibling family to
#'     co-cluster with that reference sibling. Tests that fail this check are
#'     demoted to `REJECT` with `single_parent_cluster_below_threshold;`.
#'   * `store_full_matrices`: logical, default `FALSE`. Registered-family
#'     `conflict_matrix` columns are always retained; `TRUE` additionally keeps
#'     the full new-cross and latent-parent matrix columns. It changes storage,
#'     not any decision.
#'
#' @param backend Computation backend. `"cpp"` (the default) requires the
#'   compiled kernel and stops with a toolchain-oriented error when the required
#'   symbol is not loaded, the package was compiled with relaxed floating-point
#'   settings (for example `-ffast-math`), or the native build is otherwise
#'   unavailable. `"R"` selects the pure-R numerical reference. Component
#'   kernels such as the candidate and H3 options retain their own controls;
#'   for a fully pure-R comparison, set them together:
#'   `options(sibswift.candidate_kernel = "R",
#'   sibswift.score_backend = "R", sibswift.h3_family_model = "r")`.
#'
#' @param n_cores Number of lanes to compute in. `1L` (the default) runs the
#'   same serial path the function has always run; a larger value splits the
#'   stages that can be split into that many worker processes. Two backends can
#'   carry a worker: forking, where the platform has it, and a socket cluster,
#'   which is a set of fresh R sessions. `options(sibswift.parallel_backend = )`
#'   chooses between them -- `"auto"` (the default) uses fork on Unix except
#'   macOS, and uses the socket cluster on macOS and Windows. `"fork"` and
#'   `"psock"` name one, and `"serial"` dispatches nothing. Fork is unavailable
#'   on macOS because a forked R process can crash when Accelerate starts worker
#'   threads in the child. Asking for `"fork"` where the package does not support
#'   it is an error, not a silent reroute. When neither backend can start, the call
#'   continues serially with one warning; `params$n_cores_requested` keeps what
#'   was asked for either way. The parameter is a run record: the assignment,
#'   `topk`, ties and rejection reasons are the same at every value, and it
#'   enters no threshold, ranking or rejection rule.
#'
#'   sibswift checks only its own nesting. Do not stack `n_cores > 1L` on another
#'   parallel framework, on a multi-threaded BLAS, or on a batch scheduler that
#'   already runs several copies of the call: the function cannot detect an
#'   outer layer. Forked workers share the parent's memory until a page is
#'   written, and a socket worker holds its own full copy of everything it is
#'   sent.
#'
#' @section Mating system and single-parent resolution:
#' Set `mating_system` to reflect the mating design. Both parent roles
#' default to a single mating. If a sire or dam could also have mated with
#' another registered or unregistered partner, set `allow_sire_reuse = TRUE`
#' or `allow_dam_reuse = TRUE` for that role.
#'
#' A single-parent family needs at least one usable reference sibling to
#' support a family label. A sibling needs a weight greater than
#' `.Machine$double.eps` and at least one observed genotype. Reference
#' checking can also exclude a sibling. Without usable siblings (`1P+0O`),
#' the full-sib and same-side half-sib predictions coincide. A family in
#' this state can contribute to diagnostics and competition. If it ranks
#' first, the result includes `single_parent_without_offspring_evidence;`
#' and the test individual remains unassigned.
#'
#' Reference siblings can change the predicted transmission from the untyped
#' mate. Even several siblings may leave it unchanged, for example when the
#' test individual has no observed markers in common with them.
#' The primary relationship contrast (`relation_gap_log_bf`) omits the
#' family's own same-side half-sib model under both reuse settings
#' (`relation_gate_scope = "SINGLE_PARENT_DEGENERATE_EXEMPT"`). With reuse
#' disabled, an assignment can therefore depend on the single-mating assumption.
#'
#' With reuse enabled, declared cross-family half-sib links are omitted
#' from the primary contrast. For an eligible leading single-parent family,
#' `resolution_gap_log_bf` compares that family with its own same-side
#' half-sib alternative and candidates sharing that parent. Failure gives
#' `shared_parent_unresolved;`. This reason alone cannot confirm parentage.
#' Offspring of a close relative of the registered parent may also receive it.
#' The half-sib model assumes an unrelated mate in Hardy-Weinberg equilibrium.
#' When the two mates are full siblings, three-quarter siblings can receive
#' enough support for the registered family to pass the comparison.
#'
#' @return An object of class \code{sibswift_result}, a list containing:
#' \describe{
#'   \item{schema_version}{Integer output-structure version (`1L`).}
#'   \item{package_version}{Package version that produced the result.}
#'   \item{assignment}{One row per test individual. It carries the leading and
#'     second candidate, their conditional log Bayes factors and ranking scores,
#'     `family_gap_log_score` (a separation score, not a probability), parent and
#'     reference-sibling evidence counts, conflict and relationship diagnostics,
#'     and the assignment decision. Every conflict mode includes
#'     `conflict_expected`, `conflict_tail_p`, `conflict_flag`, and
#'     `review_reason`; unevaluated entries are `NA`. A fixed ceiling sets the
#'     flag from the observed rate without computing a tail probability.
#'     `assigned_family` is a label, not always a
#'     registered family ID: it can be a registered family ID, a `VIRTUAL:`
#'     candidate-cross label, a `LATENT:` latent-parent node label, or the
#'     sentinel `REJECT`. `REJECT` is not a family ID; read
#'     `assigned_node_type` with `assigned_family`. `status` is `ASSIGNED` when
#'     one candidate family carries the required known-family evidence and
#'     separation; `REJECT` means no candidate passed every applicable rule.
#'     REJECT means evidence insufficient to assign; UNKNOWN controls are
#'     included, and it is not an error rate or proof of unrelatedness.
#'     `reject_reason` names the failed rule. A scored `1P+0O` top family is
#'     rejected with `single_parent_without_offspring_evidence`; the record can
#'     be scored but cannot carry a family label without the missing parent or
#'     at least one reference sibling. `top1_log_bf`, `top1_score`,
#'     `family_gap_log_score`, `relation_gap_log_bf` and likelihood fields are
#'     natural-log units (nats), not probabilities. `conflict` is a Mendelian
#'     conflict proportion, not a genotyping error rate.
#'     `top_alternative_family` may equal the candidate family for a
#'     within-family PHS/MHS/FS alternative. Duplicate conditional-score,
#'     score, confidence and support columns are not published.}
#'   \item{topk}{A named list of per-individual candidate tables with `rank`,
#'     `family_id`, `score`, `log_bf`, conflict, marker counts and relationship
#'     diagnostics. `log_bf`, `score`, `record_log_bf` and
#'     `family_log_prior_odds` are natural-log units (nats); `conflict` is a
#'     Mendelian conflict proportion, not a genotyping error rate. The duplicate
#'     `conditional_log_bf` column is not published.}
#'   \item{score_matrix, conditional_score_matrix, conflict_matrix,
#'     ibs_matrix}{Individual-by-family matrices aligned to `individual_id` and
#'     the scored family axis.}
#'   \item{reference_family_table, reference_check, preflight, unknown_diagnostics,
#'     mode_table, background_metadata}{Reference, preflight and diagnostic
#'     records used by the decision.}
#'   \item{params}{Model, frequency source, frozen thresholds and actual run
#'     conditions (`max_conflict` records the fixed ceiling when used;
#'     `conflict_calibration` describes the registered-family check, and
#'     `cross_conflict_calibration` is recorded when candidate crosses are
#'     evaluated). It does not duplicate `schema_version` or
#'     `package_version`.}
#' }
#' `validate_result_object()` checks this structure.
#' `summary()` returns a `sibswift_assignment_summary` object, and
#' `write_result_tables()` writes the public tables to CSV. The published
#' tables remain data frames with columns documented by
#' [result_dictionary()]; the typed summary objects are a display and
#' inspection layer, not a comprehensive typed accessor API for every field.
#' @family assignment
#' @examples
#' # Simulate data and run the full pipeline
#' sim <- simulate_sibship_data(n_families = 3, n_snps = 100, seed = 1)
#'
#' # Write temp files for reading functions
#' tmp_parents <- tempfile(fileext = ".csv")
#' write.csv(sim$parents, tmp_parents, row.names = FALSE)
#' parents <- read_parents(tmp_parents, sim$genotype)
#'
#' tmp_ref_sibs <- tempfile(fileext = ".csv")
#' write.csv(sim$ref_sibs, tmp_ref_sibs, row.names = FALSE)
#' ref_sibs <- read_ref_sibs(tmp_ref_sibs, sim$genotype)
#'
#' result <- assign_families(sim$genotype, parents, ref_sibs)
#' print(result)
#'
#' unlink(c(tmp_parents, tmp_ref_sibs))
#' @export
assign_families <- function(genotype, parents = NULL, ref_sibs = NULL,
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
                            n_cores = 1L) {
  backend <- match.arg(backend)
  # Error messages from every component inside this call name the full pure-R
  # recipe once, so an unavailable native build does not require three trials.
  recipe_context <- .native_message_context_begin()
  on.exit(.native_message_context_end(recipe_context), add = TRUE)
  .native_fp_admit(backend, "assignment")
  .native_fp_admit_score_option("assignment")
  # Public native counters describe this call, not the R session. The mark is
  # taken before any scoring or reference-check work, and the status at the end
  # subtracts it. The kernel-side session totals stay available through the
  # internal status helpers.
  native_status_marks <- .native_status_marks()
  error_rate_supplied <- !missing(error_rate)
  # The diagnostic records whether the caller passed one rate or one per marker.
  # Capture that shape before any normalization or expansion: an equal-valued
  # marker vector such as `rep(0.01, n_marker)` must stay `"marker_vector"`, and
  # value variation cannot tell the two input shapes apart.
  supplied_error_rate_mode <- .error_rate_shape(error_rate)
  .validate_genotype_matrix(genotype)
  checkmate::assert_count(n_cores, positive = TRUE)
  ctl <- .assignment_control(control)
  contamination_supplied <- "ref_sib_contamination" %in% names(control)
  tau_known_bf <- ctl$tau_known_bf
  tau_gap_bf <- ctl$tau_gap_bf
  tau_relation_bf <- ctl$tau_relation_bf
  tau_resolution_bf <- ctl$tau_resolution_bf
  conflict_policy <- .conflict_policy( # nolint: object_usage_linter. # Defined in cross_competition.R.
    ctl$max_conflict,
    ctl$conflict_action
  )
  max_conflict <- conflict_policy$limit
  min_effective_markers <- ctl$min_effective_markers
  ref_sib_contamination <- ctl$ref_sib_contamination
  research_candidates <- ctl$research_candidates
  cross_multiplicity_correction <- ctl$cross_multiplicity_correction
  error_consistency <- ctl$error_consistency
  cluster_self_only <- ctl$cluster_self_only
  cluster_min_tests <- ctl$cluster_min_tests
  single_parent_cluster_check <- ctl$single_parent_cluster_check
  store_full_matrices <- ctl$store_full_matrices
  request_conflict_probability <- error_consistency != "none"
  checkmate::assert_character(test_ids, null.ok = TRUE, any.missing = FALSE)
  checkmate::assert_count(top_k, positive = TRUE)
  mating_system <- .normalize_mating_system(mating_system)
  reference_policy <- match.arg(reference_policy)
  # Design §4.6.4.4 path b2: the bounded X layout is the default result
  # layout. `store_full_matrices = TRUE` keeps the b1 full matrices.
  bounded_x <- .use_bounded_layout(store_full_matrices, candidate_parents)
  # Design section 4.6.5: `full` is the default and leaves every existing
  # result unchanged. `screened` only exists on the bounded layout, whose
  # per-test block state is what a sparse pair set needs; asking for it on a
  # layout that would assemble the full candidate rectangle is refused rather
  # than silently ignored.
  x_scope <- .x_scope()
  .x_scope_layout(x_scope, bounded_x)
  .check_reference_args(reference_policy, reference_check)
  .check_cross_args(
    candidate_parents = candidate_parents,
    reference_check = reference_check,
    reference_policy = reference_policy,
    n_markers = ncol(genotype),
    marker_ids = colnames(genotype)
  )
  n_cores_requested <- as.integer(n_cores)
  .parallel_guard(n_cores_requested, "assign_families()")
  n_cores <- .resolve_cores(n_cores_requested)
  .parallel_hint_cores(n_cores)

  # Design section 6.2: when this call will build its own ref_check, refuse a
  # parent-pair grid larger than the reference check's own default instead of silently
  # truncating a comparison the caller never asked to bound. A supplied ref_check
  # carries its own limit; a truncated one is reported after the run completes.
  internal_pair_limit <- .internal_pair_limit(
    reference_policy, reference_check
  )
  input <- .prepare_assign_input(
    genotype,
    parents,
    ref_sibs,
    test_ids,
    candidate_parents = candidate_parents,
    max_parent_pairs = internal_pair_limit,
    min_effective_markers = min_effective_markers
  )
  parent_entries <- input$parent_entries
  ref_sib_table <- input$ref_sib_table
  test_ids <- input$test_ids
  preflight <- input$preflight

  # Upper bound on the width of the dispatch axis: the largest of the test
  # individuals, families, reference siblings, and candidate columns the X candidate scan
  # may spread across. The first dispatch uses it to size the cluster and
  # keeps that size to the end (`.parallel_scope_begin()`'s
  # `axis_bound`), so a request for 64 lanes with only 3 families does not
  # leave a room full of idle workers; conversely, an early narrow axis
  # (say 1 test individual, 1 family, 0 reference siblings) does not pin a later X scan
  # with many blocks to the same small cluster.
  saved_workers <- .parallel_scope_begin(
    n_cores,
    axis_bound = max(
      length(test_ids),
      length(parent_entries),
      nrow(ref_sib_table),
      .cross_scan_axis(candidate_parents, parent_entries)
    )
  )
  on.exit(.parallel_scope_end(saved_workers), add = TRUE)
  .parallel_outer_hint(n_cores)

  .check_candidate_overlap(test_ids, candidate_parents, reference_check)

  resolved_references <- .resolve_references(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    test_ids = test_ids,
    reference_check = reference_check,
    reference_policy = reference_policy,
    population_af = population_af,
    error_rate = error_rate,
    error_rate_supplied = error_rate_supplied,
    ref_sib_contamination = ref_sib_contamination,
    contamination_supplied = contamination_supplied,
    min_effective_markers = min_effective_markers,
    allow_no_ready = TRUE,
    candidate_parents = candidate_parents,
    n_cores = n_cores_requested
  )
  references <- .prepare_scoring_refs(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    references = resolved_references,
    reference_policy = reference_policy,
    allow_provisional_families = TRUE,
    allow_empty = TRUE,
    research_candidates = research_candidates
  )
  # Design section 2.5 separates two zero-family conditions. The scoring set
  # can include safe provisional families; the public contract counts only
  # families this Static run may actually bind. The zero-reference-sibling research
  # candidates of design 3.3.1 can be scored without making a label eligible.
  eligible_family_count <- sum(references$families$assignment_ready)
  no_eligible_reference <- eligible_family_count == 0L
  reference_check <- references$ref_check
  scoring_parents <- references$parents
  scoring_ref_sibs <- references$ref_sibs
  scoring_ref_sibs <- .drop_empty_ref_sibs(scoring_ref_sibs)
  reference_family_table <- references$families
  assignment_background <- references$background
  resolved_population_af <- references$background$population_af
  error_rate <- references$error_rate
  # Without a supplied rate, the frozen ref_check carries the shape it recorded
  # before expanding its own copy. An ref_check created before that field existed
  # only offers the expanded vector; the shape is then inferred from its length
  # and flagged in `error_rate_mode_note`. Without a reference check the default scalar
  # was used.
  error_rate_mode_record <- .ec_input_mode(
    supplied = error_rate_supplied,
    supplied_mode = supplied_error_rate_mode,
    reference_check = reference_check
  )
  error_rate_mode <- error_rate_mode_record$mode
  error_rate_mode_note <- error_rate_mode_record$note
  ref_sib_contamination <- references$ref_sib_contamination

  # A legally formed input whose ref_check leaves no family eligible for scoring
  # returns a complete rejection result instead of aborting (design 2.5).
  # Two conditions are read apart: no scorable candidate produces an `N x 0`
  # result, while a scored candidate that cannot bind still receives its
  # candidate-level verdict. Only the former replaces placeholder reason tokens.
  no_scoring_reference <- nrow(reference_family_table) == 0L

  cli::cli_alert_info("Step 2/5: Building family posterior-predictive models...")
  predictive <- if (no_scoring_reference) {
    .empty_predictive_scores(
      genotype = genotype,
      test_ids = test_ids,
      population_af = resolved_population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination
    )
  } else {
    .family_predictive_scores(
      genotype = genotype,
      parents = scoring_parents,
      ref_sibs = scoring_ref_sibs,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = resolved_population_af,
      ref_sib_contamination = ref_sib_contamination,
      backend = backend,
      n_cores = n_cores,
      request_conflict_probability = request_conflict_probability
    )
  }
  predictive <- .apply_topology_gate(
    predictive = predictive,
    parents = scoring_parents,
    mating_system = mating_system
  )
  predictive$background_metadata <- list(
    frequency_source = assignment_background$frequency_source,
    sample_ids = assignment_background$sample_ids,
    marker_ids = colnames(genotype)
  )
  mode_table <- predictive$mode_table
  conditional_score_mat <- predictive$log_bf_matrix
  family_ids <- colnames(conditional_score_mat)
  record_log_bf <- predictive$record_log_bf[family_ids]
  mode_table <- mode_table[match(family_ids, mode_table$family_id), , drop = FALSE]
  reference_family_table <- reference_family_table[
    match(family_ids, reference_family_table$family_id),
    ,
    drop = FALSE
  ]
  reference_family_table <- .joint_family_fields(
    reference_family_table
  )
  # Design 4.6.3 control run: a named `family_prior` written for the full
  # reference still names the candidates this run took out, so the strict name
  # check below is told which names the control itself removed.
  droppable_ids <- .control_drop_priors(
    research_candidates = research_candidates,
    family_prior = family_prior,
    family_ids = family_ids,
    resolved_references = resolved_references,
    parent_entries = parent_entries
  )
  prior <- .prepare_priors(
    family_ids = family_ids,
    family_prior = family_prior,
    unknown_prior = unknown_prior,
    droppable_ids = droppable_ids
  )
  cross_competition <- .assign_cross_setup(
    candidate_parents = candidate_parents,
    genotype = genotype,
    parent_entries = parent_entries,
    reference_check = reference_check,
    predictive = predictive,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    prior = prior,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = resolved_population_af,
    backend = backend,
    multiplicity_correction = cross_multiplicity_correction,
    bounded = bounded_x,
    top_k = top_k,
    mating_system = mating_system,
    n_cores = n_cores,
    x_scope = x_scope,
    tau_pair_gap = tau_gap_bf
  )
  cross_competition <- .calibrate_cross(
    cross_competition, genotype, test_ids, error_rate, resolved_population_af, backend,
    tau_known_bf, tau_relation_bf, min_effective_markers, max_conflict, n_cores
  )
  x_state <- NULL
  if (!is.null(cross_competition)) {
    predictive <- cross_competition$predictive
    mode_table <- cross_competition$mode_table
    reference_family_table <- cross_competition$reference_family_table
    prior <- cross_competition$prior
    conditional_score_mat <- predictive$log_bf_matrix
    family_ids <- colnames(conditional_score_mat)
    record_log_bf <- predictive$record_log_bf[family_ids]
    x_state <- .cross_state_of(cross_competition)
  }
  latent_competition <- .assign_latent_setup( # nolint: object_usage_linter.
    candidate_parents = candidate_parents,
    genotype = genotype,
    reference_check = reference_check,
    parent_entries = parent_entries,
    scoring_ref_sibs = scoring_ref_sibs,
    raw_ref_sibs = ref_sib_table,
    predictive = predictive,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    prior = prior,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = resolved_population_af,
    ref_sib_contamination = ref_sib_contamination,
    backend = backend,
    mating_system = mating_system,
    n_cores = n_cores,
    x_state = x_state
  )
  latent_applied <- .apply_latent_competition(
    latent_competition = latent_competition,
    predictive = predictive,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    prior = prior
  )
  predictive <- latent_applied$predictive
  mode_table <- latent_applied$mode_table
  reference_family_table <- latent_applied$reference_family_table
  prior <- latent_applied$prior
  conditional_score_mat <- predictive$log_bf_matrix
  family_ids <- colnames(conditional_score_mat)
  # In the bounded layout the X IDs are not matrix columns, but their records
  # still carry `record_log_bf` (= NA, as in the full layout); keep them so the
  # X top-k rows publish the same value. The public order stays the full
  # layout's registered, X, latent order, so both layouts return the same named
  # vector.
  record_ids <- .public_record_ids(
    family_ids, x_state, cross_competition$registered_family_ids
  )
  record_log_bf <- predictive$record_log_bf[record_ids]
  score_mat <- .decision_score(
    conditional_score_mat,
    prior$family_log_odds
  )
  decision_score_mat <- .cross_gate_scores(score_mat, cross_competition)
  effective_mat <- predictive$effective_marker_count
  reliability_mat <- .predictive_reliability(
    effective_marker_count = effective_mat,
    mode_table = mode_table
  )
  # Design §4.6.4.4: with a prior enabled the posterior is normalized over the
  # original column order (registered, X blocks, latent nodes, unknown). The
  # bounded layout keeps no X matrix, so a second pass replays that order and
  # accumulates with compensation per test. Without a prior the two posterior
  # columns stay NA and no second pass runs.
  posterior <- .bounded_posterior(
    x_state = x_state,
    prior = prior,
    cross_competition = cross_competition,
    family_ids = family_ids,
    score_mat = score_mat,
    genotype = genotype,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = resolved_population_af,
    backend = backend,
    n_cores = n_cores
  )
  cli::cli_alert_info("Step 3/5: Computing diagnostic conflict and reference-sibling matrices...")
  diagnostics <- .assignment_diagnostics(
    genotype = genotype,
    parents = scoring_parents,
    ref_sibs = scoring_ref_sibs,
    test_ids = test_ids,
    family_ids = family_ids,
    backend = backend
  )
  conflict_mat <- diagnostics$conflict
  conflict_effective_mat <- diagnostics$conflict_effective
  ibs_mat <- diagnostics$ibs
  conflict_augmented <- .cross_conflict_augment(
    conflict_mat,
    conflict_effective_mat,
    cross_competition
  )
  conflict_mat <- conflict_augmented$conflict
  conflict_effective_mat <- conflict_augmented$conflict_effective

  cli::cli_alert_info("Step 4/5: Computing explicit known-vs-unknown diagnostics...")
  unknown_state <- x_state
  if (!is.null(cross_competition) &&
      !is.null(cross_competition$cross$state_raw)) {
    unknown_state <- cross_competition$cross$state_raw
  }
  unknown_diag <- .unknown_diagnostics(
    no_scoring_reference = no_scoring_reference,
    x_state = unknown_state,
    conditional_score_mat = conditional_score_mat,
    test_ids = test_ids
  )

  cli::cli_alert_info("Step 5/5: Applying stable top-k and rejection rules...")
  decision_family_table <- reference_family_table
  decisions <- .decide_assignments(
    test_ids = test_ids,
    family_ids = family_ids,
    top_k = top_k,
    score_mat = decision_score_mat,
    conditional_score_mat = conditional_score_mat,
    effective_mat = effective_mat,
    reliability_mat = reliability_mat,
    conflict_mat = conflict_mat,
    conflict_effective_mat = conflict_effective_mat,
    mode_table = mode_table,
    reference_family_table = decision_family_table,
    record_log_bf = record_log_bf,
    prior = prior,
    min_effective_markers = min_effective_markers,
    tau_known_bf = tau_known_bf,
    tau_gap_bf = tau_gap_bf,
    max_conflict = max_conflict,
    backend = backend,
    n_cores = n_cores,
    x_state = x_state,
    posterior = posterior
  )
  # Design section 4.6.5.5, decision-entry check: a test whose omitted
  # combinations can still change the verdict is refused before the relation,
  # resolution and single-parent stages consume the binding. The red line this
  # protects is `screened` assignments being a subset of the full run's; a row
  # that cannot be proven is not published.
  scope_entry <- .x_scope_entry(
    assignment = decisions$assignment,
    cross_competition = cross_competition,
    x_scope = x_scope
  )
  decisions$assignment <- scope_entry$assignment
  decisions <- .apply_relation_decision(
    decisions = decisions,
    predictive = predictive,
    tau_relation_bf = tau_relation_bf,
    min_effective_markers = min_effective_markers,
    tau_resolution_bf = tau_resolution_bf,
    resolution_context = .resolution_gate_context(
      predictive = predictive,
      parents = scoring_parents,
      cross_competition = cross_competition,
      latent_competition = latent_competition,
      reference_family_table = decision_family_table
    ),
    cross_competition = cross_competition
  )
  cross_final <- .finalize_cross_decisions(
    decisions = decisions,
    cross_competition = cross_competition,
    score_mat = score_mat,
    tau_gap_bf = tau_gap_bf,
    min_cohort_support = 2L
  )
  if (conflict_policy$gof && !is.null(cross_competition)) {
    cross_final <- .cross_conflict_review( # nolint: object_usage_linter. # Defined in cross_competition.R.
      cross_final, genotype, resolved_population_af, error_rate, min_effective_markers, conflict_policy$action
    )
  }
  decisions <- cross_final$decisions
  cross_clean <- cross_final$clean_x_top1
  decisions <- .finalize_latent_decision(
    decisions = decisions,
    latent_competition = latent_competition
  )
  decisions$assignment <- .provisional_annotation(
    decisions$assignment,
    reference_check
  )
  # SPC and CSO share the Static post-processing chain, including an empty
  # initial scoring result.
  spc_tier <- .spc_tier_or_null(
    enabled = single_parent_cluster_check,
    skip = FALSE,
    assignment = decisions$assignment,
    genotype = genotype,
    ref_sib_table = ref_sib_table,
    reference_check = reference_check,
    population_af = resolved_population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    min_effective_markers = min_effective_markers,
    min_tests = cluster_min_tests
  )
  decisions$assignment <- spc_tier$assignment
  cluster_tier <- .cso_tier_or_null(
    enabled = cluster_self_only,
    skip = FALSE,
    assignment = decisions$assignment,
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    reference_check = reference_check,
    predictive = predictive,
    conditional_score_mat = conditional_score_mat,
    conflict_mat = conflict_mat,
    conflict_effective_mat = conflict_effective_mat,
    effective_mat = effective_mat,
    reference_family_table = decision_family_table,
    error_rate = error_rate,
    population_af = resolved_population_af,
    ref_sib_contamination = ref_sib_contamination,
    tau_known_bf = tau_known_bf,
    tau_relation_bf = tau_relation_bf,
    min_effective_markers = min_effective_markers,
    max_conflict = max_conflict,
    min_tests = cluster_min_tests
  )
  decisions$assignment <- cluster_tier$assignment
  # Design section 4.6.5.5, publish check: after SPC/CSO/L every binding is
  # re-read against its certificate. A latent or shared-parent binding needs
  # an exact scan, because the omitted pairs can move the competitor maxima
  # those stages compare against; when any binding is refused, every SPC/CSO
  # target family is refused with it, since its pool is no longer the one the
  # full run would have formed.
  scope_publish <- .x_scope_publish(
    entry = scope_entry,
    assignment = decisions$assignment,
    cross_competition = cross_competition,
    x_scope = x_scope,
    predictive = predictive,
    reference_check = reference_check,
    ref_sib_table = ref_sib_table,
    scored_family_ids = colnames(conditional_score_mat),
    single_parent = single_parent_cluster_check,
    cluster_self = cluster_self_only
  )
  decisions$assignment <- scope_publish$assignment
  assignment <- .ensure_conflict_diagnostics( # nolint: object_usage_linter. # Defined in assign_decisions.R.
    decisions$assignment
  )
  registered_calibration <- NULL
  conflict_refused_ids <- conflict_refused_family <- character(0)
  if (conflict_policy$action != "off") {
    review <- .registered_conflict_review( # nolint: object_usage_linter. # Defined in assign_decisions.R.
      assignment, genotype, scoring_parents, resolved_population_af, error_rate,
      min_effective_markers, conflict_policy$action,
      latent_competition = latent_competition,
      max_conflict = max_conflict,
      conflict_mat = conflict_mat,
      conflict_effective_mat = conflict_effective_mat
    )
    assignment <- review$assignment
    registered_calibration <- review$calibration
    conflict_refused_ids <- review$refused_ids
    conflict_refused_family <- review$refused_family
  }
  topk_list <- decisions$topk
  background_model_id <- paste0(
    "background-",
    .contract_hash(list(
      frequency_source = predictive$background_metadata$frequency_source,
      sample_ids = predictive$background_metadata$sample_ids,
      marker_ids = predictive$background_metadata$marker_ids,
      population_af = predictive$population_af
    ))
  )
  assignment$background_model_id <- background_model_id
  assignment$calibration_id <- NA_character_
  assignment$known_vs_unknown_log_bf <- assignment$known_vs_unknown_llr
  assignment$route_used <- "STATIC"
  assignment$route_fallback <- FALSE
  cli::cli_alert_success(sprintf(
    "Assignment finished: %d assigned, %d not assigned (REJECT)",
    sum(assignment$status == "ASSIGNED"),
    sum(assignment$status == "REJECT")
  ))

  result <- list(
    schema_version = .sibswift_schema_version,
    package_version = .pkg_version(),
    assignment = assignment,
    topk = topk_list,
    conflict_matrix = conflict_mat,
    conflict_effective_marker_count = conflict_effective_mat,
    ibs_matrix = ibs_mat,
    predictive_loglik_matrix = predictive$predictive_loglik_matrix,
    paternal_half_sib_loglik_matrix = predictive$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik_matrix = predictive$maternal_half_sib_loglik_matrix,
    relation_gap_matrix = predictive$relation_gap_matrix,
    relationship_alternative_loglik = predictive$relationship_alternative_loglik,
    top_alternative_relationship = predictive$top_alternative_relationship,
    top_alternative_family = predictive$top_alternative_family,
    shared_parent_annotation = predictive$shared_parent_annotation,
    background_loglik = predictive$background_loglik,
    effective_marker_count = effective_mat,
    effective_block_count = matrix(
      NA_integer_,
      nrow = nrow(effective_mat),
      ncol = ncol(effective_mat),
      dimnames = dimnames(effective_mat)
    ),
    relationship_effective_marker_count =
      predictive$relationship_effective_marker_count,
    conditional_score_matrix = conditional_score_mat,
    record_log_bf = record_log_bf,
    reliability_matrix = reliability_mat,
    score_matrix = score_mat,
    unknown_diagnostics = unknown_diag,
    preflight = preflight,
    reference_check = reference_check,
    reference_family_table = reference_family_table,
    mode_table = mode_table,
    background_metadata = predictive$background_metadata,
    params = list(
      model = "reference_checked_relation_predictive_v2",
      conditional_model = "latent_parent_relationship_predictive_v2",
      family_record_model = "shared_latent_parent_record_bf_v1",
      block_mode = "not_available",
      block_provenance = "No marker-to-block mapping was supplied to the assignment workflow.",
      background_model_id = background_model_id,
      calibration_id = NA_character_,
      reference_policy = reference_policy,
      # Design 4.6.3 control run: which side of the ablation this run is on. It
      # sits beside `reference_policy` because both say what was handed to the
      # algorithm rather than what the data holds, and it is the one field the
      # control run and the full run are allowed to differ in (1850-1855).
      research_candidates = research_candidates,
      permutation_applied_scoring = !is.null(reference_check) &&
        isTRUE(reference_check$permutation_applied),
      top_k = top_k,
      tau_known_bf = tau_known_bf,
      tau_gap_bf = tau_gap_bf,
      tau_relation_bf = tau_relation_bf,
      tau_resolution_bf = tau_resolution_bf,
      max_conflict = max_conflict,
      conflict_action = conflict_policy$action,
      conflict_mode = if (conflict_policy$action == "off") "off" else conflict_policy$mode,
      conflict_calibration = registered_calibration,
      min_effective_markers = min_effective_markers,
      error_rate = error_rate,
      population_af = predictive$population_af,
      background_frequency_source = predictive$background_metadata$frequency_source,
      ref_sib_contamination = ref_sib_contamination,
      family_prior = prior$family_prior,
      unknown_prior = prior$unknown_prior,
      mating_system = mating_system,
      candidate_parents_used = !is.null(candidate_parents),
      backend = backend,
      backend_used = predictive$backend_used,
      # Run record only: `n_cores` is the widest dispatch this call actually
      # made (`1L` when it ran serially), counting a stage that ran inside it,
      # beside the value the caller asked for. Neither carries into any decision
      # rule (design 10.5.5, item 1).
      n_cores = .parallel_workers_used(),
      n_cores_requested = n_cores_requested
    )
  )
  result <- .attach_cross_results(
    result = result,
    cross_competition = cross_competition,
    cross_clean = cross_clean,
    candidate_parents = candidate_parents,
    genotype = genotype,
    mode_table = mode_table,
    scoring_ref_sibs = scoring_ref_sibs,
    reference_check = reference_check,
    error_rate = error_rate,
    population_af = resolved_population_af,
    backend = backend,
    multiplicity_correction = cross_multiplicity_correction,
    n_cores = n_cores
  )
  if (conflict_policy$gof || conflict_policy$action == "off") {
    result$params$cross_max_conflict <- NULL
    result$params$cross_conflict_calibration <- cross_final$conflict_calibration
  }
  result <- .attach_latent_results(
    result = result,
    latent_competition = latent_competition,
    candidate_parents = candidate_parents
  )
  # Design section 4.2.2 "pre-slim observation copy": the diagnostic's observed
  # side must read the conflict matrices as they stand before
  # `.slim_node_matrices()` drops the X/L candidate columns. The copy is a
  # local object -- it never enters the result -- and the published matrices
  # still follow `store_full_matrices`.
  observation <- .ec_observation_copy(
    result = result,
    enabled = error_consistency != "none"
  )
  result$params$store_full_matrices <- store_full_matrices
  result$params$x_layout <- .x_layout(
    candidate_parents, cross_competition, bounded_x
  )
  result <- .slim_node_matrices(
    result = result,
    cross_competition = cross_competition,
    latent_competition = latent_competition,
    store_full_matrices = store_full_matrices
  )
  # Design section 4.6.5.5: the publish check is the last word. Any SPC/CSO
  # binding it refused must leave the diagnostics too, or the same result would
  # publish a REJECT row next to a tier that still counts it as assigned.
  reconciled <- .assignment_reconcile_stages( # nolint: object_usage_linter. # Defined in x_scope.R.
    assignment = result$assignment,
    cluster_tier = cluster_tier,
    spc_tier = spc_tier,
    refused_ids = scope_publish$refused_ids,
    refused_family = scope_publish$refused_family
  )
  reconciled <- .assignment_reconcile_stages( # nolint: object_usage_linter. # Defined in x_scope.R.
    assignment = result$assignment,
    cluster_tier = reconciled$cluster_tier,
    spc_tier = reconciled$spc_tier,
    refused_ids = conflict_refused_ids,
    refused_family = conflict_refused_family,
    outcome = "CONFLICT_EXCESS"
  )
  cluster_tier <- reconciled$cluster_tier
  spc_tier <- reconciled$spc_tier
  result <- .cso_attach(result, cluster_tier$diagnostics)
  result <- .spc_attach(result, spc_tier$diagnostics)
  # Stage S4: normalise the empty reference only after the shared chain has run,
  # and only for rows the chain left without usable assignment evidence.
  if (no_eligible_reference) {
    result <- .apply_empty_ref_contract(
      result,
      eligible_family_count = eligible_family_count,
      empty_scoring_set = no_scoring_reference
    )
  }
  # Stage S5: single choke point for the public column layout.
  result$assignment <- .canonical_assign_cols(result$assignment)
  # The post-assignment diagnostic reads the same references and predictive
  # model that produced the published Static conflict matrix.
  result <- .ec_append(
    result = result,
    mode = error_consistency,
    scoring_parents = scoring_parents,
    predictive = predictive,
    genotype = genotype,
    error_rate = error_rate,
    error_rate_mode = error_rate_mode,
    error_rate_mode_note = error_rate_mode_note,
    observation = observation
  )
  # Native status is published last so its counters include every native call
  # this assignment made. The mark turns session totals into run-scoped counts;
  # repeated identical calls therefore publish identical `params`.
  result$params$native_status <- .assign_native_status(native_status_marks)
  # Design section 6.2: a truncated parent-pair comparison is reported once,
  # after the result is complete, so it never passes as a finished ref_check.
  result$topk <- lapply(result$topk, .canonical_topk_cols)
  .warn_truncated_grid(reference_check)
  class(result) <- "sibswift_result"
  validate_result_object(result)
  result
}

# Merge the validated assignment control list. The public signature keeps the
# study-design arguments; thresholds, diagnostics and storage switches live
# here. Unknown, unnamed, missing or duplicated names are refused rather than
# silently ignored.
.assignment_control <- function(control = list()) {
  allowed <- c(
    "tau_known_bf", "tau_gap_bf", "tau_relation_bf", "tau_resolution_bf",
    "max_conflict", "conflict_action", "min_effective_markers", "ref_sib_contamination",
    "research_candidates", "cross_multiplicity_correction", "error_consistency",
    "cluster_self_only", "cluster_min_tests", "single_parent_cluster_check",
    "store_full_matrices"
  )
  if (!is.list(control) || is.object(control)) {
    cli::cli_abort("`control` must be a named list.")
  }
  nms <- names(control)
  if (length(control)) {
    invalid <- is.null(nms) || anyNA(nms) || any(!nzchar(nms)) ||
      anyDuplicated(nms) || any(!nms %in% allowed)
    if (invalid) {
      cli::cli_abort(c(
        "`control` contains an unknown, empty, missing or duplicated entry.",
        "x" = "Allowed entries: {.val {allowed}}."
      ))
    }
  }
  out <- list(
    tau_known_bf = log(100), tau_gap_bf = log(10), tau_relation_bf = log(10),
    tau_resolution_bf = NULL, max_conflict = NULL, conflict_action = NULL, min_effective_markers = 20L,
    ref_sib_contamination = 0.01, research_candidates = "include",
    cross_multiplicity_correction = "log_n", error_consistency = "summary",
    cluster_self_only = TRUE, cluster_min_tests = 3L,
    single_parent_cluster_check = TRUE, store_full_matrices = FALSE
  )
  out[nms] <- control[nms]
  checkmate::assert_number(out$tau_known_bf, finite = FALSE)
  checkmate::assert_number(out$tau_gap_bf, finite = FALSE)
  checkmate::assert_number(out$tau_relation_bf, finite = FALSE)
  checkmate::assert_number(out$tau_resolution_bf, finite = FALSE, null.ok = TRUE)
  checkmate::assert_count(out$min_effective_markers)
  checkmate::assert_number(out$ref_sib_contamination, lower = 0, upper = 1)
  out$research_candidates <- match.arg(out$research_candidates, c("include", "exclude"))
  out$cross_multiplicity_correction <- match.arg(out$cross_multiplicity_correction, c("log_n", "none"))
  out$error_consistency <- match.arg(out$error_consistency, c("summary", "marker", "none"))
  checkmate::assert_flag(out$cluster_self_only)
  checkmate::assert_count(out$cluster_min_tests, positive = TRUE)
  checkmate::assert_flag(out$single_parent_cluster_check)
  checkmate::assert_flag(out$store_full_matrices)
  out$tau_resolution_bf <- if (is.null(out$tau_resolution_bf)) {
    out$tau_relation_bf
  } else {
    out$tau_resolution_bf
  }
  out
}

# Design section 6.2: the limit the internal ref_check will use for the
# parent-pair grid, or `NULL` when this call does not build that ref_check. The
# value is read from `check_reference_records()` so the precheck cannot drift
# from the default the reference check actually applies.
.internal_pair_limit <- function(reference_policy, reference_check) {
  if (!identical(reference_policy, "strict") || !is.null(reference_check)) {
    return(NULL)
  }
  eval(
    formals(check_reference_records)$max_parent_pairs,
    envir = environment(check_reference_records)
  )
}

.normalize_mating_system <- function(mating_system) {
  if (is.null(mating_system)) {
    mating_system <- list()
  }
  checkmate::assert_list(mating_system, names = "unique")
  unknown_fields <- setdiff(
    names(mating_system),
    c("allow_sire_reuse", "allow_dam_reuse")
  )
  if (length(unknown_fields) > 0L) {
    cli::cli_abort(c(
      "`mating_system` only supports `allow_sire_reuse` and `allow_dam_reuse`.",
      "x" = "Unknown fields: {.val {unknown_fields}}"
    ))
  }
  allow_sire_reuse <- if (is.null(mating_system$allow_sire_reuse)) {
    FALSE
  } else {
    mating_system$allow_sire_reuse
  }
  allow_dam_reuse <- if (is.null(mating_system$allow_dam_reuse)) {
    FALSE
  } else {
    mating_system$allow_dam_reuse
  }
  checkmate::assert_flag(allow_sire_reuse)
  checkmate::assert_flag(allow_dam_reuse)
  list(
    allow_sire_reuse = allow_sire_reuse,
    allow_dam_reuse = allow_dam_reuse
  )
}

# Pairwise (bisection) summation. `sum()` and `rowSums()` accumulate in the
# platform's long double on x86 but in plain double where long double is
# double (aarch64 macOS), so a total whose exact value is representable can
# land one ulp below it there. A bisection tree uses only IEEE double
# additions: the tree, the rounding and therefore the result are the same on
# every platform. It is used where a total is compared against a fixed
# boundary; the posterior denominator uses `.blockwise_sum()` instead,
# because a full bisection there would cost hundreds of R calls per row.
.pairwise_sum <- function(values, first = 1L, last = length(values)) {
  if (first > last) {
    return(0)
  }
  if (first == last) {
    return(values[[first]])
  }
  middle <- first + (last - first) %/% 2L
  .pairwise_sum(values, first, middle) +
    .pairwise_sum(values, middle + 1L, last)
}



# Sum a vector in short blocks and combine the block totals with a bisection
# tree. `sum()` still runs in the platform's accumulator inside a block, but a
# block is at most 1,024 terms, so that difference is bounded by about 1e-13
# relative -- orders of magnitude below the 1e-10 posterior contract. Keeping
# the blocks to a handful of `sum()` calls matters: the posterior denominator
# runs once per test individual, where a full R-level bisection over every
# candidate would dominate the scan.
.blockwise_sum <- function(values, block = 1024L) {
  size <- length(values)
  if (size == 0L) {
    return(0)
  }
  if (size <= block) {
    return(sum(values))
  }
  blocks <- as.integer(ceiling(size / block))
  totals <- numeric(blocks)
  for (index in seq_len(blocks)) {
    first <- (index - 1L) * block + 1L
    last <- min(size, index * block)
    totals[[index]] <- sum(values[first:last])
  }
  .pairwise_sum(totals)
}
