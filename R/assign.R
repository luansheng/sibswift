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
#'   encoding 0/1/2/NA.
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
#'   [sibswift_check_references()]. Reuse it across test batches to keep the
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
#' @param mating_system Optional named list declaring the mating system. The
#'   declaration changes how shared-parent alternatives are interpreted; it does
#'   not change the genotype model. See the mating-system section in
#'   [sibswift_check_references()].
#'
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies: the frequency of the allele counted by dosage `2`. This is
#'   not the `reference_allele` and not the folded minor-allele frequency.
#'   Names must match the marker IDs; an unnamed vector must have one value per
#'   marker in column order; values must lie in `[0, 1]`. When `NULL`,
#'   frequencies are estimated from non-test genotype records and marked as an
#'   unvalidated background. After QC, subset the vector by the retained marker
#'   names.
#'
#' @param error_rate Scalar or marker-length vector of genotype error rates.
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
#'   * `max_conflict`: maximum Mendelian conflict rate for a registered family.
#'     Default `0.1`. It affects rejection. For candidate-cross competition,
#'     omitting it derives a separate limit from `error_rate` and the cohort
#'     conflict distribution; a supplied value overrides the derived limit.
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
#'     rejected test members that the cluster-self-only tier requires.
#'   * `single_parent_cluster_check`: logical, default `TRUE`. It enables the
#'     one-parent, one-reference-sibling cluster check. It can turn an otherwise
#'     rejected test into an assignment with an explicit evidence scope.
#'   * `store_full_matrices`: logical, default `FALSE`. `TRUE` keeps the full
#'     new-cross and latent-parent matrix columns. It changes storage, not any
#'     decision.
#'
#' @param backend Computation backend. `"auto"` selects the fastest available
#'   verified implementation, `"R"` uses the pure R reference implementation,
#'   and `"cpp"` requests the compiled implementation. A build compiled with
#'   relaxed floating-point settings (for example `-ffast-math`) is installable,
#'   but numerical native kernels without a verified strict-FP contract are
#'   disabled: `"auto"` uses the R path and `"cpp"` stops with an error.
#'
#' @param n_cores Number of lanes to compute in. `1L` (the default) runs the
#'   same serial path the function has always run; a larger value splits the
#'   stages that can be split into that many worker processes. Two backends can
#'   carry a worker: forking, where the platform has it, and a socket cluster,
#'   which is a set of fresh R sessions. `options(sibswift.parallel_backend = )`
#'   chooses between them -- `"auto"` (the default) forks where it can and uses
#'   the socket cluster where it cannot, `"fork"` and `"psock"` name one, and
#'   `"serial"` dispatches nothing. Asking for `"fork"` on a platform without it
#'   is an error, not a silent reroute. When neither backend can start, the call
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
#' @return An object of class \code{sibswift_result}, a list containing:
#' \describe{
#'   \item{schema_version}{Integer output-structure version (`1L`).}
#'   \item{package_version}{Package version that produced the result.}
#'   \item{assignment}{One row per test individual. It carries the leading and
#'     second candidate, their conditional log Bayes factors and ranking scores,
#'     `family_gap_log_score` (a separation score, not a probability), parent and
#'     reference-sibling evidence counts, conflict and relationship diagnostics,
#'     and the assignment decision. `assigned_family` is a label, not always a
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
#'     conditions. It does not duplicate `schema_version` or
#'     `package_version`.}
#' }
#' `validate_sibswift_result()` checks this structure.
#' `summary()` returns a `sibswift_assignment_summary` object, and
#' `write_sibswift_results()` writes the public tables to CSV.
#' @family assignment
#' @examples
#' # Simulate data and run the full pipeline
#' sim <- simulate_sibswift_data(n_families = 3, n_snps = 100, seed = 1)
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
#' result <- sibswift_assign(sim$genotype, parents, ref_sibs)
#' print(result)
#'
#' unlink(c(tmp_parents, tmp_ref_sibs))
#' @export
sibswift_assign <- function(genotype, parents = NULL, ref_sibs = NULL,
                            test_ids = NULL,
                            reference_check = NULL,
                            reference_policy = c("strict", "none"),
                            candidate_parents = NULL,
                            mating_system = NULL,
                            population_af = NULL,
                            error_rate = 0.001,
                            family_prior = NULL,
                            unknown_prior = NULL,
                            top_k = 5,
                            control = list(),
                            backend = c("auto", "R", "cpp"),
                            n_cores = 1L) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "assignment")
  .native_fp_admit_score_option("assignment")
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
  max_conflict_supplied <- "max_conflict" %in% names(control)
  tau_known_bf <- ctl$tau_known_bf
  tau_gap_bf <- ctl$tau_gap_bf
  tau_relation_bf <- ctl$tau_relation_bf
  tau_resolution_bf <- ctl$tau_resolution_bf
  max_conflict <- ctl$max_conflict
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
  .parallel_guard(n_cores_requested, "sibswift_assign()")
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
    tau_known_bf, tau_relation_bf, min_effective_markers,
    if (max_conflict_supplied) max_conflict else NULL, n_cores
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
  assignment <- decisions$assignment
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
      n_cores_requested = n_cores_requested,
      native_status = .assign_native_status()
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
  reconciled <- .x_scope_reconcile_stages(
    assignment = result$assignment,
    cluster_tier = cluster_tier,
    spc_tier = spc_tier,
    refused_ids = scope_publish$refused_ids,
    refused_family = scope_publish$refused_family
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
  # Design section 6.2: a truncated parent-pair comparison is reported once,
  # after the result is complete, so it never passes as a finished ref_check.
  result$topk <- lapply(result$topk, .canonical_topk_cols)
  .warn_truncated_grid(reference_check)
  class(result) <- "sibswift_result"
  validate_sibswift_result(result)
  result
}

# Merge the validated assignment control list. The public signature keeps the
# study-design arguments; thresholds, diagnostics and storage switches live
# here. Unknown, unnamed, missing or duplicated names are refused rather than
# silently ignored.
.assignment_control <- function(control = list()) {
  allowed <- c(
    "tau_known_bf", "tau_gap_bf", "tau_relation_bf", "tau_resolution_bf",
    "max_conflict", "min_effective_markers", "ref_sib_contamination",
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
    tau_resolution_bf = NULL, max_conflict = 0.1, min_effective_markers = 20L,
    ref_sib_contamination = 0.01, research_candidates = "include",
    cross_multiplicity_correction = "log_n", error_consistency = "summary",
    cluster_self_only = TRUE, cluster_min_tests = 3L,
    single_parent_cluster_check = TRUE, store_full_matrices = FALSE
  )
  for (nm in nms) out[[nm]] <- control[[nm]]
  checkmate::assert_number(out$tau_known_bf, finite = FALSE)
  checkmate::assert_number(out$tau_gap_bf, finite = FALSE)
  checkmate::assert_number(out$tau_relation_bf, finite = FALSE)
  checkmate::assert_number(out$tau_resolution_bf, finite = FALSE, null.ok = TRUE)
  checkmate::assert_number(out$max_conflict, lower = 0, upper = 1)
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

# Design section 4.2.2 "pre-slim observation copy". The diagnostic reads the
# matrices assembled before `.slim_node_matrices()` drops X/L columns.
# The copy is read-only and never enters the result.
.ec_observation_copy <- function(result, enabled) {
  if (!isTRUE(enabled)) {
    return(NULL)
  }
  list(
    conflict_matrix = result$conflict_matrix,
    conflict_effective_marker_count = result$conflict_effective_marker_count
  )
}

# Direct callers (tests and internal recomputation) carry no separate pre-slim
# copy. Falling back to the published matrices is safe for them because the two
# assemblies coincide whenever no columns were dropped.
.ec_resolve_observation <- function(observation, result) {
  if (!is.null(observation)) {
    return(observation)
  }
  list(
    conflict_matrix = result$conflict_matrix,
    conflict_effective_marker_count = result$conflict_effective_marker_count
  )
}

# Registered-family columns must survive slimming bit for bit. A difference
# means the observation copy and the published matrix are not the same
# assembly, so no reading taken from either side would be traceable.
.ec_check_observation <- function(observation, result, registered) {
  if (length(registered) == 0L) {
    return(invisible(TRUE))
  }
  fields <- c("conflict_matrix", "conflict_effective_marker_count")
  for (field in fields) {
    copy <- observation[[field]]
    published <- result[[field]]
    if (!is.matrix(copy) || !is.matrix(published)) {
      .ec_abort(
        "The pre-slim observation copy is not a matrix.",
        sprintf("Field: %s.", field)
      )
    }
    missing_copy <- setdiff(registered, colnames(copy))
    missing_published <- setdiff(registered, colnames(published))
    if (length(missing_copy) > 0L || length(missing_published) > 0L) {
      .ec_abort(
        "Registered family columns are missing from an observation matrix.",
        sprintf(
          paste0(
            "Field %s; missing from the pre-slim copy: %s; ",
            "missing from the published matrix: %s."
          ),
          field,
          if (length(missing_copy) == 0L) {
            "none"
          } else {
            paste(missing_copy, collapse = ", ")
          },
          if (length(missing_published) == 0L) {
            "none"
          } else {
            paste(missing_published, collapse = ", ")
          }
        )
      )
    }
    if (!identical(rownames(copy), rownames(published))) {
      .ec_abort(
        "The pre-slim copy and the published matrix cover different individuals.",
        sprintf("Field: %s.", field)
      )
    }
    if (!identical(
      copy[, registered, drop = FALSE],
      published[, registered, drop = FALSE]
    )) {
      .ec_abort(
        "Registered family columns differ between the pre-slim copy and the published matrix.",
        sprintf("Field: %s.", field)
      )
    }
  }
  invisible(TRUE)
}

# Append the read-only diagnostic after the final result is settled. The
# parent object and predictive model are the pair behind the published Static
# conflict matrix. An empty reference has no parent object to read.
.ec_append <- function(result, mode, scoring_parents, predictive, genotype,
                            error_rate, error_rate_mode = NULL,
                            error_rate_mode_note = NA_character_,
                            observation = NULL) {
  if (mode == "none") {
    return(result)
  }
  final_registered <- .ec_registered(result$reference_family_table)
  observation <- .ec_resolve_observation(observation, result)
  .ec_check_observation(observation, result, final_registered)
  sources <- .ec_final_sources(final_registered)
  diagnostic_parents <- if (sources$parent_source == "none" ||
    length(scoring_parents) == 0L) {
    NULL
  } else {
    scoring_parents
  }
  # A reference built only from reference siblings registers families and publishes a
  # conflict matrix without carrying any parent record at all. The diagnostic
  # can still run -- every family will report `no_trio` and the overall count
  # will be zero -- so label the source truthfully as `"none"` instead of
  # claiming a parent object that does not exist. The conflict-matrix label
  # still names the assembly that produced the published matrix.
  parent_source <- if (is.null(diagnostic_parents)) {
    "none"
  } else {
    sources$parent_source
  }
  result$error_consistency <- .error_consistency(
    assignment = result$assignment,
    conflict_matrix = observation$conflict_matrix,
    effective_count = observation$conflict_effective_marker_count,
    conflict_probability = predictive$conflict_probability,
    genotype = genotype,
    parents = diagnostic_parents,
    error_rate = error_rate,
    reference_family_table = result$reference_family_table,
    parent_source = parent_source,
    conflict_matrix_source = sources$conflict_matrix_source,
    mode = mode,
    error_rate_mode = error_rate_mode,
    error_rate_mode_note = error_rate_mode_note
  )
  result
}

# Record the caller's input shape from the rate's length, never from its
# values: `rep(0.01, n_marker)` is still a marker vector even when every value
# agrees, and value variation cannot tell the two input shapes apart.
.error_rate_shape <- function(error_rate) {
  if (length(error_rate) == 1L) "scalar" else "marker_vector"
}

# The shape that enters a call and, when it had to be inferred, the note that
# says so. A supplied rate keeps the shape recorded at the call site; an
# unsupplied rate reads the shape the frozen ref_check recorded before it expanded
# its own copy. Checks created before that field existed carry only the expanded
# vector, so its length cannot recover a scalar input: infer from the length and
# label the result as inferred.
.ec_input_mode <- function(supplied, supplied_mode,
                                reference_check = NULL) {
  if (supplied || is.null(reference_check)) {
    return(list(mode = supplied_mode, note = NA_character_))
  }
  recorded <- reference_check$error_rate_mode
  if (is.character(recorded) && length(recorded) == 1L &&
      !is.na(recorded) && recorded %in% c("scalar", "marker_vector")) {
    return(list(mode = recorded, note = NA_character_))
  }
  list(
    mode = .error_rate_shape(reference_check$error_rate),
    note = "inferred"
  )
}

# Direct diagnostic calls hand in the rate before it is expanded inside
# `.error_consistency()`, so an absent shape is readable from its length.
.ec_mode_from_rate <- function(mode, error_rate) {
  if (is.null(mode)) {
    return(.error_rate_shape(error_rate))
  }
  mode
}

.ec_final_sources <- function(final_registered) {
  if (length(final_registered) == 0L) {
    return(list(
      parent_source = "none",
      conflict_matrix_source = "empty_reference"
    ))
  }
  list(
    parent_source = "raw_scoring_parents",
    conflict_matrix_source = "raw"
  )
}

# Candidate parents and test individuals must not overlap. Both routes are
# checked once, and both reject **before any scoring**:
#   * `candidate_parents` supplied directly: it enters the pre-assignment
#     reference check (`.extend_role_pool`'s parent search pool), so
#     including test individuals would make the reference check depend on the test
#     batch composition; this must fail closed;
#   * a frozen `reference_check`: the same guard applies to the supplied-ref_check
#     route. `contract` is read only from objects that inherit from
#     `sibswift_reference_check` (`NULL` does not inherit, so no separate null
#     check is needed); other types are left to
#     `.validate_reference_check()` for an explicit must-inherit error,
#     rather than a low-level `$` operator error (old objects without IDs are
#     likewise failed closed by that validator).
# The order of the two checks and the error text match the earlier inline
# implementation.
.check_candidate_overlap <- function(test_ids, candidate_parents,
                                               reference_check) {
  if (!is.null(candidate_parents)) {
    candidate_test_overlap <- intersect(test_ids, candidate_parents$parent_id)
    if (length(candidate_test_overlap) > 0L) {
      cli::cli_abort(c(
        "`candidate_parents` must not contain test individuals.",
        "x" = sprintf(
          "Overlapping IDs: %s",
          paste(utils::head(candidate_test_overlap, 5L), collapse = ", ")
        ),
        "i" = "Candidate parents enter the pre-assignment reference check; test individuals would leak into it."
      ))
    }
  }
  if (inherits(reference_check, "sibswift_reference_check")) {
    frozen_ids <- reference_check$contract$candidate_parent_ids
    if (is.null(frozen_ids)) frozen_ids <- character(0)
    frozen_overlap <- intersect(test_ids, frozen_ids)
    if (length(frozen_overlap) > 0L) {
      cli::cli_abort(c(
        "Frozen `reference_check` candidate parents must not contain test individuals.",
        "x" = sprintf(
          "Overlapping IDs: %s",
          paste(utils::head(frozen_overlap, 5L), collapse = ", ")
        ),
        "i" = paste0(
          "Re-run the reference check without test individuals in `candidate_parents`,",
          " or drop them from `test_ids`."
        )
      ))
    }
  }
  invisible(TRUE)
}

# `reference_policy = "none"` and supplying `reference_check` are mutually
# exclusive: the none route does not run the reference check, so supplying one
# means the caller has mixed the two semantics. The error text matches the
# earlier inline implementation.
.check_reference_args <- function(reference_policy, reference_check) {
  if (reference_policy == "none" && !is.null(reference_check)) {
    cli::cli_abort("`reference_check` cannot be supplied when `reference_policy = \"none\"`.")
  }
  invisible(TRUE)
}

# Reference resolution may return a **zero-row** reference-sibling table; downstream it
# means exactly the same as no reference siblings at all, so it is normalized to `NULL`
# instead of making every consumer test for it (`nrow(NULL)` is NULL, and
# null checks are easy to get wrong).
.drop_empty_ref_sibs <- function(ref_sibs) {
  if (!is.null(ref_sibs) && nrow(ref_sibs) == 0L) {
    return(NULL)
  }
  ref_sibs
}

# Default storage policy (store_full_matrices = FALSE): X/L node columns are
# dropped from every stored test-by-node matrix once decisions are final.
# Decision-relevant X/L values stay available in `topk`, `assignment`,
# `new_mating_candidates`, and `latent_parent_nodes`; registered-family
# columns are untouched. This also removes the duplicated X conflict block
# that full storage appends after the placeholder columns.
.slim_node_matrices <- function(result, cross_competition,
                                     latent_competition, store_full_matrices) {
  if (isTRUE(store_full_matrices)) {
    return(result)
  }
  drop_ids <- c(
    if (is.null(cross_competition)) character(0) else cross_competition$x_ids,
    if (is.null(latent_competition)) {
      character(0)
    } else {
      latent_competition$latent_ids
    }
  )
  if (length(drop_ids) == 0L) {
    return(result)
  }
  matrix_fields <- c(
    "conflict_matrix",
    "conflict_effective_marker_count",
    "ibs_matrix",
    "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix",
    "maternal_half_sib_loglik_matrix",
    "relation_gap_matrix",
    "relationship_alternative_loglik",
    "top_alternative_relationship",
    "top_alternative_family",
    "shared_parent_annotation",
    "effective_marker_count",
    "effective_block_count",
    "relationship_effective_marker_count",
    "conditional_score_matrix",
    "reliability_matrix",
    "score_matrix"
  )
  for (field in matrix_fields) {
    mat <- result[[field]]
    if (is.null(mat) || !is.matrix(mat)) {
      next
    }
    result[[field]] <- mat[, !(colnames(mat) %in% drop_ids), drop = FALSE]
  }
  result
}

.resolution_gate_context <- function(predictive, parents,
                                              cross_competition,
                                              latent_competition = NULL,
                                              reference_family_table) {
  # `node_type` carries every decision node in both layouts: the bounded
  # layout does not append X columns to the matrices, but X candidates still
  # join the shared-parent sets as `candidate` level entries.
  resolution_ids <- names(predictive$node_type)
  if (is.null(resolution_ids)) {
    resolution_ids <- colnames(predictive$predictive_loglik_matrix)
  }
  .resolution_context(
    family_ids = resolution_ids,
    parent_entries = .normalize_parents(parents),
    resolution_parent_id = predictive$resolution_parent_id,
    resolution_role = predictive$resolution_role,
    cross_candidates = if (is.null(cross_competition)) {
      NULL
    } else {
      cross_competition$candidates
    },
    latent_nodes = if (is.null(latent_competition)) {
      NULL
    } else {
      latent_competition$nodes
    },
    reference_family_table = reference_family_table,
    node_type = predictive$node_type
  )
}

.apply_relation_decision <- function(decisions, predictive,
                                          tau_relation_bf,
                                          min_effective_markers,
                                          tau_resolution_bf = NULL,
                                          resolution_context = NULL,
                                          cross_competition = NULL) {
  assignment <- decisions$assignment
  test_index <- match(
    assignment$individual_id,
    rownames(predictive$relation_gap_matrix)
  )
  family_index <- match(
    assignment$top1_family,
    colnames(predictive$relation_gap_matrix)
  )
  matrix_index <- cbind(test_index, family_index)
  relation_gap <- predictive$relation_gap_matrix[matrix_index]
  relationship_effective <- predictive$relationship_effective_marker_count[
    matrix_index
  ]
  full_sib_loglik <- predictive$predictive_loglik_matrix[matrix_index]
  alternative_loglik <- unname(
    predictive$relationship_alternative_loglik[matrix_index]
  )
  alternative_relationship <- unname(
    predictive$top_alternative_relationship[matrix_index]
  )
  alternative_family <- unname(
    predictive$top_alternative_family[matrix_index]
  )
  tolerance <- .relationship_tolerance(
    predictive$predictive_loglik_matrix,
    predictive$relationship_alternative_loglik
  )[matrix_index]

  bounded <- !is.null(cross_competition) &&
    identical(cross_competition$cross$layout, "bounded")
  if (bounded) {
    state <- cross_competition$cross$state
    relation <- cross_competition$cross$relation
    state_row <- match(assignment$individual_id, state$test_ids)
    is_x <- !is.na(assignment$top1_family) &
      assignment$top1_family %in% state$x_ids
    if (any(is_x)) {
      x_slot <- vapply(which(is_x), function(index) {
        .cross_state_slot(
          state,
          state_row[[index]],
          match(assignment$top1_family[[index]], state$x_ids)
        )
      }, integer(1))
      x_index <- cbind(state_row[is_x], x_slot)
      x_full_sib <- state$slot_loglik[x_index]
      x_alternative <- relation$alternative_loglik[state_row[is_x]]
      relation_gap[is_x] <- x_full_sib - x_alternative
      relationship_effective[is_x] <-
        state$slot_relationship_effective[x_index]
      full_sib_loglik[is_x] <- x_full_sib
      alternative_loglik[is_x] <- x_alternative
      alternative_relationship[is_x] <- relation$relationship[state_row[is_x]]
      alternative_family[is_x] <- relation$family_id[state_row[is_x]]
      if (!is.null(state$slot_alternative_loglik)) {
        x_alternative <- state$slot_alternative_loglik[x_index]
        relation_gap[is_x] <- x_full_sib - x_alternative
        alternative_loglik[is_x] <- x_alternative
        alternative_relationship[is_x] <- state$slot_alternative_relationship[x_index]
        alternative_family[is_x] <- state$slot_alternative_family[x_index]
      }
      tolerance[is_x] <- 128 * .Machine$double.eps * pmax(
        1,
        abs(x_full_sib),
        abs(x_alternative),
        na.rm = TRUE
      )
    }
  }

  assignment$relation_gap_log_bf <- relation_gap
  assignment$top_alternative_relationship <- alternative_relationship
  assignment$top_alternative_family <- alternative_family
  assignment$full_sib_loglik <- full_sib_loglik
  assignment$alternative_relationship_loglik <- alternative_loglik
  assignment$relationship_effective_marker_count <- as.integer(
    relationship_effective
  )
  assignment$relation_gate_threshold <- tau_relation_bf
  if (!is.null(cross_competition$cross$absolute_gate)) {
    x_second <- assignment$top2_family %in% cross_competition$x_ids
    assignment$top2_score[x_second] <- assignment$top2_conditional_log_bf[x_second]
  }
  node_type <- predictive$node_type
  if (is.null(node_type)) {
    assignment$assigned_node_type <- "registered_cross"
  } else {
    resolved_node_type <- unname(node_type[assignment$top1_family])
    resolved_node_type[is.na(resolved_node_type)] <- "registered_cross"
    assignment$assigned_node_type <- resolved_node_type
  }
  gate_scope <- predictive$relation_gate_scope
  assignment$relation_gate_scope <- unname(gate_scope[assignment$top1_family])
  assignment$shared_parent_annotation <- unname(
    predictive$shared_parent_annotation[matrix_index]
  )

  has_candidate <- !is.na(assignment$top1_family)
  insufficient <- has_candidate & (
    is.na(relation_gap) |
      !is.finite(relation_gap) |
      relationship_effective < min_effective_markers |
      abs(relation_gap) <= tolerance
  )
  below_threshold <- has_candidate & !insufficient &
    relation_gap < tau_relation_bf
  failed <- insufficient | below_threshold
  reason <- rep(NA_character_, nrow(assignment))
  reason[insufficient] <- "insufficient_relationship_information"
  half_sib <- below_threshold & alternative_relationship %in% c("PHS", "MHS")
  reason[half_sib] <- "half_sib_like"
  reason[below_threshold & alternative_relationship == "U"] <-
    "relationship_unknown_like"
  reason[below_threshold & alternative_relationship == "FS"] <-
    "other_family_like"
  reason[below_threshold & alternative_relationship %in% c("SIRE_ONLY", "DAM_ONLY")] <-
    "one_parent_unsampled_like"
  relative <- below_threshold & grepl("_RELATIVE_", alternative_relationship, fixed = TRUE)
  reason[relative] <- "relative_parent_like"
  for (index in which(failed)) {
    token <- paste0(reason[[index]], ";")
    if (!grepl(token, assignment$reject_reason[[index]], fixed = TRUE)) {
      assignment$reject_reason[[index]] <- paste0(
        assignment$reject_reason[[index]],
        token
      )
    }
  }
  assignment$assigned_family[failed] <- "REJECT"
  assignment$status[failed] <- "REJECT"

  assignment <- .apply_resolution_decision(
    assignment, test_index, predictive, cross_competition, bounded,
    tau_resolution_bf, tau_relation_bf, resolution_context
  )
  decisions$assignment <- assignment
  decisions$topk <- .add_relationship_topk(
    decisions$topk,
    predictive,
    cross_competition = cross_competition
  )
  decisions
}

.apply_resolution_decision <- function(assignment, test_index, predictive,
                                       cross_competition, bounded,
                                       tau_resolution_bf, tau_relation_bf,
                                       resolution_context) {
  assignment$resolution_gap_log_bf <- NA_real_
  if (is.null(resolution_context)) {
    return(assignment)
  }
  if (is.null(tau_resolution_bf)) {
    tau_resolution_bf <- tau_relation_bf
  }
  top1_resolution_parent <- unname(
    resolution_context$parent_id[assignment$top1_family]
  )
  resolvable <- !is.na(assignment$top1_family) & !is.na(top1_resolution_parent)
  if (!any(resolvable)) {
    return(assignment)
  }
  unresolved <- rep(FALSE, nrow(assignment))
  annotation <- rep(NA_character_, nrow(assignment))
  for (f1 in unique(assignment$top1_family[resolvable])) {
    rows <- which(resolvable & assignment$top1_family == f1)
    resolved <- if (bounded) {
      .resolution_gap_bounded(
        f1,
        test_index[rows],
        predictive,
        resolution_context,
        cross_competition$cross$state
      )
    } else {
      .resolution_gap(
        f1, test_index[rows], predictive, resolution_context
      )
    }
    if (is.null(resolved)) {
      next
    }
    assignment$resolution_gap_log_bf[rows] <- resolved$gap
    selected <- !is.na(resolved$gap) & resolved$gap < tau_resolution_bf
    hit <- rows[selected]
    if (length(hit) == 0L) {
      next
    }
    unresolved[hit] <- TRUE
    hit_argmax <- resolved$argmax_member[selected]
    set_label <- paste0(
      resolved$members,
      "[",
      resolution_context$level[resolved$members],
      "]",
      collapse = "+"
    )
    annotation[hit] <- paste0(
      "shared_parent_unresolved:shared_",
      resolved$role,
      "=",
      resolved$parent_id,
      ":f1=",
      f1,
      "[",
      resolution_context$level[[f1]],
      "]",
      ":argmax=",
      hit_argmax,
      "[",
      resolution_context$level[hit_argmax],
      "]",
      ":set=",
      set_label
    )
  }
  if (!any(unresolved)) {
    return(assignment)
  }
  for (index in which(unresolved)) {
    token <- "shared_parent_unresolved;"
    if (!grepl(token, assignment$reject_reason[[index]], fixed = TRUE)) {
      assignment$reject_reason[[index]] <- paste0(
        assignment$reject_reason[[index]],
        token
      )
    }
  }
  assignment$assigned_family[unresolved] <- "REJECT"
  assignment$status[unresolved] <- "REJECT"
  assignment$shared_parent_annotation[unresolved] <- annotation[unresolved]
  assignment
}

# Read-only annotation: a relation-gate rejection against a 0P top-1 family
# carries the frozen reference check's provisional parent pair (never a topology edge).
.provisional_annotation <- function(assignment, reference_check) {
  pairs <- if (is.null(reference_check)) {
    NULL
  } else {
    reference_check$provisional_parent_pairs
  }
  if (is.null(pairs) || nrow(pairs) == 0L) {
    return(assignment)
  }
  rejected <- assignment$status == "REJECT" & (
    grepl("half_sib_like;", assignment$reject_reason, fixed = TRUE) |
      grepl(
        "insufficient_relationship_information;",
        assignment$reject_reason,
        fixed = TRUE
      )
  )
  rejected[is.na(rejected)] <- FALSE
  if (!any(rejected)) {
    return(assignment)
  }
  pair_index <- match(assignment$top1_family, pairs$family_id)
  for (index in which(rejected)) {
    row_n <- pair_index[[index]]
    if (is.na(row_n)) {
      next
    }
    pair_row <- pairs[row_n, , drop = FALSE]
    provisional_pair <- identical(pair_row$status, "PROVISIONAL_PARENT_PAIR") &&
      (.has_id(pair_row$sire_id) || .has_id(pair_row$dam_id))
    if (!provisional_pair) {
      next
    }
    segment <- .provisional_pair_segment(pair_row)
    existing <- assignment$shared_parent_annotation[[index]]
    assignment$shared_parent_annotation[[index]] <- if (is.na(existing)) {
      segment
    } else {
      paste0(existing, ";", segment)
    }
  }
  assignment
}

.provisional_pair_segment <- function(pair_row) {
  corrected <- sprintf("%.3f", pair_row$corrected_log_bf)
  segments <- character(0)
  if (.has_id(pair_row$sire_id)) {
    segments <- c(segments, paste0(
      "provisional_parent:sire=",
      pair_row$sire_id,
      "(best_vs_second_corrected=",
      corrected,
      ")"
    ))
  }
  if (.has_id(pair_row$dam_id)) {
    segments <- c(segments, paste0(
      "provisional_parent:dam=",
      pair_row$dam_id,
      "(best_vs_second_corrected=",
      corrected,
      ")"
    ))
  }
  paste(segments, collapse = ";")
}

.add_relationship_topk <- function(topk, predictive,
                                        cross_competition = NULL) {
  bounded <- !is.null(cross_competition) &&
    identical(cross_competition$cross$layout, "bounded")
  # Under `screened` the X portion of `topk` holds only scored pairs. A partial
  # scan therefore publishes a local ranking, not a complete top-k. The
  # per-individual coverage marker travels with every top-k row so a reader
  # cannot mistake it for the full scan's ranking (design section 4.6.5.5).
  screened <- bounded && isTRUE(cross_competition$cross$screened)
  state <- if (bounded) cross_competition$cross$state else NULL
  relation <- if (bounded) cross_competition$cross$relation else NULL
  # One certificate read for the whole list; the per-individual match in the
  # loop would make this quadratic in the number of test individuals.
  coverage <- if (screened) {
    certificate <- .x_scope_certificate(cross_competition, names(topk))
    list(
      incomplete = stats::setNames(
        !(.x_top1_covered(certificate) %in% TRUE),
        names(topk)
      ),
      # `top1_proven` says only that the first place cannot be overturned.
      # An exact scan fixes the whole ordering of the scored pairs, so every
      # X row in the published top-k is proven; a partial scan proves none of
      # them, including its first row. An individual with no top score has no
      # ranking to prove.
      proven = stats::setNames(
        (certificate$exact %in% TRUE) & !is.na(certificate$top_log_bf),
        names(topk)
      )
    )
  } else {
    NULL
  }
  for (individual_id in names(topk)) {
    current <- topk[[individual_id]]
    if (nrow(current) == 0L) {
      next
    }
    if (screened) {
      current$x_search_incomplete <- rep.int(
        coverage$incomplete[[individual_id]],
        nrow(current)
      )
      current$x_topk_proven <- rep.int(
        coverage$proven[[individual_id]],
        nrow(current)
      )
    }
    is_x <- if (bounded) {
      current$family_id %in% state$x_ids
    } else {
      rep(FALSE, nrow(current))
    }
    if (screened) {
      # Business rows inherit the individual's search state above; the proof
      # marker is about the X ranking, so it stays NA on them.
      current$x_topk_proven[!is_x] <- NA
    }
    current$relation_gap_log_bf <- rep(NA_real_, nrow(current))
    current$relationship_effective_marker_count <- rep(NA_integer_, nrow(current))
    current$top_alternative_relationship <- rep(NA_character_, nrow(current))
    current$top_alternative_family <- rep(NA_character_, nrow(current))
    if (any(!is_x)) {
      base_ids <- current$family_id[!is_x]
      current$relation_gap_log_bf[!is_x] <- predictive$relation_gap_matrix[
        individual_id,
        base_ids
      ]
      current$relationship_effective_marker_count[!is_x] <-
        predictive$relationship_effective_marker_count[
          individual_id,
          base_ids
        ]
      current$top_alternative_relationship[!is_x] <- unname(
        predictive$top_alternative_relationship[
          individual_id,
          base_ids
        ]
      )
      current$top_alternative_family[!is_x] <- unname(
        predictive$top_alternative_family[
          individual_id,
          base_ids
        ]
      )
    }
    if (bounded && any(is_x)) {
      row <- match(individual_id, state$test_ids)
      x_slot <- vapply(which(is_x), function(position) {
        .cross_state_slot(
          state,
          row,
          match(current$family_id[[position]], state$x_ids)
        )
      }, integer(1))
      index <- cbind(row, x_slot)
      current$relation_gap_log_bf[is_x] <-
        state$slot_loglik[index] - relation$alternative_loglik[[row]]
      current$relationship_effective_marker_count[is_x] <-
        state$slot_relationship_effective[index]
      current$top_alternative_relationship[is_x] <-
        relation$relationship[[row]]
      current$top_alternative_family[is_x] <-
        relation$family_id[[row]]
      if (!is.null(state$slot_alternative_loglik)) {
        current$relation_gap_log_bf[is_x] <-
          state$slot_loglik[index] - state$slot_alternative_loglik[index]
        current$top_alternative_relationship[is_x] <- state$slot_alternative_relationship[index]
        current$top_alternative_family[is_x] <- state$slot_alternative_family[index]
      }
    }
    if (!is.null(cross_competition$cross$absolute_gate)) {
      x_rows <- current$family_id %in% cross_competition$x_ids
      current$score[x_rows] <- current$conditional_log_bf[x_rows] +
        current$family_log_prior_odds[x_rows]
    }
    topk[[individual_id]] <- current
  }
  topk
}

# Design section 6.2: the limit the internal ref_check will use for the
# parent-pair grid, or `NULL` when this call does not build that ref_check. The
# value is read from `sibswift_check_references()` so the precheck cannot drift
# from the default the reference check actually applies.
.internal_pair_limit <- function(reference_policy, reference_check) {
  if (!identical(reference_policy, "strict") || !is.null(reference_check)) {
    return(NULL)
  }
  eval(
    formals(sibswift_check_references)$max_parent_pairs,
    envir = environment(sibswift_check_references)
  )
}

.prepare_assign_input <- function(genotype, parents, ref_sibs, test_ids,
                                       run_preflight = TRUE,
                                       candidate_parents = NULL,
                                       max_parent_pairs = NULL,
                                       min_effective_markers = NULL) {
  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  .validate_ref_sib_families(parent_entries, ref_sib_table)
  # Design section 6.2: the guard needs the reference-sibling table as well as the parent
  # records, because the reference check also builds zero-parent families from
  # reference siblings
  # and searches them over the registered pools. The marker floor decides each
  # one-parent family's completion search, so it has to be the reference check's value.
  if (!is.null(max_parent_pairs)) {
    .check_parent_pair_grid(
      parent_entries,
      candidate_parents = candidate_parents,
      max_parent_pairs = max_parent_pairs,
      ref_sib_table = ref_sib_table,
      genotype = genotype,
      min_effective_markers = min_effective_markers
    )
  }
  parent_ids <- .parent_ids(parent_entries)
  if (is.null(test_ids)) {
    reference_ids <- union(parent_ids, ref_sib_table$individual_id)
    if (!is.null(candidate_parents)) {
      reference_ids <- union(reference_ids, candidate_parents$parent_id)
    }
    test_ids <- setdiff(rownames(genotype), reference_ids)
  }
  if (length(test_ids) == 0L) {
    cli::cli_abort("No test individuals found.")
  }
  if (anyDuplicated(test_ids)) {
    cli::cli_abort("`test_ids` must contain unique individual IDs.")
  }
  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0L) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }
  overlap <- intersect(
    test_ids,
    union(parent_ids, ref_sib_table$individual_id)
  )
  if (length(overlap) > 0L) {
    cli::cli_abort(c(
      "Test individuals must not also be parents or reference siblings in `sibswift_assign()`.",
      "x" = sprintf(
        "Overlapping IDs: %s",
        paste(utils::head(overlap, 5L), collapse = ", ")
      ),
      "i" = "Use the dedicated leave-one-out diagnostic for reference checking."
    ))
  }
  preflight <- if (run_preflight) {
    .preflight_normalized(
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      parent_entries = parent_entries,
      ref_sib_table = ref_sib_table,
      test_ids = test_ids
    )
  } else {
    NULL
  }
  if (!is.null(preflight)) {
    .abort_failed_preflight(preflight)
  }
  list(
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    test_ids = test_ids,
    preflight = preflight
  )
}

.resolve_references <- function(genotype, parents, ref_sibs,
                                     parent_entries, ref_sib_table, test_ids,
                                     reference_check, reference_policy,
                                     population_af, error_rate,
                                     error_rate_supplied, ref_sib_contamination,
                                     contamination_supplied,
                                     min_effective_markers, allow_no_ready,
                                     candidate_parents = NULL, n_cores = 1L) {
  if (reference_policy == "strict") {
    return(.strict_references(
      genotype, parents, ref_sibs, reference_check, population_af,
      error_rate, error_rate_supplied, ref_sib_contamination,
      contamination_supplied, min_effective_markers, allow_no_ready,
      candidate_parents = candidate_parents, n_cores = n_cores
    ))
  }
  .unchecked_references(
    genotype, parents, ref_sibs, parent_entries, ref_sib_table, test_ids,
    population_af, error_rate, ref_sib_contamination
  )
}

.strict_references <- function(genotype, parents, ref_sibs,
                                    reference_check, population_af, error_rate,
                                    error_rate_supplied, ref_sib_contamination,
                                    contamination_supplied,
                                    min_effective_markers, allow_no_ready,
                                    candidate_parents = NULL, n_cores = 1L) {
  cli::cli_alert_info("Step 1/5: Freezing the parent and reference-sibling reference check...")
  if (is.null(reference_check)) {
    # The ref_check is its own stage with its own run record; the caller's request
    # is passed through as received (design 10.5.5, item 1).
    reference_check <- sibswift_check_references(
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      error_rate = error_rate,
      population_af = population_af,
      ref_sib_contamination = ref_sib_contamination,
      min_effective_markers = min_effective_markers,
      candidate_parents = candidate_parents,
      n_cores = n_cores
    )
  } else if (is.null(candidate_parents)) {
    .validate_reference_check(reference_check, genotype, parents, ref_sibs)
    # An ref_check built with a catalog cannot be reused without it: that would
    # turn the X candidate competition off (design section 6.3.2).
    .require_reused_catalog(reference_check)
    .validate_frozen_params(
      reference_check = reference_check,
      genotype = genotype,
      population_af = population_af,
      error_rate = error_rate,
      error_rate_supplied = error_rate_supplied,
      ref_sib_contamination = ref_sib_contamination,
      contamination_supplied = contamination_supplied
    )
  } else {
    # Design section 3.4 / 4.6: a frozen ref_check may be reused together with the
    # catalog it checked, but only after every material of this call has been
    # checked against the reference check's versioned source record. This runs before
    # the general structural check and before any scoring, so a mismatch is
    # reported with the field, individual and marker it came from.
    .validate_reuse_contract(
      reference_check = reference_check,
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      candidate_parents = candidate_parents,
      population_af = population_af,
      error_rate = error_rate,
      error_rate_supplied = error_rate_supplied,
      ref_sib_contamination = ref_sib_contamination,
      contamination_supplied = contamination_supplied
    )
    .validate_reference_check(reference_check, genotype, parents, ref_sibs)
  }
  if (!allow_no_ready && !any(reference_check$families$assignment_ready)) {
    cli::cli_abort("No candidate family passed the frozen reference check.")
  }
  scoring_ref_sibs <- reference_check$checked_ref_sibs
  if (nrow(scoring_ref_sibs) == 0L) {
    scoring_ref_sibs <- NULL
  }
  list(
    ref_check = reference_check,
    parents = reference_check$checked_parents,
    ref_sibs = scoring_ref_sibs,
    families = reference_check$families,
    background = list(
      population_af = reference_check$population_af,
      frequency_source = reference_check$background_metadata$frequency_source,
      sample_ids = reference_check$background_metadata$sample_ids
    ),
    error_rate = reference_check$error_rate,
    ref_sib_contamination = reference_check$params$ref_sib_contamination
  )
}

.unchecked_references <- function(genotype, parents, ref_sibs,
                                       parent_entries, ref_sib_table, test_ids,
                                       population_af, error_rate,
                                       ref_sib_contamination) {
  if (length(parent_entries) == 0L &&
      (is.null(ref_sib_table) || nrow(ref_sib_table) == 0L)) {
    cli::cli_abort(c(
      "At least one parent family or reference-sibling family is required for assignment.",
      "i" = "Use `sibswift_reconstruct_sibs()` for offspring-only sibship reconstruction."
    ))
  }
  list(
    ref_check = NULL,
    parents = parent_entries,
    ref_sibs = ref_sibs,
    families = .unchecked_family_table(parent_entries, ref_sib_table),
    background = .prepare_background(genotype, test_ids, population_af),
    error_rate = .normalize_marker_vector(
      error_rate,
      ncol(genotype),
      "error_rate",
      lower = 0,
      upper = 1,
      marker_ids = colnames(genotype)
    ),
    ref_sib_contamination = ref_sib_contamination
  )
}

.assignment_diagnostics <- function(genotype, parents, ref_sibs, test_ids,
                                         family_ids, backend) {
  conflict <- .conflict_diagnostics(
    genotype,
    parents,
    test_ids,
    family_ids,
    backend
  )
  list(
    conflict = conflict$rate,
    conflict_effective = conflict$effective,
    ibs = .ibs_diagnostics(
      genotype,
      ref_sibs,
      test_ids,
      family_ids,
      backend
    )
  )
}

.conflict_diagnostics <- function(genotype, parents, test_ids,
                                       family_ids, backend) {
  rate <- matrix(
    NA_real_,
    nrow = length(test_ids),
    ncol = length(family_ids),
    dimnames = list(test_ids, family_ids)
  )
  effective <- matrix(
    0L,
    nrow = length(test_ids),
    ncol = length(family_ids),
    dimnames = list(test_ids, family_ids)
  )
  parent_entries <- .normalize_parents(parents, genotype)
  trio_ids <- names(parent_entries)[
    vapply(parent_entries, .parent_mode, character(1)) == "trio"
  ]
  trio_ids <- intersect(trio_ids, family_ids)
  if (length(trio_ids) == 0L) {
    return(list(rate = rate, effective = effective))
  }
  trio_parents <- parent_entries[trio_ids]
  class(trio_parents) <- "sibswift_parents"
  trio_conflict <- mendelian_conflict(
    genotype,
    trio_parents,
    test_ids,
    backend = backend
  )
  rate[, trio_ids] <- trio_conflict[test_ids, trio_ids, drop = FALSE]
  trio_effective <- attr(trio_conflict, "effective_marker_count")
  effective[, trio_ids] <- trio_effective[test_ids, trio_ids, drop = FALSE]
  list(rate = rate, effective = effective)
}

.ibs_diagnostics <- function(genotype, ref_sibs, test_ids, family_ids,
                                      backend) {
  out <- matrix(
    NA_real_,
    nrow = length(test_ids),
    ncol = length(family_ids),
    dimnames = list(test_ids, family_ids)
  )
  ref_sib_object <- .prepare_ref_sibs(ref_sibs, genotype)
  if (nrow(ref_sib_object) == 0L) {
    return(out)
  }
  raw <- ref_sib_ibs(
    genotype,
    ref_sib_object,
    test_ids,
    backend = backend
  )
  out[, colnames(raw)] <- raw[test_ids, colnames(raw), drop = FALSE]
  out
}

.decide_assignments <- function(test_ids, family_ids, top_k, score_mat,
                                     conditional_score_mat, effective_mat,
                                     reliability_mat, conflict_mat,
                                     conflict_effective_mat, mode_table,
                                     reference_family_table, record_log_bf,
                                     prior,
                                     min_effective_markers, tau_known_bf,
                                     tau_gap_bf, max_conflict, backend,
                                     n_cores = 1L, x_state = NULL,
                                     posterior = NULL) {
  if (!is.null(x_state)) {
    return(.decide_bounded(
      test_ids = test_ids,
      family_ids = family_ids,
      top_k = top_k,
      score_mat = score_mat,
      conditional_score_mat = conditional_score_mat,
      effective_mat = effective_mat,
      reliability_mat = reliability_mat,
      conflict_mat = conflict_mat,
      conflict_effective_mat = conflict_effective_mat,
      mode_table = mode_table,
      reference_family_table = reference_family_table,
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
    ))
  }
  context <- list(
    family_ids = family_ids,
    top_k = min(top_k, length(family_ids)),
    conditional = conditional_score_mat,
    effective = effective_mat,
    reliability = reliability_mat,
    conflict = conflict_mat,
    conflict_effective = conflict_effective_mat,
    modes = mode_table,
    references = reference_family_table,
    record = record_log_bf,
    prior = prior,
    min_effective = min_effective_markers,
    tau_known = tau_known_bf,
    tau_gap = tau_gap_bf,
    max_conflict = max_conflict
  )
  # The compiled top-k kernel requires at least one scored family; the pure-R
  # branch below already covers the zero-family degenerate case by emitting an
  # empty assignment row and an empty top-k frame per test individual.
  use_cpp <- length(family_ids) > 0L && backend != "R" &&
    .native_kernel_available("topk_cpp", backend, "top-k ranking")
  ranked <- if (use_cpp) {
    .topk_indices_cpp(score_mat, family_ids, length(family_ids))
  } else {
    NULL
  }
  n_test <- length(test_ids)
  if (use_cpp) {
    return(.decide_ranked(
      test_ids = test_ids,
      score_mat = score_mat,
      ranked = ranked,
      context = context,
      n_cores = n_cores
    ))
  }
  # Terminal decision stage (design §10.5.4): the task axis is the number of
  # test individuals. The serial path runs the **exact same** piece of code as
  # the blocked path, `.decide_assignments_piece()`, only with `rows`
  # covering the full set; numerically there is no second path to diverge.
  piece <- function(rows) {
    .decide_assignments_piece(
      rows = rows,
      test_ids = test_ids,
      family_ids = family_ids,
      score_mat = score_mat,
      context = context
    )
  }
  blocks <- .decide_blocks(n_test, n_cores)
  merged <- if (is.null(blocks)) {
    piece(seq_len(n_test))
  } else {
    .merge_decision_pieces(
      pieces = .parallel_map_blocks(blocks, piece, n_cores),
      test_ids = test_ids
    )
  }
  assignment_rows <- merged$assignment_rows
  topk <- merged$topk
  # Root cause (measured 2026-09-19): `.empty_assignment_row`
  # (R/predictive_likelihood.R:1173) omitted the parent_evidence_count /
  # ref_sib_evidence_count columns of `.decide_one` (R/assign.R:2480),
  # so an empty row (37 columns) was two columns narrower than a scored row
  # (39 columns). The special case described above is "zero families => every
  # test individual takes the empty row", where all rows have the same width;
  # but when **only some** individuals have all-NA score rows (for example,
  # their genotype row is entirely missing, so `.rank_family_indices`
  # (R/x.R:894) returns zero length), the two row shapes are mixed and
  # the rbind below fails with "numbers of columns of arguments do not match".
  # That drift has been fixed inside `.empty_assignment_row` (which also
  # aligned the NA convention for effective_block_count); the two constructors
  # now produce the same column set in the same order.
  #
  # The code below only checks invariants; it never adds, drops, or reorders
  # columns. The former `.align_assignment_rows` padded columns using the
  # widest row as a template, which could **silently corrupt results** when
  # column names drifted (see the note on `.check_assignment_rows`).
  # Such inconsistencies must produce an explicit error, never a fallback that
  # hides the drift.
  # Column order is unified by `.canonical_assign_cols` at the single
  # exit of `sibswift_assign()` (R/assign.R:3103 onward); it is not redefined here.
  .check_assignment_rows(assignment_rows)
  assignment <- do.call(rbind, assignment_rows)
  rownames(assignment) <- NULL
  list(assignment = assignment, topk = topk)
}

# ============================================================================
# Bounded-layout setup (design §4.6.4.4, path b2)
# ============================================================================
# These helpers keep `sibswift_assign()`'s own branch count at the repository lint
# limit; each one owns a single layout decision so the reasons stay in one
# place.

# The bounded layout is the default result layout. `store_full_matrices = TRUE`
# keeps the b1 full matrices.
.use_bounded_layout <- function(store_full_matrices, candidate_parents) {
  !isTRUE(store_full_matrices) && !is.null(candidate_parents)
}

# The block state travels inside the cross-competition record; the full layout
# carries no state.
.cross_state_of <- function(cross_competition) {
  if (is.null(cross_competition)) {
    return(NULL)
  }
  if (identical(cross_competition$cross$layout, "bounded")) {
    return(cross_competition$cross$state)
  }
  NULL
}

.x_layout <- function(candidate_parents, cross_competition, bounded_x) {
  if (is.null(candidate_parents) || is.null(cross_competition)) {
    return("none")
  }
  if (bounded_x) "bounded" else "full"
}

# In the bounded layout the X IDs are not matrix columns, but their records
# still carry `record_log_bf` (= NA, as in the full layout); keep them so the X
# top-k rows publish the same value. The public order stays the full layout's
# registered, X, latent order, so both layouts return the same named vector.
.public_record_ids <- function(family_ids, x_state, registered_ids) {
  if (is.null(x_state)) {
    return(family_ids)
  }
  c(
    registered_ids,
    x_state$x_ids,
    family_ids[!family_ids %in% registered_ids]
  )
}

# The bounded layout keeps no X matrix, so a second pass replays the original
# column order (registered, X blocks, latent nodes, unknown) and accumulates
# with compensation per test. Without a prior the two posterior columns stay
# NA and no second pass runs.
.bounded_posterior <- function(x_state, prior, cross_competition,
                                    family_ids, score_mat, genotype, test_ids,
                                    error_rate, population_af, backend,
                                    n_cores = 1L) {
  if (is.null(x_state) || !isTRUE(prior$enabled)) {
    return(NULL)
  }
  # A screened run scored a per-test subset, not the candidate universe. A
  # posterior normalized over that subset would carry a local quantity under
  # a global name, so it is not formed (design section 4.6.5.3).
  if (isTRUE(cross_competition$cross$screened)) {
    return(NULL)
  }
  registered_ids <- cross_competition$registered_family_ids
  if (!identical(
    family_ids[seq_along(registered_ids)],
    registered_ids
  )) {
    cli::cli_abort(c(
      "The bounded posterior pass needs registered families first.",
      "x" = "The decision column order does not start with {.val {registered_ids}}."
    ))
  }
  trailing <- setdiff(seq_along(family_ids), seq_along(registered_ids))
  trailing_ids <- family_ids[trailing]
  maximum <- pmax(
    0,
    .finite_row_max(score_mat),
    x_state$finite_max
  )
  scan <- .cross_posterior_scan(
    genotype = genotype,
    candidates = cross_competition$candidates,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    cross_block_bytes = cross_competition$cross$cross_block_bytes,
    blocks = cross_competition$cross$blocks,
    score_mat = score_mat,
    registered_ids = registered_ids,
    trailing_ids = trailing_ids,
    maximum = maximum,
    score_offset = x_state$score_offset,
    n_cores = n_cores
  )
  list(maximum = maximum, total = scan$number)
}

# The bounded layout ranks the base columns together with the retained X
# slots; no X candidate beyond the retained top two can enter the first two
# of the combined ranking.
.unknown_diagnostics <- function(no_scoring_reference, x_state,
                                      conditional_score_mat, test_ids) {
  if (no_scoring_reference) {
    return(.zero_family_diagnostics(test_ids))
  }
  if (!is.null(x_state)) {
    return(.unknown_ratio_bounded(
      conditional_score_mat, x_state
    ))
  }
  sibswift_unknown_likelihood_ratio(conditional_score_mat, background = 0)
}

# ============================================================================
# Bounded-layout decisions (design §4.6.4.4, path b2)
# ============================================================================
# The X columns are not part of `score_mat` in the bounded layout. Each row
# combines the base families with the retained X records, applies the same
# `.rank_family_indices()` ordering (score descending, then family ID
# byte order), and reads every X field from the block state. The 39-column
# assignment row and the base 16-column top-k row are assembled field by field
# from `.decide_one()` / `.topk_row()`; no field is approximated.
# A screened run appends its coverage marker to each top-k row afterwards.
# One piece of the bounded decision: a contiguous set of test rows, decided
# exactly as the serial loop decides them. The serial route calls this with
# every row, the dispatch calls it once per block, so there is no second
# implementation to drift. Every input the decision reads comes through
# `context`; nothing here depends on how the rows were split.
.decide_bounded_piece <- function(rows, test_ids, context) {
  family_ids <- context$family_ids
  top_k <- context$top_k
  score_mat <- context$score_mat
  conditional_score_mat <- context$conditional_score_mat
  effective_mat <- context$effective_mat
  reliability_mat <- context$reliability_mat
  conflict_mat <- context$conflict_mat
  conflict_effective_mat <- context$conflict_effective_mat
  mode_table <- context$mode_table
  reference_family_table <- context$reference_family_table
  record_log_bf <- context$record_log_bf
  prior <- context$prior
  posterior <- context$posterior
  use_cpp <- context$use_cpp
  reject_context <- context$reject_context
  x_state <- context$x_state
  x_ids <- x_state$x_ids
  # X reliability follows the same formula as every other row: the X mode
  # row carries two known parents and no reference siblings.
  x_reliability <- function(effective) {
    ifelse(
      effective > 0L,
      1 - exp(-(0.08 * log1p(effective) + 0.35 * 2)),
      0
    )
  }
  assignment_rows <- vector("list", length(rows))
  topk <- vector("list", length(rows))

  for (position in seq_along(rows)) {
    row <- rows[[position]]
    individual_id <- test_ids[[row]]
    n_filled <- x_state$n_filled[[row]]
    if (n_filled > 0L) {
      slot <- seq_len(n_filled)
      x_family <- x_ids[x_state$slot_candidate[row, slot]]
      x_score <- x_state$slot_score[row, slot]
      x_conditional <- x_state$slot_log_bf[row, slot]
      x_effective <- x_state$slot_effective[row, slot]
      x_conflict <- x_state$slot_conflict[row, slot]
      x_conflict_effective <- x_state$slot_conflict_effective[row, slot]
      candidate_family <- c(family_ids, x_family)
      candidate_score <- c(
        as.numeric(score_mat[individual_id, , drop = TRUE]),
        x_score
      )
      candidate_conditional <- c(
        as.numeric(conditional_score_mat[individual_id, , drop = TRUE]),
        x_conditional
      )
      candidate_effective <- c(
        as.integer(effective_mat[individual_id, , drop = TRUE]),
        as.integer(x_effective)
      )
      candidate_reliability <- c(
        as.numeric(reliability_mat[individual_id, , drop = TRUE]),
        x_reliability(x_effective)
      )
      candidate_conflict <- c(
        as.numeric(conflict_mat[individual_id, , drop = TRUE]),
        x_conflict
      )
      candidate_conflict_effective <- c(
        as.integer(conflict_effective_mat[individual_id, , drop = TRUE]),
        as.integer(x_conflict_effective)
      )
    } else {
      candidate_family <- family_ids
      candidate_score <- as.numeric(score_mat[individual_id, , drop = TRUE])
      candidate_conditional <- as.numeric(
        conditional_score_mat[individual_id, , drop = TRUE]
      )
      candidate_effective <- as.integer(
        effective_mat[individual_id, , drop = TRUE]
      )
      candidate_reliability <- as.numeric(
        reliability_mat[individual_id, , drop = TRUE]
      )
      candidate_conflict <- as.numeric(
        conflict_mat[individual_id, , drop = TRUE]
      )
      candidate_conflict_effective <- as.integer(
        conflict_effective_mat[individual_id, , drop = TRUE]
      )
    }

    order_index <- .rank_family_indices(candidate_score, candidate_family)
    if (length(order_index) == 0L) {
      assignment_rows[[position]] <- .empty_assignment_row(individual_id)
      topk[[position]] <- .empty_topk()
      next
    }

    current_k <- min(top_k, length(order_index))
    top_position <- order_index[seq_len(current_k)]
    top_family <- candidate_family[top_position]
    reference_index <- match(top_family, reference_family_table$family_id)
    mode_index <- match(top_family, mode_table$family_id)
    # Same fields as `.ranked_topk_row()` / `.topk_row()`; the two
    # constructors only differ in row names and in the names kept on `score`
    # and `best_mode`, and the full layout publishes whichever one its backend
    # chose. On the pure-R path `score` is named with the family IDs exactly as
    # `scores[top_index]` is there, so `data.frame()` derives the same row
    # names; the compiled path explicitly drops the names.
    topk_fields <- list(
      rank = seq_len(current_k),
      family_id = top_family,
      score = if (use_cpp) {
        as.numeric(candidate_score[top_position])
      } else {
        stats::setNames(candidate_score[top_position], top_family)
      },
      log_bf = candidate_conditional[top_position],
      conditional_log_bf = candidate_conditional[top_position],
      record_log_bf = unname(record_log_bf[top_family]),
      family_log_prior_odds = unname(prior$family_log_odds[top_family]),
      conflict = candidate_conflict[top_position],
      effective_marker_count = candidate_effective[top_position],
      effective_block_count = rep.int(NA_integer_, current_k),
      reference_family_status =
        reference_family_table$status[reference_index],
      candidate_family_set =
        reference_family_table$equivalence_set[reference_index],
      joint_family_status =
        reference_family_table$joint_status[reference_index],
      joint_support_n =
        reference_family_table$joint_support_n[reference_index],
      joint_activated =
        reference_family_table$joint_activated[reference_index],
      best_mode = vapply(
        mode_table$mode[mode_index],
        .result_mode_label,
        character(1)
      )
    )
    topk[[position]] <- if (use_cpp) {
      structure(
        topk_fields,
        class = "data.frame",
        row.names = .set_row_names(current_k)
      )
    } else {
      do.call(data.frame, topk_fields)
    }

    best_position <- order_index[[1L]]
    best_family <- candidate_family[[best_position]]
    best_score <- candidate_score[[best_position]]
    best_conditional <- candidate_conditional[[best_position]]
    reference <- reference_family_table[
      match(best_family, reference_family_table$family_id),
      ,
      drop = FALSE
    ]
    mode <- mode_table[
      match(best_family, mode_table$family_id),
      ,
      drop = FALSE
    ]
    second_index <- .second_distinct_index(
      order_index,
      candidate_family,
      reference_family_table,
      best_family
    )
    second_family <- if (is.na(second_index)) {
      NA_character_
    } else {
      candidate_family[[second_index]]
    }
    second_score <- if (is.na(second_index)) {
      NA_real_
    } else {
      candidate_score[[second_index]]
    }
    second_conditional <- if (is.na(second_index)) {
      NA_real_
    } else {
      candidate_conditional[[second_index]]
    }
    second_record <- if (is.na(second_family)) {
      NA_real_
    } else {
      unname(record_log_bf[[second_family]])
    }
    score_gap <- .score_gap(best_score, second_score, second_family)
    reason <- .reject_reasons(
      best_conditional,
      candidate_effective[[best_position]],
      reference$assignment_ready[[1L]],
      reference$family_identifiable[[1L]],
      score_gap,
      candidate_conflict[[best_position]],
      candidate_conflict_effective[[best_position]],
      reject_context,
      single_parent_no_offspring =
        "reference_composition" %in% names(reference) &&
          identical(reference$reference_composition[[1L]], "1P+0O")
    )
    rejected <- nzchar(reason)

    if (isTRUE(prior$enabled) && !is.null(posterior)) {
      maximum <- posterior$maximum[[row]]
      total <- posterior$total[[row]]
      top1_posterior <- if (is.finite(best_score)) {
        exp(best_score - maximum) / total
      } else {
        0
      }
      unknown_posterior <- exp(0 - maximum) / total
    } else {
      top1_posterior <- NA_real_
      unknown_posterior <- NA_real_
    }

    assignment_rows[[position]] <- data.frame(
      individual_id = individual_id,
      assigned_family = if (rejected) "REJECT" else best_family,
      status = if (rejected) "REJECT" else "ASSIGNED",
      reject_reason = reason,
      best_mode = .result_mode_label(mode$mode[[1L]]),
      top1_family = best_family,
      top1_score = best_score,
      top1_log_bf = best_conditional,
      top1_conditional_log_bf = best_conditional,
      top1_record_log_bf = unname(record_log_bf[[best_family]]),
      top1_family_log_prior_odds = unname(prior$family_log_odds[[best_family]]),
      top1_posterior = top1_posterior,
      unknown_posterior = unknown_posterior,
      top2_family = second_family,
      top2_score = second_score,
      top2_log_bf = second_conditional,
      top2_conditional_log_bf = second_conditional,
      top2_record_log_bf = second_record,
      score = best_score,
      evidence_score = best_score,
      reliability = candidate_reliability[[best_position]],
      confidence = score_gap,
      family_gap_log_bf = score_gap,
      known_vs_unknown_llr = best_conditional,
      unknown_margin = best_conditional,
      effective_marker_count = candidate_effective[[best_position]],
      effective_block_count = NA_integer_,
      parent_evidence_count = mode$n_known_parents[[1L]],
      ref_sib_evidence_count = mode$n_ref_sibs[[1L]],
      parent_support = mode$n_known_parents[[1L]],
      ref_sib_support = mode$n_ref_sibs[[1L]],
      possible_parent_error = reference$parent_status[[1L]] == "POSSIBLE_ERROR",
      possible_ref_sib_mislabel = reference$n_flagged_ref_sibs[[1L]] > 0L,
      reference_family_status = reference$status[[1L]],
      candidate_family_set = reference$equivalence_set[[1L]],
      family_identifiable = reference$family_identifiable[[1L]],
      joint_family_status = reference$joint_status[[1L]],
      joint_support_n = reference$joint_support_n[[1L]],
      joint_activated = reference$joint_activated[[1L]],
      stringsAsFactors = FALSE
    )
  }
  names(topk) <- test_ids[rows]
  list(rows = rows, assignment_rows = assignment_rows, topk = topk)
}

# The bounded decision, one lane or several. The block loop and the merge are
# the ones the full layout's pure-R route already uses: contiguous blocks of
# test individuals in original order, merged by position with the identity of
# every row checked. A block is decided by `.decide_bounded_piece()`, and
# the serial route calls that same function with every row -- there is no
# second loop that could drift from the dispatched one. The X state and the
# posterior weights are read by absolute row, so a block's value cannot depend
# on where the cut fell.
.decide_bounded <- function(test_ids, family_ids, top_k, score_mat,
                                 conditional_score_mat, effective_mat,
                                 reliability_mat, conflict_mat,
                                 conflict_effective_mat, mode_table,
                                 reference_family_table, record_log_bf,
                                 prior, min_effective_markers, tau_known_bf,
                                 tau_gap_bf, max_conflict, backend, x_state,
                                 n_cores = 1L, posterior = NULL) {
  n_test <- length(test_ids)
  # The full layout decides top-k rows with one of two constructors: the
  # compiled path uses `.ranked_topk_row()` (numeric row names, named
  # `best_mode`), the pure-R path uses `.topk_row()` (`data.frame()` takes
  # the row names from the named `score` vector and strips every column's
  # names). The predicate below is the one `.decide_assignments()` uses,
  # with the X columns counted as families because the full layout scores them
  # as columns.
  use_cpp <- length(family_ids) + length(x_state$x_ids) > 0L && backend != "R" &&
    .native_kernel_available("topk_cpp", backend, "top-k ranking")
  context <- list(
    family_ids = family_ids,
    top_k = top_k,
    score_mat = score_mat,
    conditional_score_mat = conditional_score_mat,
    effective_mat = effective_mat,
    reliability_mat = reliability_mat,
    conflict_mat = conflict_mat,
    conflict_effective_mat = conflict_effective_mat,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    record_log_bf = record_log_bf,
    prior = prior,
    posterior = posterior,
    use_cpp = use_cpp,
    reject_context = list(
      min_effective = min_effective_markers,
      tau_known = tau_known_bf,
      tau_gap = tau_gap_bf,
      max_conflict = max_conflict
    ),
    x_state = x_state
  )
  piece <- function(rows) {
    .decide_bounded_piece(rows, test_ids, context)
  }
  blocks <- .decide_blocks(n_test, n_cores)
  merged <- if (is.null(blocks)) {
    piece(seq_len(n_test))
  } else {
    .merge_decision_pieces(
      pieces = .parallel_map_blocks(blocks, piece, n_cores),
      test_ids = test_ids
    )
  }
  assignment_rows <- merged$assignment_rows
  .check_assignment_rows(assignment_rows)
  assignment <- do.call(rbind, assignment_rows)
  rownames(assignment) <- NULL
  list(assignment = assignment, topk = merged$topk)
}

# Whether and how to block the terminal decision stage: the task axis is the
# **number of test individuals** (design §10.5.5 rule 2). Blocks are
# contiguous position ranges, `k = min(n_cores, N)`; when more lanes are
# requested than there are tasks, dispatch by task count. With one lane, or a
# single individual, nothing is dispatched (returns NULL and the caller runs
# the same single call on the full set); zero test individuals likewise
# dispatch nothing, leaving current behavior unchanged.
.decide_blocks <- function(n_test, n_cores) {
  if (n_cores <= 1L || n_test <= 1L) {
    return(NULL)
  }
  blocks <- parallel::splitIndices(n_test, min(as.integer(n_cores), n_test))
  if (length(blocks) <= 1L) NULL else blocks
}

# Pure-R decision for one piece (a contiguous run of test individuals). The
# serial path calls the same function with `rows` covering the full set; both
# paths share one implementation, so there is no second path for numbers to
# diverge. Per-individual calculation order is identical to the original loop:
# top-k rows first, then decision rows.
.decide_assignments_piece <- function(rows, test_ids, family_ids, score_mat,
                                           context) {
  assignment_rows <- vector("list", length(rows))
  topk <- vector("list", length(rows))
  for (position in seq_along(rows)) {
    index <- rows[[position]]
    individual_id <- test_ids[[index]]
    scores <- stats::setNames(
      as.numeric(score_mat[individual_id, , drop = TRUE]),
      family_ids
    )
    order_index <- .rank_family_indices(scores, family_ids)
    if (length(order_index) == 0L) {
      assignment_rows[[position]] <- .empty_assignment_row(individual_id)
      topk[[position]] <- .empty_topk()
      next
    }
    topk[[position]] <- .topk_row(
      individual_id,
      scores,
      order_index,
      context
    )
    assignment_rows[[position]] <- .decide_one(
      individual_id,
      scores,
      order_index,
      context
    )
  }
  names(topk) <- test_ids[rows]
  list(rows = rows, assignment_rows = assignment_rows, topk = topk)
}

# Position and payload-shape checks for one piece: positions must continue
# **directly after the previous piece** (no duplicates, no gaps), list names
# must match `test_ids[span]` exactly, and the number of decision rows must
# equal the number of individuals in the piece. Any failure is an error: no
# padding, no reordering, no dropping pieces (design §10.5.5 rule 2).
.decision_piece_span <- function(piece, position, n_pieces, at, n_test,
                                      test_ids) {
  rows <- piece$rows
  n_rows <- length(rows)
  if (!is.integer(rows) || n_rows < 1L || at + n_rows > n_test) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} carries {n_rows} test",
        "individual{?s} at position {at + 1L}, past the {n_test} test",
        "individual{?s}."
      ),
      "x" = paste(
        "Blocks are merged by original position, so the total must be exactly",
        "the individuals this call decides."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  span <- at + seq_len(n_rows)
  if (!identical(rows, span) || !identical(names(piece$topk), test_ids[span])) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} does not line up on the",
        "original positions."
      ),
      "x" = paste(
        "Its rows must be test individuals {at + 1L}-{at + n_rows}, in that",
        "order, and its top-k entries must carry those same names."
      ),
      "i" = "The call aborts rather than returning mislabelled rows."
    ))
  }
  span
}

# Checks for the decision-row reassembly path: the compiled path's piece
# carries posterior weights and top-k rows, not decision rows. Four checks;
# failing any one makes reassembly invalid (design §10.5.5 rule 2):
#
#   1. the number of rows equals the number of individuals in the piece;
#   2. each row is a one-row data.frame;
#   3. within the piece, every row has exactly the column names and column
#      types of the first row;
#   4. the `individual_id` in row k is exactly `test_ids[span[k]]` — this is
#      the most important check: merging is positional, so if rows within a
#      piece swap places the first three checks still pass, and the swapped
#      rows would be written back as the individuals at those positions
#      without any error.
.decision_rows_check <- function(piece, span, position, n_pieces, test_ids) {
  rows <- piece$assignment_rows
  if (length(rows) != length(span)) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} carries",
        "{length(rows)} assignment row{?s} for {length(span)}",
        "test individual{?s}."
      ),
      "x" = "One row per individual is what the serial path builds.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  reference <- rows[[1L]]
  if (!is.data.frame(reference) || nrow(reference) != 1L) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} carries an assignment row",
        "that is not a one-row data frame."
      ),
      "x" = "Every row the serial path builds is a one-row data frame.",
      "i" = "The call aborts rather than returning malformed rows."
    ))
  }
  reference_names <- names(reference)
  reference_types <- vapply(reference, typeof, character(1))
  for (k in seq_along(rows)) {
    row <- rows[[k]]
    if (!is.data.frame(row) || nrow(row) != 1L ||
      !identical(names(row), reference_names) ||
      !identical(vapply(row, typeof, character(1)), reference_types)) {
      cli::cli_abort(c(
        paste(
          "Decision block {position} of {n_pieces} carries assignment rows of",
          "different shape at row {k}."
        ),
        "x" = paste(
          "Column names, column order and column types must match the first row",
          "of the same block: {.val {reference_names}}."
        ),
        "i" = "The call aborts rather than returning rows built by two different constructors."
      ))
    }
    row_id <- row[["individual_id"]]
    expected_id <- test_ids[[span[[k]]]]
    if (!identical(row_id, expected_id)) {
      cli::cli_abort(c(
        paste(
          "Decision block {position} of {n_pieces} carries a row for another",
          "individual at position {span[[k]]}."
        ),
        "x" = paste(
          "That position is {.val {expected_id}}; the row there carries",
          "{.val {(.parallel_show(row_id))}}."
        ),
        "i" = paste(
          "Rows are merged by position, so this row would be returned as another",
          "individual's result."
        )
      ))
    }
  }
  invisible(piece)
}

# Decision-row reassembly: the merge key is **position**, not piece number;
# the number of pieces equals the number of dispatch lanes, and the reassembled
# order is the original `test_ids` order (design §10.5.5 rule 2).
.merge_decision_pieces <- function(pieces, test_ids) {
  n_test <- length(test_ids)
  n_pieces <- length(pieces)
  assignment_rows <- vector("list", n_test)
  topk <- vector("list", n_test)
  at <- 0L
  for (position in seq_len(n_pieces)) {
    piece <- pieces[[position]]
    span <- .decision_piece_span(
      piece, position, n_pieces, at, n_test, test_ids
    )
    .decision_rows_check(piece, span, position, n_pieces, test_ids)
    assignment_rows[span] <- unname(piece$assignment_rows)
    topk[span] <- unname(piece$topk)
    at <- at + length(span)
  }
  if (at != n_test) {
    cli::cli_abort(c(
      "The decision blocks cover {at} of {n_test} test individual{?s}.",
      "x" = paste(
        "A gap means some individuals were never decided; a duplicate means",
        "some were decided twice."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  names(topk) <- test_ids
  list(assignment_rows = assignment_rows, topk = topk)
}

# Reassembly path for the compiled route: the same position checks, with the
# payload replaced by the two posterior-weight vectors and the top-k rows.
.merge_ranked_pieces <- function(pieces, test_ids) {
  n_test <- length(test_ids)
  n_pieces <- length(pieces)
  posterior_family <- rep(NA_real_, n_test)
  posterior_unknown <- rep(NA_real_, n_test)
  topk <- vector("list", n_test)
  at <- 0L
  for (position in seq_len(n_pieces)) {
    piece <- pieces[[position]]
    span <- .decision_piece_span(
      piece, position, n_pieces, at, n_test, test_ids
    )
    if (!is.double(piece$posterior_family) ||
      !is.double(piece$posterior_unknown) ||
      length(piece$posterior_family) != length(span) ||
      length(piece$posterior_unknown) != length(span)) {
      cli::cli_abort(c(
        paste(
          "Decision block {position} of {n_pieces} does not line up on the",
          "posterior weights."
        ),
        "x" = "One double per individual, as in the serial path.",
        "i" = "The call aborts rather than returning mislabelled rows."
      ))
    }
    posterior_family[span] <- piece$posterior_family
    posterior_unknown[span] <- piece$posterior_unknown
    topk[span] <- unname(piece$topk)
    at <- at + length(span)
  }
  if (at != n_test) {
    cli::cli_abort(c(
      "The decision blocks cover {at} of {n_test} test individual{?s}.",
      "x" = paste(
        "A gap means some individuals were never decided; a duplicate means",
        "some were decided twice."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  names(topk) <- test_ids
  list(
    posterior_family = posterior_family,
    posterior_unknown = posterior_unknown,
    topk = topk
  )
}

# Check that a set of decision rows agrees exactly on column set, column
# order, and column type; raise an explicit error otherwise.
#
# Column type is part of the same check: when names match but types do not,
# `rbind` widens the whole column to the widest type (an integer column with
# one fractional row becomes a double column), and **the immediate numbers do
# not reveal the difference**; it only shows up when a downstream step reads
# them as integers. Different types mean the two constructors have drifted, so
# this errors for the same reason as above instead of letting `rbind` unify
# them.
#
# Why automatic padding is not an option: padding from the widest row as a
# template can **silently corrupt results** in two situations (measured
# 2026-09-20; both were triggered by the old
# `.align_assignment_rows`):
#   * same width, different names: when two rows have the same ncol but no
#     common column names, the missing-column set equals all template column
#     names, and the all-NA columns produced by `cbind` are then selected by
#     `row[, columns]`; the original row data is lost entirely, returning an
#     all-NA row without error;
#   * extra columns: a column unique to one row is silently dropped by
#     `row[, columns]`, and a same-named column falls back to NA.
# Both are cases of "object inconsistency being hidden", so this now errors
# before merging.
#
# The error reports the index of the first inconsistent row (always compared
# with row 1), the column names it has in excess and is missing relative to
# row 1, the available individual_id, and, when the column set matches but
# order differs, both orders — so it is obvious which row constructor drifted:
# `.empty_assignment_row`, `.decide_one`, or `.decide_ranked`.
.check_assignment_rows <- function(rows) {
  if (length(rows) <= 1L) {
    return(invisible(NULL))
  }
  reference <- names(rows[[1L]])
  reference_types <- vapply(rows[[1L]], typeof, character(1))
  for (index in seq_along(rows)[-1L]) {
    current <- names(rows[[index]])
    if (identical(current, reference)) {
      current_types <- vapply(rows[[index]], typeof, character(1))
      if (identical(current_types, reference_types)) {
        next
      }
      drift <- which(current_types != reference_types)
      stop(
        "Assignment rows have inconsistent column types: row ", index,
        " has the column set of row 1 but ",
        paste0(
          reference[drift], " is ", current_types[drift],
          " where row 1 is ", reference_types[drift],
          collapse = "; "
        ),
        ". All rows must come from the same row constructor; fix the drift at ",
        "the constructor (`.empty_assignment_row`, `.decide_one`, ",
        "`.decide_ranked`) rather than patching the columns here.",
        call. = FALSE
      )
    }
    extra <- setdiff(current, reference)
    absent <- setdiff(reference, current)
    if (length(extra) == 0L && length(absent) == 0L) {
      detail <- paste0(
        "row ", index, " has the same column set but a different column order; ",
        "row 1 order: ", paste(reference, collapse = ", "),
        "; row ", index, " order: ", paste(current, collapse = ", ")
      )
    } else {
      detail <- paste0(
        "row ", index, " is missing ", length(absent), " column(s) present in row 1",
        if (length(absent) > 0L) paste0(" (", paste(absent, collapse = ", "), ")"),
        " and carries ", length(extra), " column(s) absent from row 1",
        if (length(extra) > 0L) paste0(" (", paste(extra, collapse = ", "), ")")
      )
    }
    individual <- ""
    if ("individual_id" %in% names(rows[[index]])) {
      id_value <- as.character(rows[[index]]$individual_id)
      if (length(id_value) >= 1L) {
        individual <- paste0(" (individual_id = ", id_value[[1L]], ")")
      }
    }
    stop(
      "Assignment rows have inconsistent columns: ", detail, individual, ". ",
      "All rows must come from the same row constructor; fix the drift at the ",
      "constructor (`.empty_assignment_row`, `.decide_one`, ",
      "`.decide_ranked`) rather than patching the columns here.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

.decide_ranked <- function(test_ids, score_mat, ranked, context,
                                n_cores = 1L) {
  n_test <- length(test_ids)
  n_family <- length(context$family_ids)
  # Terminal decision stage (design §10.5.4): on the compiled path the two
  # per-individual calculations — posterior weights and top-k rows — are
  # **dispatched once**; both are computed in `.ranked_piece()`. The
  # whole-table vectorized part (top-k indices, assembly of the `assignment`
  # data frame, and the remaining columns derived from whole-table matrix
  # indices) stays in the main process.
  piece <- function(rows) {
    .ranked_piece(
      rows = rows,
      test_ids = test_ids,
      score_mat = score_mat,
      ranked = ranked,
      context = context
    )
  }
  blocks <- .decide_blocks(n_test, n_cores)
  merged <- if (is.null(blocks)) {
    piece(seq_len(n_test))
  } else {
    .merge_ranked_pieces(
      pieces = .parallel_map_blocks(blocks, piece, n_cores),
      test_ids = test_ids
    )
  }
  row_index <- seq_len(n_test)
  has_best <- !is.na(ranked$score[, 1L])
  best_index <- ranked$family_index[, 1L]
  safe_best_index <- best_index
  safe_best_index[!has_best] <- 1L
  best_family <- rep(NA_character_, n_test)
  best_family[has_best] <- context$family_ids[best_index[has_best]]
  best_score <- ranked$score[, 1L]
  best_score[!has_best] <- NA_real_

  reference_index <- match(context$family_ids, context$references$family_id)
  references <- context$references[reference_index, , drop = FALSE]
  mode_index <- match(context$family_ids, context$modes$family_id)
  modes <- context$modes[mode_index, , drop = FALSE]
  mode_label <- vapply(modes$mode, .result_mode_label, character(1))
  equivalence <- references$equivalence_id
  best_equivalence <- equivalence[safe_best_index]
  best_equivalence[!has_best] <- NA

  second_index <- rep(NA_integer_, n_test)
  if (n_family >= 2L) {
    for (rank in 2:n_family) {
      unresolved <- has_best & is.na(second_index) & !is.na(ranked$score[, rank])
      if (!any(unresolved)) {
        break
      }
      candidate_index <- ranked$family_index[, rank]
      candidate_equivalence <- equivalence[candidate_index]
      distinct <- is.na(best_equivalence) | is.na(candidate_equivalence) |
        candidate_equivalence != best_equivalence
      selected <- unresolved & distinct
      second_index[selected] <- candidate_index[selected]
    }
  }
  has_second <- !is.na(second_index)
  safe_second_index <- second_index
  safe_second_index[!has_second] <- 1L
  second_family <- rep(NA_character_, n_test)
  second_family[has_second] <- context$family_ids[second_index[has_second]]
  second_score <- rep(NA_real_, n_test)
  second_score[has_second] <- score_mat[cbind(
    row_index[has_second],
    second_index[has_second]
  )]

  best_matrix_index <- cbind(row_index, safe_best_index)
  second_matrix_index <- cbind(row_index, safe_second_index)
  conditional_score <- context$conditional[best_matrix_index]
  conditional_score[!has_best] <- NA_real_
  second_conditional <- context$conditional[second_matrix_index]
  second_conditional[!has_second] <- NA_real_
  best_effective <- context$effective[best_matrix_index]
  best_effective[!has_best] <- 0L
  best_conflict <- context$conflict[best_matrix_index]
  best_conflict[!has_best] <- NA_real_
  conflict_effective <- context$conflict_effective[best_matrix_index]
  conflict_effective[!has_best] <- 0L
  reliability <- context$reliability[best_matrix_index]
  reliability[!has_best] <- NA_real_

  score_gap <- rep(NA_real_, n_test)
  score_gap[has_best & !has_second] <- Inf
  paired <- has_best & has_second
  score_gap[paired] <- best_score[paired] - second_score[paired]
  same_infinite <- paired & is.infinite(best_score) &
    best_score == second_score
  score_gap[same_infinite] <- 0

  posterior <- list(
    family = merged$posterior_family,
    unknown = merged$posterior_unknown
  )
  single_parent_no_offspring <- if ("reference_composition" %in%
                                        names(references)) {
    references$reference_composition[safe_best_index] %in% "1P+0O"
  } else {
    rep(FALSE, n_test)
  }
  reason <- .reject_reasons(
    conditional_score,
    best_effective,
    references$assignment_ready[safe_best_index],
    references$family_identifiable[safe_best_index],
    score_gap,
    best_conflict,
    conflict_effective,
    context,
    has_best,
    error_on_na = FALSE,
    single_parent_no_offspring = single_parent_no_offspring
  )
  rejected <- nzchar(reason)

  best_record <- unname(context$record[context$family_ids])[safe_best_index]
  best_record[!has_best] <- NA_real_
  second_record <- unname(context$record[context$family_ids])[safe_second_index]
  second_record[!has_second] <- NA_real_
  family_log_prior_odds <- unname(
    context$prior$family_log_odds[context$family_ids]
  )[safe_best_index]
  family_log_prior_odds[!has_best] <- NA_real_
  best_mode <- mode_label[safe_best_index]
  best_mode[!has_best] <- NA_character_
  parent_support <- modes$n_known_parents[safe_best_index]
  parent_support[!has_best] <- 0L
  ref_sib_support <- modes$n_ref_sibs[safe_best_index]
  ref_sib_support[!has_best] <- 0L
  possible_parent_error <- references$parent_status[safe_best_index] == "POSSIBLE_ERROR"
  possible_parent_error[!has_best] <- NA
  possible_ref_sib_mislabel <- references$n_flagged_ref_sibs[safe_best_index] > 0L
  possible_ref_sib_mislabel[!has_best] <- NA
  reference_family_status <- references$status[safe_best_index]
  reference_family_status[!has_best] <- NA_character_
  candidate_family_set <- references$equivalence_set[safe_best_index]
  candidate_family_set[!has_best] <- NA_character_
  family_identifiable <- references$family_identifiable[safe_best_index]
  family_identifiable[!has_best] <- NA
  joint_family_status <- references$joint_status[safe_best_index]
  joint_family_status[!has_best] <- NA_character_
  joint_support_n <- references$joint_support_n[safe_best_index]
  joint_support_n[!has_best] <- NA_integer_
  joint_activated <- references$joint_activated[safe_best_index]
  joint_activated[!has_best] <- FALSE

  assignment <- data.frame(
    individual_id = test_ids,
    assigned_family = ifelse(rejected, "REJECT", best_family),
    status = ifelse(rejected, "REJECT", "ASSIGNED"),
    reject_reason = reason,
    best_mode = best_mode,
    top1_family = best_family,
    top1_score = best_score,
    top1_log_bf = conditional_score,
    top1_conditional_log_bf = conditional_score,
    top1_record_log_bf = best_record,
    top1_family_log_prior_odds = family_log_prior_odds,
    top1_posterior = posterior$family,
    unknown_posterior = posterior$unknown,
    top2_family = second_family,
    top2_score = second_score,
    top2_log_bf = second_conditional,
    top2_conditional_log_bf = second_conditional,
    top2_record_log_bf = second_record,
    score = best_score,
    evidence_score = best_score,
    reliability = reliability,
    confidence = score_gap,
    family_gap_log_bf = score_gap,
    known_vs_unknown_llr = conditional_score,
    unknown_margin = conditional_score,
    effective_marker_count = best_effective,
    effective_block_count = NA_integer_,
    parent_evidence_count = parent_support,
    ref_sib_evidence_count = ref_sib_support,
    parent_support = parent_support,
    ref_sib_support = ref_sib_support,
    possible_parent_error = possible_parent_error,
    possible_ref_sib_mislabel = possible_ref_sib_mislabel,
    reference_family_status = reference_family_status,
    candidate_family_set = candidate_family_set,
    family_identifiable = family_identifiable,
    joint_family_status = joint_family_status,
    joint_support_n = joint_support_n,
    joint_activated = joint_activated,
    stringsAsFactors = FALSE
  )
  list(
    assignment = assignment,
    topk = merged$topk
  )
}

# Posterior weights for one test individual: softmax over the whole score row,
# including the fixed 0 at the end (the unknown class). This copies the body of
# the original loop verbatim; only the row index is supplied by the caller.
.ranked_posterior_row <- function(score_row, best_index) {
  log_weight <- c(score_row, 0)
  finite <- is.finite(log_weight)
  if (!any(finite)) {
    return(list(family = 0, unknown = 0))
  }
  maximum <- max(log_weight[finite])
  weight <- exp(log_weight[finite] - maximum)
  posterior <- numeric(length(log_weight))
  # `sum()` is a long-double reduction on x86 but a plain double reduction on
  # aarch64 macOS. With one winner and a long tail of tiny weights the two
  # disagree by about 1.1e-10, just over the design's bound against the
  # bounded layout. The blockwise sum keeps that difference near 1e-13 and
  # stays well inside the bound.
  posterior[finite] <- weight / .blockwise_sum(weight)
  list(
    family = posterior[[best_index]],
    unknown = posterior[[length(log_weight)]]
  )
}

# Per-individual assembly for one compiled-path piece: posterior weights and
# top-k rows are computed in the **same dispatch** (design §10.5.4: these two
# loops must not be dispatched separately, each paying the dispatch cost
# again). Row indices are always **global positions**: they index matrices
# built over all test individuals below, and mixing piece-local with global
# indices would read the wrong rows (design §10.5.5 rule 2).
.ranked_piece <- function(rows, test_ids, score_mat, ranked, context) {
  n_rows <- length(rows)
  posterior_family <- rep(NA_real_, n_rows)
  posterior_unknown <- rep(NA_real_, n_rows)
  topk <- vector("list", n_rows)
  enabled <- context$prior$enabled
  for (position in seq_along(rows)) {
    index <- rows[[position]]
    if (enabled && !is.na(ranked$score[index, 1L])) {
      posterior <- .ranked_posterior_row(
        score_mat[index, ],
        ranked$family_index[index, 1L]
      )
      posterior_family[[position]] <- posterior$family
      posterior_unknown[[position]] <- posterior$unknown
    }
    topk[[position]] <- .ranked_topk_row(index, ranked, context)
  }
  names(topk) <- test_ids[rows]
  list(
    rows = rows,
    posterior_family = posterior_family,
    posterior_unknown = posterior_unknown,
    topk = topk
  )
}

# Top-k row for one test individual on the compiled path. `index` is the
# **global row number**: it is used below to build `matrix_index` for indexing
# `context$conditional`, `context$conflict`, and `context$effective`, all
# built over all test individuals (design §10.5.5 rule 2, "original position").
.ranked_topk_row <- function(index, ranked, context) {
  valid_count <- sum(!is.na(ranked$score[index, ]))
  current_k <- min(context$top_k, valid_count)
  if (current_k == 0L) {
    return(.empty_topk())
  }
  rank <- seq_len(current_k)
  family_index <- ranked$family_index[index, rank]
  family_id <- context$family_ids[family_index]
  reference_index <- match(family_id, context$references$family_id)
  mode_index <- match(family_id, context$modes$family_id)
  matrix_index <- cbind(rep.int(index, current_k), family_index)
  structure(
    list(
      rank = rank,
      family_id = family_id,
      score = as.numeric(ranked$score[index, rank]),
      log_bf = as.numeric(context$conditional[matrix_index]),
      conditional_log_bf = as.numeric(context$conditional[matrix_index]),
      record_log_bf = unname(context$record[family_id]),
      family_log_prior_odds = unname(context$prior$family_log_odds[family_id]),
      conflict = as.numeric(context$conflict[matrix_index]),
      effective_marker_count = as.integer(context$effective[matrix_index]),
      effective_block_count = rep.int(NA_integer_, current_k),
      reference_family_status = context$references$status[reference_index],
      candidate_family_set = context$references$equivalence_set[reference_index],
      joint_family_status = context$references$joint_status[reference_index],
      joint_support_n = context$references$joint_support_n[reference_index],
      joint_activated = context$references$joint_activated[reference_index],
      best_mode = vapply(
        context$modes$mode[mode_index],
        .result_mode_label,
        character(1)
      )
    ),
    class = "data.frame",
    row.names = .set_row_names(current_k)
  )
}

.topk_row <- function(individual_id, scores, order_index, context) {
  current_k <- min(context$top_k, length(order_index))
  top_index <- order_index[seq_len(current_k)]
  top_family <- context$family_ids[top_index]
  reference_index <- match(top_family, context$references$family_id)
  mode_index <- match(top_family, context$modes$family_id)
  data.frame(
    rank = seq_len(current_k),
    family_id = top_family,
    score = scores[top_index],
    log_bf = context$conditional[individual_id, top_family],
    conditional_log_bf = context$conditional[individual_id, top_family],
    record_log_bf = unname(context$record[top_family]),
    family_log_prior_odds = unname(context$prior$family_log_odds[top_family]),
    conflict = context$conflict[individual_id, top_family],
    effective_marker_count = context$effective[individual_id, top_family],
    effective_block_count = NA_integer_,
    reference_family_status = context$references$status[reference_index],
    candidate_family_set = context$references$equivalence_set[reference_index],
    joint_family_status = context$references$joint_status[reference_index],
    joint_support_n = context$references$joint_support_n[reference_index],
    joint_activated = context$references$joint_activated[reference_index],
    best_mode = vapply(
      context$modes$mode[mode_index],
      .result_mode_label,
      character(1)
    ),
    stringsAsFactors = FALSE
  )
}

.decide_one <- function(individual_id, scores, order_index, context) {
  best_index <- order_index[[1L]]
  best_family <- context$family_ids[[best_index]]
  best_score <- scores[[best_index]]
  conditional_score <- context$conditional[individual_id, best_family]
  reference <- context$references[
    match(best_family, context$references$family_id),
    ,
    drop = FALSE
  ]
  second_index <- .second_distinct_index(
    order_index,
    context$family_ids,
    context$references,
    best_family
  )
  second_family <- if (is.na(second_index)) {
    NA_character_
  } else {
    context$family_ids[[second_index]]
  }
  second_score <- if (is.na(second_index)) NA_real_ else scores[[second_index]]
  second_conditional <- if (is.na(second_family)) {
    NA_real_
  } else {
    context$conditional[individual_id, second_family]
  }
  second_record <- if (is.na(second_family)) {
    NA_real_
  } else {
    context$record[[second_family]]
  }
  score_gap <- .score_gap(best_score, second_score, second_family)
  best_effective <- context$effective[individual_id, best_family]
  best_conflict <- context$conflict[individual_id, best_family]
  conflict_effective <- context$conflict_effective[individual_id, best_family]
  mode <- context$modes[match(best_family, context$modes$family_id), ]
  posterior <- .assignment_posterior(scores, context$prior$enabled)
  reason <- .reject_reasons(
    conditional_score,
    best_effective,
    reference$assignment_ready[[1L]],
    reference$family_identifiable[[1L]],
    score_gap,
    best_conflict,
    conflict_effective,
    context,
    single_parent_no_offspring =
      "reference_composition" %in% names(reference) &&
        identical(reference$reference_composition[[1L]], "1P+0O")
  )
  rejected <- nzchar(reason)
  data.frame(
    individual_id = individual_id,
    assigned_family = if (rejected) "REJECT" else best_family,
    status = if (rejected) "REJECT" else "ASSIGNED",
    reject_reason = reason,
    best_mode = .result_mode_label(mode$mode),
    top1_family = best_family,
    top1_score = best_score,
    top1_log_bf = conditional_score,
    top1_conditional_log_bf = conditional_score,
    top1_record_log_bf = context$record[[best_family]],
    top1_family_log_prior_odds = context$prior$family_log_odds[[best_family]],
    top1_posterior = posterior$family[[best_family]],
    unknown_posterior = posterior$unknown,
    top2_family = second_family,
    top2_score = second_score,
    top2_log_bf = second_conditional,
    top2_conditional_log_bf = second_conditional,
    top2_record_log_bf = second_record,
    score = best_score,
    evidence_score = best_score,
    reliability = context$reliability[individual_id, best_family],
    confidence = score_gap,
    family_gap_log_bf = score_gap,
    known_vs_unknown_llr = conditional_score,
    unknown_margin = conditional_score,
    effective_marker_count = best_effective,
    effective_block_count = NA_integer_,
    parent_evidence_count = mode$n_known_parents,
    ref_sib_evidence_count = mode$n_ref_sibs,
    parent_support = mode$n_known_parents,
    ref_sib_support = mode$n_ref_sibs,
    possible_parent_error = reference$parent_status[[1L]] == "POSSIBLE_ERROR",
    possible_ref_sib_mislabel = reference$n_flagged_ref_sibs[[1L]] > 0L,
    reference_family_status = reference$status[[1L]],
    candidate_family_set = reference$equivalence_set[[1L]],
    family_identifiable = reference$family_identifiable[[1L]],
    joint_family_status = reference$joint_status[[1L]],
    joint_support_n = reference$joint_support_n[[1L]],
    joint_activated = reference$joint_activated[[1L]],
    stringsAsFactors = FALSE
  )
}

.score_gap <- function(best_score, second_score, second_family) {
  if (is.na(second_family)) {
    return(Inf)
  }
  if (is.infinite(best_score) && identical(best_score, second_score)) {
    return(0)
  }
  best_score - second_score
}

.reject_reasons <- function(conditional_score, effective,
                                 assignment_ready, family_identifiable,
                                 score_gap, conflict,
                                 conflict_effective, context,
                                 has_best = NULL, error_on_na = TRUE,
                                 single_parent_no_offspring = NULL) {
  if (error_on_na) {
    raise_missing_value <- function() {
      if (NA) {
        NULL
      }
    }
    if (anyNA(effective) || anyNA(assignment_ready) ||
        anyNA(family_identifiable)) {
      raise_missing_value()
    }
    if (anyNA(conflict_effective) &&
        any(is.na(conflict_effective) & is.finite(conflict) &
              conflict > context$max_conflict)) {
      raise_missing_value()
    }
  }
  if (is.null(has_best)) {
    has_best <- rep(TRUE, length(conditional_score))
  }
  if (is.null(single_parent_no_offspring)) {
    single_parent_no_offspring <- rep(FALSE, length(conditional_score))
  } else {
    single_parent_no_offspring <- rep_len(
      single_parent_no_offspring, length(conditional_score)
    )
  }
  single_parent_no_offspring[is.na(single_parent_no_offspring)] <- FALSE
  reason <- rep("", length(conditional_score))
  reason[!has_best] <- "no_supported_evidence;"
  add_reason <- function(reason, flag, label) {
    selected <- which(has_best & flag %in% TRUE)
    reason[selected] <- paste0(reason[selected], label, ";")
    reason
  }
  reason <- add_reason(reason, is.na(conditional_score), "no_supported_evidence")
  reason <- add_reason(
    reason,
    effective < context$min_effective,
    "insufficient_effective_markers"
  )
  reason <- add_reason(
    reason,
    !is.na(conditional_score) & conditional_score < context$tau_known,
    "known_vs_unknown_below_threshold"
  )
  reason <- add_reason(
    reason,
    !assignment_ready & !single_parent_no_offspring,
    "reference_family_not_ready"
  )
  reason <- add_reason(
    reason,
    !assignment_ready & single_parent_no_offspring,
    "single_parent_without_offspring_evidence"
  )
  reason <- add_reason(
    reason,
    !family_identifiable,
    "non_identifiable_family_set"
  )
  reason <- add_reason(
    reason,
    is.finite(score_gap) & score_gap < context$tau_gap,
    "insufficient_gap"
  )
  reason <- add_reason(
    reason,
    conflict_effective >= context$min_effective &
      is.finite(conflict) & conflict > context$max_conflict,
    "conflict_too_high"
  )
  reason
}

.validate_frozen_params <- function(reference_check, genotype,
                                         population_af, error_rate,
                                         error_rate_supplied,
                                         ref_sib_contamination,
                                         contamination_supplied) {
  if (!is.null(population_af)) {
    supplied_af <- .population_af(genotype, population_af)
    if (!isTRUE(all.equal(
      as.numeric(supplied_af),
      as.numeric(reference_check$population_af),
      tolerance = sqrt(.Machine$double.eps)
    ))) {
      cli::cli_abort(
        "`population_af` does not match the frequencies frozen in `reference_check`."
      )
    }
  }
  if (error_rate_supplied) {
    supplied_error <- .normalize_marker_vector(
      error_rate,
      ncol(genotype),
      "error_rate",
      lower = 0,
      upper = 1,
      marker_ids = colnames(genotype)
    )
    if (!isTRUE(all.equal(
      as.numeric(supplied_error),
      as.numeric(reference_check$error_rate),
      tolerance = sqrt(.Machine$double.eps)
    ))) {
      cli::cli_abort(
        "`error_rate` does not match the values frozen in `reference_check`."
      )
    }
  }
  if (contamination_supplied && !isTRUE(all.equal(
    ref_sib_contamination,
    reference_check$params$ref_sib_contamination,
    tolerance = sqrt(.Machine$double.eps)
  ))) {
    cli::cli_abort(
      "`ref_sib_contamination` does not match the value frozen in `reference_check`."
    )
  }
  invisible(TRUE)
}

# Names this run may legitimately not score even though the caller's prior
# carries them. The design 4.6.3 control run re-runs the same input with the
# layer's own addition out of the competition, while the prior was written for
# the full reference and so still names those records; the exact-name check
# below would otherwise abort with "Not scored" on the very families the control
# removed. Only the records this run was allowed to drop are excused, so any
# name outside that set still reports `Not scored`. `"include"` -- the ordinary
# run -- drops nothing.
#
# The exempt set is the drop mask itself, read off the frozen reference check's own family
# table exactly as `.prepare_scoring_refs()` reads it: the increment the
# zero-reference-sibling layer adds on top of the reference it was handed. Composition
# alone is not that set. A `2P+0O` record the reference check concluded wrong, one whose
# parents carry no scoring evidence, and one an authorisation door already made
# bindable are all zero-reference-sibling by composition, yet the control removes none of
# them -- so a prior naming one of those has to come back as `Not scored`
# instead of being quietly dropped here. The unchecked route
# (`reference_policy = "none"`) drops nothing: its blanket trust makes its
# registered records bindable before section 4.6.3 exists, so there is no
# addition for the control to take out and no name it may excuse (ruling of
# 2026-10-10).
.control_drop_priors <- function(research_candidates, family_prior,
                                      family_ids, resolved_references,
                                      parent_entries) {
  if (!identical(research_candidates, "exclude") ||
      length(names(family_prior)) == 0L) {
    return(character(0))
  }
  extras <- setdiff(names(family_prior), family_ids)
  if (length(extras) == 0L) {
    return(character(0))
  }
  families <- resolved_references$ref_check$families
  if (is.null(families) || nrow(families) == 0L) {
    return(character(0))
  }
  scoring_parents <- resolved_references$parents
  layer_added <- .layer_added_mask(families, scoring_parents)
  intersect(extras, families$family_id[layer_added])
}

# `droppable_ids` names the families this run may legitimately not score even
# though the caller's vector carries them: the design 4.6.3 control run takes
# the zero-reference-sibling candidates out of the competition while the prior was written
# for the full reference. Those names are dropped from use without being
# reported, and the total below is still taken over the vector the caller wrote
# -- so the caller's distribution is checked as written and the surviving
# families keep their supplied values exactly.
.prepare_priors <- function(family_ids, family_prior, unknown_prior,
                                 droppable_ids = character(0)) {
  if (is.null(family_prior) && is.null(unknown_prior)) {
    return(list(
      enabled = FALSE,
      family_prior = NULL,
      unknown_prior = NULL,
      family_log_odds = stats::setNames(numeric(length(family_ids)), family_ids)
    ))
  }
  if (is.null(family_prior) || is.null(unknown_prior)) {
    cli::cli_abort("`family_prior` and `unknown_prior` must be supplied together.")
  }
  checkmate::assert_numeric(family_prior, any.missing = FALSE, min.len = 1)
  checkmate::assert_number(unknown_prior, lower = 0, upper = 1, finite = TRUE)
  supplied_ids <- names(family_prior)
  if (is.null(supplied_ids)) {
    supplied_ids <- character(0)
  }
  missing_ids <- setdiff(family_ids, supplied_ids)
  unexpected_ids <- setdiff(setdiff(supplied_ids, family_ids), droppable_ids)
  if (length(missing_ids) > 0L || length(unexpected_ids) > 0L) {
    # Name both sides: the strict rule stands, but a caller who wrote a prior
    # for the families of an earlier run has to be told which IDs the scored set
    # gained or lost (0-reference-sibling candidates are the ones that appear now without
    # appearing in the records).
    bullets <- character(0)
    if (length(missing_ids) > 0L) {
      bullets <- c(
        bullets,
        "x" = sprintf("Missing: %s", paste(missing_ids, collapse = ", "))
      )
    }
    if (length(unexpected_ids) > 0L) {
      bullets <- c(
        bullets,
        "x" = sprintf("Not scored: %s", paste(unexpected_ids, collapse = ", "))
      )
    }
    cli::cli_abort(c(
      "Named `family_prior` values must cover the scored family IDs exactly.",
      bullets
    ))
  }
  # Both checks read the vector as the caller wrote it, before the dropped names
  # come out: a name this run legitimately removes is still part of the
  # distribution the caller supplied, so a control run checks the same values
  # and the same total the full run does. Reading the values after the
  # subsetting would let an impossible probability ride on a dropped candidate
  # -- accepted by the control, refused by the ordinary run, on one and the same
  # vector.
  supplied_total <- sum(family_prior) + unknown_prior
  if (any(!is.finite(family_prior)) || any(family_prior <= 0) || unknown_prior <= 0) {
    cli::cli_abort("All family and unknown prior probabilities must be finite and strictly positive.")
  }
  if (abs(supplied_total - 1) > 1e-8) {
    cli::cli_abort("`family_prior` and `unknown_prior` must sum to one.")
  }
  family_prior <- family_prior[family_ids]
  list(
    enabled = TRUE,
    family_prior = family_prior,
    unknown_prior = unknown_prior,
    family_log_odds = log(family_prior / unknown_prior)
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

.decision_score <- function(conditional_score, family_log_prior_odds) {
  family_ids <- colnames(conditional_score)
  sweep(conditional_score, 2L, family_log_prior_odds[family_ids], "+")
}

# Assignment-only normalizer. The ref_check normalizer keeps the original `sum()`
# reduction because it feeds reference-sibling classifications, parent posteriors and
# responsibility updates. This copy uses the blockwise sum so the full-column
# assignment posterior stays inside the design's 1e-10 bound against the
# bounded layout without moving the reference check path.
.norm_assign_log_weights <- function(log_weight) {
  finite <- is.finite(log_weight)
  out <- stats::setNames(numeric(length(log_weight)), names(log_weight))
  if (!any(finite)) {
    return(out)
  }
  maximum <- max(log_weight[finite])
  weight <- exp(log_weight[finite] - maximum)
  out[finite] <- weight / .blockwise_sum(weight)
  out
}

.assignment_posterior <- function(score, enabled) {
  if (!enabled) {
    return(list(
      family = stats::setNames(rep(NA_real_, length(score)), names(score)),
      unknown = NA_real_
    ))
  }
  posterior <- .norm_assign_log_weights(c(score, UNKNOWN = 0))
  list(
    family = posterior[seq_along(score)],
    unknown = posterior[[length(posterior)]]
  )
}

.unchecked_family_table <- function(parent_entries, ref_sib_table) {
  family_ids <- union(names(parent_entries), unique(ref_sib_table$family_id))
  complete_parents <- .complete_parent_entries(parent_entries, family_ids)
  equivalence <- .parent_equivalence(complete_parents, family_ids)
  n_usable_parents <- vapply(complete_parents, .known_parent_count, integer(1))
  n_confirmed_ref_sibs <- as.integer(table(factor(
    ref_sib_table$family_id,
    levels = family_ids
  )))
  composition <- paste0(n_usable_parents, "P+", n_confirmed_ref_sibs, "O")
  data.frame(
    family_id = family_ids,
    status = "NOT_CHECKED",
    # Adjudication of 2026-10-08 (Q1): this column says the reference
    # authorised the record *and* that it can structurally carry a label. On
    # this route nothing was verified at all -- every record rests on the
    # caller's blanket trust, recorded as `external_authorised` -- but even
    # that trust cannot separate a `1P+0O` record's full-sib model from the
    # corresponding half-sib model (design 4.6 / 4.9), so such a record is
    # never assignment-ready. It is still scored and diagnosed.
    assignment_ready = !(n_usable_parents == 1L & n_confirmed_ref_sibs == 0L),
    external_authorised = TRUE,
    parent_status = "NOT_CHECKED",
    n_usable_parents = n_usable_parents,
    n_confirmed_ref_sibs = n_confirmed_ref_sibs,
    # Same composition spelling the checked table carries (reference_check.R),
    # built from the counts this side has: parents known vs reference siblings recorded.
    # Without it the unchecked route cannot tell a `1P+0O` record from any
    # other, and design 3.3 / 4.6 requires that such a record -- a single
    # parent with no offspring evidence of its own -- be scored and diagnosed
    # but never carry a business label, on this route as much as on any other.
    reference_composition = composition,
    n_flagged_ref_sibs = 0L,
    closest_confusing_family = NA_character_,
    equivalence_id = equivalence$equivalence_id,
    equivalence_set = equivalence$equivalence_set,
    family_identifiable = equivalence$family_identifiable,
    validation_source = "not_checked",
    stringsAsFactors = FALSE
  )
}

.joint_family_fields <- function(family_table) {
  if (!"reference_assignment_ready" %in% names(family_table)) {
    family_table$reference_assignment_ready <-
      .reference_authorised(family_table)
  }
  if (!"joint_seed_eligible" %in% names(family_table)) {
    family_table$joint_seed_eligible <- family_table$assignment_ready
  }
  if (!"joint_seed_source" %in% names(family_table)) {
    family_table$joint_seed_source <- ifelse(
      family_table$assignment_ready,
      "frozen_reference",
      "none"
    )
  }
  # Length-aware defaults: the zero-eligible-reference result (design 2.5)
  # carries an checked family table with zero rows, which scalar recycling
  # cannot fill.
  if (!"joint_support_n" %in% names(family_table)) {
    family_table$joint_support_n <- rep(0L, nrow(family_table))
  }
  if (!"joint_support_weight" %in% names(family_table)) {
    family_table$joint_support_weight <- rep(0, nrow(family_table))
  }
  if (!"joint_activated" %in% names(family_table)) {
    family_table$joint_activated <- rep(FALSE, nrow(family_table))
  }
  if (!"joint_status" %in% names(family_table)) {
    family_table$joint_status <- rep("NOT_RUN", nrow(family_table))
  }
  family_table
}

.second_distinct_index <- function(order_index, family_ids,
                                        reference_family_table,
                                        best_family) {
  if (length(order_index) < 2L) {
    return(NA_integer_)
  }
  equivalence <- stats::setNames(
    reference_family_table$equivalence_id,
    reference_family_table$family_id
  )
  best_equivalence <- equivalence[[best_family]]
  for (index in order_index[-1L]) {
    family_id <- family_ids[[index]]
    if (is.na(best_equivalence) || is.na(equivalence[[family_id]]) ||
          equivalence[[family_id]] != best_equivalence) {
      return(as.integer(index))
    }
  }
  NA_integer_
}

#' Print method for sibswift_result
#'
#' @param x An \code{sibswift_result} object.
#' @param ... Additional arguments (ignored).
#' @return `x`, invisibly.
#' @family assignment
#' @export
print.sibswift_result <- function(x, ...) {
  asgn <- x$assignment
  n_total <- nrow(asgn)
  n_assigned <- sum(asgn$status == "ASSIGNED")
  n_rejected <- sum(asgn$status == "REJECT")
  pct_assigned <- if (n_total > 0L) round(100 * n_assigned / n_total, 1) else 0
  pct_rejected <- if (n_total > 0L) round(100 * n_rejected / n_total, 1) else 0

  cli::cli_h1(paste(.brand(), "Assignment Result"))
  cli::cli_text(sprintf("Total individuals: %d", n_total))
  cli::cli_text(sprintf("Assigned: %d (%.1f%%)", n_assigned, pct_assigned))
  cli::cli_text(sprintf("Not assigned (REJECT): %d (%.1f%%)", n_rejected, pct_rejected))
  cli::cli_text(sprintf(
    "Scored family columns: %d (candidate columns, not registered-family count)",
    ncol(x$score_matrix)
  ))
  cli::cli_text(paste0(
    "Not assigned includes UNKNOWN controls and records whose evidence did ",
    "not meet the assignment criteria; it is not an error rate or proof of ",
    "unrelatedness."
  ))
  cli::cli_text(
    sprintf(
      "Model: %s (%s); background=%s; top_k=%s; min_log_BF=%.3f; min_gap=%.3f",
      x$params$model,
      x$params$backend_used,
      x$params$background_frequency_source,
      x$params$top_k,
      x$params$tau_known_bf,
      x$params$tau_gap_bf
    )
  )
  invisible(x)
}

#' Summary method for sibswift_result
#'
#' @param object An \code{sibswift_result} object.
#' @param ... Additional arguments (ignored).
#' @return A `sibswift_assignment_summary` object. The method itself does not
#'   write to the console; use [print.sibswift_assignment_summary()] for
#'   display.
#' @details `n_rejected` counts test individuals with status `REJECT`. It
#'   includes UNKNOWN controls and individuals whose evidence did not meet the
#'   assignment criteria; it is not an error rate, an exclusion count or proof
#'   of unrelatedness. `n_scored_families` counts candidate family columns in
#'   `score_matrix`, including registered families, `VIRTUAL:` candidate crosses
#'   and `LATENT:` nodes; it is not a registered-family count.
#' @family assignment
#' @export
summary.sibswift_result <- function(object, ...) {
  asgn <- object$assignment
  scored_family_ids <- colnames(object$score_matrix)
  if (is.null(scored_family_ids)) {
    scored_family_ids <- character()
  }
  status <- as.character(asgn$status)
  assigned <- asgn[status == "ASSIGNED", , drop = FALSE]
  rejected <- asgn[status == "REJECT", , drop = FALSE]
  assigned_family <- as.character(assigned$assigned_family)
  assigned_family <- assigned_family[!is.na(assigned_family)]
  family_ids <- union(scored_family_ids, unique(assigned_family))
  family_counts <- data.frame(
    family_id = family_ids,
    n_assigned = as.integer(table(factor(assigned_family, levels = family_ids))),
    stringsAsFactors = FALSE
  )
  reasons <- unlist(strsplit(as.character(rejected$reject_reason), ";", fixed = TRUE))
  reasons <- trimws(reasons)
  reasons <- reasons[nzchar(reasons)]
  rejection_counts <- if (length(reasons)) {
    counts <- table(reasons)
    data.frame(
      reason = names(counts),
      n_individuals = as.integer(counts),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(reason = character(), n_individuals = integer(), stringsAsFactors = FALSE)
  }
  rownames(rejection_counts) <- NULL
  structure(list(
    schema_version = object$schema_version,
    package_version = object$package_version,
    n_individuals = nrow(asgn),
    n_assigned = nrow(assigned),
    n_rejected = nrow(rejected),
    n_scored_families = length(scored_family_ids),
    status_counts = table(factor(status, levels = c("ASSIGNED", "REJECT"))),
    family_counts = family_counts,
    rejection_counts = rejection_counts,
    rejection_counts_note = paste0(
      "One individual can contribute more than one reason; counts are not ",
      "mutually exclusive. REJECT is non-assignment, not an error rate or ",
      "proof of unrelatedness."
    ),
    top1_log_bf = .assignment_summary_numeric(asgn$top1_log_bf),
    top1_score = .assignment_summary_numeric(asgn$top1_score),
    family_gap_log_score = .assignment_summary_numeric(asgn$family_gap_log_score),
    frequency_source = object$params$background_frequency_source,
    backend = object$params$backend_used,
    n_cores_requested = object$params$n_cores_requested,
    n_cores = object$params$n_cores
  ), class = "sibswift_assignment_summary")
}

.assignment_summary_numeric <- function(x) {
  finite <- is.finite(x)
  values <- x[finite]
  if (!length(values)) {
    return(list(
      n_finite = 0L, n_missing = length(x), min = NA_real_, q1 = NA_real_,
      median = NA_real_, mean = NA_real_, q3 = NA_real_, max = NA_real_
    ))
  }
  qs <- stats::quantile(values, probs = c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  list(
    n_finite = length(values), n_missing = length(x) - length(values),
    min = min(values), q1 = qs[[1L]], median = qs[[2L]], mean = mean(values),
    q3 = qs[[3L]], max = max(values)
  )
}

#' @rdname summary.sibswift_result
#' @param x A `sibswift_assignment_summary` object.
#' @param ... Additional arguments (ignored).
#' @export
print.sibswift_assignment_summary <- function(x, ...) {
  cli::cli_h1(paste(.brand(), "Assignment Summary"))
  cli::cli_text(
    paste0(
      "Individuals: {x$n_individuals}; assigned: {x$n_assigned}; ",
      "not assigned (REJECT): {x$n_rejected}; ",
      "scored family columns: {x$n_scored_families}."
    )
  )
  cli::cli_text(paste0(
    "Not assigned includes UNKNOWN controls and records whose evidence did ",
    "not meet the assignment criteria; it is not an error rate or proof of ",
    "unrelatedness. Scored family columns include registered families, ",
    "VIRTUAL: candidate crosses and LATENT: nodes, not only registered families."
  ))
  cli::cli_h2("Status counts")
  print(x$status_counts)
  cli::cli_h2("Assignments per family label")
  print(x$family_counts)
  cli::cli_h2("Reasons for non-assignment (not mutually exclusive)")
  print(x$rejection_counts)
  cli::cli_h2("Known-family vs unknown log Bayes factor")
  print(x$top1_log_bf)
  cli::cli_h2("Decision score")
  print(x$top1_score)
  cli::cli_h2("Family gap log score (not a probability)")
  print(x$family_gap_log_score)
  cli::cli_text(
    paste0(
      "Frequency source: {x$frequency_source}; backend: {x$backend}; ",
      "n_cores: {x$n_cores} (requested {x$n_cores_requested})."
    )
  )
  invisible(x)
}


# ============================================================================
# CLUSTER_SELF_ONLY tier (design Section 6.4, 2026-08-01)
# ============================================================================
#
# Conservative post-Static increment for single-reference-sibling (`0P+1O`) families. When
# the family's ref_check-safe reference sibling forms a complete-link full-sib cluster with at
# least `cluster_min_tests` REJECT tests, no ready/provisional registered family claims any
# cluster member under the formal per-cell gates, and the indirect parentage
# check passes (or is explicitly marked unavailable), the cluster tests are
# assigned to the family with `label_evidence_scope = "CLUSTER_SELF_ONLY"`.
# The tier is a pure increment: it only converts some REJECT rows and never
# alters any other individual's decision.

.cso_min_tests_default <- 3L
.cso_tau_pair <- log(100)
.safe_ref_sib_status <- c("CONFIRMED", "AMBIGUOUS", "INSUFFICIENT_INFORMATION")

# Disabled or skipped runs keep the legacy pipeline untouched: no new columns,
# no result component, no parameter record.
.cso_tier_or_null <- function(enabled, assignment, ..., skip = FALSE) {
  if (!isTRUE(enabled) || isTRUE(skip)) {
    return(list(assignment = assignment, diagnostics = NULL))
  }
  .cluster_self_only_stage(assignment = assignment, ...)
}

.cso_attach <- function(result, diagnostics) {
  if (is.null(diagnostics)) {
    return(result)
  }
  result$cluster_self_only <- diagnostics
  result$params$cluster_self_only <- TRUE
  result
}

# ============================================================================
# Single-parent cluster verification (design Section 6.4, 2026-08-02)
# ============================================================================
#
# Post-Static verification for provisional single-parent single-reference-sibling
# (`1P+1O`, `INSUFFICIENT_INFORMATION`) families. The per-individual
# full-sib-versus-half-sib distinction is structurally degenerate for these
# families, so Static assignment alone cannot exclude same-side half-sibs; the
# assigned tests must instead co-cluster with the family's ref_check-safe reference sibling
# under the same cluster machinery as the CLUSTER_SELF_ONLY tier
# (`.cso_form_cluster`, `cluster_min_tests`). Assigned tests that do not
# co-cluster are demoted to REJECT with
# `reject_reason = "single_parent_cluster_below_threshold;"`. Disabled runs
# keep the legacy pipeline untouched: no result component, no parameter record.

.spc_frame <- function() {
  data.frame(
    family_id = character(0),
    outcome = character(0),
    n_pool = integer(0),
    n_kept = integer(0),
    n_demoted = integer(0),
    cluster_gap_log_bf = numeric(0),
    min_member_cavity_log_bf = numeric(0),
    stringsAsFactors = FALSE
  )
}

.spc_tier_or_null <- function(enabled, assignment, genotype, ref_sib_table,
                                   reference_check, population_af, error_rate,
                                   ref_sib_contamination, min_effective_markers,
                                   min_tests, skip = FALSE) {
  if (!isTRUE(enabled) || isTRUE(skip) || is.null(reference_check)) {
    return(list(assignment = assignment, diagnostics = NULL))
  }
  .spc_cluster_check(
    assignment = assignment,
    genotype = genotype,
    ref_sib_table = ref_sib_table,
    reference_check = reference_check,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    min_effective_markers = min_effective_markers,
    min_tests = min_tests
  )
}

.spc_attach <- function(result, diagnostics) {
  if (is.null(diagnostics)) {
    return(result)
  }
  result$single_parent_cluster <- diagnostics
  result$params$single_parent_cluster_check <- TRUE
  result
}

.spc_cluster_check <- function(assignment, genotype, ref_sib_table,
                                              reference_check, population_af,
                                              error_rate, ref_sib_contamination,
                                              min_effective_markers, min_tests) {
  diagnostics <- list(
    enabled = TRUE,
    min_cluster_tests = min_tests,
    n_target_families = 0L,
    n_demoted = 0L,
    families = .spc_frame()
  )
  families <- reference_check$families
  target_ids <- families$family_id[
    families$reference_composition == "1P+1O" &
      families$status == "INSUFFICIENT_INFORMATION" &
      !families$assignment_ready
  ]
  diagnostics$n_target_families <- length(target_ids)
  if (length(target_ids) == 0L) {
    return(list(assignment = assignment, diagnostics = diagnostics))
  }
  checked_ref_sibs <- as.data.frame(reference_check$ref_sibs)
  check_params <- reference_check$params
  family_rows <- vector("list", length(target_ids))
  for (target_index in seq_along(target_ids)) {
    family_id <- target_ids[[target_index]]
    pool <- assignment$individual_id[
      assignment$status == "ASSIGNED" & assignment$assigned_family == family_id
    ]
    if (length(pool) == 0L) {
      next
    }
    ref_sib_ids <- ref_sib_table$individual_id[ref_sib_table$family_id == family_id]
    ref_sib_status <- checked_ref_sibs$status[
      match(ref_sib_ids, checked_ref_sibs$individual_id)
    ]
    safe_ref_sib <- ref_sib_ids[ref_sib_status %in% .safe_ref_sib_status]
    outcome <- NULL
    keep <- character(0)
    cluster_gap <- NA_real_
    min_cavity <- NA_real_
    if (length(safe_ref_sib) == 0L) {
      outcome <- "NO_SAFE_REF_SIB"
    } else {
      cluster <- .cso_form_cluster(
        genotype = genotype,
        ref_sib_id = safe_ref_sib[[1L]],
        pool = pool,
        population_af = population_af,
        error_rate = error_rate,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = check_params$ref_sib_mislabel_prior,
        max_bundle_states = check_params$max_bundle_states,
        min_effective_markers = min_effective_markers,
        min_tests = min_tests
      )
      cluster_gap <- cluster$cluster_gap_log_bf
      min_cavity <- cluster$min_member_cavity_log_bf
      outcome <- if (is.null(cluster$outcome)) "VERIFIED" else cluster$outcome
      keep <- cluster$members
    }
    demote <- setdiff(pool, keep)
    if (length(demote) > 0L) {
      rows <- match(demote, assignment$individual_id)
      assignment$status[rows] <- "REJECT"
      assignment$assigned_family[rows] <- "REJECT"
      assignment$reject_reason[rows] <- "single_parent_cluster_below_threshold;"
      if ("label_evidence_scope" %in% names(assignment)) {
        assignment$label_evidence_scope[rows] <- NA_character_
      }
      diagnostics$n_demoted <- diagnostics$n_demoted + length(demote)
    }
    family_rows[[target_index]] <- data.frame(
      family_id = family_id,
      outcome = outcome,
      n_pool = length(pool),
      n_kept = length(keep),
      n_demoted = length(demote),
      cluster_gap_log_bf = cluster_gap,
      min_member_cavity_log_bf = min_cavity,
      stringsAsFactors = FALSE
    )
  }
  diagnostics$families <- do.call(rbind, family_rows)
  list(assignment = assignment, diagnostics = diagnostics)
}


# Keep one canonical public assignment column layout. This only reorders
# columns: it adds none, drops none, and changes no value. `intersect()` and
# `setdiff()` preserve the relative order required by the Static contract.
.canonical_assign_cols <- function(assignment) {
  if (!"family_gap_log_score" %in% names(assignment)) {
    source_name <- intersect(c("confidence", "family_gap_log_bf"), names(assignment))
    if (length(source_name)) {
      names(assignment)[names(assignment) == source_name[[1L]]] <- "family_gap_log_score"
    } else {
      assignment$family_gap_log_score <- rep(NA_real_, nrow(assignment))
    }
  }
  # The published assignment table keeps one evidence name per quantity and
  # drops the duplicated aliases. Columns that describe a layout or a search
  # route (cross competition, screened X scan, error consistency) are part of
  # the result contract and stay in place.
  dropped <- c(
    "top1_conditional_log_bf", "top2_conditional_log_bf",
    "score", "evidence_score", "confidence", "family_gap_log_bf",
    "known_vs_unknown_llr", "unknown_margin", "parent_support",
    "ref_sib_support", "known_vs_unknown_log_bf"
  )
  assignment[, setdiff(names(assignment), dropped), drop = FALSE]
}

.canonical_topk_cols <- function(topk) {
  if (is.null(topk)) {
    return(NULL)
  }
  topk[, setdiff(names(topk), "conditional_log_bf"), drop = FALSE]
}


.cluster_self_only_stage <- function(assignment, genotype, parent_entries,
                                          ref_sib_table, reference_check,
                                          predictive, conditional_score_mat,
                                          conflict_mat, conflict_effective_mat,
                                          effective_mat, reference_family_table,
                                          error_rate, population_af,
                                          ref_sib_contamination,
                                          tau_known_bf, tau_relation_bf,
                                          min_effective_markers, max_conflict,
                                          min_tests = .cso_min_tests_default) {
  assignment$label_evidence_scope <- .check_label_scope(
    assignment$assigned_family,
    reference_check
  )
  assignment$no_indirect_parentage_evidence <- NA
  diagnostics <- list(
    enabled = TRUE,
    min_cluster_tests = min_tests,
    tau_pair_log_bf = .cso_tau_pair,
    n_target_families = 0L,
    n_assigned = 0L,
    families = .cso_family_frame(),
    members = .cso_member_frame()
  )
  if (is.null(reference_check)) {
    return(list(assignment = assignment, diagnostics = diagnostics))
  }
  targets <- .cluster_tier_targets(
    reference_check = reference_check,
    ref_sib_table = ref_sib_table,
    scored_family_ids = colnames(conditional_score_mat)
  )
  reject_pool <- assignment$individual_id[assignment$status == "REJECT"]
  if (length(targets) == 0L || length(reject_pool) == 0L) {
    diagnostics$n_target_families <- length(targets)
    return(list(assignment = assignment, diagnostics = diagnostics))
  }
  check_params <- reference_check$params
  competitor_ids <- .cso_competitor_ids(
    colnames(conditional_score_mat),
    predictive$node_type
  )
  claimed <- character(0)
  family_rows <- vector("list", length(targets))
  member_rows <- list()
  # Every target competes for the same reject pool. Forming all clusters first
  # keeps the tier independent of the reference check table's row order: a test that two
  # single-reference-sibling families can both claim is genuine ambiguity, so neither
  # family may absorb it (the same rule insurance 2 already applies to
  # registered competitors).
  clusters <- lapply(targets, function(target) {
    .cso_form_cluster(
      genotype = genotype,
      ref_sib_id = target$ref_sib_id,
      pool = reject_pool,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = check_params$ref_sib_mislabel_prior,
      max_bundle_states = check_params$max_bundle_states,
      min_effective_markers = min_effective_markers,
      min_tests = min_tests
    )
  })
  contested <- .cso_contested_members(clusters)
  for (target_index in seq_along(targets)) {
    target <- targets[[target_index]]
    cluster <- clusters[[target_index]]
    outcome <- cluster$outcome
    members <- cluster$members
    competitors <- NA_character_
    indirect_status <- "NOT_EVALUATED"
    indirect_detail <- NA_character_
    if (is.null(outcome) && any(members %in% contested)) {
      outcome <- "COMPETING_CLUSTER_TARGET"
      competitors <- .cso_rival_targets(
        targets, clusters, target_index, members
      )
    }
    if (is.null(outcome)) {
      hit <- .cso_competitor_check(
        member_ids = members,
        competitor_ids = competitor_ids,
        predictive = predictive,
        conditional_score_mat = conditional_score_mat,
        conflict_mat = conflict_mat,
        conflict_effective_mat = conflict_effective_mat,
        effective_mat = effective_mat,
        reference_family_table = reference_family_table,
        tau_known_bf = tau_known_bf,
        tau_relation_bf = tau_relation_bf,
        min_effective_markers = min_effective_markers,
        max_conflict = max_conflict
      )
      if (length(hit) > 0L) {
        outcome <- "COMPETING_FAMILY"
        competitors <- paste(hit, collapse = "|")
      }
    }
    if (is.null(outcome)) {
      indirect <- .cso_indirect_parentage(
        family_id = target$family_id,
        cluster_ids = c(target$ref_sib_id, members),
        parent_entries = parent_entries,
        reference_check = reference_check,
        genotype = genotype,
        population_af = population_af,
        error_rate = error_rate,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = check_params$ref_sib_mislabel_prior,
        max_bundle_states = check_params$max_bundle_states,
        tau_relation_bf = tau_relation_bf,
        min_effective_markers = min_effective_markers
      )
      indirect_status <- indirect$status
      indirect_detail <- indirect$detail
      if (identical(indirect$status, "CONTRADICTED")) {
        outcome <- "INDIRECT_PARENTAGE_CONTRADICTED"
      }
    }
    if (is.null(outcome)) {
      outcome <- "ASSIGNED"
      rows <- match(members, assignment$individual_id)
      member_rows[[target$family_id]] <- data.frame(
        individual_id = members,
        family_id = target$family_id,
        original_reject_reason = assignment$reject_reason[rows],
        stringsAsFactors = FALSE
      )
      assignment$status[rows] <- "ASSIGNED"
      assignment$assigned_family[rows] <- target$family_id
      assignment$reject_reason[rows] <- ""
      assignment$label_evidence_scope[rows] <- "CLUSTER_SELF_ONLY"
      assignment$no_indirect_parentage_evidence[rows] <-
        identical(indirect_status, "NOT_AVAILABLE")
      claimed <- c(claimed, members)
    }
    family_rows[[target_index]] <- data.frame(
      family_id = target$family_id,
      ref_sib_id = target$ref_sib_id,
      ref_sib_status = target$ref_sib_status,
      n_reject_pool = length(reject_pool),
      n_ref_sib_consistent = cluster$n_ref_sib_consistent,
      n_cluster_tests = length(members),
      cluster_gap_log_bf = cluster$cluster_gap_log_bf,
      min_member_cavity_log_bf = cluster$min_member_cavity_log_bf,
      min_member_cavity_fs_vs_hs_log_bf =
        cluster$min_member_cavity_fs_vs_hs_log_bf,
      competing_families = competitors,
      indirect_parentage = indirect_status,
      indirect_detail = indirect_detail,
      outcome = outcome,
      stringsAsFactors = FALSE
    )
  }
  diagnostics$n_target_families <- length(targets)
  diagnostics$n_assigned <- length(claimed)
  diagnostics$families <- do.call(rbind, family_rows)
  if (length(member_rows) > 0L) {
    diagnostics$members <- do.call(rbind, member_rows)
  }
  if (length(claimed) > 0L) {
    cli::cli_alert_info(sprintf(
      "CLUSTER_SELF_ONLY tier: %d test(s) assigned to %d single-reference-sibling family(ies) (%s).",
      length(claimed),
      length(targets),
      "label evidence not genetically verified"
    ))
  }
  list(assignment = assignment, diagnostics = diagnostics)
}

# Ordinary assignments inherit the frozen reference check's family-level label scope;
# REJECT rows and families without a reference check scope stay `NA`.
.check_label_scope <- function(assigned_family, reference_check) {
  out <- rep(NA_character_, length(assigned_family))
  if (is.null(reference_check)) {
    return(out)
  }
  families <- reference_check$families
  if (!"label_evidence_scope" %in% names(families)) {
    return(out)
  }
  scope <- stats::setNames(families$label_evidence_scope, families$family_id)
  matched <- unname(scope[assigned_family])
  replace <- !is.na(matched)
  out[replace] <- matched[replace]
  out
}

# Tier targets: frozen `0P+1O` families with insufficient checked information,
# no usable parents, no assignment readiness, an identifiable family set, no
# scored column, and exactly one recorded reference sibling that is ref_check-safe.
.cluster_tier_targets <- function(reference_check, ref_sib_table,
                                       scored_family_ids) {
  families <- reference_check$families
  ref_sib_status <- stats::setNames(
    reference_check$ref_sibs$status,
    reference_check$ref_sibs$individual_id
  )
  targets <- vector("list", nrow(families))
  for (index in seq_len(nrow(families))) {
    row <- families[index, ]
    if (!.cso_target_eligible(row, scored_family_ids)) {
      next
    }
    ref_sib_id <- ref_sib_table$individual_id[ref_sib_table$family_id == row$family_id]
    if (length(ref_sib_id) != 1L) {
      next
    }
    status <- unname(ref_sib_status[ref_sib_id])
    if (length(status) == 0L || is.na(status) ||
          !status %in% .safe_ref_sib_status) {
      next
    }
    targets[[index]] <- list(
      family_id = row$family_id,
      ref_sib_id = ref_sib_id,
      ref_sib_status = status
    )
  }
  Filter(Negate(is.null), targets)
}

.cso_target_eligible <- function(row, scored_family_ids) {
  composition <- row$reference_composition
  if (is.na(composition) || composition != "0P+1O") {
    return(FALSE)
  }
  if (is.na(row$status) || row$status != "INSUFFICIENT_INFORMATION") {
    return(FALSE)
  }
  if (isTRUE(row$assignment_ready) || !isTRUE(row$n_usable_parents == 0L)) {
    return(FALSE)
  }
  isTRUE(row$family_identifiable) && !row$family_id %in% scored_family_ids
}

# Registered-family competitors only: X nodes are unregistered crosses by
# design, and a winning L node already removes the member from the REJECT pool.
.cso_competitor_ids <- function(scored_family_ids, node_type) {
  if (length(scored_family_ids) == 0L) {
    return(character(0))
  }
  resolved <- rep("registered_cross", length(scored_family_ids))
  if (!is.null(node_type)) {
    type <- unname(node_type[scored_family_ids])
    type[is.na(type)] <- "registered_cross"
    resolved <- type
  }
  scored_family_ids[resolved == "registered_cross"]
}

# Tests that more than one 0P+1O target would absorb. Only clusters that pass
# their own formation checks can stake a claim, so a rejected cluster never
# blocks a healthy one.
.cso_contested_members <- function(clusters) {
  claims <- lapply(clusters, function(cluster) {
    if (!is.null(cluster$outcome)) {
      return(character(0))
    }
    cluster$members
  })
  claims <- unlist(claims, use.names = FALSE)
  if (length(claims) == 0L) {
    return(character(0))
  }
  counts <- table(claims)
  names(counts)[counts > 1L]
}

# Family identifiers of the other targets claiming any of `members`.
.cso_rival_targets <- function(targets, clusters, target_index, members) {
  rivals <- vapply(seq_along(targets), function(index) {
    if (index == target_index || !is.null(clusters[[index]]$outcome)) {
      return(NA_character_)
    }
    if (!any(clusters[[index]]$members %in% members)) {
      return(NA_character_)
    }
    targets[[index]]$family_id
  }, character(1))
  rivals <- sort(unique(rivals[!is.na(rivals)]))
  if (length(rivals) == 0L) {
    return(NA_character_)
  }
  paste(rivals, collapse = "|")
}

# Insurance 1 reference-sibling screen: 0P+1O family predictive evidence of every REJECT
# test against the family reference sibling (full-sib versus unrelated log Bayes factor),
# scored by the reference check's formal relationship oracle. The half-sib alternative is
# deliberately left to the cluster-level leave-one-out check below: pairwise
# full-sib-versus-half-sib gaps have a thick left tail on real panels (4 of 23
# J055-reference-sibling pairs fall below log(100) despite overwhelming cluster evidence),
# while full-sib-versus-unrelated separates cleanly.
.cluster_ref_sib_screen <- function(genotype, ref_sib_id, pool, population_af,
                                        error_rate, ref_sib_contamination,
                                        ref_sib_mislabel_prior, max_bundle_states,
                                        min_effective_markers) {
  pass <- rep(FALSE, length(pool))
  gap <- stats::setNames(rep(NA_real_, length(pool)), pool)
  for (index in seq_along(pool)) {
    relation <- .cluster_pair_relation(
      genotype = genotype,
      left_id = ref_sib_id,
      right_id = pool[[index]],
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      max_bundle_states = max_bundle_states
    )
    if (!isTRUE(relation$exceeded)) {
      gap[[index]] <- relation$full_sib$loglik - relation$score[["unrelated"]]
      pass[[index]] <- is.finite(gap[[index]]) &&
        gap[[index]] >= .cso_tau_pair &&
        relation$full_sib$effective >= min_effective_markers
    }
  }
  list(pass = pass, gap = gap)
}

# Cluster formation: reference-sibling-consistent candidates plus iterative cluster-level
# quality control. Every retained member (reference sibling included) must carry
# leave-one-out full-sib evidence against the rest of the cluster, both versus
# the unrelated background and versus the shared-single-parent alternative.
.cso_form_cluster <- function(genotype, ref_sib_id, pool, population_af,
                                   error_rate, ref_sib_contamination,
                                   ref_sib_mislabel_prior, max_bundle_states,
                                   min_effective_markers,
                                   min_tests = .cso_min_tests_default) {
  screened <- .cluster_ref_sib_screen(
    genotype = genotype,
    ref_sib_id = ref_sib_id,
    pool = pool,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    min_effective_markers = min_effective_markers
  )
  candidates <- sort(pool[screened$pass])
  out <- list(
    outcome = NULL,
    members = character(0),
    n_ref_sib_consistent = length(candidates),
    cluster_gap_log_bf = NA_real_,
    min_member_cavity_log_bf = NA_real_,
    min_member_cavity_fs_vs_hs_log_bf = NA_real_
  )
  if (length(candidates) < min_tests) {
    out$outcome <- "CLUSTER_TOO_SMALL"
    return(out)
  }
  evidence <- .cso_cluster_evidence(
    genotype = genotype,
    ref_sib_id = ref_sib_id,
    candidate_ids = candidates,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    min_effective_markers = min_effective_markers,
    min_tests = min_tests
  )
  out$members <- evidence$members
  out$cluster_gap_log_bf <- evidence$cluster_gap_log_bf
  out$min_member_cavity_log_bf <- evidence$min_member_cavity_log_bf
  out$min_member_cavity_fs_vs_hs_log_bf <-
    evidence$min_member_cavity_fs_vs_hs_log_bf
  if (!evidence$pass) {
    out$members <- character(0)
    out$outcome <- "CLUSTER_EVIDENCE_BELOW_THRESHOLD"
  }
  out
}

# Iterative cluster quality control: recompute the joint full-sib/half-sib/
# unrelated evidence after dropping the weakest leave-one-out test (the reference sibling
# is never dropped). Passes only when the cluster gap and every member's
# leave-one-out Bayes factors all clear the frozen Stage S eligibility scale.
.cso_cluster_evidence <- function(genotype, ref_sib_id, candidate_ids,
                                       population_af, error_rate,
                                       ref_sib_contamination,
                                       min_effective_markers,
                                       min_tests = .cso_min_tests_default) {
  members <- c(ref_sib_id, candidate_ids)
  repeat {
    scores <- .cso_cluster_scores(
      genotype, members, population_af, error_rate, ref_sib_contamination,
      cavity = TRUE
    )
    cavity <- .cso_member_cavity(
      genotype, members, scores, population_af, error_rate, ref_sib_contamination
    )
    gap_pass <- is.finite(scores$cluster_gap_log_bf) &&
      scores$cluster_gap_log_bf >= .cso_tau_pair &&
      scores$effective_marker_count >= min_effective_markers
    cavity_pass <- is.finite(cavity$fs_vs_u) & cavity$fs_vs_u >= .cso_tau_pair &
      is.finite(cavity$fs_vs_hs) & cavity$fs_vs_hs >= .cso_tau_pair
    if (gap_pass && all(cavity_pass)) {
      return(list(
        pass = length(members) - 1L >= min_tests,
        members = setdiff(members, ref_sib_id),
        cluster_gap_log_bf = scores$cluster_gap_log_bf,
        min_member_cavity_log_bf = min(cavity$fs_vs_u),
        min_member_cavity_fs_vs_hs_log_bf = min(cavity$fs_vs_hs)
      ))
    }
    failed <- !cavity_pass
    if (!gap_pass || isTRUE(failed[[ref_sib_id]]) ||
          length(members) - 2L < min_tests) {
      return(list(
        pass = FALSE,
        members = character(0),
        cluster_gap_log_bf = scores$cluster_gap_log_bf,
        min_member_cavity_log_bf = min(cavity$fs_vs_u),
        min_member_cavity_fs_vs_hs_log_bf = min(cavity$fs_vs_hs)
      ))
    }
    drop <- .cso_weakest_member(names(cavity$fs_vs_u)[failed], cavity)
    members <- setdiff(members, drop)
  }
}

# Weakest failing member: lowest full-sib-versus-half-sib leave-one-out Bayes
# factor, then lowest full-sib-versus-unrelated, then ID order.
.cso_weakest_member <- function(failed_ids, cavity) {
  scored <- order(
    cavity$fs_vs_hs[failed_ids],
    cavity$fs_vs_u[failed_ids],
    failed_ids
  )
  failed_ids[scored[[1L]]]
}

# Joint cluster log-likelihoods under one latent parental pair (full sib), one
# latent shared parent (half sib), and the unrelated background, reusing the
# reference check's formal shared-offspring kernels.
.cso_cluster_scores <- function(genotype, member_ids, population_af,
                                     error_rate, ref_sib_contamination,
                                     cavity = FALSE) {
  weight <- rep(1, length(member_ids))
  full <- .shared_offspring_loglik(
    genotype = genotype,
    child_ids = member_ids,
    child_weight = weight,
    sire_geno = NULL,
    dam_geno = NULL,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    cavity = cavity
  )
  half <- .shared_parent_loglik(
    genotype = genotype,
    child_ids = member_ids,
    child_weight = weight,
    shared_parent_geno = NULL,
    shared_role = "sire",
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    cavity = cavity
  )
  unrelated <- sum(vapply(member_ids, function(individual_id) {
    .background_loglik(
      genotype[individual_id, ],
      population_af,
      error_rate
    )
  }, numeric(1)))
  list(
    full_sib_loglik = full$loglik,
    half_sib_loglik = half$loglik,
    unrelated_loglik = unrelated,
    cluster_gap_log_bf = full$loglik - max(half$loglik, unrelated),
    effective_marker_count = full$effective,
    full_sib_cavity_loglik = full$cavity_loglik,
    half_sib_cavity_loglik = half$cavity_loglik
  )
}

# Per-member leave-one-out Bayes factors: the member's marginal full-sib
# contribution against the unrelated background and against the shared
# single-parent alternative. The leave-one-out logliks come from the kernels'
# additive joint log state, so no cluster score is recomputed per member.
.cso_member_cavity <- function(genotype, member_ids, scores, population_af,
                                    error_rate, ref_sib_contamination) {
  fs_contrib <- scores$full_sib_loglik - scores$full_sib_cavity_loglik
  hs_contrib <- scores$half_sib_loglik - scores$half_sib_cavity_loglik
  background <- vapply(member_ids, function(individual_id) {
    .background_loglik(
      genotype[individual_id, ],
      population_af,
      error_rate
    )
  }, numeric(1))
  list(
    fs_vs_u = stats::setNames(fs_contrib - background, member_ids),
    fs_vs_hs = stats::setNames(fs_contrib - hs_contrib, member_ids)
  )
}

# Insurance 2 wrapper: registered families whose per-cell formal gates pass
# for at least one cluster member.
.cso_competitor_check <- function(member_ids, competitor_ids, predictive,
                                       conditional_score_mat, conflict_mat,
                                       conflict_effective_mat, effective_mat,
                                       reference_family_table, tau_known_bf,
                                       tau_relation_bf, min_effective_markers,
                                       max_conflict) {
  if (length(competitor_ids) == 0L) {
    return(character(0))
  }
  claim <- .registered_claim_matrix(
    member_ids = member_ids,
    competitor_ids = competitor_ids,
    predictive = predictive,
    conditional_score_mat = conditional_score_mat,
    conflict_mat = conflict_mat,
    conflict_effective_mat = conflict_effective_mat,
    effective_mat = effective_mat,
    reference_family_table = reference_family_table,
    tau_known_bf = tau_known_bf,
    tau_relation_bf = tau_relation_bf,
    min_effective_markers = min_effective_markers,
    max_conflict = max_conflict
  )
  colnames(claim)[colSums(claim) > 0L]
}

# Insurance 2: per-cell formal gates for every cluster member against every
# registered competitor family. The family gap is a between-candidate decision
# quantity and is deliberately excluded (consistent with the `G0` envelope);
# non-identifiable families still count as competitors when the genetic gates
# pass, because an ambiguous registered duplicate is a real claimant.
.registered_claim_matrix <- function(member_ids, competitor_ids, predictive,
                                          conditional_score_mat, conflict_mat,
                                          conflict_effective_mat, effective_mat,
                                          reference_family_table, tau_known_bf,
                                          tau_relation_bf, min_effective_markers,
                                          max_conflict) {
  table_index <- match(competitor_ids, reference_family_table$family_id)
  ready <- reference_family_table$assignment_ready[table_index]
  ready[is.na(ready)] <- FALSE
  conditional <- conditional_score_mat[member_ids, competitor_ids, drop = FALSE]
  effective <- effective_mat[member_ids, competitor_ids, drop = FALSE]
  relation_gap <- predictive$relation_gap_matrix[member_ids, competitor_ids, drop = FALSE]
  relationship_effective <- predictive$relationship_effective_marker_count[
    member_ids,
    competitor_ids,
    drop = FALSE
  ]
  conflict <- conflict_mat[member_ids, competitor_ids, drop = FALSE]
  conflict_effective <- conflict_effective_mat[member_ids, competitor_ids, drop = FALSE]
  tolerance <- .relationship_tolerance(
    predictive$predictive_loglik_matrix[member_ids, competitor_ids, drop = FALSE],
    predictive$relationship_alternative_loglik[member_ids]
  )
  known_pass <- !is.na(conditional) & conditional >= tau_known_bf
  effective_pass <- !is.na(effective) & effective >= min_effective_markers
  relation_pass <- !is.na(relation_gap) & is.finite(relation_gap) &
    !is.na(relationship_effective) & relationship_effective >= min_effective_markers &
    abs(relation_gap) > tolerance & relation_gap >= tau_relation_bf
  conflict_block <- conflict_effective >= min_effective_markers &
    is.finite(conflict) & conflict > max_conflict
  claim <- known_pass & effective_pass & relation_pass & !conflict_block
  sweep(claim, 2L, ready, `&`)
}

# Insurance 3: recorded sire/dam IDs (possibly `NA`) of the target family with
# ref_check-safe reference-sibling offspring in other registered families (same-role sharing)
# must be pairwise full-sib-or-half-sib consistent with every cluster member.
.cso_indirect_parentage <- function(family_id, cluster_ids,
                                             parent_entries, reference_check,
                                             genotype, population_af, error_rate,
                                             ref_sib_contamination,
                                             ref_sib_mislabel_prior,
                                             max_bundle_states, tau_relation_bf,
                                             min_effective_markers) {
  entry <- parent_entries[[family_id]]
  recorded <- c(
    if (!is.null(entry) && .has_id(entry$sire_id)) c(sire = entry$sire_id),
    if (!is.null(entry) && .has_id(entry$dam_id)) c(dam = entry$dam_id)
  )
  not_available <- list(
    status = "NOT_AVAILABLE",
    detail = NA_character_,
    offspring_families = NA_character_
  )
  if (length(recorded) == 0L) {
    return(not_available)
  }
  any_offspring <- FALSE
  checked_families <- character(0)
  for (role in names(recorded)) {
    check <- .cso_role_offspring_check(
      family_id = family_id,
      role = role,
      parent_id = recorded[[role]],
      cluster_ids = cluster_ids,
      parent_entries = parent_entries,
      reference_check = reference_check,
      genotype = genotype,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      max_bundle_states = max_bundle_states,
      tau_relation_bf = tau_relation_bf,
      min_effective_markers = min_effective_markers
    )
    if (identical(check$status, "CONTRADICTED")) {
      return(list(
        status = "CONTRADICTED",
        detail = check$detail,
        offspring_families = paste(
          unique(c(checked_families, check$families)),
          collapse = "|"
        )
      ))
    }
    if (identical(check$status, "CONSISTENT")) {
      any_offspring <- TRUE
      checked_families <- c(checked_families, check$families)
    }
  }
  if (!any_offspring) {
    return(not_available)
  }
  list(
    status = "CONSISTENT",
    detail = NA_character_,
    offspring_families = paste(unique(checked_families), collapse = "|")
  )
}

# One recorded parent's ref_check-safe reference-sibling offspring in other registered
# families (same role), checked pairwise against every cluster member.
.cso_role_offspring_check <- function(family_id, role, parent_id,
                                           cluster_ids, parent_entries,
                                           reference_check, genotype,
                                           population_af, error_rate,
                                           ref_sib_contamination,
                                           ref_sib_mislabel_prior,
                                           max_bundle_states, tau_relation_bf,
                                           min_effective_markers) {
  id_field <- paste0(role, "_id")
  sharing <- names(parent_entries)[vapply(parent_entries, function(candidate) {
    .has_id(candidate[[id_field]]) &&
      identical(candidate[[id_field]], parent_id)
  }, logical(1))]
  sharing <- setdiff(sharing, family_id)
  no_offspring <- list(
    status = "NO_OFFSPRING",
    families = character(0),
    detail = NA_character_
  )
  if (length(sharing) == 0L) {
    return(no_offspring)
  }
  ref_sib_check <- reference_check$ref_sibs
  offspring <- ref_sib_check$individual_id[
    ref_sib_check$recorded_family %in% sharing &
      ref_sib_check$status %in% .safe_ref_sib_status
  ]
  if (length(offspring) == 0L) {
    return(no_offspring)
  }
  for (offspring_id in offspring) {
    for (member_id in cluster_ids) {
      relation <- .cluster_pair_relation(
        genotype = genotype,
        left_id = offspring_id,
        right_id = member_id,
        population_af = population_af,
        error_rate = error_rate,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = ref_sib_mislabel_prior,
        max_bundle_states = max_bundle_states
      )
      if (!.pair_half_sib_pass(
        relation,
        tau_relation_bf,
        min_effective_markers
      )) {
        return(list(
          status = "CONTRADICTED",
          families = sharing,
          detail = paste0(
            role, "=", parent_id,
            ";offspring=", offspring_id,
            ";member=", member_id,
            ";offspring_families=", paste(sharing, collapse = "|")
          )
        ))
      }
    }
  }
  list(status = "CONSISTENT", families = sharing, detail = NA_character_)
}

# Pairwise relationship scoring reuses the reference check's formal relationship oracle
# (full_sib/half_sib/split/unrelated posterior-predictive comparison); no new
# empirical score is introduced for the tier.
.cluster_pair_relation <- function(genotype, left_id, right_id,
                                        population_af, error_rate,
                                        ref_sib_contamination,
                                        ref_sib_mislabel_prior,
                                        max_bundle_states) {
  .bundle_relation_oracle(
    genotype = genotype,
    child_ids = c(left_id, right_id),
    child_weight = c(1, 1),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states
  )
}

.pair_half_sib_pass <- function(relation, tau_relation_bf,
                                     min_effective_markers) {
  !isTRUE(relation$exceeded) &&
    relation$best_relationship %in% c("full_sib", "half_sib") &&
    is.finite(relation$relationship_gap) &&
    relation$relationship_gap >= tau_relation_bf &&
    relation$effective >= min_effective_markers
}

.cso_family_frame <- function() {
  data.frame(
    family_id = character(0),
    ref_sib_id = character(0),
    ref_sib_status = character(0),
    n_reject_pool = integer(0),
    n_ref_sib_consistent = integer(0),
    n_cluster_tests = integer(0),
    cluster_gap_log_bf = numeric(0),
    min_member_cavity_log_bf = numeric(0),
    min_member_cavity_fs_vs_hs_log_bf = numeric(0),
    competing_families = character(0),
    indirect_parentage = character(0),
    indirect_detail = character(0),
    outcome = character(0),
    stringsAsFactors = FALSE
  )
}

.cso_member_frame <- function() {
  data.frame(
    individual_id = character(0),
    family_id = character(0),
    original_reject_reason = character(0),
    stringsAsFactors = FALSE
  )
}

# ============================================================================
# Post-assignment genotyping-error consistency (design section 4.2.2)
# ============================================================================

#' Post-assignment genotyping-error consistency diagnostic
#'
#' Compares the Mendelian conflicts observed on the `ASSIGNED` set with the
#' conflicts the same calls would produce under the error rate the assignment
#' actually used. The comparison is read-only: it changes no decision, writes
#' no error rate back, and never starts a re-ref_check or a re-assignment.
#'
#' Only complete trios enter the denominator: an individual, its assigned
#' registered family, and both parent genotypes must be non-missing at a
#' marker. The expected conflict probability for one family and marker is the
#' posterior-predictive mass on offspring dosages outside the set the observed
#' parents can produce, exactly as `.build_family_models()` computes it.
#' The diagnostic is therefore a comparison against the fitted model, not a
#' comparison of the observed conflict rate with the raw `error_rate`.
#'
#' Conflict counts are correlated within families and across markers, so the
#' intervals are descriptive: the overall interval is a delete-one-family
#' sensitivity summary, and the family and marker intervals are Poisson working
#' approximations. They are not calibrated confidence intervals and are not
#' used for a formal test.
#'
#' @param assignment The final individual-level assignment data frame. Only
#'   rows with `status = "ASSIGNED"` enter the denominator.
#' @param conflict_matrix The final individual-by-family Mendelian conflict
#'   rate matrix, with individuals in rows and family columns. Columns outside
#'   the registered set (X candidate types) are read for observed readings only.
#' @param effective_count The final individual-by-family count of markers at
#'   which the individual and both parents are non-missing, published as
#'   `result$conflict_effective_marker_count`.
#' @param conflict_probability A family-by-marker matrix of expected conflict
#'   probabilities, aligned by family ID to the columns of `conflict_matrix` and
#'   by marker ID to the columns of `genotype`. It is produced alongside the
#'   posterior-predictive model and is not stored on the result object.
#' @param genotype The genotype matrix used for assignment.
#' @param parents The parent object that produced `conflict_matrix`, or `NULL`
#'   when the run has no parent record at all (no scoring reference, or an
#'   reference-sibling-only reference). In that state every family is a `no_trio` row and
#'   `parent_source` is `"none"`.
#' @param error_rate The marker error rate vector actually used by the call.
#' @param reference_family_table The final reference family table. Registered
#'   families are identified by `status`, not by table membership: rows whose
#'   status is `"UNREGISTERED_CROSS"` (X candidate type) or
#'   `"LATENT_PARENT_NODE"` (L candidate type) are diagnostics candidates and are
#'   excluded. Both candidate types are appended to this table, so membership
#'   alone would wrongly treat them as registered.
#' @param parent_source Label recorded in `settings$parent_source`.
#' @param conflict_matrix_source Label recorded in
#'   `settings$conflict_matrix_source`.
#' @param mode One of `"summary"`, `"marker"`, or `"none"`. `"none"` returns
#'   `NULL`; `"marker"` adds the per-marker table when the `2e8` cell budget is
#'   respected.
#' @param error_rate_mode The shape of the rate before expansion: `"scalar"`
#'   when one value was supplied, `"marker_vector"` when one value per marker
#'   was supplied, even if all values are equal. `NULL` derives the shape from
#'   the length of `error_rate`.
#' @param error_rate_mode_note `"inferred"` when `error_rate_mode` could only be
#'   inferred from a frozen ref_check created before the reference check recorded the input
#'   shape; `NA` otherwise.
#'
#' @return `NULL` for `mode = "none"`; otherwise a list with `overall` (one
#'   row), `by_family` (one row per family carrying at least one assigned
#'   individual, zero-call rows included; a family outside the final reference
#'   table reports observed calls and conflicts when its trio is scorable, with
#'   `expected_conflicts = NA` and note `no_predictive_model`, and a `no_trio`
#'   zero-call row when it has no scorable trio; such families never enter the
#'   overall totals), `by_marker` (`NULL`
#'   unless computed), and `settings`. Status words are `NO_CONFLICT`, `EXPECTED_ZERO`,
#'   `WITHIN_ASSUMED`, `ABOVE_ASSUMED`, and `INSUFFICIENT`. There is no
#'   `BELOW_ASSUMED`: a deployed error rate is an upper bound, so a low observed
#'   rate is not an anomaly.
#'
#' @family assignment
#' @examples
#' sim <- simulate_sibswift_data(n_families = 2, n_snps = 80, seed = 1)
#' tmp_parents <- tempfile(fileext = ".csv")
#' write.csv(sim$parents, tmp_parents, row.names = FALSE)
#' parents <- read_parents(tmp_parents, sim$genotype)
#' tmp_ref_sibs <- tempfile(fileext = ".csv")
#' write.csv(sim$ref_sibs, tmp_ref_sibs, row.names = FALSE)
#' ref_sibs <- read_ref_sibs(tmp_ref_sibs, sim$genotype)
#' result <- sibswift_assign(sim$genotype, parents, ref_sibs)
#' str(result$error_consistency)
#' unlink(c(tmp_parents, tmp_ref_sibs))
#' @keywords internal
.error_consistency <- function(
    assignment, conflict_matrix, effective_count,
    conflict_probability, genotype, parents, error_rate,
    reference_family_table, parent_source, conflict_matrix_source,
    mode = c("summary", "marker", "none"), error_rate_mode = NULL,
    error_rate_mode_note = NA_character_) {
  mode <- match.arg(mode)
  if (mode == "none") {
    return(NULL)
  }
  # `sibswift_assign()` passes the shape it recorded before expanding the rate.
  # Direct callers hand in the rate before the expansion below, so their input
  # shape is still readable from its length.
  error_rate_mode <- .ec_mode_from_rate(error_rate_mode, error_rate)
  error_rate_mode <- match.arg(error_rate_mode, c("scalar", "marker_vector"))
  level <- 0.95
  min_expected <- 5
  marker_ids <- colnames(genotype)
  if (length(error_rate) == 1L) {
    error_rate <- rep(error_rate, length(marker_ids))
  }
  registered <- .ec_registered(reference_family_table)
  .ec_validate(
    assignment, conflict_matrix, effective_count,
    genotype, error_rate, registered
  )
  if (length(registered) == 0L) {
    parent_source <- "none"
    conflict_matrix_source <- "empty_reference"
  }
  .ec_check_sources(parent_source, conflict_matrix_source)

  assigned <- assignment[assignment$status == "ASSIGNED", , drop = FALSE]
  n_assigned_total <- nrow(assigned)
  assigned_id <- as.character(assigned$individual_id)
  assigned_family <- as.character(assigned$assigned_family)
  scorable <- intersect(registered, colnames(conflict_matrix))
  not_scorable <- !(assigned_family %in% scorable)
  # A family that is registered but has no final conflict column cannot be
  # matched by ID. Silently dropping it would make the denominator depend on a
  # matrix-assembly defect, so the diagnostic aborts instead.
  missing_column <- assigned_family %in% registered & not_scorable
  if (any(missing_column)) {
    .ec_abort(
      "A registered assigned family has no column in `conflict_matrix`.",
      sprintf(
        "Families: %s",
        paste(unique(assigned_family[missing_column]), collapse = ", ")
      )
    )
  }
  # Every family carrying an assigned individual gets a `by_family` row, even
  # when it is not in the registered set. An empty formal reference can still
  # hand a business assignment to a family with no reference record
  # (`CLUSTER_SELF_ONLY` does exactly that), and the published contract is one
  # row per family with assigned individuals -- zero-call rows included.
  family_ids <- unique(assigned_family[!is.na(assigned_family)])
  family_index <- match(assigned_family, family_ids)
  scorable_family <- family_ids %in% scorable
  # `scorable` is the denominator set. A non-registered family may still own a
  # conflict-matrix column (X candidate types do), so observed conflicts are
  # looked up on the wider column set while overall totals stay registered-only.
  scorable_index <- match(assigned_family, scorable)
  observed_index <- match(assigned_family, colnames(conflict_matrix))
  # `parent_source = "none"` is the honest state of a reference-sibling-only reference:
  # there is no parent record, so every family is a `no_trio` row. Any other
  # label declares a parent object and must be able to supply it.
  if (length(family_ids) > 0L && is.null(parents) &&
      !identical(parent_source, "none")) {
    .ec_abort(
      "The parent object is missing for registered assigned families.",
      "The parent object must be the one that produced `conflict_matrix`."
    )
  }
  availability <- .ec_availability(
    parents, family_ids, marker_ids, genotype
  )
  # A non-registered family keeps the availability its parent record supports.
  # An X candidate with both parents and a conflict column is scorable: its
  # observed calls and conflicts are reported, its expected mass stays `NA`
  # because the fitted model has no row for it, and it never enters the overall
  # totals. A family with no scorable trio stays a zero-call row.
  marker_requested <- mode == "marker"
  budget_exceeded <- .ec_marker_budget(
    n_assigned_total, length(marker_ids)
  )
  marker_computed <- marker_requested && !budget_exceeded
  marker_reason <- if (!marker_requested) {
    "not_requested"
  } else if (budget_exceeded) {
    "compute_budget"
  } else {
    NA_character_
  }
  # The budget must gate the counting as well as the table: the per-marker
  # conflict pass is the expensive part of the sweep.
  accumulated <- .ec_accumulate(
    genotype = genotype,
    ids = assigned_id,
    family_ids = family_ids,
    family_index = family_index,
    vectors = availability,
    marker_detail = marker_computed,
    aggregate_family = scorable_family
  )
  # A scorable trio whose family has no observation column is an assembly
  # defect, not a zero-conflict reading. The missing cell would otherwise stay
  # `NA` and the family and overall sums would silently count it as zero.
  missing_observed <- is.na(observed_index) & accumulated$n_calls > 0
  if (any(missing_observed)) {
    first <- which(missing_observed)[[1L]]
    .ec_abort(
      "A scorable assigned family has no column in the observation conflict matrix.",
      sprintf(
        "%d row(s); first: individual %s, family %s, calls %d.",
        sum(missing_observed),
        assigned_id[[first]],
        assigned_family[[first]],
        as.integer(accumulated$n_calls[[first]])
      )
    )
  }
  observed <- .ec_observed_counts(
    assigned = assigned,
    scorable_index = scorable_index,
    observed_index = observed_index,
    calls = accumulated$n_calls,
    conflict_matrix = conflict_matrix,
    effective_count = effective_count
  )
  included <- observed$included
  conflicts <- observed$counts
  registered_rows <- !is.na(scorable_index)
  n_included <- sum(included)
  n_calls <- sum(accumulated$n_calls[registered_rows])

  # Expected mass is only defined for families the fitted model covers. A
  # non-registered family has no predictive row even when its trio is scorable,
  # so its expected mass stays `NA`; the observed side is still reported.
  expected_family <- rep(NA_real_, length(family_ids))
  expected_marker <- if (marker_computed) numeric(length(marker_ids)) else NULL
  unavailable <- FALSE
  if (any(scorable_family)) {
    expected_state <- .ec_expected_mass(
      conflict_probability,
      family_ids[scorable_family],
      marker_ids,
      accumulated$n_fm[scorable_family, , drop = FALSE],
      marker_detail = marker_computed
    )
    unavailable <- expected_state$unavailable
    expected_family[scorable_family] <- expected_state$expected_family
    expected_marker <- expected_state$expected_marker
  }
  expected_total <- .pairwise_sum(expected_family[scorable_family])
  n_informative <- sum(expected_family[scorable_family] > 0)

  family_calls <- numeric(length(family_ids))
  family_conflicts <- numeric(length(family_ids))
  family_included <- integer(length(family_ids))
  for (family in seq_along(family_ids)) {
    rows <- which(family_index == family)
    family_included[[family]] <- sum(included[rows])
    family_calls[[family]] <- sum(accumulated$n_calls[rows])
    family_conflicts[[family]] <- sum(conflicts[rows], na.rm = TRUE)
  }

  excluded <- .ec_excluded(
    assignment = assignment,
    assigned_family = assigned_family,
    not_scorable = not_scorable,
    family_index = family_index,
    family_notes = availability$notes,
    calls = accumulated$n_calls,
    included = included
  )
  counted <- sum(unlist(excluded, use.names = FALSE)) + n_included
  if (counted != nrow(assignment)) {
    .ec_abort(
      "Individual exclusion classes do not add up to the assignment rows.",
      sprintf("Counted %d of %d.", counted, nrow(assignment))
    )
  }

  # The delete-one summary must see the same family set as the totals: an
  # outside family's conflicts are reported in `by_family` but contribute to
  # neither side of the overall ratio, so they are zeroed here.
  overall_family_conflicts <- family_conflicts
  overall_family_conflicts[!scorable_family] <- 0
  overall_family_expected <- expected_family
  overall_family_expected[!scorable_family] <- 0
  overall <- .ec_overall(
    n_included = n_included,
    n_families = sum(family_included > 0L),
    n_informative_families = n_informative,
    n_calls = n_calls,
    n_conflicts = sum(conflicts[registered_rows], na.rm = TRUE),
    expected_conflicts = expected_total,
    family_conflicts = overall_family_conflicts,
    family_expected = overall_family_expected,
    level = level,
    min_expected = min_expected,
    fallback_note = .ec_overall_note(
      n_assigned_total, length(registered), n_calls
    )
  )
  by_family <- .ec_family_table(
    family_ids = family_ids,
    notes = availability$notes,
    family_included = family_included,
    calls = family_calls,
    conflicts = family_conflicts,
    expected = expected_family,
    level = level,
    min_expected = min_expected,
    unavailable = unavailable
  )
  by_marker <- if (marker_computed) {
    .ec_marker_table(
      marker_ids = marker_ids,
      n_fm = accumulated$n_fm,
      conflicts = accumulated$marker_conflicts,
      expected = if (unavailable) {
        rep(NA_real_, length(marker_ids))
      } else {
        expected_marker
      },
      level = level,
      min_expected = min_expected,
      unavailable = unavailable
    )
  } else {
    NULL
  }
  if (unavailable) {
    overall <- .ec_force_unavailable(overall)
    overall$note <- "predictive_model_unavailable"
    by_family <- .ec_force_unavailable(by_family)
    by_marker <- .ec_force_unavailable(by_marker)
  }

  settings <- list(
    error_rate_source = "params$error_rate",
    error_rate_mode = error_rate_mode,
    error_rate_mode_note = error_rate_mode_note,
    error_rate_summary = list(
      min = min(error_rate),
      median = stats::median(error_rate),
      max = max(error_rate)
    ),
    n_assigned_total = n_assigned_total,
    parent_source = parent_source,
    conflict_matrix_source = conflict_matrix_source,
    trio_definition = "individual_and_both_parents_non_missing",
    excluded = excluded,
    marker_min_expected_conflicts = min_expected,
    interval_level = level,
    ci_method_overall = "delete_one_family_sensitivity",
    ci_method_family = "poisson_working_approximation",
    ci_method_marker = "poisson_working_approximation",
    error_consistency_mode = mode,
    diagnostic_version = "sibswift_error_consistency_v1",
    marker_detail = list(
      requested = marker_requested,
      computed = marker_computed,
      reason = marker_reason
    )
  )
  if (unavailable) {
    settings$unavailable_reason <- "predictive_model_unavailable"
  }
  list(
    overall = overall,
    by_family = by_family,
    by_marker = by_marker,
    settings = settings
  )
}

.ec_abort <- function(message, detail = NULL) {
  cli::cli_abort(c(message, "x" = detail))
}

# Registered families are identified by the explicit `status` marker, never by
# table membership: the X and L candidate types are appended to the final
# reference family table (`R/registered_cross_discovery.R`) and would otherwise
# enter the denominator if a future release lets them reach `ASSIGNED`.
.ec_registered <- function(reference_family_table) {
  if (!is.data.frame(reference_family_table) ||
      !"family_id" %in% names(reference_family_table)) {
    .ec_abort(
      "`reference_family_table` must carry a `family_id` column.",
      "The diagnostic matches families by ID, never by position."
    )
  }
  ids <- as.character(reference_family_table$family_id)
  if (anyNA(ids) || anyDuplicated(ids)) {
    .ec_abort(
      "`reference_family_table$family_id` must be unique and non-missing."
    )
  }
  keep <- rep(TRUE, length(ids))
  if ("status" %in% names(reference_family_table)) {
    keep <- !reference_family_table$status %in%
      c("UNREGISTERED_CROSS", "LATENT_PARENT_NODE")
  }
  ids[keep]
}

.ec_marker_budget <- function(n_assigned, n_marker) {
  # Cast before multiplying: integer overflow would turn the comparison into
  # `NA` and silently skip the budget.
  as.numeric(n_assigned) * as.numeric(n_marker) > 2e8
}

.ec_check_sources <- function(parent_source, conflict_matrix_source) {
  if (!parent_source %in% c(
    "raw_scoring_parents", "static_references_parents", "none"
  )) {
    .ec_abort("Unknown `parent_source` label.", parent_source)
  }
  if (!conflict_matrix_source %in% c(
    "raw", "static_baseline", "empty_reference"
  )) {
    .ec_abort(
      "Unknown `conflict_matrix_source` label.", conflict_matrix_source
    )
  }
  invisible(TRUE)
}

.ec_validate <- function(assignment, conflict_matrix, effective_count,
                              genotype, error_rate, registered) {
  ids <- .ec_validate_assignment(assignment)
  .ec_validate_matrix(
    assignment, ids, conflict_matrix, effective_count, genotype
  )
  .ec_validate_error_rate(error_rate, ncol(genotype))
  if (anyDuplicated(registered)) {
    .ec_abort("Registered family IDs are duplicated.")
  }
  invisible(TRUE)
}

.ec_validate_assignment <- function(assignment) {
  required <- c("individual_id", "assigned_family", "status")
  if (!is.data.frame(assignment) || !all(required %in% names(assignment))) {
    .ec_abort(
      "`assignment` must carry `individual_id`, `assigned_family`, and `status`."
    )
  }
  if (!all(assignment$status %in% c("ASSIGNED", "REJECT"))) {
    .ec_abort(
      "`assignment$status` carries a state this diagnostic does not handle.",
      "Only `ASSIGNED` enters the denominator."
    )
  }
  ids <- as.character(assignment$individual_id)
  if (anyNA(ids) || anyDuplicated(ids)) {
    .ec_abort("`assignment$individual_id` must be unique and non-missing.")
  }
  ids
}

.ec_validate_matrix <- function(assignment, ids, conflict_matrix,
                                     effective_count, genotype) {
  if (!is.matrix(conflict_matrix) ||
      !identical(dim(conflict_matrix), dim(effective_count)) ||
      !identical(dimnames(conflict_matrix), dimnames(effective_count))) {
    .ec_abort(
      "The conflict matrix and its effective-marker count are not paired."
    )
  }
  if (is.null(colnames(genotype))) {
    .ec_abort("`genotype` must carry marker column names.")
  }
  # An empty reference publishes an N-by-0 matrix with no dimnames. There is
  # then nothing to match by ID, so the name check only applies once a column
  # exists.
  if (ncol(conflict_matrix) > 0L &&
      (is.null(rownames(conflict_matrix)) ||
       is.null(colnames(conflict_matrix)))) {
    .ec_abort(
      "A non-empty conflict matrix must carry row and column names."
    )
  }
  assigned_ids <- ids[assignment$status == "ASSIGNED"]
  if (ncol(conflict_matrix) > 0L &&
      !all(assigned_ids %in% rownames(conflict_matrix))) {
    .ec_abort(
      "Assigned individuals are missing from `conflict_matrix`.",
      "The conflict matrix and assignment must describe the same test set."
    )
  }
  invisible(TRUE)
}

.ec_validate_error_rate <- function(error_rate, n_marker) {
  if (length(error_rate) == 1L) {
    error_rate <- rep(error_rate, n_marker)
  }
  if (length(error_rate) != n_marker ||
      anyNA(error_rate) || any(!is.finite(error_rate)) ||
      any(error_rate < 0 | error_rate > 1)) {
    .ec_abort(
      "`error_rate` must be one value or one value per marker, in [0, 1]."
    )
  }
  invisible(TRUE)
}

.ec_parent_vector <- function(parent, which, marker_ids) {
  n_marker <- length(marker_ids)
  genotype <- if (is.null(parent)) NULL else parent[[paste0(which, "_geno")]]
  if (is.null(genotype)) {
    return(rep(NA_integer_, n_marker))
  }
  if (!is.null(names(genotype))) {
    if (!all(marker_ids %in% names(genotype))) {
      .ec_abort(
        "A parent genotype vector does not cover every marker.",
        sprintf("Role: %s.", which)
      )
    }
    genotype <- genotype[marker_ids]
  }
  if (length(genotype) != n_marker) {
    .ec_abort(
      "A parent genotype vector has the wrong length.",
      sprintf("Role: %s.", which)
    )
  }
  invalid <- !is.na(genotype) & (
    genotype < 0 | genotype > 2 | genotype != as.integer(genotype)
  )
  if (any(invalid)) {
    .ec_abort(
      "A parent genotype vector does not use dosage encoding 0/1/2/NA.",
      sprintf("Role: %s.", which)
    )
  }
  as.integer(genotype)
}

.ec_availability <- function(parents, family_ids, marker_ids, genotype) {
  n_family <- length(family_ids)
  notes <- rep(NA_character_, n_family)
  sire_list <- vector("list", n_family)
  dam_list <- vector("list", n_family)
  # The Joint route publishes the raw parent table, the raw route publishes a
  # resolved lookup. `.normalize_parents()` is the package's single bridge
  # between those shapes: it resolves ID-only rows from `genotype` exactly as
  # the scoring call did, so the diagnostic reads the same parent dosages.
  parent_map <- .normalize_parents(parents, genotype)
  for (family in seq_len(n_family)) {
    family_id <- family_ids[[family]]
    parent <- parent_map[[family_id]]
    sire <- .ec_parent_vector(parent, "sire", marker_ids)
    dam <- .ec_parent_vector(parent, "dam", marker_ids)
    sire_list[[family]] <- sire
    dam_list[[family]] <- dam
    registered_trio <- !is.null(parent) &&
      (.has_id(parent$sire_id) || !is.null(parent$sire_geno)) &&
      (.has_id(parent$dam_id) || !is.null(parent$dam_geno))
    if (!registered_trio) {
      notes[[family]] <- "no_trio"
      next
    }
    # All-missing parent genotypes are a separate diagnostic from an incomplete
    # registered trio, even though they carry no parental genetic evidence.
    if (!any(!is.na(sire)) || !any(!is.na(dam))) {
      notes[[family]] <- "no_parent_genotype"
      next
    }
    if (!any(!is.na(sire) & !is.na(dam))) {
      notes[[family]] <- "no_joint_parent_marker"
    }
  }
  list(notes = notes, sire = sire_list, dam = dam_list)
}

.ec_allowed_grid <- function() {
  grid <- array(FALSE, dim = c(3L, 3L, 3L))
  for (sire in 0:2) {
    for (dam in 0:2) {
      grid[sire + 1L, dam + 1L, ] <-
        .compute_allowed_genotypes(sire, dam)[1L, ]
    }
  }
  grid
}

# Split a position vector into consecutive blocks so that one
# individual-by-marker block never exceeds `cell_budget` cells. Bounding the
# block bounds the peak of the sweep independently of how many markers the
# genotype carries; without it, 1,000 assigned individuals at 100,000 markers
# would materialize a 400 MB integer matrix per family block, and four
# same-sized logical copies (`valid`, `conflicts`, `hit`, and the expanded
# parent pattern) would add 1.6 GB on top.
.ec_marker_blocks <- function(index, n_row, cell_budget = 1e6) {
  size <- max(1L, floor(cell_budget / max(1L, n_row)))
  split(index, ceiling(seq_along(index) / size))
}

.ec_accumulate <- function(genotype, ids, family_ids, family_index,
                                vectors, marker_detail,
                                aggregate_family = rep(TRUE, length(family_ids)),
                                chunk_size = 1000L, cell_budget = 1e6) {
  n_marker <- ncol(genotype)
  n_family <- length(family_ids)
  n_fm <- matrix(
    0L,
    nrow = n_family,
    ncol = n_marker,
    dimnames = list(family_ids, colnames(genotype))
  )
  n_calls <- numeric(length(ids))
  marker_conflicts <- if (marker_detail) numeric(n_marker) else NULL
  allowed_grid <- .ec_allowed_grid()
  for (family in seq_len(n_family)) {
    rows <- which(family_index == family)
    if (length(rows) == 0L) {
      next
    }
    sire <- vectors$sire[[family]]
    dam <- vectors$dam[[family]]
    parent_ok <- !is.na(sire) & !is.na(dam)
    if (!any(parent_ok)) {
      next
    }
    size <- sum(parent_ok)
    allowed <- matrix(FALSE, nrow = size, ncol = 3L)
    for (child in 0:2) {
      allowed[, child + 1L] <- allowed_grid[cbind(
        sire[parent_ok] + 1L,
        dam[parent_ok] + 1L,
        child + 1L
      )]
    }
    positions <- seq_len(n_marker)[parent_ok]
    blocks <- split(rows, ceiling(seq_along(rows) / chunk_size))
    for (block in blocks) {
      marker_blocks <- .ec_marker_blocks(
        seq_along(positions), length(block), cell_budget
      )
      for (chunk in marker_blocks) {
        markers <- positions[chunk]
        called <- genotype[ids[block], markers, drop = FALSE]
        valid <- !is.na(called)
        n_fm[family, markers] <- n_fm[family, markers] + colSums(valid)
        n_calls[block] <- n_calls[block] + rowSums(valid)
        # Per-family and per-marker aggregates feed the denominator and the
        # marker table, so families outside the denominator contribute calls
        # only. Their `n_fm` row is zeroed after the sweep.
        if (!marker_detail || !aggregate_family[[family]]) {
          next
        }
        conflicts <- matrix(
          FALSE,
          nrow = nrow(called),
          ncol = length(markers)
        )
        for (child in 0:2) {
          hit <- !is.na(called) & called == child
          if (!any(hit)) {
            next
          }
          bad <- !allowed[chunk, child + 1L]
          conflicts[hit] <- rep(bad, each = nrow(called))[hit]
        }
        marker_conflicts[markers] <-
          marker_conflicts[markers] + colSums(conflicts)
      }
    }
  }
  n_fm[!aggregate_family, ] <- 0L
  list(n_fm = n_fm, n_calls = n_calls, marker_conflicts = marker_conflicts)
}

.ec_observed_counts <- function(assigned, scorable_index, observed_index,
                                     calls, conflict_matrix, effective_count) {
  n_assigned <- nrow(assigned)
  counts <- rep(NA_real_, n_assigned)
  # `included` is the denominator flag: registered families with at least one
  # call. `observed` is wider: a non-registered family with a conflict column
  # gets its observed readings without entering any overall total.
  included <- !is.na(scorable_index) & calls > 0
  observed <- which(!is.na(observed_index))
  if (length(observed) > 0L) {
    index <- cbind(
      match(
        as.character(assigned$individual_id[observed]),
        rownames(conflict_matrix)
      ),
      match(
        as.character(assigned$assigned_family[observed]),
        colnames(conflict_matrix)
      )
    )
    if (anyNA(index)) {
      .ec_abort(
        "An assigned individual and family pair is missing from `conflict_matrix`."
      )
    }
    effective <- effective_count[index]
    if (anyNA(effective) || any(effective != calls[observed])) {
      mismatch <- which(is.na(effective) | effective != calls[observed])
      first <- observed[mismatch[[1L]]]
      .ec_abort(
        "`conflict_effective_marker_count` does not match the trio call counts.",
        sprintf(
          "%d mismatched rows; first: %s/%s matrix=%s computed=%s.",
          length(mismatch),
          as.character(assigned$individual_id[first]),
          as.character(assigned$assigned_family[first]),
          format(effective[mismatch[[1L]]]),
          format(calls[first])
        )
      )
    }
  }
  counted <- observed[calls[observed] > 0]
  if (length(counted) == 0L) {
    return(list(counts = counts, included = included))
  }
  index <- cbind(
    match(as.character(assigned$individual_id[counted]),
          rownames(conflict_matrix)),
    match(as.character(assigned$assigned_family[counted]),
          colnames(conflict_matrix))
  )
  rate <- conflict_matrix[index]
  if (anyNA(rate)) {
    .ec_abort(
      "Observed individuals carry a missing conflict rate.",
      "The conflict matrix and the trio definition are not from the same run."
    )
  }
  scaled <- rate * calls[counted]
  if (max(abs(scaled - round(scaled))) >= 1e-6) {
    .ec_abort(
      "A conflict rate does not restore to an integer conflict count."
    )
  }
  counts[counted] <- round(scaled)
  list(counts = counts, included = included)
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

# Row sums with vectorised compensated (Neumaier) accumulation: one pass over
# the columns, each pass adding a whole column at once. The expected-conflict
# boundary needs a family total of exactly one from six equal marker terms;
# a plain double row sum gives 0.99999999999999989 on platforms where long
# double is double, while the compensated sum rounds to one everywhere.
.compensated_row_sums <- function(values) {
  if (ncol(values) == 0L) {
    return(numeric(nrow(values)))
  }
  total <- numeric(nrow(values))
  compensation <- numeric(nrow(values))
  for (column in seq_len(ncol(values))) {
    updated <- .neumaier_add(
      total, compensation, as.numeric(values[, column])
    )
    total <- updated$total
    compensation <- updated$compensation
  }
  total + compensation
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

# Resolve the expected-conflict mass for the assigned families. A missing
# predictive model is a declared state, not an error: the observed side is
# still reported, while every ratio and interval stays NA. An empty assigned
# set is not that state -- there is simply nothing to weigh.
.ec_expected_mass <- function(conflict_probability, family_ids,
                                   marker_ids, n_fm, marker_detail = FALSE,
                                   cell_budget = 1e6) {
  if (length(family_ids) == 0L) {
    return(list(
      unavailable = FALSE,
      probability = NULL,
      expected_family = numeric(0),
      expected_marker = if (marker_detail) numeric(length(marker_ids)) else NULL
    ))
  }
  if (is.null(conflict_probability)) {
    return(list(
      unavailable = TRUE,
      probability = NULL,
      expected_family = rep(NA_real_, length(family_ids)),
      expected_marker = NULL
    ))
  }
  probability <- .ec_probability(
    conflict_probability, family_ids, marker_ids
  )
  # Multiply in marker blocks as well: the full family-by-marker product is a
  # second copy of the largest matrix the diagnostic holds, and it is avoidable
  # at no extra pass over the cells.
  expected_family <- numeric(length(family_ids))
  compensation <- numeric(length(family_ids))
  expected_marker <- if (marker_detail) numeric(length(marker_ids)) else NULL
  blocks <- .ec_marker_blocks(
    seq_along(marker_ids), length(family_ids), cell_budget
  )
  for (block in blocks) {
    weighted <- n_fm[, block, drop = FALSE] *
      probability[, block, drop = FALSE]
    # The boundary fixture has five families at an expected mass of exactly
    # one. A plain double row sum reaches 0.99999999999999989 there and the
    # total falls below `min_expected`; the compensated row sum rounds it to
    # one on every platform. Block totals are added with compensation too, so
    # a multi-block run keeps the same guarantee.
    updated <- .neumaier_add(
      expected_family, compensation, .compensated_row_sums(weighted)
    )
    expected_family <- updated$total
    compensation <- updated$compensation
    if (marker_detail) {
      expected_marker[block] <- colSums(weighted)
    }
  }
  expected_family <- expected_family + compensation
  list(
    unavailable = FALSE,
    probability = probability,
    expected_family = expected_family,
    expected_marker = expected_marker
  )
}

.ec_probability <- function(conflict_probability, family_ids,
                                 marker_ids) {
  if (!is.matrix(conflict_probability) ||
      is.null(rownames(conflict_probability)) ||
      is.null(colnames(conflict_probability))) {
    .ec_abort(
      "`conflict_probability` must be a named family-by-marker matrix."
    )
  }
  missing_family <- setdiff(family_ids, rownames(conflict_probability))
  missing_marker <- setdiff(marker_ids, colnames(conflict_probability))
  if (length(missing_family) > 0L || length(missing_marker) > 0L) {
    .ec_abort(
      "`conflict_probability` is not aligned with the conflict matrix.",
      sprintf(
        "%d family and %d marker IDs are missing.",
        length(missing_family), length(missing_marker)
      )
    )
  }
  out <- conflict_probability[family_ids, marker_ids, drop = FALSE]
  # A probability mass may round a hair above one; anything further out is a
  # model defect rather than arithmetic, so the bound keeps a small tolerance.
  if (any(!is.finite(out)) || any(out < 0 | out > 1 + 1e-9)) {
    .ec_abort(
      "`conflict_probability` carries non-finite or out-of-range values."
    )
  }
  out
}

.ec_excluded <- function(assignment, assigned_family, not_scorable,
                              family_index, family_notes, calls, included) {
  # Every vector except `assignment` has one entry per ASSIGNED row. A rejected
  # row is therefore never in `not_scorable`, even though `sibswift_assign()`
  # writes the literal `"REJECT"` into `assigned_family`; the classes stay
  # exclusive in the design's fixed order.
  notes <- family_notes[family_index]
  # Non-registered assigned families also carry a `by_family` row, so their
  # individuals must not be counted a second time in the zero-call classes.
  # `n_not_registered_family` owns them.
  registered_rows <- !not_scorable
  list(
    n_reject = sum(assignment$status == "REJECT"),
    n_not_registered_family = sum(not_scorable),
    n_no_trio_family = sum(
      registered_rows & !is.na(notes) & notes == "no_trio"
    ),
    n_no_parent_genotype = sum(
      registered_rows & !is.na(notes) & notes == "no_parent_genotype"
    ),
    n_no_joint_parent_marker = sum(
      registered_rows & !is.na(notes) & notes == "no_joint_parent_marker"
    ),
    n_no_informative_marker = sum(
      registered_rows & is.na(notes) & !included
    )
  )
}

.ec_overall_note <- function(n_assigned_total, n_registered, n_calls) {
  # `no_scoring_reference` comes first: with no registered family nothing can
  # be assigned, so the reverse order would make this note unreachable.
  if (n_registered == 0L) {
    return("no_scoring_reference")
  }
  if (n_assigned_total == 0L) {
    return("no_assigned")
  }
  if (n_calls == 0L) {
    return("no_calls")
  }
  NA_character_
}

.ec_row_values <- function(n_calls, n_conflicts, expected_conflicts,
                                level, min_expected) {
  n <- length(n_calls)
  status <- rep(NA_character_, n)
  note <- rep(NA_character_, n)
  ratio <- rep(NA_real_, n)
  ci_low <- rep(NA_real_, n)
  ci_high <- rep(NA_real_, n)
  ci_method <- rep(NA_character_, n)

  zero_call <- n_calls == 0
  status[zero_call] <- "INSUFFICIENT"
  note[zero_call] <- "no_calls"

  # A called family outside the fitted model's family set has observed
  # readings but no expected side: the ratio and interval stay `NA` rather than
  # borrowing another family's model. Zero-call rows keep their availability
  # note instead, because they say why no call exists at all.
  no_model <- !zero_call & is.na(expected_conflicts)
  status[no_model] <- "INSUFFICIENT"
  note[no_model] <- "no_predictive_model"

  expected_zero <- !zero_call & !is.na(expected_conflicts) &
    expected_conflicts == 0
  status[expected_zero & n_conflicts == 0] <- "NO_CONFLICT"
  status[expected_zero & n_conflicts > 0] <- "EXPECTED_ZERO"
  note[expected_zero & n_conflicts > 0] <-
    "conflicts_under_zero_expectation"

  low_expected <- !zero_call & !is.na(expected_conflicts) &
    expected_conflicts > 0 & expected_conflicts < min_expected
  status[low_expected] <- "INSUFFICIENT"
  note[low_expected] <- "expected_conflicts_below_5"

  usable <- !zero_call & !is.na(expected_conflicts) &
    expected_conflicts >= min_expected
  ratio[usable] <- n_conflicts[usable] / expected_conflicts[usable]

  alpha <- 1 - level
  lower <- rep(NA_real_, n)
  upper <- rep(NA_real_, n)
  positive <- usable & n_conflicts > 0
  lower[positive] <- stats::qgamma(
    alpha / 2,
    shape = n_conflicts[positive]
  )
  lower[usable & n_conflicts == 0] <- 0
  upper[usable] <- stats::qgamma(
    1 - alpha / 2,
    shape = n_conflicts[usable] + 1
  )
  ci_ok <- usable & is.finite(lower) & is.finite(upper)
  ci_low[ci_ok] <- lower[ci_ok] / expected_conflicts[ci_ok]
  ci_high[ci_ok] <- upper[ci_ok] / expected_conflicts[ci_ok]
  ci_method[ci_ok] <- "poisson_working_approximation"
  status[ci_ok] <- ifelse(
    ci_low[ci_ok] > 1,
    "ABOVE_ASSUMED",
    "WITHIN_ASSUMED"
  )
  degenerate <- usable & !ci_ok
  status[degenerate] <- "INSUFFICIENT"
  note[degenerate] <- "degenerate_interval"

  observed <- ifelse(n_calls > 0, n_conflicts / n_calls, NA_real_)
  expected_rate <- ifelse(
    n_calls > 0,
    expected_conflicts / n_calls,
    NA_real_
  )
  data.frame(
    n_calls = n_calls,
    n_conflicts = n_conflicts,
    expected_conflicts = expected_conflicts,
    observed_rate = observed,
    expected_rate = expected_rate,
    excess = observed - expected_rate,
    ratio = ratio,
    ci_low = ci_low,
    ci_high = ci_high,
    ci_method = ci_method,
    status = status,
    note = note,
    stringsAsFactors = FALSE
  )
}

.ec_family_table <- function(family_ids, notes, family_included,
                                  calls, conflicts, expected, level,
                                  min_expected, unavailable) {
  values <- .ec_row_values(
    calls, conflicts, expected, level, min_expected
  )
  zero_call <- calls == 0
  values$note[zero_call] <- ifelse(
    is.na(notes[zero_call]),
    "no_informative_marker",
    notes[zero_call]
  )
  if (unavailable) {
    values <- .ec_force_unavailable(values)
  }
  out <- data.frame(
    family_id = family_ids,
    n_included = as.integer(family_included),
    values,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

.ec_marker_table <- function(marker_ids, n_fm, conflicts, expected,
                                  level, min_expected, unavailable) {
  n_calls <- colSums(n_fm)
  n_families <- colSums(n_fm > 0)
  values <- .ec_row_values(
    n_calls, conflicts, expected, level, min_expected
  )
  if (unavailable) {
    values <- .ec_force_unavailable(values)
  }
  out <- data.frame(
    marker_id = marker_ids,
    n_families = as.integer(n_families),
    values,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

.ec_overall <- function(n_included, n_families, n_informative_families,
                             n_calls, n_conflicts, expected_conflicts,
                             family_conflicts, family_expected, level,
                             min_expected, fallback_note) {
  values <- .ec_row_values(
    n_calls, n_conflicts, expected_conflicts, level, min_expected
  )
  values <- .ec_overall_values(
    values = values,
    n_calls = n_calls,
    n_conflicts = n_conflicts,
    expected_conflicts = expected_conflicts,
    n_informative_families = n_informative_families,
    family_conflicts = family_conflicts,
    family_expected = family_expected,
    level = level,
    min_expected = min_expected,
    fallback_note = fallback_note
  )
  data.frame(
    n_included = as.integer(n_included),
    n_families = as.integer(n_families),
    n_informative_families = as.integer(n_informative_families),
    values,
    stringsAsFactors = FALSE
  )
}

.ec_overall_values <- function(values, n_calls, n_conflicts,
                                    expected_conflicts,
                                    n_informative_families,
                                    family_conflicts, family_expected,
                                    level, min_expected, fallback_note) {
  if (n_calls == 0L) {
    values$note <- fallback_note
    return(values)
  }
  # The zero-expectation statuses are already settled by
  # `.ec_row_values()`, which is the design's priority order: they are
  # decided before the overall sufficiency rule is consulted.
  if (is.na(expected_conflicts) || expected_conflicts < min_expected) {
    return(values)
  }
  if (n_calls < 30L || n_informative_families < 5L) {
    values$status <- "INSUFFICIENT"
    values$ratio <- NA_real_
    values$ci_low <- NA_real_
    values$ci_high <- NA_real_
    values$ci_method <- NA_character_
    values$note <- if (n_calls < 30L) {
      "insufficient_calls"
    } else {
      "insufficient_informative_families"
    }
    return(values)
  }
  if (n_conflicts == 0) {
    values$status <- "WITHIN_ASSUMED"
    values$ratio <- 0
    values$ci_low <- 0
    values$ci_high <- NA_real_
    values$ci_method <- NA_character_
    values$note <- "all_zero_observed"
    return(values)
  }
  summary <- .ec_jackknife(
    n_conflicts = n_conflicts,
    expected_conflicts = expected_conflicts,
    family_conflicts = family_conflicts,
    family_expected = family_expected,
    level = level
  )
  values$status <- summary$status
  values$ratio <- summary$ratio
  values$ci_low <- summary$ci_low
  values$ci_high <- summary$ci_high
  values$ci_method <- summary$ci_method
  values$note <- summary$note
  values
}

# Delete-one-family sensitivity summary of the observed-to-expected ratio.
# A family enters the deletion set when it contributes to either side of the
# ratio: positive expected mass, or at least one observed conflict. A family
# with zero expected mass but conflicts would otherwise stay in every
# leave-one-out numerator while never being deleted, so the interval would not
# reflect its influence. Families contributing nothing are skipped because
# deleting them leaves the ratio unchanged. When fewer than two finite
# estimates remain, or they carry no spread, the interval degenerates and the
# caller reports INSUFFICIENT with the point ratio kept.
.ec_jackknife <- function(n_conflicts, expected_conflicts,
                               family_conflicts, family_expected, level) {
  theta <- n_conflicts / expected_conflicts
  deletable <- family_expected > 0 | family_conflicts > 0
  theta_minus <- (
    n_conflicts - family_conflicts[deletable]
  ) / (
    expected_conflicts - family_expected[deletable]
  )
  spread <- if (all(is.finite(theta_minus))) length(theta_minus) else 0L
  se <- if (spread > 1L) {
    sqrt(
      (spread - 1) / spread *
        sum((theta_minus - mean(theta_minus))^2)
    )
  } else {
    NA_real_
  }
  if (!is.finite(se) || se == 0) {
    return(list(
      status = "INSUFFICIENT",
      ratio = theta,
      ci_low = NA_real_,
      ci_high = NA_real_,
      ci_method = NA_character_,
      note = "degenerate_jackknife"
    ))
  }
  half <- stats::qt(1 - (1 - level) / 2, df = spread - 1) * se
  ci_low <- theta - half
  list(
    status = if (ci_low > 1) "ABOVE_ASSUMED" else "WITHIN_ASSUMED",
    ratio = theta,
    ci_low = ci_low,
    ci_high = theta + half,
    ci_method = "delete_one_family_sensitivity",
    note = NA_character_
  )
}

.ec_force_unavailable <- function(table) {
  if (is.null(table)) {
    return(NULL)
  }
  table$status <- "INSUFFICIENT"
  table$ratio <- NA_real_
  table$ci_low <- NA_real_
  table$ci_high <- NA_real_
  table$ci_method <- NA_character_
  if ("note" %in% names(table)) {
    table$note[table$n_calls > 0] <- "predictive_model_unavailable"
  }
  table
}
