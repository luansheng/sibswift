# ============================================================================
# reference_check.R — Reference-family ref_check before test assignment
# ============================================================================

#' Check sibswift parent and offspring reference-sibling references
#'
#' Check registered parents and offspring reference siblings before assigning test
#' individuals. Complete QC-passed family bundles are compared before any
#' leave-one-reference-sibling-out localisation. Conditional LOO diagnostics then identify
#' possible outliers or label errors without screening the main bundle input.
#' Parent records are compared with role-compatible alternatives, and
#' reference-sibling-only bundles compare exact full-sib, half-sib, split, and unrelated
#' hypotheses. The original labels are retained; the function only freezes
#' usable records and suggests records for review. A recorded pair decisively
#' beaten by a single-side unsampled candidate is marked `CONTRADICTED`: only
#' the contradicted side is isolated and the family is downgraded to the
#' remaining one-parent or reference-sibling-only configuration. The isolation is a hard
#' conclusion, but when the downgrade lands on `1P+1O` the residual
#' configuration is evidence-limited rather than disproven, so the family is
#' kept as provisional (`INSUFFICIENT_INFORMATION`) and remains usable
#' through the static provisional scoring channel instead of failing outright.
#' Records with
#' insufficient or ambiguous evidence are not errors; they are kept as
#' provisional parent records instead of being cleared. A `1P` record whose
#' missing side is named by a `completion` candidate keeps its recorded side as
#' well: every completion candidate holds the recorded parent fixed, so it
#' evidences that the missing side is identifiable rather than that the
#' recorded side is wrong (design §6.2/§6.3).
#'
#' @param genotype Numeric matrix with individuals in rows, markers in columns,
#'   and dosage encoding `0/1/2/NA`.
#' @param parents Optional parent information accepted by [assign_families()].
#' @param ref_sibs Optional reference-sibling information accepted by [assign_families()].
#' @param error_rate Scalar or marker-length vector of genotype error rates in
#'   `[0, 1]`. Defaults to `0.01` when omitted; an explicit value is used
#'   unchanged. `0` requests an error-free likelihood model. Zero-probability
#'   observations can make a log likelihood or Bayes factor `-Inf`; a difference
#'   can be `-Inf` or `Inf`, and `-Inf - (-Inf)` is `NA`. These are boundary diagnostics,
#'   not posterior probabilities.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies: the frequency of the allele counted by dosage `2`. This is
#'   not the `reference_allele` and not the folded minor-allele frequency.
#'   Names must match the marker IDs; an unnamed vector must have one value per
#'   marker in column order; values must lie in `[0, 1]`. An unnamed scalar is
#'   broadcast to every marker; a named scalar is not broadcast and must name
#'   every marker or the call errors. If `NULL`, frequencies are estimated from
#'   the supplied parent and reference-sibling records and marked as
#'   unvalidated. After QC, subset the vector by the retained marker names.
#' @param ref_sib_contamination Per-marker observation-contamination probability.
#'   This is distinct from the whole-individual `ref_sib_mislabel_prior`.
#' @param ref_sib_mislabel_prior Prior probability that a reference sibling's entire family
#'   label is wrong or that the reference sibling comes from the unknown background.
#' @param parent_error_prior Prior probability that a recorded parent pair is
#'   wrong when evaluated against the controlled candidate pool.
#' @param tau_ref_sib_bf Minimum leave-one-out log Bayes factor for confirming a
#'   reference sibling or suggesting an alternative family.
#' @param tau_ref_sib_gap_bf Minimum log-score gap between the leading reference sibling
#'   hypothesis and its runner-up.
#' @param min_ref_sib_posterior Minimum posterior probability for a decisive
#'   reference-sibling status.
#' @param tau_parent_bf Minimum log-likelihood gain required to flag a recorded
#'   parent pair in favour of a controlled alternative.
#' @param tau_bundle_bf Minimum log Bayes factor required for a coherent
#'   reference bundle to beat its strongest relationship or unrelated
#'   alternative.
#' @param tau_unsampled_bf Minimum log Bayes factor by which a recorded
#'   two-parent configuration must beat its strongest single-side unsampled
#'   candidate (`half_sib_missing_sire` or `half_sib_missing_dam`) before it
#'   can be frozen as `SUPPORTED`; a recorded pair that only wins the relative
#'   posterior is capped at `AMBIGUOUS`. The default `log(10)` is a
#'   development placeholder that has not been calibrated against the research
#'   plan (section 10.2.3); do not describe it as a validated production
#'   threshold. Set to `-Inf` to disable the floor and recover the previous
#'   behaviour.
#' @param min_parent_posterior Minimum posterior probability required to freeze
#'   a recorded parent configuration.
#' @param min_effective_markers Minimum effective markers required for a reference sibling
#'   ref_check decision.
#' @param min_ref_sib_peers Minimum number of other reference siblings confirmed
#'   by this check required for a reference-sibling-only family to be
#'   assignment-ready.
#' @param min_parent_support Conservative minimum number of bundle-supported
#'   reference siblings for incomplete-parent configurations. A complete `2P+1O` trio is
#'   evaluated jointly and does not require a second offspring.
#' @param allow_unverified_parents Logical. If `FALSE` (the default), a parent
#'   record with too little independent offspring evidence is reported but is
#'   not frozen for strict assignment. Set to `TRUE` only when those records
#'   have been validated outside sibswift.
#' @param max_parent_pairs Maximum number of role-compatible parent pairs to
#'   evaluate per family. A truncated comparison cannot return `SUPPORTED`.
#' @param max_bundle_states Maximum number of whole-individual reference-sibling-validity
#'   states to enumerate for one family. Families exceeding the limit are
#'   reported as information-limited rather than approximated silently: they are
#'   flagged in the `state_space_exceeded` column of `$bundles` and `$parents`,
#'   and the reference check warns so the downgrade is not read as weak evidence.
#' @param max_iter Maximum leave-one-out responsibility iterations.
#' @param tol Convergence tolerance for reference-sibling responsibilities.
#' @param candidate_parents Optional `sibswift_candidate_parents` catalog (from
#'   [read_candidate_parents()] or [.build_candidate_parents()]) with
#'   genotyped, role-compatible candidate parents. When supplied, the parent
#'   candidate pool for the parent-record ref_check is the union of the registered
#'   parents and the catalog individuals of each role; catalog individuals that
#'   conflict with registered roles or genotypes abort. The catalog is archived
#'   in the returned object's source record, which is what allows the reference check to
#'   be reused together with that same catalog in [assign_families()]. `NULL` (the
#'   default) restricts the pool to registered records, and such a reference check
#'   cannot later be paired with a catalog.
#' @param apply_permutation Logical. If `TRUE`, an unambiguous cross-family
#'   reference-sibling-label permutation is applied to a copy of the reference-sibling records: the
#'   swap must involve exactly two families, cover every reference sibling of both
#'   families with a complete bidirectional mapping, and must not close a
#'   component-ambiguity loop with a parent-record alternative. The ref_check is
#'   then rerun with the permuted labels and the returned object carries
#'   `permutation_applied = TRUE`, the `permutation_map` with its evidence
#'   columns, and the unmodified pre-permutation `ref_sibs_original`. The
#'   default `FALSE` only reports the suggested repair and never rewrites
#'   labels. The recompute the permutation runs is always serial, whatever
#'   `n_cores` this call used.
#' @param n_cores Number of lanes to compute in. `1L` (the default) runs the
#'   same serial path the function has always run. The value is resolved at this
#'   entry and recorded as `params$n_cores` beside `params$n_cores_requested`.
#'   As in [assign_families()], `"auto"` uses forked workers on Unix except
#'   macOS and uses a socket cluster on macOS and Windows; only when neither
#'   supported backend can start does the call continue serially, with one
#'   warning. An assignment call that computed this ref_check
#'   inside itself summarizes both stages in its own record, reporting the
#'   wider of the two. The parameter enters no threshold, status
#'   or ordering: the reference check tables, Bayes factors, evidence counts,
#'   responsibilities, iteration counts, damping and convergence trace are the
#'   same at every value. Nested parallelism is refused: called with
#'   `n_cores > 1L` from inside an sibswift worker, the call aborts. Outer
#'   parallelism is not detected and not claimed to be -- do not stack this on
#'   another parallel framework, a multi-threaded BLAS or a batch scheduler;
#'   see [assign_families()] for the full note.
#' @return An object of class `sibswift_reference_check`. It contains reference-sibling,
#'   parent, reference-bundle, and family ref_check tables; frozen
#'   `checked_ref_sibs` and `checked_parents`; cross-family component-ambiguity
#'   diagnostics; parent-conditioned reference-sibling results and alternative-parent
#'   source families; reference-sibling score matrices; background metadata; convergence
#'   diagnostics; `error_rate_mode`, the shape of `error_rate` as this call
#'   received it (`"scalar"` or `"marker_vector"`), captured before a scalar is
#'   expanded to one value per marker;
#'   reference-sibling-only relationship status, split-partition diagnostics,
#'   and bounded-enumeration metadata; and the versioned source record required
#'   for reuse by [assign_families()]. That record (`contract`, version
#'   `"sibswift-reference-contract-v2"`) keeps the ordered marker axis, the frozen
#'   reference genotypes, the registered parent and reference-sibling maps (original and,
#'   under permutation, effective), background/frequency provenance, the error
#'   rate and its input shape, every ref_check condition, the frozen conclusions,
#'   and — when this call was given `candidate_parents` — the full catalog
#'   (IDs, roles, order, class, columns and genotype attributes). An ref_check
#'   built with a catalog can be handed back to [assign_families()] together with
#'   that same catalog; the record is checked against the call's materials
#'   before scoring, and any mismatch aborts naming the item. An ref_check built
#'   without one cannot be paired with a catalog afterwards. When an
#'   reference-sibling-label permutation has been applied, the
#'   object additionally carries `permutation_applied`, `permutation_map`, and
#'   `ref_sibs_original` (all `NULL`/`FALSE` otherwise). The
#'   `provisional_parent_pairs` table reports, for every `0P+kO` family, the
#'   best shared parent pair found over the role-compatible candidate pool
#'   (typed sire x dam grid plus single-side and double-unsampled candidates)
#'   with `status = "PROVISIONAL_PARENT_PAIR"`, the best-vs-second log Bayes
#'   factor, its `log(n_examined)` multiplicity penalty, the corrected
#'   difference, the Mendelian conflict rate, `n_examined`, and
#'   `candidate_truncated`; `0P+1O` families are not searched (a single
#'   offspring cannot separate a true parent from a close relative) and are
#'   marked `"INSUFFICIENT_INFORMATION"`. The table is a read-only diagnostic:
#'   it never rewrites parent records, never changes family status, and never
#'   enters the shared-parent structure. The `families` table carries one row per
#'   registered family with its composition, ref_check status, label evidence
#'   scope, `assignment_ready` verdict, and the design §3.3.1 qualification
#'   tier: `qualification_tier` (`FORMAL`, `RESEARCH_CANDIDATE`,
#'   `PARENT_OFFSPRING_EVIDENCE`, `EXCLUDED`) with `exclusion_reason` and
#'   `exclusion_basis` filled for an excluded family. The tier normally follows
#'   the reference composition. A single-parent record with no safe,
#'   positive-weight reference sibling carrying an observed genotype is also
#'   `PARENT_OFFSPRING_EVIDENCE`, even when reference rows remain in its recorded
#'   composition. A `2P+0O` record can remain `RESEARCH_CANDIDATE` when external
#'   trust makes it assignment-ready: the tier records what the genotype evidence
#'   says, not what the run was allowed to do. `assignment_ready` is that separate
#'   verdict, and it holds
#'   two conditions at once: the reference authorised the record (its own
#'   verdict, or the caller's explicit external trust under
#'   `allow_unverified_parents = TRUE`) *and* the record can structurally carry
#'   a label. A `1P+0O` family fails the second condition whatever the
#'   authorisation: with one parent and no offspring evidence of its own, its
#'   full-sib model and the corresponding half-sib model are the same by
#'   construction (design §4.6 / §4.9). It is scored and diagnosed and keeps
#'   competing for the family ranking, but no reference verdict lets it write a
#'   `family_id`; when the assignment path scores it, the non-assignment reason
#'   is `single_parent_without_offspring_evidence` (a strict run with no eligible
#'   reference instead reports `no_eligible_reference`). Supply the missing
#'   parent or at least one reference sibling to make the record bindable.
#'   `external_authorised` records the first condition on its own,
#'   so a record the structural condition then held back still shows that the
#'   reference was willing to clear it, and on which basis.
#'
#'   Read the reference status fields by their decision role. `status =
#'   "NOT_CHECKED"` means the family was not examined under this run's strategy;
#'   it is not a failed check. `EXCLUDED` is the qualification tier for a family
#'   not used under this run's rules; it is not proof of non-parentage or
#'   unrelatedness. `assignment_ready` is structural eligibility to carry a
#'   label, not genetic validation or a probability. `external_authorised`
#'   records caller-selected external trust under
#'   `allow_unverified_parents = TRUE`, not approval by an external authority
#'   and not an independent genetic result. `parent-only` is ambiguous between
#'   `2P+0O` and `1P+0O`; read `reference_composition` (P = genotyped parent,
#'   O = genotyped offspring reference sibling).
#' @family assignment
#' @examples
#' sim <- simulate_sibship_data(n_families = 3, n_snps = 100, seed = 1)
#' ref_check <- check_reference_records(
#'   sim$genotype,
#'   parents = sim$parents,
#'   ref_sibs = sim$ref_sibs,
#'   min_effective_markers = 10
#' )
#' ref_check$families[, c("family_id", "status", "assignment_ready")]
#' @export
check_reference_records <- function(genotype, parents = NULL, ref_sibs = NULL,
                                  error_rate = 0.01, population_af = NULL,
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
                                  tol = 1e-4,
                                  candidate_parents = NULL,
                                  apply_permutation = FALSE,
                                  n_cores = 1L) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_count(n_cores, positive = TRUE)
  checkmate::assert_number(ref_sib_contamination, lower = 0, upper = 1)
  checkmate::assert_number(ref_sib_mislabel_prior, lower = 0, upper = 1)
  checkmate::assert_number(parent_error_prior, lower = 0, upper = 1)
  checkmate::assert_number(tau_ref_sib_bf, finite = FALSE)
  checkmate::assert_number(tau_ref_sib_gap_bf, finite = FALSE)
  checkmate::assert_number(min_ref_sib_posterior, lower = 0, upper = 1)
  checkmate::assert_number(tau_parent_bf, finite = FALSE)
  checkmate::assert_number(tau_bundle_bf, finite = FALSE)
  checkmate::assert_number(tau_unsampled_bf, finite = FALSE)
  checkmate::assert_number(min_parent_posterior, lower = 0, upper = 1)
  checkmate::assert_count(min_effective_markers)
  checkmate::assert_count(min_ref_sib_peers)
  checkmate::assert_count(min_parent_support)
  checkmate::assert_flag(allow_unverified_parents)
  checkmate::assert_count(max_parent_pairs, positive = TRUE)
  checkmate::assert_count(max_bundle_states, positive = TRUE)
  checkmate::assert_count(max_iter, positive = TRUE)
  checkmate::assert_number(tol, lower = 0, finite = TRUE)
  checkmate::assert_flag(apply_permutation)

  if (ref_sib_mislabel_prior <= 0 || ref_sib_mislabel_prior >= 1) {
    cli::cli_abort("`ref_sib_mislabel_prior` must be strictly between zero and one.")
  }
  if (parent_error_prior <= 0 || parent_error_prior >= 1) {
    cli::cli_abort("`parent_error_prior` must be strictly between zero and one.")
  }
  if (!is.null(candidate_parents)) {
    .validate_candidate_parents(
      candidate_parents,
      n_markers = ncol(genotype),
      marker_ids = colnames(genotype)
    )
    candidate_ids <- as.character(candidate_parents$parent_id)
    missing_rows <- setdiff(candidate_ids, rownames(genotype))
    if (length(missing_rows) > 0L) {
      cli::cli_abort(c(
        "`candidate_parents` must all have a genotype row in `genotype`.",
        "x" = "Missing: {.val {utils::head(missing_rows, 5L)}}"
      ))
    }
    candidate_geno <- attr(candidate_parents, "geno")
    mismatched <- candidate_ids[vapply(candidate_ids, function(parent_id) {
      !.same_numeric(candidate_geno[parent_id, ], genotype[parent_id, ])
    }, logical(1))]
    if (length(mismatched) > 0L) {
      cli::cli_abort(c(
        "`candidate_parents` genotypes do not match the genotype matrix.",
        "x" = "Mismatched: {.val {utils::head(mismatched, 5L)}}"
      ))
    }
  }
  n_cores_requested <- as.integer(n_cores)
  .parallel_guard(n_cores_requested, "check_reference_records()")
  n_cores <- .resolve_cores(n_cores_requested)
  .parallel_hint_cores(n_cores)

  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  .validate_ref_sib_families(parent_entries, ref_sib_table)
  family_ids <- sort(union(names(parent_entries), unique(ref_sib_table$family_id)))
  if (length(family_ids) == 0L) {
    cli::cli_abort("At least one parent family or reference-sibling family is required for reference checking.")
  }

  # Width bound of the dispatch axis: the reference check's sections split along the
  # family and reference-sibling axes, and this takes the larger of the two. The first
  # dispatch builds the cluster from it and uses it through to the end
  # (`axis_bound` of `.parallel_scope_begin()`).
  saved_workers <- .parallel_scope_begin(
    n_cores,
    axis_bound = max(length(family_ids), nrow(ref_sib_table))
  )
  on.exit(.parallel_scope_end(saved_workers), add = TRUE)
  # Outer-parallel reminder: this entry point is itself a top-level call, so
  # callers who invoke only the reference check would never receive it if it were sent
  # only from `assign_families()` (design §10.5.5 item 6). When both are reached in
  # the same call, send it once; the scope is "the same call".
  .parallel_outer_hint(n_cores)
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  ref_sib_object <- if (nrow(ref_sib_table) > 0L) {
    .prepare_ref_sibs(ref_sibs, genotype)
  } else {
    .empty_ref_sib_object(genotype)
  }
  .validate_reference_roles(parent_entries, ref_sib_object)

  # Record the caller's input shape before normalization expands a scalar to one
  # value per marker. The diagnostic reads this field on the assignment side;
  # checks created before it existed can only offer the expanded vector.
  error_rate_mode <- .error_rate_shape(error_rate)

  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  background <- .reference_background(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    population_af = population_af,
    allow_unverified_parents = allow_unverified_parents
  )

  cli::cli_alert_info("Checking complete reference bundles before reference-sibling LOO...")
  parent_check <- .check_parent_records(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    ref_sib_check = NULL,
    population_af = background$population_af,
    error_rate = error_rate,
    parent_error_prior = parent_error_prior,
    tau_parent_bf = tau_parent_bf,
    tau_bundle_bf = tau_bundle_bf,
    tau_unsampled_bf = tau_unsampled_bf,
    min_parent_posterior = min_parent_posterior,
    min_effective_markers = min_effective_markers,
    min_parent_support = min_parent_support,
    max_parent_pairs = max_parent_pairs,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    mode_aware_support = TRUE,
    candidate_parents = candidate_parents,
    n_cores = n_cores
  )

  sibling_check <- .check_sibling_bundles(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    family_ids = family_ids,
    population_af = background$population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    tau_bundle_bf = tau_bundle_bf,
    min_parent_posterior = min_parent_posterior,
    min_effective_markers = min_effective_markers,
    min_ref_sib_peers = min_ref_sib_peers,
    max_bundle_states = max_bundle_states,
    n_cores = n_cores
  )
  bundle_check <- .compose_bundle_check(
    parent_check = parent_check,
    sibling_check = sibling_check,
    family_ids = family_ids
  )

  # One static-block cache for this call, spanning both reference-sibling ref_check passes
  # (design 10.5.8.2). It is local, never written to disk, and dies with the
  # call.
  ref_sib_static_cache <- .static_cache_new()

  cli::cli_alert_info("Localizing reference-sibling records with conditional leave-one-out models...")
  ref_sib_check <- .run_ref_sib_check(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    family_ids = family_ids,
    population_af = background$population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    tau_ref_sib_bf = tau_ref_sib_bf,
    tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
    min_ref_sib_posterior = min_ref_sib_posterior,
    min_effective_markers = min_effective_markers,
    max_iter = max_iter,
    tol = tol,
    n_cores = n_cores,
    static_cache = ref_sib_static_cache
  )
  conditioned_ref_sib_check <- ref_sib_check$table

  unverified_parent_families <- parent_check$family_id[
    parent_check$status %in% c(
      "POSSIBLE_ERROR",
      "RELATIONSHIP_CONFLICT",
      "CONTRADICTED",
      "AMBIGUOUS",
      "INSUFFICIENT_INFORMATION"
    )
  ]
  if (length(unverified_parent_families) > 0L && nrow(ref_sib_object) > 0L) {
    ref_sib_parent_entries <- .apply_record_actions(
      parent_entries,
      .parent_record_actions(
        parent_check,
        allow_unverified_parents = FALSE
      ),
      provisional = "clear"
    )
    ref_sib_check <- .run_ref_sib_check(
      genotype = genotype,
      parent_entries = ref_sib_parent_entries,
      ref_sibs = ref_sib_object,
      family_ids = family_ids,
      population_af = background$population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      tau_ref_sib_bf = tau_ref_sib_bf,
      tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
      min_ref_sib_posterior = min_ref_sib_posterior,
      min_effective_markers = min_effective_markers,
      max_iter = max_iter,
      tol = tol,
      n_cores = n_cores,
      static_cache = ref_sib_static_cache
    )
  }
  ref_sib_check$table <- .add_conditioned_ref_sib(
    ref_sib_check = ref_sib_check$table,
    parent_conditioned = conditioned_ref_sib_check
  )
  parent_check <- .add_parent_loo_support(
    parent_check = parent_check,
    ref_sibs = ref_sib_object,
    ref_sib_check = ref_sib_check$table
  )
  component_ambiguity <- .component_ambiguity(
    conditioned_ref_sib_check = conditioned_ref_sib_check,
    parent_check = parent_check,
    family_ids = family_ids
  )

  record_actions <- .parent_record_actions(
    parent_check = parent_check,
    allow_unverified_parents = allow_unverified_parents
  )
  parent_check$isolated_sire <- record_actions$isolated_sire
  parent_check$isolated_dam <- record_actions$isolated_dam

  frozen <- .freeze_reference_check(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    ref_sib_check = ref_sib_check$table,
    parent_check = parent_check,
    bundle_check = bundle_check,
    component_ambiguity = component_ambiguity,
    family_ids = family_ids,
    min_ref_sib_peers = min_ref_sib_peers,
    allow_unverified_parents = allow_unverified_parents,
    record_actions = record_actions
  )

  provisional_parent_pairs <- .search_0p_parents(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    population_af = background$population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_parent_pairs = max_parent_pairs,
    max_bundle_states = max_bundle_states,
    candidate_parents = candidate_parents,
    n_cores = n_cores
  )

  public_ref_sib_check <- ref_sib_check$table
  public_ref_sib_check$best_alternative_type <- NULL
  out <- list(
    ref_sibs = public_ref_sib_check,
    parents = parent_check,
    bundles = bundle_check,
    provisional_parent_pairs = provisional_parent_pairs,
    component_ambiguity = component_ambiguity,
    families = frozen$families,
    checked_ref_sibs = frozen$ref_sibs,
    checked_parents = frozen$parents,
    permutation_applied = FALSE,
    permutation_map = NULL,
    ref_sibs_original = NULL,
    ref_sib_log_bf_matrix = ref_sib_check$log_bf_matrix,
    ref_sib_effective_marker_count = ref_sib_check$effective_marker_count,
    background_metadata = list(
      frequency_source = background$frequency_source,
      sample_ids = background$sample_ids,
      marker_ids = colnames(genotype)
    ),
    population_af = background$population_af,
    error_rate = error_rate,
    error_rate_mode = error_rate_mode,
    convergence = ref_sib_check$convergence,
    # The versioned source record (design section 3.4) replaces the earlier
    # field-by-field contract. It is filled in below, once `params` exists: the
    # record freezes the reference check conditions it ran under, so it cannot be built
    # from a list that already contains it.
    contract = NULL,
    params = list(
      model = "reference_bundle_check_v3",
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      parent_error_prior = parent_error_prior,
      tau_ref_sib_bf = tau_ref_sib_bf,
      tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
      min_ref_sib_posterior = min_ref_sib_posterior,
      tau_parent_bf = tau_parent_bf,
      tau_bundle_bf = tau_bundle_bf,
      tau_unsampled_bf = tau_unsampled_bf,
      min_parent_posterior = min_parent_posterior,
      min_effective_markers = min_effective_markers,
      min_ref_sib_peers = min_ref_sib_peers,
      min_parent_support = min_parent_support,
      allow_unverified_parents = allow_unverified_parents,
      max_parent_pairs = max_parent_pairs,
      max_bundle_states = max_bundle_states,
      max_iter = max_iter,
      tol = tol,
      candidate_parents_used = !is.null(candidate_parents),
      apply_permutation = apply_permutation,
      # This reference check's own run record: the widest dispatch this call actually made
      # (`1L` when it ran serially) beside the caller's request. An assignment
      # call that computed this ref_check inside itself summarizes both stages in
      # its own record (design 10.5.5, item 1).
      n_cores = .parallel_workers_used(),
      n_cores_requested = n_cores_requested
    )
  )
  class(out) <- "sibswift_reference_check"
  out$contract <- .reference_contract_v2(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    family_ids = family_ids,
    candidate_parents = candidate_parents,
    background = background,
    population_af = out$population_af,
    error_rate = out$error_rate,
    error_rate_mode = out$error_rate_mode,
    params = out$params,
    conclusions = .check_conclusions(out)
  )
  if (apply_permutation) {
    permutation_map <- .ref_sib_permutation_plan(
      component_ambiguity = component_ambiguity,
      conditioned_ref_sib_check = conditioned_ref_sib_check
    )
    if (!is.null(permutation_map)) {
      permuted_ref_sibs <- ref_sib_table
      permuted_index <- match(
        permutation_map$individual_id,
        permuted_ref_sibs$individual_id
      )
      permuted_ref_sibs$family_id[permuted_index] <- permutation_map$to_family
      applied <- check_reference_records(
        genotype = genotype,
        parents = parents,
        ref_sibs = permuted_ref_sibs,
        error_rate = error_rate,
        population_af = population_af,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = ref_sib_mislabel_prior,
        parent_error_prior = parent_error_prior,
        tau_ref_sib_bf = tau_ref_sib_bf,
        tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
        min_ref_sib_posterior = min_ref_sib_posterior,
        tau_parent_bf = tau_parent_bf,
        tau_bundle_bf = tau_bundle_bf,
        tau_unsampled_bf = tau_unsampled_bf,
        min_parent_posterior = min_parent_posterior,
        min_effective_markers = min_effective_markers,
        min_ref_sib_peers = min_ref_sib_peers,
        min_parent_support = min_parent_support,
        allow_unverified_parents = allow_unverified_parents,
        max_parent_pairs = max_parent_pairs,
        max_bundle_states = max_bundle_states,
        max_iter = max_iter,
        tol = tol,
        candidate_parents = candidate_parents,
        apply_permutation = FALSE,
        # The permutation recompute is part of the global handling this stage
        # keeps in the master process, and it never takes the outer `n_cores`
        # (design 10.5.5, item 1). It is pinned at `1L` explicitly rather than
        # by leaving the argument out.
        n_cores = 1L
      )
      applied$permutation_applied <- TRUE
      applied$permutation_map <- permutation_map
      applied$ref_sibs_original <- ref_sib_object
      # The recompute received the already expanded vector, so its own shape
      # record cannot speak for this call. Keep the shape this call recorded.
      applied$error_rate_mode <- out$error_rate_mode
      applied$params$apply_permutation <- TRUE
      # The object returned is this call's ref_check, so its run record is this
      # call's, not the pinned recompute's.
      applied$params$n_cores <- out$params$n_cores
      applied$params$n_cores_requested <- out$params$n_cores_requested
      # Rebuild the source record for the object actually returned. The
      # original reference-sibling map stays the caller's; the effective map carries the
      # permuted family labels the reference check ran with. Permutation can change which
      # reference records count as bindable, so the record quotes this object's
      # own frequencies rather than the outer call's.
      effective_map <- .ref_sib_contract_map(ref_sib_object)
      effective_index <- match(
        permutation_map$individual_id,
        effective_map$individual_id
      )
      effective_map$family_id[effective_index] <- permutation_map$to_family
      applied$contract <- .reference_contract_v2(
        genotype = genotype,
        parent_entries = parent_entries,
        ref_sibs = ref_sib_object,
        family_ids = family_ids,
        candidate_parents = candidate_parents,
        background = list(
          frequency_source = applied$background_metadata$frequency_source,
          sample_ids = applied$background_metadata$sample_ids
        ),
        population_af = applied$population_af,
        error_rate = applied$error_rate,
        error_rate_mode = applied$error_rate_mode,
        params = applied$params,
        conclusions = .check_conclusions(applied),
        ref_sib_effective_map = effective_map,
        permutation_applied = TRUE,
        permutation_map = permutation_map
      )
      return(applied)
    }
  }
  .warn_state_space_cap(out, max_bundle_states)
  out
}

# A record capped by `max_bundle_states` is downgraded to
# INSUFFICIENT_INFORMATION for a computational reason, not an evidential one.
# The ref_check tables carry `state_space_exceeded`, but callers reading only
# `status` cannot tell the two apart, so the warning must distinguish them.
.warn_state_space_cap <- function(ref_check, max_bundle_states) {
  capped <- lapply(c("parents", "bundles"), function(component) {
    table <- ref_check[[component]]
    if (is.null(table) || !"state_space_exceeded" %in% names(table)) {
      return(character(0))
    }
    flag <- table$state_space_exceeded
    table$family_id[!is.na(flag) & flag]
  })
  capped <- sort(unique(unlist(capped, use.names = FALSE)))
  if (length(capped) == 0L) {
    return(invisible(FALSE))
  }
  cli::cli_warn(c(
    paste(
      "{length(capped)} famil{?y/ies} hit the {.arg max_bundle_states} cap",
      "and {cli::qty(length(capped))}{?was/were} recorded as",
      "INSUFFICIENT_INFORMATION for lack of computation, not lack of evidence."
    ),
    "i" = "Affected: {.val {capped}}.",
    "i" = paste(
      "Raise {.arg max_bundle_states} (currently {max_bundle_states}) to score",
      "them, and read the {.code state_space_exceeded} column of",
      "{.code $bundles} and {.code $parents} to keep the two causes apart."
    )
  ))
  invisible(TRUE)
}

#' Print an sibswift reference check
#'
#' @param x An `sibswift_reference_check` object.
#' @param ... Additional arguments, currently ignored.
#' @return `x`, invisibly.
#' @family assignment
#' @export
print.sibswift_reference_check <- function(x, ...) {
  cli::cli_h1(paste(.brand(), "Reference Check"))
  cli::cli_text("Families: {nrow(x$families)}")
  cli::cli_text("Structurally assignment-ready (not genetic validation): {sum(x$families$assignment_ready)}")
  if (nrow(x$ref_sibs) > 0L) {
    cli::cli_text("Reference siblings: {nrow(x$ref_sibs)}")
    print(table(x$ref_sibs$status))
  }
  if (nrow(x$parents) > 0L) {
    cli::cli_text("Parent records: {nrow(x$parents)}")
    print(table(x$parents$status))
  }
  capped <- sum(x$bundles$state_space_exceeded, na.rm = TRUE)
  if (capped > 0L) {
    cli::cli_text(
      "State-space capped: {capped} (not scored; raise max_bundle_states)"
    )
  }
  invisible(x)
}

.complete_parent_entries <- function(parent_entries, family_ids) {
  out <- stats::setNames(vector("list", length(family_ids)), family_ids)
  for (family_id in family_ids) {
    parent <- parent_entries[[family_id]]
    out[[family_id]] <- if (is.null(parent)) {
      list(
        family_id = family_id,
        sire_id = NA_character_,
        dam_id = NA_character_,
        sire_geno = NULL,
        dam_geno = NULL
      )
    } else {
      parent
    }
  }
  out
}

.validate_ref_sib_families <- function(parent_entries, ref_sib_table) {
  if (length(parent_entries) == 0L || nrow(ref_sib_table) == 0L) {
    return(invisible(TRUE))
  }
  unknown <- setdiff(unique(ref_sib_table$family_id), names(parent_entries))
  if (length(unknown) > 0L) {
    cli::cli_abort(c(
      "Reference sibling family IDs must exist in the declared candidate family set.",
      "x" = sprintf("Unknown reference-sibling families: %s", paste(unknown, collapse = ", "))
    ))
  }
  invisible(TRUE)
}

.empty_ref_sib_object <- function(genotype) {
  table <- data.frame(
    individual_id = character(0),
    family_id = character(0),
    weight = numeric(0),
    stringsAsFactors = FALSE
  )
  structure(
    table,
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = genotype[FALSE, , drop = FALSE]
  )
}

.validate_reference_roles <- function(parent_entries, ref_sibs) {
  overlap <- intersect(.parent_ids(parent_entries), ref_sibs$individual_id)
  if (length(overlap) > 0L) {
    cli::cli_abort(c(
      "Reference individuals cannot be both registered parents and offspring reference siblings.",
      "x" = sprintf("Overlapping IDs: %s", paste(utils::head(overlap, 5L), collapse = ", "))
    ))
  }
  invisible(TRUE)
}

.parent_ids <- function(parent_entries) {
  ids <- unique(unlist(lapply(parent_entries, function(parent) {
    c(parent$sire_id, parent$dam_id)
  }), use.names = FALSE))
  ids[!is.na(ids) & ids != ""]
}

.parent_map <- function(parent_entries) {
  data.frame(
    family_id = names(parent_entries),
    sire_id = vapply(parent_entries, function(parent) parent$sire_id, character(1)),
    dam_id = vapply(parent_entries, function(parent) parent$dam_id, character(1)),
    stringsAsFactors = FALSE
  )
}

.reference_contract <- function(genotype, parent_entries, ref_sibs,
                                     family_ids = NULL,
                                     candidate_parent_ids = character(0)) {
  if (is.null(family_ids)) {
    family_ids <- sort(union(names(parent_entries), unique(ref_sibs$family_id)))
  }
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  parent_ids <- .parent_ids(parent_entries)
  reference_ids <- union(parent_ids, ref_sibs$individual_id)
  list(
    marker_ids = colnames(genotype),
    family_ids = family_ids,
    parent_ids = parent_ids,
    ref_sib_ids = ref_sibs$individual_id,
    parent_map = .parent_map(parent_entries),
    ref_sib_map = as.data.frame(
      ref_sibs[, c("individual_id", "family_id", "weight"), drop = FALSE],
      stringsAsFactors = FALSE
    ),
    reference_genotype = genotype[reference_ids, , drop = FALSE],
    # Frozen contract (2026-09-24): record the candidate parent IDs that
    # actually took part in the reference check, so that
    # `assign_families(test_ids, reference_check = ...)` can run an intersection
    # guard before scoring.
    candidate_parent_ids = sort(as.character(candidate_parent_ids))
  )
}

.reference_background <- function(genotype, parent_entries, ref_sibs,
                                       population_af,
                                       allow_unverified_parents = FALSE) {
  if (!is.null(population_af)) {
    return(list(
      population_af = .population_af(genotype, population_af),
      frequency_source = "user_supplied",
      sample_ids = character(0)
    ))
  }

  reference_ids <- union(.parent_ids(parent_entries), ref_sibs$individual_id)
  reference_ids <- intersect(reference_ids, rownames(genotype))
  sample_ids <- intersect(
    .frequency_sample_ids(
      parent_entries,
      ref_sibs,
      allow_unverified_parents = allow_unverified_parents
    ),
    rownames(genotype)
  )
  # A reference made only of the zero-reference-sibling layer has nothing formally
  # bindable to estimate from. Those records are still scored, so a frequency
  # is still needed; fall back to the whole reference set rather than refusing
  # to run. Design section 2.5's empty-reference shape (a reference that can
  # bind nothing) reaches this through here.
  if (length(sample_ids) == 0L) {
    sample_ids <- reference_ids
  }
  if (length(sample_ids) == 0L) {
    cli::cli_abort("`population_af` is required when no genotyped reference records are available.")
  }
  list(
    population_af = .population_af(genotype[sample_ids, , drop = FALSE]),
    frequency_source = "reference_records_unvalidated",
    sample_ids = sample_ids
  )
}

# The reference records the default allele frequency is estimated from (design
# 3.3.1; adjudication of 2026-10-08, Q2). The frequency is one number used by
# every hypothesis, and the zero-reference-sibling research layer is scored against it --
# but that layer does not help estimate it. Adding such a candidate therefore
# cannot move the frequencies the formally bindable families are scored with;
# it can still move the gaps and the refusals, because it joins their
# alternative sets. A `2P+0O` record on the external-trust channel counts as
# formally bindable in this run, so its parents stay in the sample, exactly as
# they did before the layer existed. A `1P+0O` record is never bindable and
# never contributes. A caller-supplied `population_af` bypasses this entirely:
# those frequencies are used as given.
.frequency_sample_ids <- function(parent_entries, ref_sibs,
                                       allow_unverified_parents = FALSE) {
  family_ids <- sort(union(names(parent_entries), unique(ref_sibs$family_id)))
  if (length(family_ids) == 0L) {
    return(character(0))
  }
  parent_n <- vapply(family_ids, function(family_id) {
    .known_parent_count(parent_entries[[family_id]])
  }, integer(1))
  ref_sib_n <- tabulate(
    match(ref_sibs$family_id, family_ids),
    nbins = length(family_ids)
  )
  composition <- paste0(parent_n, "P+", ref_sib_n, "O")
  research_layer <- composition %in% c("2P+0O", "1P+0O") &
    !(allow_unverified_parents & composition == "2P+0O")
  kept_ids <- family_ids[!research_layer]
  kept_parents <- unique(unlist(lapply(
    parent_entries[kept_ids],
    function(parent) c(parent$sire_id, parent$dam_id)
  ), use.names = FALSE))
  kept_parents <- kept_parents[!is.na(kept_parents) & kept_parents != ""]
  union(kept_parents, ref_sibs$individual_id[ref_sibs$family_id %in% kept_ids])
}

# Design 10.5.8.1: reuse the converged round's scores only when the
# responsibility vector after the last update is bitwise identical to the one
# that produced them. `identical()`'s defaults treat `0` and `-0` as equal;
# `num.eq = FALSE` and `single.NA = FALSE` close that gap. A loop that never
# ran (`scored_responsibility = NULL`) or ended without convergence always
# takes the rebuild path.
.reuse_final_scores <- function(converged, responsibility,
                                     scored_responsibility) {
  isTRUE(converged) &&
    !is.null(scored_responsibility) &&
    identical(
      responsibility,
      scored_responsibility,
      num.eq = FALSE,
      single.NA = FALSE
    )
}

# The iteration loop stays here, in the master: the responsibility update, the
# global `max_change`, the stall count, the damping and the stopping rule (design
# 10.5.2b, 10.5.2c). Only the scoring of one round -- `.ref_sib_loo_scores()`
# -- splits by reference sibling, and each round's pieces are merged back before any of the
# above sees them.
.run_ref_sib_check <- function(genotype, parent_entries, ref_sibs,
                                   family_ids, population_af, error_rate,
                                   ref_sib_contamination,
                                   ref_sib_mislabel_prior, tau_ref_sib_bf,
                                   tau_ref_sib_gap_bf, min_ref_sib_posterior,
                                   min_effective_markers, max_iter, tol,
                                   n_cores = 1L, static_cache = NULL) {
  if (nrow(ref_sibs) == 0L) {
    return(list(
      table = .empty_ref_sib_check(),
      log_bf_matrix = matrix(
        numeric(0),
        nrow = 0L,
        ncol = length(family_ids),
        dimnames = list(character(0), family_ids)
      ),
      effective_marker_count = matrix(
        integer(0),
        nrow = 0L,
        ncol = length(family_ids),
        dimnames = list(character(0), family_ids)
      ),
      convergence = list(
        converged = TRUE,
        iterations = 0L,
        max_change = 0,
        max_change_trace = numeric(0),
        adaptive_damping_used = FALSE,
        damping = 0
      )
    ))
  }

  # Design 10.5.8.3: the previous build's state for the loop below and for the
  # post-loop call. It is created here, inside one ref_check call, and never leaves
  # it; the second ref_check pass of `check_reference_records()` gets its own.
  check_state <- new.env(parent = emptyenv())
  responsibility <- rep(1, nrow(ref_sibs))
  names(responsibility) <- ref_sibs$individual_id
  converged <- FALSE
  scored_responsibility <- NULL
  max_change <- Inf
  iterations <- 0L
  max_change_trace <- numeric(max_iter)
  previous_change <- Inf
  stalled_iterations <- 0L
  damping <- 0

  for (iteration in seq_len(max_iter)) {
    scored_responsibility <- responsibility
    scores <- .ref_sib_loo_scores(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache,
      state = check_state
    )
    classified <- .classify_ref_sib_scores(
      ref_sibs = ref_sibs,
      log_bf_matrix = scores$log_bf_matrix,
      effective_marker_count = scores$effective_marker_count,
      peer_count = scores$peer_count,
      parent_count = scores$parent_count,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      tau_ref_sib_bf = tau_ref_sib_bf,
      tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
      min_ref_sib_posterior = min_ref_sib_posterior,
      min_effective_markers = min_effective_markers
    )
    proposed <- classified$recorded_family_posterior
    names(proposed) <- ref_sibs$individual_id
    proposed[!is.finite(proposed)] <- 0
    max_change <- max(abs(proposed - responsibility))
    if (damping == 0 && is.finite(previous_change)) {
      stalled_iterations <- if (max_change >= 0.99 * previous_change) {
        stalled_iterations + 1L
      } else {
        0L
      }
      if (stalled_iterations >= 2L) {
        damping <- 0.5
      }
    }
    previous_change <- max_change
    updated <- damping * responsibility + (1 - damping) * proposed
    max_change_trace[[iteration]] <- max_change
    responsibility <- updated
    iterations <- iteration
    if (max_change <= tol) {
      converged <- TRUE
      break
    }
  }

  # Design 10.5.8.1: after convergence, the scores of the last loop iteration
  # are the scores of the final responsibility vector whenever that vector did
  # not move bitwise. Reuse only under that exact condition; anything else
  # (non-convergence, a loop that never ran, any bitwise difference) takes the
  # original rebuild path. The fixed-scoring-context requirement of the design
  # holds inside this single function call.
  if (!.reuse_final_scores(
    converged = converged,
    responsibility = responsibility,
    scored_responsibility = scored_responsibility
  )) {
    scores <- .ref_sib_loo_scores(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache,
      state = check_state
    )
  }
  classified <- .classify_ref_sib_scores(
    ref_sibs = ref_sibs,
    log_bf_matrix = scores$log_bf_matrix,
    effective_marker_count = scores$effective_marker_count,
    peer_count = scores$peer_count,
    parent_count = scores$parent_count,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    tau_ref_sib_bf = tau_ref_sib_bf,
    tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
    min_ref_sib_posterior = min_ref_sib_posterior,
    min_effective_markers = min_effective_markers
  )
  classified$responsibility <- classified$recorded_family_posterior
  classified$loo_converged <- converged
  if (!converged) {
    classified$status[] <- "NON_CONVERGED"
    classified$suggested_family[] <- NA_character_
  }

  list(
    table = classified,
    log_bf_matrix = scores$log_bf_matrix,
    effective_marker_count = scores$effective_marker_count,
    convergence = list(
      converged = converged,
      iterations = iterations,
      max_change = max_change,
      max_change_trace = max_change_trace[seq_len(iterations)],
      adaptive_damping_used = damping > 0,
      damping = damping
    )
  )
}


.normalize_log_weights <- function(log_weight) {
  finite <- is.finite(log_weight)
  out <- stats::setNames(numeric(length(log_weight)), names(log_weight))
  if (!any(finite)) {
    return(out)
  }
  maximum <- max(log_weight[finite])
  weight <- exp(log_weight[finite] - maximum)
  # This normalizer feeds reference-sibling classifications, parent posteriors and
  # responsibility updates. It deliberately keeps the original `sum()`
  # reduction so the assignment-only denominator repair cannot move those
  # ref_check decisions.
  out[finite] <- weight / sum(weight)
  out
}

.rank_hypotheses <- function(log_weight) {
  valid <- !is.na(log_weight)
  index <- which(valid)
  index[order(-log_weight[valid], names(log_weight)[valid], na.last = NA)]
}

.known_parent_count <- function(parent) {
  if (is.null(parent)) {
    return(0L)
  }
  as.integer(.entry_has_parent(parent, "sire")) +
    as.integer(.entry_has_parent(parent, "dam"))
}

.empty_ref_sib_check <- function() {
  data.frame(
    individual_id = character(0),
    recorded_family = character(0),
    original_weight = numeric(0),
    status = character(0),
    recorded_family_log_bf = numeric(0),
    recorded_family_posterior = numeric(0),
    best_hypothesis = character(0),
    best_log_bf = numeric(0),
    best_posterior = numeric(0),
    best_alternative = character(0),
    best_alternative_type = character(0),
    best_alternative_log_bf = numeric(0),
    own_vs_alternative_gap_log_bf = numeric(0),
    unknown_posterior = numeric(0),
    suggested_family = character(0),
    effective_marker_count = integer(0),
    best_effective_marker_count = integer(0),
    peer_ref_sib_count = integer(0),
    known_parent_count = integer(0),
    responsibility = numeric(0),
    loo_converged = logical(0),
    stringsAsFactors = FALSE
  )
}

.background_loglik <- function(observed, population_af, error_rate) {
  valid <- which(!is.na(observed))
  if (length(valid) == 0L) {
    return(NA_real_)
  }
  probability <- vapply(valid, function(marker) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    sum(prior * emission[, observed[[marker]] + 1L])
  }, numeric(1))
  sum(log(probability))
}
