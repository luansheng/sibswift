# ============================================================================
# compiled_kernels.R — R wrappers around sibswift-X C++ kernels
# ============================================================================

.mendelian_conflict_cpp <- function(test_genotype, sire_genotype,
                                         dam_genotype) {
  .native_require_fp("Mendelian-conflict", "mendelian_conflict_cpp")
  storage.mode(test_genotype) <- "double"
  storage.mode(sire_genotype) <- "double"
  storage.mode(dam_genotype) <- "double"
  .Call(
    "mendelian_conflict_cpp",
    test_genotype,
    sire_genotype,
    dam_genotype,
    PACKAGE = .pkg_name()
  )
}

.relative_pair_loglik_cpp <- function(sire, dam, test_genotype, model) {
  .native_require_fp(
    "relative-parent likelihood", "relative_pair_loglik_cpp"
  )
  storage.mode(test_genotype) <- "double"
  out <- .Call(
    "relative_pair_loglik_cpp",
    as.numeric(sire),
    as.numeric(dam),
    test_genotype,
    model$gamete,
    model$relative_gamete,
    as.numeric(model$population_af),
    as.numeric(model$error_rate),
    PACKAGE = .pkg_name()
  )
  dimnames(out) <- list(
    rownames(test_genotype),
    c(
      "DAM_ONLY", "SIRE_RELATIVE_PO_FS", "SIRE_RELATIVE_SECOND_DEGREE",
      "SIRE_ONLY", "DAM_RELATIVE_PO_FS", "DAM_RELATIVE_SECOND_DEGREE"
    )
  )
  out
}

.cross_scores_cpp <- function(
  genotype, parents, test_ids, error_rate, population_af
) {
  .native_require_fp("registered-cross", "family_predictive_scores_cpp")
  family_ids <- names(parents)
  test_geno <- genotype[test_ids, , drop = FALSE]
  sire_mat <- .parent_matrix(parents, "sire_geno", genotype)
  dam_mat <- .parent_matrix(parents, "dam_geno", genotype)
  empty_ref_sib <- matrix(numeric(), nrow = 0L, ncol = ncol(genotype))
  storage.mode(test_geno) <- "double"
  storage.mode(sire_mat) <- "double"
  storage.mode(dam_mat) <- "double"

  out <- .Call(
    "family_predictive_scores_cpp",
    test_geno,
    sire_mat,
    dam_mat,
    empty_ref_sib,
    integer(),
    numeric(),
    as.numeric(error_rate),
    as.numeric(population_af),
    0,
    FALSE,
    FALSE,
    PACKAGE = .pkg_name()
  )
  dimnames(out$predictive_loglik_matrix) <- list(test_ids, family_ids)
  dimnames(out$log_bf_matrix) <- list(test_ids, family_ids)
  dimnames(out$effective_marker_count) <- list(test_ids, family_ids)
  dimnames(out$relationship_effective_marker_count) <- list(test_ids, family_ids)
  dimnames(out$paternal_half_sib_loglik_matrix) <- list(test_ids, family_ids)
  dimnames(out$maternal_half_sib_loglik_matrix) <- list(test_ids, family_ids)
  list(
    loglik = out$predictive_loglik_matrix,
    log_bf = out$log_bf_matrix,
    effective = out$effective_marker_count,
    relationship_effective = out$relationship_effective_marker_count,
    paternal_half_sib_loglik = out$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = out$maternal_half_sib_loglik_matrix
  )
}

.predictive_scores_cpp <- function(
  genotype, parents = NULL, ref_sibs = NULL,
  test_ids, error_rate = 0.01,
  population_af = NULL,
  ref_sib_contamination = 0.01,
  return_model = FALSE,
  request_conflict_probability = FALSE
) {
  .native_require_fp(
    "posterior-predictive", "family_predictive_scores_cpp"
  )
  .validate_genotype_matrix(genotype)
  checkmate::assert_character(test_ids, min.len = 1, any.missing = FALSE, unique = TRUE)
  checkmate::assert_number(ref_sib_contamination, lower = 0, upper = 1)

  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }

  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  if (nrow(ref_sib_table) > 0) {
    ref_sib_table <- .prepare_ref_sibs(ref_sibs, genotype)
    .validate_ref_sib_weights(ref_sib_table$weight)
  }

  mode_table <- classify_assignment_mode(genotype = genotype, parents = parents, ref_sibs = ref_sibs)
  mode_table <- mode_table[mode_table$mode != "unsupported", , drop = FALSE]
  family_ids <- mode_table$family_id
  if (length(family_ids) == 0) {
    cli::cli_abort("At least one supported family evidence source is required.")
  }

  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  background <- .prepare_background(genotype, test_ids, population_af)
  population_af <- background$population_af

  family_parents <- lapply(family_ids, function(family_id) parent_entries[[family_id]])
  names(family_parents) <- family_ids
  sire_mat <- .parent_matrix(family_parents, "sire_geno", genotype)
  dam_mat <- .parent_matrix(family_parents, "dam_geno", genotype)
  test_geno <- genotype[test_ids, , drop = FALSE]

  if (nrow(ref_sib_table) > 0) {
    keep_ref <- ref_sib_table$family_id %in% family_ids
    ref_sib_geno <- attr(ref_sib_table, "geno")[keep_ref, , drop = FALSE]
    ref_sib_family <- match(ref_sib_table$family_id[keep_ref], family_ids)
    ref_sib_weight <- ref_sib_table$weight[keep_ref]
  } else {
    ref_sib_geno <- matrix(numeric(), nrow = 0L, ncol = ncol(genotype))
    ref_sib_family <- integer()
    ref_sib_weight <- numeric()
  }

  storage.mode(test_geno) <- "double"
  storage.mode(sire_mat) <- "double"
  storage.mode(dam_mat) <- "double"
  storage.mode(ref_sib_geno) <- "double"

  out <- .Call(
    "family_predictive_scores_cpp",
    test_geno,
    sire_mat,
    dam_mat,
    ref_sib_geno,
    as.integer(ref_sib_family),
    as.numeric(ref_sib_weight),
    as.numeric(error_rate),
    as.numeric(population_af),
    as.numeric(ref_sib_contamination),
    as.logical(return_model),
    as.logical(request_conflict_probability),
    PACKAGE = .pkg_name()
  )
  joint_model <- out$joint_model
  out$joint_model <- NULL
  record_log_bf <- out$record_log_bf
  out$record_log_bf <- NULL
  dimnames(out$log_bf_matrix) <- list(test_ids, family_ids)
  dimnames(out$predictive_loglik_matrix) <- list(test_ids, family_ids)
  dimnames(out$paternal_half_sib_loglik_matrix) <- list(test_ids, family_ids)
  dimnames(out$maternal_half_sib_loglik_matrix) <- list(test_ids, family_ids)
  names(out$background_loglik) <- test_ids
  dimnames(out$effective_marker_count) <- list(test_ids, family_ids)
  dimnames(out$relationship_effective_marker_count) <- list(test_ids, family_ids)
  dimnames(out$informative_marker) <- list(family_ids, colnames(genotype))
  dimnames(out$relationship_informative_marker) <- list(family_ids, colnames(genotype))
  if (!is.null(out$conflict_probability)) {
    dimnames(out$conflict_probability) <- list(family_ids, colnames(genotype))
  }
  alternative <- .relationship_alternative(
    full_sib_loglik = out$predictive_loglik_matrix,
    paternal_half_sib_loglik = out$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = out$maternal_half_sib_loglik_matrix,
    unknown_loglik = out$background_loglik
  )
  out$relation_gap_matrix <- alternative$relation_gap
  out$relationship_alternative_loglik <- alternative$alternative_loglik
  out$top_alternative_relationship <- alternative$relationship
  out$top_alternative_family <- alternative$family_id
  out$mode_table <- mode_table
  out$parent_support <- stats::setNames(mode_table$n_known_parents, family_ids)
  out$ref_sib_support <- stats::setNames(mode_table$n_ref_sibs, family_ids)
  out$record_log_bf <- stats::setNames(record_log_bf, family_ids)
  out$population_af <- population_af
  out$error_rate <- error_rate
  out$ref_sib_contamination <- ref_sib_contamination
  out$background_metadata <- list(
    frequency_source = background$frequency_source,
    sample_ids = background$sample_ids,
    marker_ids = colnames(genotype)
  )
  out$backend_used <- "cpp"
  if (return_model) {
    dimnames(joint_model$predictive_obs) <- list(
      family_ids,
      colnames(genotype),
      c("0", "1", "2")
    )
    dimnames(joint_model$paternal_half_sib_obs) <- list(
      family_ids,
      colnames(genotype),
      c("0", "1", "2")
    )
    dimnames(joint_model$maternal_half_sib_obs) <- list(
      family_ids,
      colnames(genotype),
      c("0", "1", "2")
    )
    dimnames(joint_model$background_obs) <- list(
      colnames(genotype),
      c("0", "1", "2")
    )
    dimnames(joint_model$informative) <- list(family_ids, colnames(genotype))
    dimnames(joint_model$relationship_informative) <- list(
      family_ids,
      colnames(genotype)
    )
    dimnames(joint_model$family_log_state) <- list(
      family_ids,
      colnames(genotype),
      sire_genotype = c("0", "1", "2"),
      dam_genotype = c("0", "1", "2")
    )
    names(joint_model$record_log_bf) <- family_ids
    out$joint_model <- joint_model
  }
  output_order <- c(
    "log_bf_matrix",
    "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix",
    "maternal_half_sib_loglik_matrix",
    "relation_gap_matrix",
    "relationship_alternative_loglik",
    "top_alternative_relationship",
    "top_alternative_family",
    "background_loglik",
    "effective_marker_count",
    "relationship_effective_marker_count",
    "informative_marker",
    "relationship_informative_marker",
    if (request_conflict_probability) "conflict_probability",
    "mode_table",
    "parent_support",
    "ref_sib_support",
    "record_log_bf",
    "population_af",
    "error_rate",
    "ref_sib_contamination",
    "background_metadata",
    "backend_used",
    if (return_model) "joint_model"
  )
  out <- out[output_order]
  .filter_family_scores(out)
}

.topk_indices_cpp <- function(score_mat, family_ids, k) {
  .native_require_fp("top-k ranking", "topk_cpp")
  storage.mode(score_mat) <- "double"
  .Call(
    "topk_cpp",
    score_mat,
    family_ids,
    as.integer(k),
    PACKAGE = .pkg_name()
  )
}

# nolint start: object_length_linter.
.parent_likelihood_cpp <- function(genotype, parent_entries, test_ids,
                                        error_rate, population_af) {
  .native_require_fp("parent likelihood", "parent_likelihood_cpp")
  family_ids <- names(parent_entries)
  sire_mat <- .parent_matrix(parent_entries, "sire_geno", genotype)
  dam_mat <- .parent_matrix(parent_entries, "dam_geno", genotype)
  test_geno <- genotype[test_ids, , drop = FALSE]

  storage.mode(test_geno) <- "double"
  storage.mode(sire_mat) <- "double"
  storage.mode(dam_mat) <- "double"

  out <- .Call(
    "parent_likelihood_cpp",
    test_geno,
    sire_mat,
    dam_mat,
    as.numeric(error_rate),
    as.numeric(population_af),
    PACKAGE = .pkg_name()
  )

  dimnames(out) <- list(test_ids, family_ids)
  effective <- attr(out, "effective_marker_count")
  dimnames(effective) <- list(test_ids, family_ids)
  parent_mode <- vapply(parent_entries, .parent_mode, character(1))
  # The kernel writes the empty sum (0) for a family with no genotyped parent.
  # The pure-R reference leaves such a family at NA because no_parent has no
  # transmission model: its likelihood is undefined, and 0 would outrank every
  # real family (each marker contributes at most log(1) = 0).
  no_parent <- parent_mode == "no_parent"
  if (any(no_parent)) {
    out[, no_parent] <- NA_real_
  }
  attr(out, "effective_marker_count") <- effective
  attr(out, "parent_mode") <- parent_mode
  out
}
# nolint end

.ref_sib_ibs_cpp <- function(genotype, ref_sibs, test_ids, top_r) {
  .native_require_fp("reference-sibling IBS", "ref_sib_ibs_cpp")
  families <- unique(ref_sibs$family_id)
  ref_sib_family <- match(ref_sibs$family_id, families)
  test_geno <- genotype[test_ids, , drop = FALSE]
  ref_sib_geno <- attr(ref_sibs, "geno")
  storage.mode(test_geno) <- "double"
  storage.mode(ref_sib_geno) <- "double"

  out <- .Call(
    "ref_sib_ibs_cpp",
    test_geno,
    ref_sib_geno,
    as.integer(ref_sib_family),
    as.numeric(ref_sibs$weight),
    as.integer(length(families)),
    as.integer(top_r),
    PACKAGE = .pkg_name()
  )
  dimnames(out) <- list(test_ids, families)
  out
}

.parent_matrix <- function(parent_entries, field, genotype) {
  out <- matrix(NA_real_, nrow = length(parent_entries), ncol = ncol(genotype))
  rownames(out) <- names(parent_entries)
  colnames(out) <- colnames(genotype)

  for (ii in seq_along(parent_entries)) {
    parent_geno <- parent_entries[[ii]][[field]]
    if (!is.null(parent_geno)) {
      out[ii, ] <- parent_geno[colnames(genotype)]
    }
  }

  out
}

.pair_scores_compiled <- function(genotype, pairs, lookup, threads = 1L) {
  .native_require_fp("pair scoring", "pair_scores_cpp")
  # The kernel addresses `g[first + n * marker]` and
  # `table[marker + m * (observed + 9 * relation)]` directly, with no bounds
  # check: a parameter mismatch is a **process-level segfault**
  # (`address 0x4b01`), not a catchable R error. Both invariants hold at every
  # call site; they are checked explicitly here so misuse becomes a
  # diagnosable error. Measured trigger: `genotype` with missing column names
  # -> `.pair_lookup()` returns a zero-row lookup table -> the kernel
  # reads out of bounds at 45 times the marker count.
  if (length(lookup$log_probability) != 45L * NCOL(genotype)) {
    cli::cli_abort(c(
      "Pair-score lookup table does not match the genotype marker count.",
      x = "Expected {45L * NCOL(genotype)} entries (45 per marker), found {length(lookup$log_probability)}.",
      i = "`genotype` must carry the marker names the lookup was built from."
    ))
  }
  if (length(pairs) && !isTRUE(all(pairs >= 1L & pairs <= NROW(genotype)))) {
    cli::cli_abort(c(
      "Pair indices fall outside the genotype matrix.",
      x = "Indices span {min(pairs)}..{max(pairs)} but `genotype` has {NROW(genotype)} rows."
    ))
  }
  if (!is.double(genotype)) storage.mode(genotype) <- "double"
  if (!is.integer(pairs)) storage.mode(pairs) <- "integer"
  raw <- .Call("pair_scores_cpp", genotype, pairs, lookup$log_probability,
    as.integer(threads),
    PACKAGE = .pkg_name()
  )
  colnames(raw[[1L]]) <- lookup$relationship_ids
  effective <- stats::setNames(as.numeric(raw[[2L]]), rownames(genotype)[pairs[, 1L]])
  list(loglik = raw[[1L]], effective = effective)
}

.pair_openmp <- function() {
  is.loaded("pair_openmp_cpp", PACKAGE = .pkg_name()) &&
    .Call("pair_openmp_cpp", PACKAGE = .pkg_name())
}

# ---------------------------------------------------------------------------
# Compiled kernel for the inner individual loop of `.score_tests()`.
#
# Inputs are **within-block, already log-transformed** probability tables
# (the R side passes them after splitting by `family_block`); the three
# per-individual lists are parallel and equal-length, contain only individuals
# with **at least one observed marker**, and are in the same order as the
# output rows. Numeric conventions (long double accumulation, log_ratio
# rounded to double first) are documented at the kernel in
# `src/kernels.cpp`; the R side keeps a pure-R implementation with the
# same conventions as an explicit numerical reference.
#
# `genotype` must be converted to `integer` first: on the R side it is
# `row[markers] + 1L` (double), while the kernel reads it with `INTEGER()`.
# ---------------------------------------------------------------------------
# nolint start: object_length_linter.
.score_tests_block_cpp <- function(log_predictive, log_paternal,
                                        log_maternal, informative,
                                        relationship_informative, markers,
                                        genotype, log_background, n_marker) {
  .native_require_fp(
    "individual scoring", "score_tests_block_cpp"
  )
  .Call(
    "score_tests_block_cpp",
    log_predictive,
    log_paternal,
    log_maternal,
    informative,
    relationship_informative,
    markers,
    lapply(genotype, as.integer),
    log_background,
    as.integer(n_marker),
    PACKAGE = .pkg_name()
  )
}
# nolint end

# Compiled kernel for the inner loop of `.parent_predictive_loglik()`.
# Same origin and conventions as the above, but with a single table and a
# single summation pass; individuals with all markers missing are kept as NA
# on the R side and never enter the kernel.
.parent_loglik_block_cpp <- function(log_probability, markers, genotype,
                                          n_marker) {
  .native_require_fp(
    "parent-likelihood scoring", "parent_loglik_block_cpp"
  )
  .Call(
    "parent_loglik_block_cpp",
    log_probability,
    markers,
    lapply(genotype, as.integer),
    as.integer(n_marker),
    PACKAGE = .pkg_name()
  )
}

# Availability of the compiled kernels and the user's choice. Consistent with
# the `backend` convention of `.family_predictive_scores()`: `"cpp"` is the
# required compiled route and stops with a toolchain-oriented error when the
# kernel is not compiled. `"R"` is the explicit pure-R numerical reference.
# `sibswift.score_backend` also controls the relative-parent likelihood kernel
# through the same dispatch.
#
# On the parallel path this choice is made by the main process and sent to
# the worker with the dispatch (`.parallel_state$score_backend`, see
# `.parallel_dispatch()` in R/parallel.R): a socket worker is a fresh
# session that cannot see the caller's `options()`, so letting it decide would
# diverge from the kernel chosen by the main process. The value read in the
# worker takes precedence over this session's option; in the main process the
# value is empty, so the option is read as before.
.score_backend <- function(kernel) {
  frozen <- .parallel_state$score_backend
  backend <- if (is.null(frozen)) {
    getOption(.pkg_opt("score_backend"), "cpp")
  } else {
    frozen
  }
  if (!is.character(backend) || length(backend) != 1L ||
      is.na(backend) || !backend %in% c("cpp", "R")) {
    cli::cli_abort(c(
      "`sibswift.score_backend` must be one of \"cpp\" or \"R\".",
      "x" = "It is {.val {backend}}."
    ))
  }
  if (isTRUE(backend == "R")) {
    return("R")
  }
  if (!.native_compile_fp_safe()) {
    .native_cpp_abort(
      "scoring", kernel,
      reason = paste0(
        "the package was compiled with relaxed floating-point settings; ",
        "the native kernel is disabled"
      ),
      pure_r = "`options(sibswift.score_backend = \"R\")`"
    )
  }
  if (!is.loaded(kernel, PACKAGE = .pkg_name())) {
    .native_cpp_abort(
      "scoring", kernel,
      reason = paste0("the `", kernel, "` symbol is not loaded"),
      pure_r = "`options(sibswift.score_backend = \"R\")`"
    )
  }
  "cpp"
}
