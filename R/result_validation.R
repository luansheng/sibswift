#' Validate a sibswift result
#'
#' Check the structure, identifiers, dimensions and status columns of an
#' assignment result, an offspring-only reconstruction result, a candidate
#' parent-pair discovery result or an individual pedigree. [assign_families()]
#' and [reconstruct_sibships()] call this validator before returning, so an
#' inconsistent assignment or reconstruction result is reported at the source.
#' [discover_parent_pairs()] does not call it automatically; validate a
#' discovery result by calling `validate_result_object()` explicitly.
#'
#' @param x An object returned by [assign_families()],
#'   [reconstruct_sibships()], [discover_parent_pairs()] or [as_pedigree()].
#' @return `x`, invisibly, when the result is valid. An invalid result stops
#'   with an error that names the failed component.
#' @details The validator checks the output contract, not the genetic model.
#'   It does not re-score candidates or re-run an assignment decision rule. A valid result
#'   may still carry `NA` in a numeric evidence column, and an empty candidate
#'   set is valid when the corresponding matrix has zero columns. For a
#'   reconstruction, every pair label is cross-checked against the membership
#'   FS/HS status and group IDs used by the public relation table. For a
#'   discovery result, clean-candidate status is cross-checked against the
#'   candidate catalog and the top-k tables must name the same test individuals
#'   in the same order. `CANDIDATE` is not an assignment or pedigree
#'   confirmation, and `UNCERTAIN` is not proof that the pair is absent. For an
#'   individual pedigree, the validator also checks parent roles, reserved
#'   missing-parent encodings, self-parenting, duplicate parent slots and the
#'   source-specific evidence contract.
#' @family result-contract
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 60, n_offspring_per_family = 3,
#'   n_ref_sibs_per_family = 2, n_unknown = 1, seed = 7
#' )
#' fit <- assign_families(
#'   sim$genotype, sim$parents, sim$ref_sibs,
#'   backend = "R", n_cores = 1L
#' )
#' validate_result_object(fit)
#' @export
validate_result_object <- function(x) {
  result_classes <- c(
    "sibswift_result",
    "sibswift_fs_reconstruction",
    "sibswift_parent_pair_discovery",
    "sibswift_pedigree"
  )
  # Use the repository's checkmate assertion, then preserve the established
  # cli error text for this public entry point.
  tryCatch(
    checkmate::assert_multi_class(x, result_classes, .var.name = "x"),
    error = function(e) {
      cli::cli_abort(c(
        "`x` is not a sibswift result.",
        "x" = paste0(
          "Expected class `sibswift_result`, `sibswift_fs_reconstruction`, ",
          "`sibswift_parent_pair_discovery` or `sibswift_pedigree`."
        )
      ))
    }
  )
  if (inherits(x, "sibswift_pedigree")) {
    .validate_pedigree_result(x) # nolint: object_usage_linter. # Defined in pedigree_export.R.
  } else if (inherits(x, "sibswift_result")) {
    .validate_assignment_result(x)
  } else if (inherits(x, "sibswift_fs_reconstruction")) {
    .validate_recon_result(x)
  } else if (inherits(x, "sibswift_parent_pair_discovery")) {
    .validate_discovery_result(x)
  }
  invisible(x)
}

.validate_result_abort <- function(component, message) {
  cli::cli_abort(c(
    "Invalid sibswift result in {.field {component}}.",
    "x" = message
  ))
}

.validate_result_versions <- function(x) {
  if (!identical(x$schema_version, .sibswift_schema_version)) {
    .validate_result_abort(
      "schema_version",
      "Expected the current output structure version."
    )
  }
  if (!is.character(x$package_version) || length(x$package_version) != 1L ||
      is.na(x$package_version) || !nzchar(x$package_version)) {
    .validate_result_abort(
      "package_version",
      "Expected one non-missing package version string."
    )
  }
  invisible(NULL)
}

.validate_result_frame <- function(x, component, required) {
  if (!is.data.frame(x)) {
    .validate_result_abort(component, "Expected a data frame.")
  }
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      component,
      paste("Missing columns:", paste(missing, collapse = ", "), ".")
    )
  }
  invisible(NULL)
}

.validate_no_list_columns <- function(x, component) {
  list_columns <- names(x)[vapply(x, is.list, logical(1))]
  if (length(list_columns)) {
    .validate_result_abort(
      component,
      paste("List columns are not allowed:", paste(list_columns, collapse = ", "), ".")
    )
  }
  invisible(NULL)
}

.validate_result_column_types <- function(x, component, schema) {
  for (column in names(schema)) {
    expected <- schema[[column]]
    actual <- x[[column]]
    ok <- switch(expected,
      character = is.character(actual),
      numeric = is.numeric(actual),
      integer = is.integer(actual),
      logical = is.logical(actual),
      FALSE
    )
    if (!ok) {
      .validate_result_abort(
        paste0(component, "$", column),
        paste0(
          "Expected a ", expected, " column; got ",
          paste(typeof(actual), collapse = "/"), "."
        )
      )
    }
  }
  invisible(NULL)
}

.validate_result_matrix <- function(x, component, ids, family_ids = NULL) {
  if (!is.matrix(x)) {
    .validate_result_abort(component, "Expected a matrix.")
  }
  if (!is.numeric(x)) {
    .validate_result_abort(component, "Expected a numeric matrix.")
  }
  # R drops zero-length dimnames, so a matrix with no individuals has NULL
  # row names rather than `character(0)`. Treat that as the empty ID vector so
  # an empty result can still be validated and exported.
  rn <- if (is.null(rownames(x)) && nrow(x) == 0L) character(0) else rownames(x)
  if (!identical(rn, ids)) {
    .validate_result_abort(
      component,
      "Row names must be the assignment individual IDs in the same order."
    )
  }
  cn <- colnames(x)
  if (ncol(x) > 0L) {
    if (is.null(cn) || anyNA(cn) || any(!nzchar(cn)) || anyDuplicated(cn)) {
      .validate_result_abort(
        component,
        "Column names must be unique, non-missing and nonblank (zero columns are allowed)."
      )
    }
  } else if (!is.null(cn) && length(cn)) {
    .validate_result_abort(
      component,
      "A zero-column matrix must not carry column names."
    )
  }
  if (!is.null(family_ids) && !identical(cn, family_ids)) {
    .validate_result_abort(
      component,
      "Column names must match the scored family axis."
    )
  }
  invisible(NULL)
}

.validate_assignment_result <- function(x) {
  .validate_result_versions(x)
  required <- c(
    "assignment", "topk", "score_matrix", "conditional_score_matrix",
    "conflict_matrix", "ibs_matrix", "reference_family_table", "params"
  )
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      "result",
      paste("Missing components:", paste(missing, collapse = ", "), ".")
    )
  }
  reference_policy <- if (is.list(x$params) &&
      is.character(x$params$reference_policy) &&
      length(x$params$reference_policy) == 1L &&
      !is.na(x$params$reference_policy)) {
    x$params$reference_policy
  } else {
    NULL
  }
  reference_ids <- .validate_reference_table(
    x$reference_family_table, reference_policy
  )
  asgn <- .validate_assignment_table(x$assignment)
  ids <- as.character(asgn$individual_id)
  family_ids <- .validate_assignment_matrices(x, ids)
  universe <- .assignment_family_universe(x, family_ids, reference_ids)
  .validate_family_labels(asgn, universe)
  .validate_assignment_topk(x$topk, ids, universe)
  .validate_assignment_params(x$params, family_ids, asgn)
  invisible(NULL)
}

.validate_assignment_table <- function(asgn) {
  required <- c(
    "individual_id", "assigned_family", "status", "reject_reason",
    "top1_family", "top1_log_bf", "top1_score", "top2_family",
    "top2_log_bf", "top2_score", "family_gap_log_score",
    "parent_evidence_count", "ref_sib_evidence_count",
    "conflict_expected", "conflict_tail_p", "conflict_flag", "review_reason"
  )
  .validate_result_frame(asgn, "assignment", required)
  .validate_no_list_columns(asgn, "assignment")
  .validate_result_column_types(asgn, "assignment", c(
    individual_id = "character",
    assigned_family = "character",
    status = "character",
    reject_reason = "character",
    top1_family = "character",
    top1_log_bf = "numeric",
    top1_score = "numeric",
    top2_family = "character",
    top2_log_bf = "numeric",
    top2_score = "numeric",
    family_gap_log_score = "numeric",
    parent_evidence_count = "integer",
    ref_sib_evidence_count = "integer",
    conflict_expected = "numeric",
    conflict_tail_p = "numeric",
    conflict_flag = "logical",
    review_reason = "character"
  ))
  .validate_conflict_diagnostics(asgn, "assignment")
  if ("assigned_node_type" %in% names(asgn) &&
      !is.character(asgn$assigned_node_type)) {
    .validate_result_abort(
      "assignment$assigned_node_type",
      "Expected a character column."
    )
  }
  if ("top1_family_log_prior_odds" %in% names(asgn)) {
    .validate_result_column_types(
      asgn, "assignment", c(top1_family_log_prior_odds = "numeric")
    )
    odds <- asgn$top1_family_log_prior_odds
    if (any(is.nan(odds)) ||
        any(!is.na(odds) & !is.finite(odds))) {
      .validate_result_abort(
        "assignment$top1_family_log_prior_odds",
        "Non-missing log prior odds must be finite."
      )
    }
  }
  ids <- as.character(asgn$individual_id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    .validate_result_abort(
      "assignment$individual_id",
      "Individual IDs must be unique, non-missing and nonblank."
    )
  }
  status <- as.character(asgn$status)
  if (anyNA(status) || any(!status %in% c("ASSIGNED", "REJECT"))) {
    .validate_result_abort(
      "assignment$status",
      "Status must be `ASSIGNED` or `REJECT`."
    )
  }
  reason <- as.character(asgn$reject_reason)
  if (any(status == "REJECT" & (is.na(reason) | !nzchar(reason)))) {
    .validate_result_abort(
      "assignment$reject_reason",
      "Every not-assigned (REJECT) individual must carry a reason."
    )
  }
  assigned <- as.character(asgn$assigned_family)
  if (any(status == "ASSIGNED" & (is.na(assigned) | !nzchar(assigned)))) {
    .validate_result_abort(
      "assignment$assigned_family",
      "Every assigned individual must carry an assigned_family label."
    )
  }
  if (any(status == "ASSIGNED" & assigned %in% "REJECT")) {
    .validate_result_abort(
      "assignment$assigned_family",
      "An assigned individual cannot carry the literal `REJECT` label."
    )
  }
  asgn
}

.reference_contract_schema <- function() {
  dictionary <- result_dictionary()
  schema <- dictionary[
    dictionary$result_class == "sibswift_result" &
      dictionary$table == "reference_families",
    c("column", "type"),
    drop = FALSE
  ]
  if (!nrow(schema) || anyDuplicated(schema$column) ||
      anyNA(schema$column) || any(!nzchar(schema$column))) {
    .validate_result_abort(
      "reference_family_table",
      "The package output dictionary has no unique reference-family schema."
    )
  }
  schema
}

.reference_core_schema <- function() {
  data.frame(
    column = c(
      "family_id", "status", "assignment_ready", "external_authorised",
      "parent_status", "n_usable_parents", "n_confirmed_ref_sibs",
      "reference_composition", "n_flagged_ref_sibs",
      "closest_confusing_family", "equivalence_id", "equivalence_set",
      "family_identifiable", "validation_source",
      "reference_assignment_ready", "joint_seed_eligible",
      "joint_seed_source", "joint_support_n", "joint_support_weight",
      "joint_activated", "joint_status"
    ),
    type = c(
      "character", "character", "logical", "logical", "character",
      "integer", "integer", "character", "integer", "character",
      "character", "character", "logical", "character", "logical",
      "logical", "character", "integer", "numeric", "logical",
      "character"
    ),
    stringsAsFactors = FALSE
  )
}

.validate_reference_table <- function(ref, reference_policy = NULL) {
  if (!is.data.frame(ref)) {
    .validate_result_abort(
      "reference_family_table",
      "Expected a data frame with the published reference-family columns."
    )
  }
  if (identical(reference_policy, "none")) {
    schema <- .reference_core_schema()
    missing <- setdiff(schema$column, names(ref))
    if (length(missing)) {
      .validate_result_abort(
        "reference_family_table",
        paste("Missing required columns:", paste(missing, collapse = ", "), ".")
      )
    }
    .validate_no_list_columns(ref, "reference_family_table")
    .validate_result_column_types(
      ref, "reference_family_table",
      stats::setNames(schema$type, schema$column)
    )
  } else {
    schema <- .reference_contract_schema()
    if (!identical(names(ref), schema$column)) {
      missing <- setdiff(schema$column, names(ref))
      extra <- setdiff(names(ref), schema$column)
      .validate_result_abort(
        "reference_family_table",
        paste0(
          "Columns must match the published schema exactly.",
          if (length(missing)) {
            paste0(" Missing: ", paste(missing, collapse = ", "), ".")
          } else {
            ""
          },
          if (length(extra)) {
            paste0(" Extra: ", paste(extra, collapse = ", "), ".")
          } else {
            ""
          },
          if (!length(missing) && !length(extra)) {
            " The column order differs."
          } else {
            ""
          }
        )
      )
    }
    .validate_no_list_columns(ref, "reference_family_table")
    .validate_result_column_types(
      ref, "reference_family_table",
      stats::setNames(schema$type, schema$column)
    )
  }
  ids <- as.character(ref$family_id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    .validate_result_abort(
      "reference_family_table$family_id",
      "Family IDs must be unique, non-missing and nonblank."
    )
  }
  ids
}

.assignment_family_universe <- function(x, family_ids, reference_ids) {
  universe <- unique(c(family_ids, reference_ids))
  latent_prefix <- universe[startsWith(universe, "LATENT:")]
  latent_families <- sub("^LATENT:", "", latent_prefix)
  nodes <- x$latent_parent_nodes
  if (is.data.frame(nodes) && "family_id" %in% names(nodes)) {
    node_families <- as.character(nodes$family_id)
    node_families <- node_families[!is.na(node_families) & nzchar(node_families)]
    latent_families <- unique(c(latent_families, node_families))
    universe <- unique(c(universe, paste0("LATENT:", node_families)))
  }
  tier_families <- character()
  for (component in c("cluster_self_only", "single_parent_cluster")) {
    tier <- x[[component]]
    if (is.list(tier) && is.data.frame(tier$families) &&
        "family_id" %in% names(tier$families)) {
      values <- as.character(tier$families$family_id)
      tier_families <- c(
        tier_families, values[!is.na(values) & nzchar(values)]
      )
    }
  }
  unique(c(universe, latent_families, tier_families))
}

.validate_family_labels <- function(asgn, universe) {
  status <- as.character(asgn$status)
  assigned <- as.character(asgn$assigned_family)
  top1 <- as.character(asgn$top1_family)
  top2 <- as.character(asgn$top2_family)
  if (any(status == "REJECT" & assigned != "REJECT")) {
    .validate_result_abort(
      "assignment$assigned_family",
      "A not-assigned (REJECT) row must carry exactly `REJECT`."
    )
  }
  if (any(status == "ASSIGNED" & !assigned %in% universe)) {
    .validate_result_abort(
      "assignment$assigned_family",
      "An assigned family label must belong to the scored or reference family universe."
    )
  }
  invalid_top1 <- !is.na(top1) & !top1 %in% universe
  if (any(invalid_top1)) {
    .validate_result_abort(
      "assignment$top1_family",
      "Top-1 labels must belong to the scored or reference family universe."
    )
  }
  invalid_top2 <- !is.na(top2) & !top2 %in% universe
  if (any(invalid_top2)) {
    .validate_result_abort(
      "assignment$top2_family",
      "Top-2 labels must belong to the scored or reference family universe."
    )
  }
  invisible(NULL)
}

.validate_assignment_matrices <- function(x, ids) {
  .validate_result_matrix(x$score_matrix, "score_matrix", ids)
  family_ids <- colnames(x$score_matrix)
  for (component in c(
    "conditional_score_matrix", "conflict_matrix", "ibs_matrix"
  )) {
    .validate_result_matrix(x[[component]], component, ids, family_ids)
  }
  family_ids
}

.validate_assignment_topk <- function(topk, ids, universe) {
  topk_names <- if (is.null(names(topk)) && !length(topk)) {
    character(0)
  } else {
    names(topk)
  }
  if (!is.list(topk) || !identical(topk_names, ids)) {
    .validate_result_abort(
      "topk",
      "Expected a named list with one table per assignment individual, in order."
    )
  }
  for (i in seq_along(topk)) {
    .validate_topk_table(topk[[i]], ids[[i]], universe)
  }
  invisible(NULL)
}

.validate_topk_table <- function(tab, id, universe) {
  component <- paste0("topk$", id)
  .validate_result_frame(tab, component, c(
    "rank", "family_id", "score", "log_bf", "conflict"
  ))
  .validate_no_list_columns(tab, component)
  .validate_result_column_types(tab, component, c(
    rank = "integer",
    family_id = "character",
    score = "numeric",
    log_bf = "numeric",
    conflict = "numeric"
  ))
  if (!nrow(tab)) {
    return(invisible(NULL))
  }
  fam <- as.character(tab$family_id)
  if (anyNA(fam) || any(!nzchar(fam)) || any(!fam %in% universe)) {
    .validate_result_abort(
      paste0(component, "$family_id"),
      "Candidate families must trace to the scored or reference family set."
    )
  }
  if (anyDuplicated(fam)) {
    .validate_result_abort(
      paste0(component, "$family_id"),
      "A top-k table must not repeat a candidate family."
    )
  }
  rank <- tab$rank
  if (anyNA(rank) || anyDuplicated(rank) ||
      !identical(as.integer(rank), seq_len(nrow(tab)))) {
    .validate_result_abort(
      paste0(component, "$rank"),
      "Candidate ranks must be unique, non-missing and run from 1 to the table size."
    )
  }
  invisible(NULL)
}

.validate_assignment_params <- function(params, family_ids, asgn) {
  .validate_params_frame(params)
  .validate_params_scalars(params)
  .validate_params_prior(params, family_ids)
  .validate_assignment_posterior(asgn)
  invisible(NULL)
}

.validate_params_frame <- function(params) {
  .validate_params_list(params)
  required <- c(
    "model", "background_frequency_source", "backend_used",
    "n_cores_requested", "n_cores", "top_k", "tau_known_bf", "tau_gap_bf"
  )
  .validate_params_required(params, required)
  invisible(NULL)
}

.validate_params_list <- function(params) {
  if (!is.list(params) || is.object(params)) {
    .validate_result_abort("params", "Expected a named list.")
  }
  if (length(params)) {
    nms <- names(params)
    if (is.null(nms) || anyNA(nms) || any(!nzchar(nms)) ||
        anyDuplicated(nms)) {
      .validate_result_abort(
        "params",
        "Every entry must have a unique, non-missing, nonblank name."
      )
    }
  }
  invisible(NULL)
}

.validate_params_required <- function(params, required) {
  missing <- setdiff(required, names(params))
  if (length(missing)) {
    .validate_result_abort(
      "params",
      paste("Missing fields:", paste(missing, collapse = ", "), ".")
    )
  }
  invisible(NULL)
}

.validate_params_scalars <- function(params) {
  .validate_params_strings(params)
  .validate_params_counts(params)
  .validate_params_taus(params)
  invisible(NULL)
}

.validate_params_strings <- function(params) {
  for (field in c("model", "background_frequency_source", "backend_used")) {
    value <- params[[field]]
    if (!is.character(value) || length(value) != 1L ||
        is.na(value) || !nzchar(value)) {
      .validate_result_abort(
        paste0("params$", field),
        "Expected one non-missing, nonblank string."
      )
    }
  }
  invisible(NULL)
}

.validate_params_counts <- function(params) {
  for (field in c("n_cores_requested", "n_cores", "top_k")) {
    value <- params[[field]]
    if (!is.numeric(value) || length(value) != 1L ||
        is.na(value) || !is.finite(value) || value < 1) {
      .validate_result_abort(
        paste0("params$", field),
        "Expected one finite number greater than or equal to one."
      )
    }
  }
  invisible(NULL)
}

.validate_params_taus <- function(params) {
  for (field in c("tau_known_bf", "tau_gap_bf")) {
    value <- params[[field]]
    if (!is.numeric(value) || length(value) != 1L || is.na(value)) {
      .validate_result_abort(
        paste0("params$", field),
        "Expected one non-missing numeric threshold."
      )
    }
  }
  invisible(NULL)
}

.validate_params_prior <- function(params, family_ids) {
  family_prior <- params$family_prior
  unknown_prior <- params$unknown_prior
  if (is.null(family_prior) != is.null(unknown_prior)) {
    .validate_result_abort(
      "params",
      "`family_prior` and `unknown_prior` must be supplied together."
    )
  }
  if (is.null(family_prior)) {
    return(invisible(NULL))
  }
  .validate_prior_vector(family_prior, family_ids)
  .validate_unknown_prior(unknown_prior)
  invisible(NULL)
}

.validate_prior_vector <- function(family_prior, family_ids) {
  .validate_prior_values(family_prior)
  .validate_prior_names(family_prior, family_ids)
  invisible(NULL)
}

.validate_prior_values <- function(family_prior) {
  if (!is.numeric(family_prior) || !length(family_prior) ||
      anyNA(family_prior) || any(!is.finite(family_prior)) ||
      any(family_prior <= 0)) {
    .validate_result_abort(
      "params$family_prior",
      "Prior probabilities must be finite, strictly positive and non-missing."
    )
  }
  invisible(NULL)
}

.validate_prior_names <- function(family_prior, family_ids) {
  prior_names <- names(family_prior)
  if (is.null(prior_names) || anyNA(prior_names) ||
      any(!nzchar(prior_names)) || anyDuplicated(prior_names)) {
    .validate_result_abort(
      "params$family_prior",
      "Prior names must be unique, non-missing and nonblank."
    )
  }
  if (any(!prior_names %in% family_ids)) {
    .validate_result_abort(
      "params$family_prior",
      "Every prior name must belong to the scored family IDs."
    )
  }
  invisible(NULL)
}

.validate_unknown_prior <- function(unknown_prior) {
  if (!is.numeric(unknown_prior) || length(unknown_prior) != 1L ||
      is.na(unknown_prior) || !is.finite(unknown_prior) ||
      unknown_prior <= 0) {
    .validate_result_abort(
      "params$unknown_prior",
      "Expected one finite, strictly positive probability."
    )
  }
  invisible(NULL)
}

.posterior_upper_bound <- function() {
  # A normalized posterior can land one representable double above 1 when
  # the winning weight and the normalizer agree at the boundary. In IEEE
  # double, `1 + eps` is exactly the next value above 1; a value beyond that
  # one ULP is not a rounded probability.
  1 + .Machine$double.eps
}

.validate_assignment_posterior <- function(asgn) {
  for (column in c("top1_posterior", "unknown_posterior")) {
    if (!column %in% names(asgn)) {
      next
    }
    value <- asgn[[column]]
    if (!is.numeric(value)) {
      .validate_result_abort(
        paste0("assignment$", column),
        "Expected a numeric posterior column."
      )
    }
    if (any(is.nan(value)) ||
        any(!is.na(value) & !is.finite(value)) ||
        any(!is.na(value) & (value < 0 | value > .posterior_upper_bound()))) {
      .validate_result_abort(
        paste0("assignment$", column),
        paste0(
          "Posterior values must be finite probabilities in [0, 1], ",
          "allowing only one ULP above 1 for floating-point rounding, ",
          "or NA when undefined."
        )
      )
    }
  }
  if ("top1_posterior" %in% names(asgn)) {
    scope <- if ("label_evidence_scope" %in% names(asgn)) {
      as.character(asgn$label_evidence_scope)
    } else {
      rep(NA_character_, nrow(asgn))
    }
    same_family <- as.character(asgn$assigned_family) ==
      as.character(asgn$top1_family)
    cso <- !is.na(scope) & scope == "CLUSTER_SELF_ONLY"
    assigned <- asgn$status == "ASSIGNED" &
      !is.na(asgn$top1_posterior) & same_family & !cso
    if (any(assigned & asgn$top1_posterior <= 0)) {
      .validate_result_abort(
        "assignment$top1_posterior",
        "An assigned individual must not carry zero posterior weight."
      )
    }
  }
  invisible(NULL)
}

.validate_recon_result <- function(x) {
  .validate_result_versions(x)
  required <- c(
    "membership", "fs_groups", "hs_groups", "family_partition",
    "pairs", "diagnostics", "params"
  )
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      "result",
      paste("Missing components:", paste(missing, collapse = ", "), ".")
    )
  }
  mem <- .validate_recon_membership(x$membership)
  .validate_group_table(
    x$fs_groups, "fs_groups", "fs_group_id",
    mem$fs_group_id, mem$fs_status, "FS"
  )
  .validate_group_table(
    x$hs_groups, "hs_groups", "hs_group_id",
    mem$hs_group_id, mem$hs_status, "HS"
  )
  if (!is.null(x$pairs)) {
    .validate_recon_pairs(x$pairs, mem, x$params)
  }
  .validate_family_partition(x$family_partition, x$membership)
  invisible(NULL)
}

.validate_family_partition <- function(fp, membership) {
  .validate_fp_columns(fp, membership)
  .validate_fp_ids(fp)
  .validate_fp_bijection(fp$inferred_family_id, fp$evidence_status, membership$fs_group_id)
  invisible(NULL)
}

.validate_fp_group_rows <- function(rows, fp) {
  sizes <- fp$family_sample_size[rows]
  st <- fp$evidence_status[rows]
  blks <- fp$internal_block_id[rows]
  if (length(unique(sizes)) != 1L || unique(sizes) != length(rows) ||
      length(unique(st)) != 1L || length(unique(blks)) != 1L) {
    .validate_result_abort(
      "family_partition$family_sample_size",
      "Each inferred_family_id must have consistent size, status and block ID matching its row count."
    )
  }
  if (st[1L] %in% c("singleton_in_block", "singleton_unplaced") && length(rows) != 1L) {
    .validate_result_abort(
      "family_partition$inferred_family_id",
      "Each singleton family unit must contain exactly one individual."
    )
  }
  if (identical(st[1L], "model_accepted_FS") && length(rows) < 2L) {
    .validate_result_abort(
      "family_partition$inferred_family_id",
      "A model_accepted_FS family unit must contain at least two individuals."
    )
  }
  invisible(NULL)
}

.validate_fp_bijection <- function(fam_ids, status, group_ids) {
  conf_rows <- which(status == "model_accepted_FS")
  conf_fam <- fam_ids[conf_rows]
  conf_grp <- group_ids[conf_rows]
  if (any(!nzchar(conf_grp)) || length(unique(conf_fam)) != length(unique(conf_grp))) {
    .validate_result_abort(
      "family_partition$inferred_family_id",
      "Confirmed family IDs must map one-to-one to nonblank public fs_group_id values."
    )
  }
  for (fid in unique(conf_fam)) {
    if (length(unique(conf_grp[conf_fam == fid])) != 1L) {
      .validate_result_abort(
        "family_partition$inferred_family_id",
        "Each inferred_family_id must map to at most one public fs_group_id."
      )
    }
  }
  for (gid in unique(conf_grp)) {
    if (length(unique(conf_fam[conf_grp == gid])) != 1L) {
      .validate_result_abort(
        "family_partition$inferred_family_id",
        "Each public fs_group_id must map to one inferred_family_id."
      )
    }
  }
  invisible(NULL)
}

.validate_fp_columns <- function(fp, membership) {
  columns <- c(
    "individual_id", "inferred_family_id", "family_sample_size",
    "evidence_status", "internal_block_id"
  )
  .validate_result_frame(fp, "family_partition", columns)
  if (!identical(names(fp), columns)) {
    .validate_result_abort("family_partition", "Expected the five documented columns in order.")
  }
  .validate_no_list_columns(fp, "family_partition")
  types <- c("character", "character", "integer", "character", "character")
  .validate_result_column_types(fp, "family_partition", stats::setNames(types, columns))
  if (!identical(fp$individual_id, membership$individual_id)) {
    .validate_result_abort(
      "family_partition$individual_id", "Must match membership individual_id in the same order."
    )
  }
  levels <- c("model_accepted_FS", "singleton_in_block", "singleton_unplaced", "unresolved")
  if (anyNA(fp$evidence_status) || any(!fp$evidence_status %in% levels)) {
    .validate_result_abort(
      "family_partition$evidence_status", "Must contain only the four documented family evidence levels."
    )
  }
  if (any((fp$evidence_status == "model_accepted_FS") != (membership$fs_status == "FS")) ||
      any((fp$evidence_status == "unresolved") != (membership$fs_status == "UNRESOLVED"))) {
    .validate_result_abort("family_partition$evidence_status", "Inconsistent with public fs_status.")
  }
  in_blk <- fp$evidence_status == "singleton_in_block"
  if (any(is.na(membership$reason[in_blk])) ||
      any(membership$reason[in_blk] != "SINGLETON_WITHIN_BLOCK")) {
    .validate_result_abort(
      "family_partition$evidence_status",
      "Block singletons must correspond to reason SINGLETON_WITHIN_BLOCK."
    )
  }
  unplaced <- fp$evidence_status == "singleton_unplaced"
  allowed_reason <- c("NO_SELECTED_BLOCK", "SINGLE_INDIVIDUAL")
  if (any(!membership$reason[unplaced] %in% allowed_reason)) {
    .validate_result_abort(
      "family_partition$evidence_status",
      "Unplaced singletons must correspond to unselected or single-individual reasons."
    )
  }
  invisible(NULL)
}

.validate_fp_ids <- function(fp) {
  has_fam <- !is.na(fp$inferred_family_id)
  is_unres <- fp$evidence_status == "unresolved"
  if (any(has_fam == is_unres) || any(is.na(fp$family_sample_size) != is_unres)) {
    .validate_result_abort(
      "family_partition$inferred_family_id",
      "Only unresolved rows may have missing family assignment and sample size."
    )
  }
  has_block <- !is.na(fp$internal_block_id)
  expect_block <- fp$evidence_status %in% c("model_accepted_FS", "singleton_in_block")
  if (any(has_block != expect_block)) {
    .validate_result_abort(
      "family_partition$internal_block_id",
      "Internal block IDs are required exactly for block-assigned resolved units."
    )
  }
  ids_present <- fp$inferred_family_id[has_fam]
  if (any(!nzchar(ids_present)) || any(!nzchar(fp$internal_block_id[has_block]))) {
    .validate_result_abort("family_partition$inferred_family_id", "Identifiers must be nonblank.")
  }

  fam_groups <- split(seq_len(nrow(fp))[has_fam], ids_present)
  for (rows in fam_groups) {
    .validate_fp_group_rows(rows, fp)
  }

  invisible(NULL)
}

.validate_recon_membership <- function(mem) {
  .validate_result_frame(mem, "membership", c(
    "individual_id", "fs_group_id", "fs_status", "reason",
    "hs_group_id", "hs_status"
  ))
  ids <- as.character(mem$individual_id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    .validate_result_abort(
      "membership$individual_id",
      "Individual IDs must be unique, non-missing and nonblank."
    )
  }
  fs <- .validate_recon_level(mem, "fs", "FS", "full-sib")
  hs <- .validate_recon_level(mem, "hs", "HS", "shared-parent")
  list(
    ids = ids,
    fs_status = fs$status, fs_group_id = fs$group_id,
    hs_status = hs$status, hs_group_id = hs$group_id
  )
}

.validate_recon_level <- function(mem, level, asserted, label) {
  status <- as.character(mem[[paste0(level, "_status")]])
  if (anyNA(status) || any(!status %in% c(asserted, "NOT_ASSERTED", "UNRESOLVED"))) {
    .validate_result_abort(
      paste0("membership$", level, "_status"),
      paste0(
        label, " status must be `", asserted,
        "`, `NOT_ASSERTED` or `UNRESOLVED`."
      )
    )
  }
  group <- as.character(mem[[paste0(level, "_group_id")]])
  if (anyNA(group)) {
    .validate_result_abort(
      paste0("membership$", level, "_group_id"),
      "Group IDs must not be missing; use an empty string when absent."
    )
  }
  if (any(status == asserted & !nzchar(group)) ||
      any(status != asserted & nzchar(group))) {
    .validate_result_abort(
      paste0("membership$", level, "_group_id"),
      paste0(
        "A ", label, " group ID must be present exactly for `",
        asserted, "` rows."
      )
    )
  }
  list(status = status, group_id = group)
}

.validate_recon_pairs <- function(pairs, mem, params) {
  .validate_result_frame(pairs, "pairs", c("id1", "id2", "relation_status"))
  ids <- mem$ids
  id1 <- as.character(pairs$id1)
  id2 <- as.character(pairs$id2)
  rel <- as.character(pairs$relation_status)
  if (anyNA(id1) || anyNA(id2) || any(id1 == id2) ||
      any(!id1 %in% ids) || any(!id2 %in% ids)) {
    .validate_result_abort(
      "pairs",
      "Pair IDs must be distinct members of the membership table."
    )
  }
  if (anyNA(rel) || any(!rel %in% c("FS", "HS", "NOT_ASSERTED", "UNRESOLVED"))) {
    .validate_result_abort(
      "pairs$relation_status",
      "Pair status must be `FS`, `HS`, `NOT_ASSERTED` or `UNRESOLVED`."
    )
  }
  canonical <- as.character(params$canonical_sample_order)
  if (length(canonical) != length(ids) || any(!ids %in% canonical)) {
    .validate_result_abort(
      "params$canonical_sample_order",
      "Expected the canonical order of every membership individual."
    )
  }
  r1 <- match(id1, canonical)
  r2 <- match(id2, canonical)
  if (any(r1 >= r2)) {
    .validate_result_abort(
      "pairs",
      "Each unordered pair must appear once with `id1` before `id2` in the canonical order."
    )
  }
  key <- paste(pmin(r1, r2), pmax(r1, r2), sep = "-")
  if (anyDuplicated(key)) {
    .validate_result_abort(
      "pairs",
      "Each unordered pair must appear exactly once."
    )
  }
  pos1 <- match(id1, ids)
  pos2 <- match(id2, ids)
  fs1 <- mem$fs_status[pos1]
  fs2 <- mem$fs_status[pos2]
  fsg1 <- mem$fs_group_id[pos1]
  fsg2 <- mem$fs_group_id[pos2]
  hs1 <- mem$hs_status[pos1]
  hs2 <- mem$hs_status[pos2]
  hsg1 <- mem$hs_group_id[pos1]
  hsg2 <- mem$hs_group_id[pos2]
  same_fs <- fs1 == "FS" & fs2 == "FS" &
    nzchar(fsg1) & fsg1 == fsg2
  same_hs <- hs1 == "HS" & hs2 == "HS" &
    nzchar(hsg1) & hsg1 == hsg2
  resolved <- fs1 != "UNRESOLVED" & fs2 != "UNRESOLVED"
  expected <- ifelse(
    same_fs, "FS",
    ifelse(resolved & same_hs & !same_fs, "HS",
           ifelse(resolved, "NOT_ASSERTED", "UNRESOLVED"))
  )
  mismatch <- which(rel != expected)
  if (length(mismatch)) {
    i <- mismatch[[1L]]
    .validate_result_abort(
      "pairs$relation_status",
      paste0(
        "Pair ", id1[[i]], "-", id2[[i]], " has status `", rel[[i]],
        "` but membership implies `", expected[[i]], "`."
      )
    )
  }
  invisible(NULL)
}

.validate_group_table <- function(groups, component, id_column, member_ids, status, level) {
  if (!is.data.frame(groups) || !all(c(id_column, "n_members") %in% names(groups))) {
    .validate_result_abort(
      component,
      paste("Expected a data frame with", id_column, "and n_members.")
    )
  }
  group_ids <- as.character(groups[[id_column]])
  if (anyNA(group_ids) || any(!nzchar(group_ids)) || anyDuplicated(group_ids)) {
    .validate_result_abort(
      paste0(component, "$", id_column),
      "Group IDs must be unique, non-missing and nonblank."
    )
  }
  expected_ids <- unique(member_ids[status == level])
  if (!setequal(expected_ids, group_ids)) {
    .validate_result_abort(
      component,
      "Group IDs must match the membership rows carrying that status."
    )
  }
  expected_n <- vapply(group_ids, function(g) sum(member_ids == g), integer(1))
  if (!identical(as.integer(groups$n_members), as.integer(expected_n))) {
    .validate_result_abort(
      paste0(component, "$n_members"),
      "Member counts must match the membership table."
    )
  }
  invisible(NULL)
}

.validate_discovery_result <- function(x) {
  required <- c(
    "discovery", "topk", "candidates", "background_loglik", "score_matrix",
    "predictive_loglik_matrix", "conflict_matrix",
    "conflict_effective_marker_count", "effective_marker_count", "params"
  )
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      "result",
      paste("Missing components:", paste(missing, collapse = ", "), ".")
    )
  }
  discovery <- .validate_discovery_table(x$discovery)
  ids <- as.character(discovery$individual_id)
  role <- .discovery_result_role(x$params)
  candidates <- .validate_discovery_candidates(x$candidates, ids, role)
  .validate_discovery_topk(x$topk, ids, candidates)
  .validate_discovery_catalog(discovery, candidates)
  .validate_discovery_params(x$params, discovery, candidates)
  .validate_discovery_matrices(x, ids, candidates)
  invisible(NULL)
}

# The searched candidate unit (design §4.6.8). Results written before
# single-parent discovery carry no `parent_role` and are pair searches.
.discovery_result_role <- function(params) {
  role <- if (is.list(params)) params$parent_role else NULL
  if (is.null(role)) {
    return("pair")
  }
  if (!is.character(role) || length(role) != 1L || is.na(role) ||
      !role %in% c("pair", "dam", "sire")) {
    .validate_result_abort(
      "params$parent_role",
      "Expected one of `pair`, `dam` or `sire`."
    )
  }
  role
}

.validate_discovery_table <- function(discovery) {
  required <- c(
    "individual_id", "candidate_id", "sire_id", "dam_id",
    "discovery_status", "clean_new_mating_candidate",
    "candidate_reference_class", "cross_vs_unknown_log_bf",
    "pair_gap_log_bf", "pair_gap_corrected_log_bf", "relation_gap_log_bf",
    "top_alternative_relationship", "conflict_rate",
    "effective_marker_count", "relationship_effective_marker_count",
    "n_candidate_support", "cohort_supported", "reject_reason",
    "search_status"
  )
  .validate_result_frame(discovery, "discovery", required)
  .validate_no_list_columns(discovery, "discovery")
  .validate_result_column_types(discovery, "discovery", c(
    individual_id = "character",
    candidate_id = "character",
    sire_id = "character",
    dam_id = "character",
    discovery_status = "character",
    clean_new_mating_candidate = "logical",
    candidate_reference_class = "character",
    cross_vs_unknown_log_bf = "numeric",
    pair_gap_log_bf = "numeric",
    pair_gap_corrected_log_bf = "numeric",
    relation_gap_log_bf = "numeric",
    top_alternative_relationship = "character",
    conflict_rate = "numeric",
    effective_marker_count = "integer",
    relationship_effective_marker_count = "integer",
    n_candidate_support = "integer",
    cohort_supported = "logical",
    reject_reason = "character",
    search_status = "character"
  ))
  ids <- as.character(discovery$individual_id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    .validate_result_abort(
      "discovery$individual_id",
      "Individual IDs must be unique, non-missing and nonblank."
    )
  }
  status <- as.character(discovery$discovery_status)
  if (anyNA(status) || any(!status %in% c("CANDIDATE", "UNCERTAIN"))) {
    .validate_result_abort(
      "discovery$discovery_status",
      "Status must be `CANDIDATE` or `UNCERTAIN`."
    )
  }
  clean <- as.logical(discovery$clean_new_mating_candidate)
  flagged <- .validate_discovery_conflict(discovery)
  if (anyNA(clean) || any(clean != (status == "CANDIDATE" & !flagged))) {
    .validate_result_abort(
      "discovery$clean_new_mating_candidate",
      "The clean flag must match CANDIDATE rows without a conflict review flag."
    )
  }
  reason <- as.character(discovery$reject_reason)
  if (any(status == "UNCERTAIN" & (is.na(reason) | !nzchar(reason)))) {
    .validate_result_abort(
      "discovery$reject_reason",
      "Every `UNCERTAIN` individual must carry at least one reason."
    )
  }
  search <- as.character(discovery$search_status)
  if (anyNA(search) || any(!nzchar(search))) {
    .validate_result_abort(
      "discovery$search_status",
      "Search status must be a non-missing, nonblank string."
    )
  }
  discovery
}

.validate_conflict_diagnostics <- function(frame, component, required = TRUE) {
  diagnostic_types <- c(
    conflict_expected = "numeric", conflict_tail_p = "numeric",
    conflict_flag = "logical", review_reason = "character"
  )
  if (!required && !any(names(diagnostic_types) %in% names(frame))) {
    return(rep(FALSE, nrow(frame)))
  }
  .validate_result_frame(frame, component, names(diagnostic_types))
  .validate_result_column_types(frame, component, diagnostic_types)
  flag <- frame$conflict_flag
  reason <- frame$review_reason
  flagged <- flag %in% TRUE
  invalid_reason <- !is.na(reason) & reason != "CONFLICT_EXCESS"
  invalid <- any(flagged != (reason %in% "CONFLICT_EXCESS")) ||
    any(invalid_reason) ||
    any(frame$conflict_expected < 0, na.rm = TRUE) ||
    any(frame$conflict_tail_p < 0 | frame$conflict_tail_p > 1, na.rm = TRUE) ||
    !identical(is.na(frame$conflict_tail_p), is.na(frame$conflict_expected)) ||
    any(is.na(flag) & !is.na(frame$conflict_tail_p))
  if (invalid) {
    .validate_result_abort(
      component,
      "Conflict diagnostics must have matching flags, reasons and valid values."
    )
  }
  flagged
}

.validate_discovery_conflict <- function(discovery) {
  .validate_conflict_diagnostics(discovery, "discovery", required = FALSE)
}

.validate_discovery_candidates <- function(candidates, ids, role = "pair") {
  required <- c(
    "candidate_id", "sire_id", "dam_id", "candidate_reference_class",
    "n_candidate_support", "cohort_supported", "supporting_individual_ids"
  )
  .validate_result_frame(candidates, "candidates", required)
  .discovery_candidate_cols(candidates, role)
  .discovery_candidate_support(candidates, ids)
  candidates
}

.discovery_candidate_cols <- function(candidates, role = "pair") {
  list_columns <- names(candidates)[vapply(candidates, is.list, logical(1))]
  if (!identical(list_columns, "supporting_individual_ids")) {
    .validate_result_abort(
      "candidates",
      "Only `supporting_individual_ids` may be a list column."
    )
  }
  .validate_result_column_types(candidates, "candidates", c(
    candidate_id = "character",
    sire_id = "character",
    dam_id = "character",
    candidate_reference_class = "character",
    n_candidate_support = "integer",
    cohort_supported = "logical"
  ))
  candidate_ids <- as.character(candidates$candidate_id)
  if (anyNA(candidate_ids) || any(!nzchar(candidate_ids)) ||
      anyDuplicated(candidate_ids)) {
    .validate_result_abort(
      "candidates$candidate_id",
      "Candidate IDs must be unique, non-missing and nonblank."
    )
  }
  .validate_discovery_parent_ids(candidates, role)
  support <- as.integer(candidates$n_candidate_support)
  if (anyNA(support) || any(support < 0L)) {
    .validate_result_abort(
      "candidates$n_candidate_support",
      "Support counts must be non-missing, non-negative integers."
    )
  }
  cohort <- as.logical(candidates$cohort_supported)
  if (anyNA(cohort)) {
    .validate_result_abort(
      "candidates$cohort_supported",
      "Cohort support flags must not be missing."
    )
  }
  invisible(NULL)
}

.validate_discovery_parent_ids <- function(candidates, role) {
  sire <- as.character(candidates$sire_id)
  dam <- as.character(candidates$dam_id)
  if (identical(role, "pair")) {
    if (anyNA(sire) || any(!nzchar(sire)) || anyNA(dam) || any(!nzchar(dam))) {
      .validate_result_abort(
        "candidates",
        "Candidate sire and dam IDs must be non-missing and nonblank."
      )
    }
  } else {
    # A single-parent candidate names the searched parent only.
    searched <- if (identical(role, "sire")) sire else dam
    other <- if (identical(role, "sire")) dam else sire
    if (anyNA(searched) || any(!nzchar(searched)) || !all(is.na(other))) {
      .validate_result_abort(
        "candidates",
        sprintf(
          "A `%s` candidate must name a non-missing, nonblank %s ID and no %s ID.",
          role, role, if (identical(role, "sire")) "dam" else "sire"
        )
      )
    }
  }
  invisible(NULL)
}

.discovery_candidate_support <- function(candidates, ids) {
  support <- as.integer(candidates$n_candidate_support)
  supporting <- candidates$supporting_individual_ids
  if (!is.list(supporting) || length(supporting) != nrow(candidates)) {
    .validate_result_abort(
      "candidates$supporting_individual_ids",
      "Expected one supporting-ID list per candidate pair."
    )
  }
  if (!identical(as.integer(support), as.integer(lengths(supporting)))) {
    .validate_result_abort(
      "candidates$supporting_individual_ids",
      "Supporting-ID counts must match `n_candidate_support`."
    )
  }
  for (i in seq_along(supporting)) {
    values <- as.character(supporting[[i]])
    if (anyNA(values) || any(!nzchar(values)) ||
        any(!values %in% ids) || anyDuplicated(values)) {
      .validate_result_abort(
        "candidates$supporting_individual_ids",
        "Supporting IDs must be unique, non-missing test individuals."
      )
    }
  }
  invisible(NULL)
}

.validate_discovery_topk <- function(topk, ids, candidates) {
  topk_names <- if (is.null(names(topk)) && !length(topk)) {
    character(0)
  } else {
    names(topk)
  }
  if (!is.list(topk) || !identical(topk_names, ids)) {
    .validate_result_abort(
      "topk",
      "Expected a named list with one table per discovery individual, in order."
    )
  }
  candidate_ids <- as.character(candidates$candidate_id)
  for (i in seq_along(topk)) {
    .validate_discovery_topk_table(
      topk[[i]], ids[[i]], candidate_ids, candidates
    )
  }
  invisible(NULL)
}

.validate_discovery_topk_table <- function(tab, id, candidate_ids, candidates) {
  component <- paste0("topk$", id)
  required <- c(
    "rank", "candidate_id", "sire_id", "dam_id", "log_bf", "conflict_rate",
    "effective_marker_count", "relation_gap_log_bf",
    "relationship_effective_marker_count", "top_alternative_relationship"
  )
  .validate_result_frame(tab, component, required)
  .validate_no_list_columns(tab, component)
  .validate_result_column_types(tab, component, c(
    rank = "integer",
    candidate_id = "character",
    sire_id = "character",
    dam_id = "character",
    log_bf = "numeric",
    conflict_rate = "numeric",
    effective_marker_count = "integer",
    relation_gap_log_bf = "numeric",
    relationship_effective_marker_count = "integer",
    top_alternative_relationship = "character"
  ))
  if (!nrow(tab)) {
    return(invisible(NULL))
  }
  candidate <- as.character(tab$candidate_id)
  if (anyNA(candidate) || any(!nzchar(candidate)) ||
      any(!candidate %in% candidate_ids) || anyDuplicated(candidate)) {
    .validate_result_abort(
      paste0(component, "$candidate_id"),
      "Top-k candidate IDs must be unique and belong to the examined candidate catalog."
    )
  }
  rank <- tab$rank
  if (anyNA(rank) || anyDuplicated(rank) ||
      !identical(as.integer(rank), seq_len(nrow(tab)))) {
    .validate_result_abort(
      paste0(component, "$rank"),
      "Candidate ranks must be unique, non-missing and run from 1 to the table size."
    )
  }
  index <- match(candidate, candidate_ids)
  if (!identical(as.character(tab$sire_id), as.character(candidates$sire_id[index])) ||
      !identical(as.character(tab$dam_id), as.character(candidates$dam_id[index]))) {
    .validate_result_abort(
      paste0(component, "$sire_id"),
      "Top-k sire and dam IDs must match the candidate catalog."
    )
  }
  invisible(NULL)
}

.validate_discovery_catalog <- function(discovery, candidates) {
  candidate_ids <- as.character(candidates$candidate_id)
  present <- !is.na(discovery$candidate_id)
  index <- match(as.character(discovery$candidate_id), candidate_ids)
  if (any(present & is.na(index))) {
    .validate_result_abort(
      "discovery$candidate_id",
      "A recorded candidate ID must belong to the examined candidate catalog."
    )
  }
  status <- as.character(discovery$discovery_status)
  if (any(status == "CANDIDATE" & !present)) {
    .validate_result_abort(
      "discovery$candidate_id",
      "Every `CANDIDATE` row must name its candidate pair."
    )
  }
  if (any(present)) {
    selected <- index[present]
    if (!identical(
      as.character(discovery$sire_id[present]),
      as.character(candidates$sire_id[selected])
    ) || !identical(
      as.character(discovery$dam_id[present]),
      as.character(candidates$dam_id[selected])
    )) {
      .validate_result_abort(
        "discovery",
        "Sire and dam IDs must match the recorded candidate pair."
      )
    }
  }
  expected <- unname(vapply(candidate_ids, function(id) {
    sum(
      discovery$clean_new_mating_candidate & !is.na(discovery$candidate_id) &
        discovery$candidate_id == id
    )
  }, integer(1)))
  if (!identical(as.integer(candidates$n_candidate_support), expected)) {
    .validate_result_abort(
      "candidates$n_candidate_support",
      "Support counts must match the clean discovery rows."
    )
  }
  expected_ids <- lapply(candidate_ids, function(id) {
    as.character(
      discovery$individual_id[
        discovery$clean_new_mating_candidate & !is.na(discovery$candidate_id) &
          discovery$candidate_id == id
      ]
    )
  })
  actual_ids <- lapply(candidates$supporting_individual_ids, as.character)
  if (!identical(actual_ids, expected_ids)) {
    .validate_result_abort(
      "candidates$supporting_individual_ids",
      "Supporting IDs must match the clean discovery rows."
    )
  }
  invisible(NULL)
}

.validate_discovery_params <- function(params, discovery, candidates) {
  .validate_params_list(params)
  required <- c(
    "model", "task", "search_status", "x_scope", "x_layout",
    "n_examined", "n_pool_sire", "n_pool_dam", "n_test", "n_markers",
    "top_k", "tau_known_bf", "tau_gap_bf", "tau_relation_bf",
    "max_conflict", "min_effective_markers", "error_rate", "population_af",
    "background_metadata", "cross_multiplicity_correction",
    "multiplicity_penalty_log_bf", "min_cohort_support",
    "store_full_matrices", "backend", "backend_used", "n_cores",
    "n_cores_requested"
  )
  .validate_params_required(params, required)
  .discovery_param_strings(params)
  .discovery_param_counts(params)
  .discovery_param_values(params)
  .discovery_param_consistency(params, discovery, candidates)
  invisible(NULL)
}

.discovery_param_strings <- function(params) {
  for (field in c(
    "model", "task", "search_status", "x_scope", "x_layout",
    "cross_multiplicity_correction", "backend", "backend_used"
  )) {
    value <- params[[field]]
    if (!is.character(value) || length(value) != 1L ||
        is.na(value) || !nzchar(value)) {
      .validate_result_abort(
        paste0("params$", field),
        "Expected one non-missing, nonblank string."
      )
    }
  }
  invisible(NULL)
}

.discovery_param_counts <- function(params) {
  for (field in c(
    "n_examined", "n_pool_sire", "n_pool_dam", "n_test", "n_markers",
    "min_effective_markers", "min_cohort_support", "n_cores",
    "n_cores_requested", "top_k"
  )) {
    value <- params[[field]]
    minimum <- if (field %in% c(
      "n_markers", "n_cores", "n_cores_requested", "top_k"
    )) {
      1
    } else {
      0
    }
    if (!is.numeric(value) || length(value) != 1L ||
        is.na(value) || !is.finite(value) || value < minimum) {
      .validate_result_abort(
        paste0("params$", field),
        "Expected one finite count in the documented range."
      )
    }
  }
  invisible(NULL)
}

.discovery_param_values <- function(params) {
  .discovery_param_thresholds(params)
  .discovery_param_conflict(params)
  .discovery_param_vectors(params)
  if (!is.logical(params$store_full_matrices) ||
      length(params$store_full_matrices) != 1L ||
      is.na(params$store_full_matrices)) {
    .validate_result_abort(
      "params$store_full_matrices",
      "Expected one non-missing logical flag."
    )
  }
  .validate_discovery_metadata(params$background_metadata, params$n_markers)
  invisible(NULL)
}

.discovery_param_thresholds <- function(params) {
  for (field in c(
    "tau_known_bf", "tau_gap_bf", "tau_relation_bf",
    "multiplicity_penalty_log_bf"
  )) {
    value <- params[[field]]
    if (!is.numeric(value) || length(value) != 1L || is.na(value)) {
      .validate_result_abort(
        paste0("params$", field),
        "Expected one non-missing numeric threshold."
      )
    }
  }
  invisible(NULL)
}

.discovery_param_conflict <- function(params) {
  max_conflict <- params$max_conflict
  calibration <- params$conflict_calibration
  if (is.null(max_conflict) && isTRUE(params$conflict_action %in% c("flag", "reject", "off")) &&
      isTRUE(calibration$method %in% c("marker_error_tail", "off"))) {
    return(invisible(NULL))
  }
  if (is.null(max_conflict) && isTRUE(params$parent_role %in% c("sire", "dam")) &&
      is.list(calibration) && identical(calibration$method, "duo_marker_error_tail")) {
    tail <- calibration$tail_probability
    if (!checkmate::test_number(tail, finite = TRUE) || !isTRUE(tail > 0 & tail < 1)) {
      .validate_result_abort("params$conflict_calibration", "Expected a tail probability in (0, 1).")
    }
    return(invisible(NULL))
  }
  if (!checkmate::test_number(max_conflict, lower = 0, upper = 1)) {
    .validate_result_abort(
      "params$max_conflict",
      "Expected one numeric conflict limit in [0, 1]."
    )
  }
  invisible(NULL)
}

.discovery_param_vectors <- function(params) {
  for (field in c("error_rate", "population_af")) {
    value <- params[[field]]
    if (!is.numeric(value) || length(value) != params$n_markers ||
        anyNA(value) || any(value < 0 | value > 1)) {
      .validate_result_abort(
        paste0("params$", field),
        "Expected one numeric value per marker in [0, 1]."
      )
    }
  }
  invisible(NULL)
}

.validate_discovery_metadata <- function(metadata, n_markers) {
  if (!is.list(metadata) ||
      !is.character(metadata$frequency_source) ||
      length(metadata$frequency_source) != 1L ||
      is.na(metadata$frequency_source) ||
      !nzchar(metadata$frequency_source)) {
    .validate_result_abort(
      "params$background_metadata",
      "Expected a frequency source string."
    )
  }
  if (!is.null(metadata$marker_ids) &&
      length(metadata$marker_ids) != n_markers) {
    .validate_result_abort(
      "params$background_metadata$marker_ids",
      "Expected one marker ID per scored marker."
    )
  }
  invisible(NULL)
}

.discovery_param_consistency <- function(params, discovery, candidates) {
  if (!identical(as.integer(params$n_test), nrow(discovery)) ||
      !identical(as.integer(params$n_examined), nrow(candidates))) {
    .validate_result_abort(
      "params",
      "`n_test` and `n_examined` must match the discovery and candidate tables."
    )
  }
  if (!identical(as.integer(params$n_markers), length(params$population_af))) {
    .validate_result_abort(
      "params$population_af",
      "Expected one allele frequency per marker."
    )
  }
  if (length(unique(discovery$search_status)) > 1L ||
      (nrow(discovery) &&
        !identical(as.character(discovery$search_status[[1L]]), params$search_status))) {
    .validate_result_abort(
      "discovery$search_status",
      "Row search status must match `params$search_status`."
    )
  }
  expected_support <- as.integer(candidates$n_candidate_support) >=
    as.integer(params$min_cohort_support)
  if (!identical(as.logical(candidates$cohort_supported), expected_support)) {
    .validate_result_abort(
      "candidates$cohort_supported",
      "Cohort support must match `n_candidate_support >= min_cohort_support`."
    )
  }
  invisible(NULL)
}

.validate_discovery_matrices <- function(x, ids, candidates) {
  background <- x$background_loglik
  if (!is.numeric(background) || length(background) != length(ids)) {
    .validate_result_abort(
      "background_loglik",
      "Expected one numeric background log likelihood per test individual."
    )
  }
  if (length(background) &&
      (is.null(names(background)) || !identical(names(background), ids))) {
    .validate_result_abort(
      "background_loglik",
      "Names must be the discovery individual IDs in the same order."
    )
  }
  components <- c(
    "score_matrix", "predictive_loglik_matrix", "conflict_matrix",
    "conflict_effective_marker_count", "effective_marker_count"
  )
  if (!isTRUE(x$params$store_full_matrices)) {
    non_null <- components[!vapply(x[components], is.null, logical(1))]
    if (length(non_null)) {
      .validate_result_abort(
        "result",
        "Full scoring matrices must be NULL when `store_full_matrices = FALSE`."
      )
    }
    return(invisible(NULL))
  }
  .validate_result_matrix(x$score_matrix, "score_matrix", ids)
  family_ids <- colnames(x$score_matrix)
  if (is.null(family_ids) && ncol(x$score_matrix) == 0L) {
    family_ids <- character(0)
  }
  if (!identical(family_ids, as.character(candidates$candidate_id))) {
    .validate_result_abort(
      "score_matrix",
      "Column names must be the examined candidate IDs in table order."
    )
  }
  for (component in components[-1L]) {
    .validate_result_matrix(
      x[[component]], component, ids, family_ids
    )
  }
  invisible(NULL)
}
