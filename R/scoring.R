# ============================================================================
# scoring.R — Core scoring engine for sibswift
# ============================================================================

#' Compute Mendelian conflict rate
#'
#' For each test individual and each candidate family, calculate the
#' proportion of loci where the individual's genotype is incompatible
#' with the expected offspring genotypes given the parental cross.
#'
#' @param genotype Numeric matrix (individuals x SNPs), dosage 0/1/2/NA.
#' @param parents An \code{sibswift_parents} object (from \code{read_parents()} or
#'   a named list of families with \code{sire_geno} and \code{dam_geno}).
#' @param test_ids Character vector of individual IDs to test. If NULL,
#'   all non-parent individuals in genotype are used. Supplied IDs must be
#'   non-missing and unique.
#' @param backend Computation backend. `"cpp"` (the default) requires the
#'   compiled kernel and stops with a toolchain-oriented error when the required
#'   symbol is not loaded, the package was compiled with relaxed floating-point
#'   settings (for example `-ffast-math`), or the native build is otherwise
#'   unavailable. `"R"` selects the pure-R numerical reference.
#' @return A numeric matrix of dimension (n_test x n_families) with
#'   Mendelian conflict rates in \code{[0, 1]}. Attribute
#'   `effective_marker_count` records the number of comparable trio markers.
#' @family scoring
#' @examples
#' sim <- simulate_sibship_data(n_families = 3, n_snps = 100)
#' tmp <- tempfile(fileext = ".csv")
#' write.csv(sim$parents, tmp, row.names = FALSE)
#' parents <- read_parents(tmp, genotype_matrix = sim$genotype)
#' cm <- mendelian_conflict(sim$genotype, parents)
#' unlink(tmp)
#' @export
mendelian_conflict <- function(genotype, parents, test_ids = NULL,
                               backend = c("cpp", "R")) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "Mendelian-conflict")
  .validate_genotype_matrix(genotype)
  .conflict_prepared(genotype, parents, test_ids, backend)
}

# Internal continuation of `mendelian_conflict()` after the genotype value
# scan. The public entry always validates; the block loop may use this function
# (through `.cross_conflict()`) because `.run_cross_blocks()` scans its matrix
# once before any block runs, and every matrix a block scores is that object or
# a row subset of it.
# The other caller that used to re-scan the whole cohort,
# `.pair_conflict_rate()`, now calls the public entry on the three rows it
# reads instead, so its subset is still validated by the public path.
# The parent object is still validated here, by `.align_parents_to_markers()`;
# the standalone `.validate_parents_object()` call that used to precede the
# alignment checked the same fields twice.
.conflict_prepared <- function(
    genotype, parents, test_ids = NULL,
    backend = c("cpp", "R")) {
  checkmate::assert_character(
    test_ids,
    any.missing = FALSE,
    unique = TRUE,
    null.ok = TRUE
  )
  backend <- match.arg(backend)
  .native_fp_admit(backend, "Mendelian-conflict")

  parents <- .align_parents_to_markers(parents, colnames(genotype))

  if (is.null(test_ids)) {
    parent_ids <- unique(unlist(lapply(parents, function(x) {
      c(x$sire_id, x$dam_id)
    })))
    test_ids <- setdiff(rownames(genotype), parent_ids)
  }
  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0L) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }

  test_geno <- genotype[test_ids, , drop = FALSE]
  n_test <- nrow(test_geno)
  n_fam <- length(parents)
  .native_kernel_available("mendelian_conflict_cpp", backend, "Mendelian-conflict")
  if (backend == "cpp") {
    observed <- .mendelian_conflict_cpp(
      test_geno,
      .parent_matrix(parents, "sire_geno", genotype),
      .parent_matrix(parents, "dam_geno", genotype)
    )
    dimnames(observed$rate) <- list(test_ids, names(parents))
    dimnames(observed$effective) <- dimnames(observed$rate)
    attr(observed$rate, "effective_marker_count") <- observed$effective
    return(observed$rate)
  }

  # Pre-compute allowed offspring genotypes for each family and locus
  # For dosage coding: sire_alleles x dam_alleles -> possible offspring dosages
  conflict_mat <- matrix(NA_real_, nrow = n_test, ncol = n_fam)
  rownames(conflict_mat) <- test_ids
  colnames(conflict_mat) <- names(parents)
  effective_marker_count <- matrix(
    0L,
    nrow = n_test,
    ncol = n_fam,
    dimnames = dimnames(conflict_mat)
  )

  for (fi in seq_along(parents)) {
    fam <- parents[[fi]]
    sg <- fam$sire_geno # length M
    dg <- fam$dam_geno # length M

    # Compute allowed genotype set per locus
    # Sire dosage s -> alleles (0: {0,0}, 1: {0,1}, 2: {1,1})
    # Dam dosage d  -> alleles (0: {0,0}, 1: {0,1}, 2: {1,1})
    # Possible offspring dosage = sire_allele + dam_allele
    allowed <- .compute_allowed_genotypes(sg, dg)

    for (ii in seq_len(n_test)) {
      ig <- test_geno[ii, ]
      # Valid loci: both individual and parents are non-missing
      valid <- !is.na(ig) & !is.na(sg) & !is.na(dg)
      n_valid <- sum(valid)
      effective_marker_count[ii, fi] <- n_valid
      if (n_valid == 0) {
        conflict_mat[ii, fi] <- NA_real_
        next
      }
      # Count conflicts
      n_conflict <- sum(!.is_compatible(ig[valid], allowed[valid, , drop = FALSE]))
      conflict_mat[ii, fi] <- n_conflict / n_valid
    }
  }
  attr(conflict_mat, "effective_marker_count") <- effective_marker_count
  conflict_mat
}

# Mendelian conflicts for one block of X candidates. A complete pair uses the
# trio check of `.conflict_prepared()`. A single-parent candidate (one missing
# parent ID) has no comparable trio marker, so it uses the parent-offspring
# duo check of `.duo_conflict()`. Both keep the `effective_marker_count`
# attribute contract, and a block of complete pairs is returned unchanged.
.cross_conflict <- function(genotype, parents, test_ids, backend) {
  complete <- vapply(parents, function(parent) {
    .has_id(parent$sire_id) && .has_id(parent$dam_id)
  }, logical(1))
  if (all(complete)) {
    return(.conflict_prepared(
      genotype = genotype,
      parents = parents,
      test_ids = test_ids,
      backend = backend
    ))
  }
  rate <- matrix(
    NA_real_, length(test_ids), length(parents),
    dimnames = list(test_ids, names(parents))
  )
  effective <- matrix(0L, length(test_ids), length(parents), dimnames = dimnames(rate))
  if (any(complete)) {
    trio <- .conflict_prepared(
      genotype = genotype,
      parents = structure(parents[complete], class = class(parents)),
      test_ids = test_ids,
      backend = backend
    )
    rate[, complete] <- trio
    effective[, complete] <- attr(trio, "effective_marker_count")
  }
  duo <- .duo_conflict(
    genotype,
    structure(parents[!complete], class = class(parents)),
    test_ids
  )
  rate[, !complete] <- duo$rate
  effective[, !complete] <- duo$effective
  attr(rate, "effective_marker_count") <- effective
  rate
}

# Parent-offspring duo conflicts. A marker is comparable when the candidate
# parent and the test individual are both observed, and it conflicts when they
# are opposite homozygotes (0 and 2), the only Mendelian inconsistency of a
# duo. The counts are exact integer sums, so the R and C++ backends share this
# path. Markers are processed in chunks that keep each indicator matrix near
# one million cells.
.duo_conflict <- function(genotype, parents, test_ids) {
  parents <- .align_parents_to_markers(parents, colnames(genotype))
  n_marker <- ncol(genotype)
  parent_geno <- matrix(
    vapply(parents, function(parent) {
      geno <- if (.has_id(parent$sire_id)) parent$sire_geno else parent$dam_geno
      as.numeric(geno)
    }, numeric(n_marker)),
    nrow = n_marker
  )
  test_geno <- genotype[test_ids, , drop = FALSE]
  conflict <- matrix(0, length(test_ids), length(parents))
  effective <- conflict
  chunk <- max(1L, as.integer(2^20 / max(1L, length(test_ids), length(parents))))
  for (first in seq.int(1L, n_marker, by = chunk)) {
    columns <- first:min(n_marker, first + chunk - 1L)
    test <- test_geno[, columns, drop = FALSE]
    parent <- parent_geno[columns, , drop = FALSE]
    test_observed <- !is.na(test)
    parent_observed <- !is.na(parent)
    effective <- effective + test_observed %*% parent_observed
    conflict <- conflict +
      (test_observed & test == 0) %*% (parent_observed & parent == 2) +
      (test_observed & test == 2) %*% (parent_observed & parent == 0)
  }
  rate <- conflict / effective
  rate[effective == 0] <- NA_real_
  list(
    rate = rate,
    effective = matrix(as.integer(effective), nrow(effective), ncol(effective))
  )
}

# Under true parentage an opposite homozygote requires at least one call
# error. Use the binomial tail for equal bounds and a conservative Chernoff
# bound for independent markers with different error rates.
.duo_conflict_tail <- function(count, error_bound) {
  if (count == 0L || !length(error_bound)) {
    return(1)
  }
  if (all(error_bound == error_bound[[1L]])) {
    return(stats::pbinom(count - 1, length(error_bound), error_bound[[1L]], lower.tail = FALSE))
  }
  expected <- sum(error_bound)
  if (count <= expected) {
    return(1)
  }
  exp(count - expected - count * log(count / expected))
}

.empty_conflict_diagnostics <- function(n) {
  data.frame(
    conflict_expected = rep(NA_real_, n),
    conflict_tail_p = rep(NA_real_, n),
    conflict_flag = rep(NA, n),
    review_reason = rep(NA_character_, n),
    stringsAsFactors = FALSE
  )
}

.conflict_over_limit <- function(conflict, effective, min_effective_markers,
                                 max_conflict) {
  if (is.null(max_conflict)) {
    return(rep(FALSE, length(conflict)))
  }
  over <- effective >= min_effective_markers & is.finite(conflict) &
    conflict > max_conflict
  over[is.na(over)] <- FALSE
  over
}

.trio_conflict_cache <- new.env(parent = emptyenv())

.trio_conflict_coefficients <- function(population_af) {
  key <- .contract_hash(population_af)
  if (identical(.trio_conflict_cache$key, key)) {
    return(.trio_conflict_cache$coefficients)
  }
  transmission <- as.vector(.transmission_array())
  calls <- as.matrix(expand.grid(sire = 0:2, dam = 0:2, child = 0:2))
  compatible <- calls[transmission > 0, , drop = FALSE]
  impossible <- calls[transmission == 0, , drop = FALSE]
  counts <- t(vapply(seq_len(nrow(compatible)), function(i) {
    distance <- rowSums(sweep(impossible, 2L, compatible[i, ], "!="))
    tabulate(distance + 1L, nbins = 4L)[-1L]
  }, integer(3L)))
  prior <- .hwe_probs_matrix(population_af)
  joint <- prior[, compatible[, 1L] + 1L, drop = FALSE] *
    prior[, compatible[, 2L] + 1L, drop = FALSE]
  coefficients <- sweep(joint, 2L, transmission[transmission > 0], "*") %*% counts
  .trio_conflict_cache$key <- key
  .trio_conflict_cache$coefficients <- coefficients
  coefficients
}

.trio_conflict_probability <- function(population_af, error_rate) {
  if (length(error_rate) == 1L) {
    error_rate <- rep(error_rate, length(population_af))
  }
  checkmate::assert_numeric(
    error_rate,
    len = length(population_af),
    lower = 0,
    upper = 1,
    finite = TRUE,
    any.missing = FALSE
  )
  coefficients <- .trio_conflict_coefficients(population_af)
  terms <- .genotype_emission_terms(error_rate) # nolint: object_usage_linter. # Defined in predictive_likelihood.R.
  correct <- terms$correct
  miscoded <- terms$miscoded
  rowSums(coefficients * cbind(
    correct^2 * miscoded,
    correct * miscoded^2,
    miscoded^3
  ))
}

.conflict_row <- function(index, genotype, test_ids, parent_ids, dam_ids, trio,
                          probability, duo_bound, transmission,
                          min_effective_markers, observed, effective, fixed) {
  child <- genotype[test_ids[[index]], ]
  parent <- genotype[parent_ids[[index]], ]
  dam <- if (trio[[index]]) genotype[dam_ids[[index]], ] else parent
  comparable <- which(!is.na(child) & !is.na(parent) & !is.na(dam))
  available <- if (!is.null(effective) && !is.na(effective[[index]])) {
    effective[[index]]
  } else {
    length(comparable)
  }
  out <- list(
    comparable = comparable,
    effective = as.integer(available),
    observed = NA_real_,
    expected = NA_real_,
    tail = NA_real_
  )
  if (!available || available < min_effective_markers) {
    return(out)
  }
  if (!is.null(observed) && !is.na(observed[[index]])) {
    out$observed <- observed[[index]]
  } else if (trio[[index]]) {
    out$observed <- sum(transmission[cbind(
      parent[comparable], dam[comparable], child[comparable]
    ) + 1L] == 0)
  } else {
    out$observed <- sum(abs(parent[comparable] - child[comparable]) == 2)
  }
  if (fixed) {
    return(out)
  }
  if (trio[[index]]) {
    out$expected <- sum(probability[comparable])
  } else {
    out$expected <- sum(duo_bound[comparable])
    out$tail <- .duo_conflict_tail(out$observed, duo_bound[comparable])
  }
  out
}

.conflict_fit <- function(genotype, test_ids, sire_ids, dam_ids,
                          population_af, error_rate, min_effective_markers,
                          eligible, max_conflict = NULL, observed = NULL,
                          effective = NULL) {
  n <- length(test_ids)
  n_marker <- ncol(genotype)
  if (length(error_rate) == 1L) {
    error_rate <- rep(error_rate, n_marker)
  }
  checkmate::assert_numeric(
    error_rate,
    len = n_marker,
    lower = 0,
    upper = 1,
    finite = TRUE,
    any.missing = FALSE
  )
  checkmate::assert_number(
    max_conflict,
    lower = 0,
    upper = 1,
    null.ok = TRUE
  )
  checkmate::assert_numeric(observed, len = n, null.ok = TRUE)
  checkmate::assert_numeric(effective, len = n, null.ok = TRUE)
  estimate <- error_rate
  error_scale <- 1
  observed_count <- expected <- tail <- rep(NA_real_, n)
  effective_count <- rep(NA_integer_, n)
  comparable_markers <- vector("list", n)
  parent_typed <- function(ids) {
    vapply(seq_along(ids), function(i) {
      !is.na(ids[[i]]) && ids[[i]] %in% rownames(genotype) &&
        any(!is.na(genotype[ids[[i]], ]))
    }, logical(1))
  }
  sire_typed <- parent_typed(sire_ids)
  dam_typed <- parent_typed(dam_ids)
  trio <- sire_typed & dam_typed
  parent_ids <- ifelse(sire_typed, sire_ids, dam_ids)
  typed <- sire_typed | dam_typed
  fixed <- !is.null(max_conflict)
  probability <- if (!fixed && any(trio)) {
    .trio_conflict_probability(population_af, error_rate)
  }
  transmission <- .transmission_array()
  duo_bound <- error_rate * (2 - error_rate)
  for (i in which(typed)) {
    row <- .conflict_row(
      i, genotype, test_ids, parent_ids, dam_ids, trio, probability, duo_bound,
      transmission, min_effective_markers, observed, effective, fixed
    )
    comparable_markers[[i]] <- row$comparable
    effective_count[[i]] <- row$effective
    observed_count[[i]] <- row$observed
    expected[[i]] <- row$expected
    tail[[i]] <- row$tail
  }

  training <- integer(0)
  if (fixed) {
    rate <- observed_count / effective_count
    flag <- .conflict_over_limit(
      rate,
      effective_count,
      min_effective_markers,
      max_conflict
    )
    flag[is.na(rate)] <- NA
  } else {
    training <- which(trio & eligible & is.finite(expected) & expected > 0)
    if (length(training) >= 20L) {
      error_scale <- max(1, stats::median(observed_count[training] / expected[training]))
    }
    if (error_scale > 1) {
      estimate <- pmin(1 - .Machine$double.eps, error_rate * error_scale)
      probability <- .trio_conflict_probability(population_af, estimate)
      for (i in which(trio & is.finite(expected))) {
        expected[[i]] <- sum(probability[comparable_markers[[i]]])
      }
    }
    evaluated <- trio & is.finite(expected)
    tail[evaluated] <- stats::ppois(
      observed_count[evaluated] - 1,
      expected[evaluated],
      lower.tail = FALSE
    )
    flag <- tail < ifelse(trio, 0.001, 0.01)
  }
  review_reason <- rep(NA_character_, n)
  review_reason[flag %in% TRUE] <- "CONFLICT_EXCESS"
  calibration <- if (fixed) {
    list(
      method = "fixed_ceiling", max_conflict = max_conflict,
      error_rate_estimated = error_rate, error_scale = 1,
      n_calibration = 0L,
      trio_tail_probability = NA_real_, duo_tail_probability = NA_real_
    )
  } else {
    list(
      method = "marker_error_tail", error_rate_estimated = estimate,
      error_scale = error_scale, n_calibration = length(training),
      trio_tail_probability = 0.001, duo_tail_probability = 0.01
    )
  }
  list(
    diagnostics = data.frame(
      conflict_expected = expected, conflict_tail_p = tail, conflict_flag = flag,
      review_reason = review_reason, stringsAsFactors = FALSE
    ),
    calibration = calibration,
    observed = observed_count,
    effective = effective_count
  )
}

#' Compute allowed offspring genotypes per locus
#'
#' @param sire_geno Integer vector of sire dosages (0/1/2/NA).
#' @param dam_geno Integer vector of dam dosages (0/1/2/NA).
#' @return A logical matrix (n_loci x 3) where columns correspond to
#'   dosage 0, 1, 2 indicating whether each is an allowed offspring genotype.
#' @keywords internal
.compute_allowed_genotypes <- function(sire_geno, dam_geno) {
  n <- length(sire_geno)
  allowed <- matrix(FALSE, nrow = n, ncol = 3)
  colnames(allowed) <- c("0", "1", "2")

  for (j in seq_len(n)) {
    s <- sire_geno[j]
    d <- dam_geno[j]
    if (is.na(s) || is.na(d)) {
      allowed[j, ] <- TRUE # unknown parent -> all allowed
      next
    }
    # Sire alleles
    s_alleles <- switch(as.character(s),
      "0" = c(0, 0),
      "1" = c(0, 1),
      "2" = c(1, 1),
      c(0, 1)
    ) # fallback
    # Dam alleles
    d_alleles <- switch(as.character(d),
      "0" = c(0, 0),
      "1" = c(0, 1),
      "2" = c(1, 1),
      c(0, 1)
    )
    # All possible offspring dosages
    possible <- unique(outer(s_alleles, d_alleles, "+"))
    allowed[j, as.character(possible)] <- TRUE
  }
  allowed
}

#' Check compatibility of individual genotypes with allowed set
#'
#' @param ind_geno Integer vector of individual dosages.
#' @param allowed Logical matrix (n_loci x 3).
#' @return Logical vector; TRUE if compatible.
#' @keywords internal
.is_compatible <- function(ind_geno, allowed) {
  vapply(seq_along(ind_geno), function(j) {
    g <- ind_geno[j]
    if (is.na(g) || g < 0 || g > 2) {
      return(TRUE)
    }
    allowed[j, as.character(g)]
  }, logical(1))
}

#' Compute reference-sibling IBS similarity
#'
#' For each test individual and each candidate family, compute a mean
#' identity-by-state (IBS) similarity with the family's reference siblings.
#' The similarity for one test/reference pair is
#' `1 - mean(abs(dosage difference)) / 2` over markers observed in both
#' individuals, so it lies in `[0, 1]`. For each family, the `top_r`
#' best-matching reference siblings are averaged with their weights. This is
#' an IBS similarity, not a kinship coefficient and not a probability of
#' relationship.
#'
#' @param genotype Numeric matrix (individuals x SNPs).
#' @param ref_sibs An \code{sibswift_ref_sibs} object (from \code{read_ref_sibs()}).
#' @param test_ids Character vector of test individual IDs. IDs must be
#'   non-missing and unique.
#' @param method Similarity method. Currently only `"ibs"` is supported.
#' @param top_r Number of best-matching reference siblings to aggregate per
#'   family. Defaults to 3 and is automatically capped at the number of
#'   available reference siblings.
#' @param backend Computation backend. `"cpp"` (the default) requires the
#'   compiled kernel and stops with a toolchain-oriented error when the required
#'   symbol is not loaded, the package was compiled with relaxed floating-point
#'   settings (for example `-ffast-math`), or the native build is otherwise
#'   unavailable. `"R"` selects the pure-R numerical reference.
#' @return A numeric matrix (n_test x n_families) of IBS similarities in
#'   `[0, 1]`. Rows are named by `test_ids`; columns by family ID.
#' @family scoring
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 40, n_offspring_per_family = 4,
#'   n_ref_sibs_per_family = 2, seed = 42
#' )
#' tmp <- tempfile(fileext = ".csv")
#' write.csv(sim$ref_sibs, tmp, row.names = FALSE)
#' ref_sibs <- read_ref_sibs(tmp, sim$genotype)
#' test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
#' ibs <- ref_sib_ibs(sim$genotype, ref_sibs, test_ids[1:2], backend = "R")
#' dim(ibs)
#' ibs
#' unlink(tmp)
#' @export
ref_sib_ibs <- function(genotype, ref_sibs, test_ids,
                        method = "ibs",
                        top_r = 3L,
                        backend = c("cpp", "R")) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "reference-sibling IBS")
  .validate_genotype_matrix(genotype)
  .validate_ref_sibs_object(ref_sibs)
  checkmate::assert_character(
    test_ids,
    min.len = 1L,
    any.missing = FALSE,
    unique = TRUE
  )
  checkmate::assert_choice(method, c("ibs"))
  checkmate::assert_count(top_r, positive = TRUE)

  ref_sibs <- .align_ref_sibs_to_markers(ref_sibs, colnames(genotype))
  ref_sib_geno <- attr(ref_sibs, "geno")
  families <- unique(ref_sibs$family_id)
  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0L) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }
  .native_kernel_available("ref_sib_ibs_cpp", backend, "reference-sibling IBS")
  if (backend == "cpp") {
    return(.ref_sib_ibs_cpp(genotype, ref_sibs, test_ids, top_r))
  }

  kin_mat <- matrix(NA_real_, nrow = length(test_ids), ncol = length(families))
  rownames(kin_mat) <- test_ids
  colnames(kin_mat) <- families

  for (fi in seq_along(families)) {
    fid <- families[fi]
    anc_ids <- ref_sibs$individual_id[ref_sibs$family_id == fid]
    anc_weights <- ref_sibs$weight[ref_sibs$family_id == fid]

    if (length(anc_ids) == 0) next

    for (ii in seq_along(test_ids)) {
      tid <- test_ids[ii]
      ig <- genotype[tid, ]

      ibs_scores <- numeric(length(anc_ids))
      for (ai in seq_along(anc_ids)) {
        ag <- ref_sib_geno[anc_ids[ai], ]
        valid <- !is.na(ig) & !is.na(ag)
        if (sum(valid) == 0) {
          ibs_scores[ai] <- NA_real_
          next
        }
        diff <- abs(ig[valid] - ag[valid])
        ibs_scores[ai] <- 1 - mean(diff) / 2
      }
      valid_scores <- !is.na(ibs_scores)
      if (any(valid_scores)) {
        kin_mat[ii, fi] <- .top_r_weighted_mean(
          ibs_scores[valid_scores],
          anc_weights[valid_scores],
          top_r
        )
      }
    }
  }
  kin_mat
}
