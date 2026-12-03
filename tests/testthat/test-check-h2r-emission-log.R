testthat::skip_on_cran()
# ============================================================================
# test-ref_check-h2r-emission-log.R -- H2-R: the per-marker emission log
#
# `.bundle_candidate_cache()` used to evaluate
#   log((1 - c) * family_probability + c * background_probability)
# in the innermost child loop, i.e. once per marker x parent observation x state
# x child, although the value depends only on (marker, observed dosage).
# H2-R builds that table once per marker and reads it at the original positions;
# the weight multiplication and the per-child accumulation stay where they were,
# in the same order.
#
# CR-A A3 then hoisted the second half of the same innermost expression:
#   child_weight[[child]] * emission_log[[observed + 1L]]
# depends only on (marker, child), so it is now computed once per marker too and
# read at the original positions. The addition stays per child and in the same
# order, so `contribution` / `effective` are unchanged bit for bit. The oracle
# below still holds the pre-change body with both products inside the loop, so
# it guards the H2-R form and the A3 form together.
#
# The oracle is the pre-change function body, copied verbatim from
# `origin/main` (58e611e) and kept here on purpose: the comparison rule is the
# design's `identical(x, y, num.eq = FALSE, single.NA = FALSE)`, plus a raw
# double-byte check and a structure check (type, dim, dimnames, class).
# ============================================================================

.h2r_strict <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE)
}

.h2r_raw_double <- function(x) {
  writeBin(as.vector(x), raw(), size = 8L, endian = .Platform$endian)
}

.h2r_raw_integer <- function(x) {
  writeBin(as.vector(x), raw(), size = 4L, endian = .Platform$endian)
}

.h2r_expect_same <- function(observed, expected, label) {
  # Layer 1: the public shape of the two arrays.
  testthat::expect_identical(typeof(observed), typeof(expected), label = label)
  testthat::expect_identical(dim(observed), dim(expected), label = label)
  testthat::expect_identical(
    dimnames(observed), dimnames(expected),
    label = label
  )
  testthat::expect_identical(class(observed), class(expected), label = label)
  testthat::expect_identical(names(observed), names(expected), label = label)
  # Layer 2: bitwise value identity (0 vs -0, NA vs NaN stay apart).
  testthat::expect_true(.h2r_strict(observed, expected), label = label)
  # Layer 3: the raw bytes of every leaf.
  if (is.double(observed)) {
    testthat::expect_identical(
      .h2r_raw_double(observed), .h2r_raw_double(expected),
      label = paste(label, "| raw double bytes")
    )
  } else if (is.integer(observed)) {
    testthat::expect_identical(
      .h2r_raw_integer(observed), .h2r_raw_integer(expected),
      label = paste(label, "| raw integer bytes")
    )
  } else if (is.logical(observed)) {
    testthat::expect_identical(
      .h2r_raw_integer(as.integer(observed)),
      .h2r_raw_integer(as.integer(expected)),
      label = paste(label, "| raw logical bytes")
    )
  }
}

# Temporarily install the pre-change body as `.bundle_candidate_cache` in
# the package namespace, so one whole ref_check can be run against it. Only the
# serial path is compared this way: a socket worker loads the namespace fresh
# and would silently keep the new body.
with_reference_cache <- function(expr) {
  ns <- asNamespace(test_pkg_name()) # nolint: object_usage_linter. # helper fn
  original <- get(".bundle_candidate_cache", envir = ns)
  unlockBinding(".bundle_candidate_cache", ns)
  assign(".bundle_candidate_cache", .h2r_reference_cache, envir = ns)
  lockBinding(".bundle_candidate_cache", ns)
  on.exit({
    unlockBinding(".bundle_candidate_cache", ns)
    assign(".bundle_candidate_cache", original, envir = ns)
    lockBinding(".bundle_candidate_cache", ns)
  }, add = TRUE)
  force(expr)
}

# --- the pre-change implementation, with a signature adapter -----------------
# Source: `git show origin/main:R/reference_check.R`, function
# `.bundle_candidate_cache` (lines 2144-2217 at 58e611e).
.h2r_reference_cache <- function(genotype, spec, population_af,
                                 error_rate, ref_sib_contamination,
                                 precompute = NULL,
                                 parent_index_usage = NULL) {
  if (is.function(precompute)) {
    precompute <- precompute(matrix(TRUE, nrow = ncol(genotype), ncol = 16L))
  }
  if (is.null(precompute)) {
    precompute <- .bundle_precompute(
      genotype = genotype,
      population_af = population_af,
      error_rate = error_rate
    )
  }
  parent_informative <- precompute$parent_informative
  n_marker <- precompute$n_marker
  n_state <- nrow(spec$state)
  contribution <- array(
    0,
    dim = c(n_marker, precompute$n_parent_observation, n_state)
  )
  effective <- array(FALSE, dim = dim(contribution))
  child_genotype <- genotype[spec$child_ids, , drop = FALSE]
  state_valid <- lapply(seq_len(n_state), function(state_index) {
    which(spec$state[state_index, ])
  })

  for (marker in seq_len(n_marker)) {
    background_obs <- precompute$background_obs[[marker]]
    offspring_probability <- precompute$offspring_probability[[marker]]
    marker_id <- precompute$marker_id[[marker]]
    marker_states <- precompute$parent_log_state[[marker]]
    marker_observed_child <- lapply(state_valid, function(valid) {
      valid[!is.na(child_genotype[valid, marker])]
    })
    for (parent_index in seq_len(precompute$n_parent_observation)) {
      parent_log_state <- marker_states[[parent_index]]
      parent_normalizer <- precompute$parent_normalizer[marker, parent_index]
      parent_informative_this <- parent_informative[[parent_index]]
      for (state_index in seq_len(n_state)) {
        observed_child <- marker_observed_child[[state_index]]
        if (length(observed_child) == 0L) {
          next
        }
        joint_log_state <- parent_log_state
        for (child in observed_child) {
          observed <- child_genotype[child, marker]
          family_probability <- offspring_probability[[observed + 1L]]
          robust_probability <-
            (1 - ref_sib_contamination) * family_probability +
            ref_sib_contamination * background_obs[[observed + 1L]]
          joint_log_state <- joint_log_state +
            spec$child_weight[[child]] * log(robust_probability)
        }
        joint_normalizer <- .log_sum_exp(
          joint_log_state,
          family_id = "BUNDLE_CACHE",
          marker_id = marker_id
        )
        contribution[marker, parent_index, state_index] <-
          joint_normalizer - parent_normalizer
        effective[marker, parent_index, state_index] <-
          parent_informative_this || length(observed_child) >= 2L
      }
    }
  }
  list(contribution = contribution, effective = effective)
}

# --- fixtures ---------------------------------------------------------------

# Deterministic dosages: row i, marker m gets (i + m - 2) %% 3. No RNG, so the
# fixture is the same in every session and on every R version.
.h2r_genotype <- function(n_child, n_marker) {
  values <- outer(
    seq_len(n_child), seq_len(n_marker),
    function(i, m) (i + m - 2L) %% 3L
  )
  genotype <- values
  storage.mode(genotype) <- "double"
  rownames(genotype) <- paste0("C", seq_len(n_child))
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  genotype
}

.h2r_spec <- function(genotype, weights, af, error_rate) {
  .bundle_state_spec(
    genotype = genotype,
    child_ids = rownames(genotype),
    child_weight = weights,
    population_af = af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L,
    enumerate_states = TRUE
  )
}

.h2r_compare <- function(label, genotype, weights, af, error_rate,
                         contamination) {
  spec <- .h2r_spec(genotype, weights, af, error_rate)
  precompute <- .bundle_precompute(genotype, af, error_rate)
  reference <- .h2r_reference_cache(
    genotype, spec, af, error_rate, contamination,
    precompute = precompute
  )
  observed <- .bundle_candidate_cache(
    genotype, spec, af, error_rate, contamination,
    precompute = precompute
  )
  .h2r_expect_same(
    observed$contribution, reference$contribution,
    paste(label, "| contribution")
  )
  .h2r_expect_same(
    observed$effective, reference$effective,
    paste(label, "| effective")
  )
  invisible(observed)
}

test_that("H2-R cache is bitwise identical to the pre-change body", {
  n_marker <- 12L
  af <- seq(0.1, 0.9, length.out = n_marker)
  genotype <- .h2r_genotype(2L, n_marker)

  .h2r_compare("base", genotype, c(1, 1), af, rep(0.001, n_marker), 0.01)
  .h2r_compare("error 0", genotype, c(1, 1), af, rep(0, n_marker), 0.01)
  .h2r_compare("error 0.2", genotype, c(1, 1), af, rep(0.2, n_marker), 0.01)
  .h2r_compare("contamination 0", genotype, c(1, 1), af,
               rep(0.001, n_marker), 0)
  .h2r_compare("contamination 1", genotype, c(1, 1), af,
               rep(0.001, n_marker), 1)
  .h2r_compare("zero weights", genotype, c(0, 0), af,
               rep(0.001, n_marker), 0.01)

  # Endpoint frequencies on a subset of markers. With error_rate = 0 the
  # precompute rejects the impossible dosage before either body runs; that
  # case is compared through its error condition in the last test.
  af_endpoint <- af
  af_endpoint[c(1L, 2L)] <- 0
  af_endpoint[c(3L, 4L)] <- 1
  .h2r_compare("endpoint af, error 0.001", genotype, c(1, 1), af_endpoint,
               rep(0.001, n_marker), 0)
  .h2r_compare("endpoint af, contamination 1", genotype, c(1, 1), af_endpoint,
               rep(0.001, n_marker), 1)
  .h2r_compare("endpoint af, error 0.2", genotype, c(1, 1), af_endpoint,
               rep(0.2, n_marker), 0.01)
})

test_that("H2-R cache keeps all-missing and partially missing markers", {
  n_marker <- 9L
  af <- rep(0.35, n_marker)
  genotype <- .h2r_genotype(2L, n_marker)
  genotype[, 1L] <- NA_real_
  genotype[1L, 2L] <- NA_real_
  genotype[2L, 3L] <- NA_real_
  .h2r_compare("missing markers", genotype, c(1, 1), af,
               rep(0.001, n_marker), 0.01)
  .h2r_compare("missing markers, contamination 1", genotype, c(1, 1), af,
               rep(0.001, n_marker), 1)
  .h2r_compare("missing markers, zero weight", genotype, c(0, 0), af,
               rep(0.001, n_marker), 0.01)
})

test_that("H2-R cache is bitwise identical at every state count", {
  n_marker <- 10L
  af <- seq(0.2, 0.8, length.out = n_marker)
  for (n_child in c(1L, 3L, 4L)) {
    genotype <- .h2r_genotype(n_child, n_marker)
    weights <- seq(0.5, 1.5, length.out = n_child)
    .h2r_compare(
      paste("states", 2^n_child), genotype, weights, af,
      rep(0.001, n_marker), 0.01
    )
  }
})

test_that("H2-R emission log matches the pre-change expression", {
  af <- c(0, 0.25, 0.5, 1)
  for (error_rate in c(0, 0.001, 0.2)) {
    for (contamination in c(0, 0.01, 1)) {
      for (marker in seq_along(af)) {
        prior <- .hwe_probs(af[[marker]])
        emission <- .genotype_emission(error_rate)
        background_obs <- as.numeric(prior %*% emission)
        transmission <- .transmission_array()
        observed_probability <- lapply(0:2, function(observed) {
          .offspring_obs_prob(transmission, emission, observed)
        })
        for (observed in 0:2) {
          expected <- log(
            (1 - contamination) * observed_probability[[observed + 1L]] +
              contamination * background_obs[[observed + 1L]]
          )
          implicit <- .offspring_emission_log(
            transmission, emission, background_obs, contamination,
            observed
          )[[observed + 1L]]
          supplied <- .offspring_emission_log(
            transmission, emission, background_obs, contamination,
            observed,
            offspring_probability = observed_probability
          )[[observed + 1L]]
          label <- sprintf(
            "af=%s error=%s contamination=%s observed=%d",
            af[[marker]], error_rate, contamination, observed
          )
          .h2r_expect_same(implicit, expected, paste(label, "| implicit"))
          .h2r_expect_same(supplied, expected, paste(label, "| supplied"))
        }
      }
    }
  }
})

test_that("H2-R leaves the whole ref_check bitwise identical", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 4L,
    n_snps = 80L,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 2L,
    n_unknown = 0L,
    missing_rate = 0.02,
    error_rate = 0.01,
    seed = 20261021L
  ))
  parents <- sim$parents
  parents$sire_id[parents$family_id == "FAM004"] <- NA_character_
  parents$dam_id[parents$family_id == "FAM004"] <- NA_character_
  run <- function() {
    suppressMessages(check_reference_records(
      sim$genotype, parents, sim$ref_sibs,
      min_effective_markers = 20L
    ))
  }

  reference <- with_reference_cache(run())
  observed <- run()
  testthat::expect_true(
    .check_bitwise(observed, reference),
    label = "whole ref_check object"
  )
})

test_that("H2-R ref_check agrees bitwise across serial and parallel lanes", {
  # On Windows the workers are PSOCK and cannot load a package from a source
  # tree, so the dispatcher falls back to a serial run with a warning and the
  # comparison below would be serial against serial.
  skip_on_os("windows")
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 4L,
    n_snps = 80L,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 2L,
    n_unknown = 0L,
    missing_rate = 0.02,
    error_rate = 0.01,
    seed = 20261022L
  ))
  lanes <- test_lanes(2L)
  testthat::skip_if(lanes < 2L, "this session allows only one child process")
  run <- function(n_cores) {
    suppressMessages(check_reference_records(
      sim$genotype, sim$parents, sim$ref_sibs,
      min_effective_markers = 20L,
      n_cores = n_cores
    ))
  }
  strip_record <- function(x) {
    x$params$n_cores <- NULL
    x$params$n_cores_requested <- NULL
    x
  }
  serial <- strip_record(run(1L))
  parallel <- run(lanes)
  # A fallback to one lane would make the comparison serial against serial.
  testthat::expect_gt(parallel$params$n_cores, 1L)
  parallel <- strip_record(parallel)
  testthat::expect_true(
    .check_bitwise(serial, parallel),
    label = sprintf("serial vs %d lanes", lanes)
  )
})

test_that("H2-R keeps the pre-change error conditions", {
  # af = 0 and error_rate = 0 make the observed dosage 2 impossible. Both bodies
  # stop inside the shared marker precompute before reaching the inner loop, so
  # this case guards the rejection order and the condition text across the whole
  # call, not the changed loop itself; the illegal-dosage block below is the one
  # that reaches the changed code.
  n_marker <- 4L
  genotype <- matrix(2, nrow = 1L, ncol = n_marker)
  rownames(genotype) <- "C1"
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  af <- rep(0, n_marker)
  error_rate <- rep(0, n_marker)
  spec <- .h2r_spec(genotype, 1, af, error_rate)

  capture_error <- function(fun) {
    tryCatch(
      list(value = fun(), error = NULL),
      error = function(e) list(value = NULL, error = e)
    )
  }
  reference <- capture_error(function() {
    .h2r_reference_cache(genotype, spec, af, error_rate, 0)
  })
  observed <- capture_error(function() {
    .bundle_candidate_cache(genotype, spec, af, error_rate, 0)
  })
  testthat::expect_null(reference$value)
  testthat::expect_null(observed$value)
  testthat::expect_identical(
    class(observed$error), class(reference$error)
  )
  testthat::expect_identical(
    conditionMessage(observed$error), conditionMessage(reference$error)
  )

  # An illegal dosage is unreachable through the public entry points
  # (`.validate_genotype_matrix()` rejects anything but 0/1/2/NA and
  # `.bundle_state_spec()` rejects it again), but a direct call to the
  # internal function can still carry one. R's `[[` truncates a fractional
  # index and rejects a negative or infinite one, so the pre-change body either
  # returned the truncated entry or failed at
  # `offspring_probability[[observed + 1L]]`. The new body indexes the same
  # expression in the same way, so it must return the same numbers or fail with
  # the same condition class and message.
  legal <- matrix(c(0, 0, 1, 2), nrow = 1L)
  rownames(legal) <- "C1"
  colnames(legal) <- paste0("M", seq_len(4L))
  af_ok <- rep(0.3, 4L)
  error_ok <- rep(0.001, 4L)
  legal_spec <- .h2r_spec(legal, 1, af_ok, error_ok)
  legal_precompute <- .bundle_precompute(legal, af_ok, error_ok)
  for (dosage in c(3, -1, Inf, -Inf, 0.5, 1.5, 2.5, -0.5)) {
    illegal <- legal
    illegal[1L, 1L] <- dosage
    reference <- capture_error(function() {
      .h2r_reference_cache(
        illegal, legal_spec, af_ok, error_ok, 0.01,
        precompute = legal_precompute
      )
    })
    observed <- capture_error(function() {
      .bundle_candidate_cache(
        illegal, legal_spec, af_ok, error_ok, 0.01,
        precompute = legal_precompute
      )
    })
    label <- sprintf("illegal dosage %s", format(dosage))
    if (is.null(reference$error)) {
      testthat::expect_null(observed$error, label = label)
      .h2r_expect_same(
        observed$value$contribution, reference$value$contribution,
        paste(label, "| contribution")
      )
      .h2r_expect_same(
        observed$value$effective, reference$value$effective,
        paste(label, "| effective")
      )
    } else {
      testthat::expect_null(observed$value, label = label)
      testthat::expect_identical(
        class(observed$error), class(reference$error),
        label = label
      )
      testthat::expect_identical(
        conditionMessage(observed$error), conditionMessage(reference$error),
        label = label
      )
    }
  }
})
