# ============================================================================
# test-predictive-ref-sib-index.R -- H6: two lookups that do not depend on the
# marker, done once per family instead of once per cell
#
# H6-1. `.build_family_models()` used to run
# `which(ref_sib_table$family_id == family_id)` inside the marker loop, so a
# family's reference-sibling rows were looked up once per (family, marker) cell. The build
# now looks them up once, before the marker loop, and passes the vector down to
# `.family_marker_state()` and `.family_marker_log_state()`.
#
# The claim this file has to pin: the vector passed in is the one the cell
# would have built for itself, on the same table, with the same family id, and
# nothing about the table is re-sorted, merged or re-indexed on the way. The
# per-cell lookup stays as the default, so every caller outside the build loop
# -- leave-one-out, the static-cache rebuild, the tests -- keeps the behaviour
# it had.
#
# H6-2. `.partial_pc_probability()` keeps its `match.arg()` check for any
# caller that carries a role in from outside; the family model calls the
# literal `"sire"` and `"dam"` and enters the arithmetic half directly. A
# literal resolves to itself, so the check that is skipped is a check that
# could not have changed the answer. The parity block below is the outside
# reference: it rebuilds the model with the check put back on every cell and
# requires the two models to agree in all three layers.
#
# Comparison rule: identical(x, y, num.eq = FALSE, single.NA = FALSE).
# ============================================================================

.h6_strict <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE)
}

.h6_fixture <- function(n_families = 6L, n_snps = 40L,
                        n_offspring_per_family = 3L,
                        n_ref_sibs_per_family = 3L,
                        seed = 20261L) {
  suppressMessages(simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = n_offspring_per_family,
    n_ref_sibs_per_family = n_ref_sibs_per_family,
    n_unknown = 0L,
    # Misplaced labels put some families on the reference-sibling table with rows that
    # belong to another family's brood, and leave at least one family with no
    # reference-sibling rows at all -- the `integer(0)` case the build has to keep working.
    ref_sib_mislabel_rate = 0.3,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = seed
  ))
}

.h6_components <- function(sim) {
  genotype <- sim$genotype
  parent_entries <- .normalize_parents(sim$parents, genotype)
  # One registered family is left with no reference-sibling rows at all, so the build has
  # to carry an `integer(0)` index for it rather than assuming every family on
  # the axis has something to look up.
  ref_sib_frame <- sim$ref_sibs
  ref_sib_frame <- ref_sib_frame[
    ref_sib_frame$family_id != sim$parents$family_id[[nrow(sim$parents)]],
    ,
    drop = FALSE
  ]
  ref_sib_object <- .prepare_ref_sibs(ref_sib_frame, genotype)
  family_axis <- sort(union(
    names(parent_entries), unique(ref_sib_object$family_id)
  ))
  list(
    genotype = genotype,
    parent_entries = .complete_parent_entries(parent_entries, family_axis),
    ref_sibs = ref_sib_object,
    family_ids = family_axis,
    population_af = .population_af(genotype),
    error_rate = rep(0.001, ncol(genotype)),
    ref_sib_contamination = 0.01
  )
}

.h6_model <- function(comp, static_cache = NULL) {
  # The probes in this file instrument the pure-R per-cell lookup functions.
  withr::with_options(list(sibswift.h3_family_model = "r"), {
    .build_family_models(
      genotype = comp$genotype,
      parent_entries = comp$parent_entries,
      ref_sib_table = comp$ref_sibs,
      family_ids = comp$family_ids,
      population_af = comp$population_af,
      error_rate = comp$error_rate,
      ref_sib_contamination = comp$ref_sib_contamination,
      return_log_state = TRUE,
      static_cache = static_cache,
      return_conflict_probability = TRUE
    )
  })
}

# The same call, with the per-cell lookup forced back on: the state function
# receives `ref_sib_index = NULL` and runs the `which()` itself.
.h6_model_forced_lookup <- function(comp, static_cache = NULL) {
  original <- .family_marker_state
  forced <- function(parent, family_id, marker, marker_id, prior, emission,
                     transmission, ref_sib_table, ref_sib_geno, background_obs,
                     ref_sib_contamination, base = NULL,
                     ref_sib_log_probability = NULL, ref_sib_index = NULL) {
    original(
      parent = parent,
      family_id = family_id,
      marker = marker,
      marker_id = marker_id,
      prior = prior,
      emission = emission,
      transmission = transmission,
      ref_sib_table = ref_sib_table,
      ref_sib_geno = ref_sib_geno,
      background_obs = background_obs,
      ref_sib_contamination = ref_sib_contamination,
      base = base,
      ref_sib_log_probability = ref_sib_log_probability,
      ref_sib_index = NULL
    )
  }
  testthat::local_mocked_bindings(.family_marker_state = forced)
  .h6_model(comp, static_cache = static_cache)
}

test_that("the build passes each family the reference-sibling rows it would have looked up", {
  comp <- .h6_components(.h6_fixture())
  original <- .family_marker_state
  seen <- list()
  probe <- function(parent, family_id, marker, marker_id, prior, emission,
                    transmission, ref_sib_table, ref_sib_geno, background_obs,
                    ref_sib_contamination, base = NULL,
                    ref_sib_log_probability = NULL, ref_sib_index = NULL) {
    seen[[length(seen) + 1L]] <<- list(
      family_id = family_id,
      marker = marker,
      null = is.null(ref_sib_index),
      matches = .h6_strict(
        ref_sib_index, which(ref_sib_table$family_id == family_id)
      )
    )
    original(
      parent = parent,
      family_id = family_id,
      marker = marker,
      marker_id = marker_id,
      prior = prior,
      emission = emission,
      transmission = transmission,
      ref_sib_table = ref_sib_table,
      ref_sib_geno = ref_sib_geno,
      background_obs = background_obs,
      ref_sib_contamination = ref_sib_contamination,
      base = base,
      ref_sib_log_probability = ref_sib_log_probability,
      ref_sib_index = ref_sib_index
    )
  }
  testthat::local_mocked_bindings(.family_marker_state = probe)
  invisible(.h6_model(comp))

  # One call per cell, every one of them handed a vector, and every vector is
  # the `which()` on the same table with the same family id. A build that
  # looked the rows up once and handed them to the wrong family, or that
  # passed `NULL` and quietly paid the per-cell lookup anyway, fails here.
  expect_identical(length(seen), length(comp$family_ids) * ncol(comp$genotype))
  expect_false(any(vapply(seen, function(x) x$null, logical(1))))
  expect_true(all(vapply(seen, function(x) x$matches, logical(1))))
  # Families without reference-sibling rows are part of the fixture and travel as
  # `integer(0)`, not as a missing value.
  empty <- vapply(seen, function(x) {
    length(which(comp$ref_sibs$family_id == x$family_id)) == 0L
  }, logical(1))
  expect_true(any(empty))
})

test_that("the two forms of the state function agree cell by cell", {
  comp <- .h6_components(.h6_fixture())
  transmission <- .transmission_array()
  ref_sib_table <- comp$ref_sibs
  ref_sib_geno <- attr(ref_sib_table, "geno")
  n_cell <- 0L
  n_dropped_matters <- 0L
  for (family_id in comp$family_ids) {
    rows <- which(ref_sib_table$family_id == family_id)
    for (marker in seq_len(ncol(comp$genotype))) {
      prior <- .hwe_probs(comp$population_af[[marker]])
      emission <- .genotype_emission(comp$error_rate[[marker]])
      arguments <- list(
        parent = comp$parent_entries[[family_id]],
        family_id = family_id,
        marker = marker,
        prior = prior,
        emission = emission,
        transmission = transmission,
        ref_sib_table = ref_sib_table,
        ref_sib_geno = ref_sib_geno,
        background_obs = as.numeric(prior %*% emission),
        ref_sib_contamination = comp$ref_sib_contamination
      )
      on_demand <- do.call(.family_marker_log_state, arguments)
      hoisted <- do.call(
        .family_marker_log_state,
        c(arguments, list(ref_sib_index = rows))
      )
      expect_true(
        .h6_strict(hoisted, on_demand),
        info = paste(family_id, "marker", marker)
      )
      # The vector has to be load-bearing: dropping a family's reference siblings must
      # move the answer wherever the cell had a usable reference sibling to read.
      usable <- any(
        !is.na(ref_sib_geno[rows, marker]) & ref_sib_table$weight[rows] != 0
      )
      if (usable) {
        dropped <- do.call(
          .family_marker_log_state,
          c(arguments, list(ref_sib_index = integer(0)))
        )
        expect_false(
          .h6_strict(dropped, on_demand),
          info = paste("dropped reference siblings", family_id, "marker", marker)
        )
        n_dropped_matters <- n_dropped_matters + 1L
      }
      n_cell <- n_cell + 1L
    }
  }
  expect_identical(n_cell, length(comp$family_ids) * ncol(comp$genotype))
  expect_gt(n_dropped_matters, 0L)
})

test_that("a build that drops the hoisted index is bitwise the build that uses it", {
  comp <- .h6_components(.h6_fixture())
  reference <- .h6_model(comp)
  forced <- .h6_model_forced_lookup(comp)
  expect_true(.h6_strict(forced, reference))

  # Same two builds with the static cache switched on: the reference-sibling index is not
  # part of the cached layer, and the cached and uncached answers must stay the
  # pair they were before.
  cached <- .h6_model(comp, static_cache = .static_cache_new())
  expect_true(.h6_strict(cached, reference))
  cached_forced <- .h6_model_forced_lookup(
    comp, static_cache = .static_cache_new()
  )
  expect_true(.h6_strict(cached_forced, reference))
})

test_that("a role resolved up front is the role match.arg() would pick", {
  # The real array is symmetric in (sire, dam), and on a symmetric array the
  # two roles give the same three numbers for any input -- the sum over the
  # product is the same either way. This test is about which branch runs, so
  # it uses an array made asymmetric on one cell: now the two roles separate,
  # and a swapped branch would show up in the parity checks below.
  transmission <- .transmission_array()
  transmission[1, 2, ] <- transmission[1, 2, ] + c(0.10, -0.10, 0.05)
  shared <- c(0.10, 0.20, 0.70)
  unrelated <- c(0.30, 0.50, 0.20)
  resolved <- function(role) {
    .partial_pc_resolved(
      shared_parent = shared,
      unrelated_parent = unrelated,
      transmission = transmission,
      shared_role = role
    )
  }
  checked <- function(role) {
    .partial_pc_probability(
      shared_parent = shared,
      unrelated_parent = unrelated,
      transmission = transmission,
      shared_role = role
    )
  }

  # Every spelling `match.arg()` accepts on the two-name choice resolves to one
  # of the two literals, and the arithmetic half returns the same values.
  for (spelling in c("sire", "si", "s")) {
    expect_true(.h6_strict(checked(spelling), resolved("sire")), info = spelling)
  }
  for (spelling in c("dam", "d")) {
    expect_true(.h6_strict(checked(spelling), resolved("dam")), info = spelling)
  }
  # Nothing is collapsed: the two roles give different numbers on inputs that
  # are not symmetric, so a swapped branch would be caught above.
  expect_false(.h6_strict(resolved("sire"), resolved("dam")))

  # The check still runs for callers that carry a role in unresolved.
  for (bad in c("", "x", "Sire", "dams")) {
    expect_error(checked(bad), info = bad)
  }
})

test_that("the family model's half-sib tables equal the checked path per cell", {
  comp <- .h6_components(.h6_fixture())
  reference <- .h6_model(comp)

  # Put `match.arg()` back on every cell: the resolved half is replaced by a
  # function that runs the check first and then calls the original arithmetic.
  # The call counter is the guard against a vacuous pass: if the build ever goes
  # back through the wrapper, the mock never fires and the comparison below
  # would report agreement between two identical builds.
  original_parsed <- .partial_pc_resolved
  checked_calls <- 0L
  checked <- function(shared_parent, unrelated_parent, transmission,
                      shared_role) {
    checked_calls <<- checked_calls + 1L
    shared_role <- match.arg(shared_role, c("sire", "dam"))
    original_parsed(
      shared_parent = shared_parent,
      unrelated_parent = unrelated_parent,
      transmission = transmission,
      shared_role = shared_role
    )
  }
  testthat::local_mocked_bindings(
    .partial_pc_resolved = checked
  )
  restored <- .h6_model(comp)

  expect_gt(checked_calls, 0L)
  expect_true(.h6_strict(restored$predictive_obs, reference$predictive_obs))
  expect_true(.h6_strict(
    restored$paternal_half_sib_obs, reference$paternal_half_sib_obs
  ))
  expect_true(.h6_strict(
    restored$maternal_half_sib_obs, reference$maternal_half_sib_obs
  ))
  expect_true(.h6_strict(restored, reference))
})

test_that("the model still matches values computed before this change", {
  # Taken from the bc9f98f implementation on 2026-10-23 with this fixture and
  # seed. Every other comparison in this file is new-vs-new or new-vs-fallback,
  # so a mistake shared by both sides would go unseen; these literals are the
  # outside reference. The paternal/maternal pair at [3, 7] also pins which margin
  # feeds which role: the two call sites pass different margins, so swapping the
  # role literals would move those six numbers.
  #
  # The comparison is `expect_equal(tolerance = 1e-12)`, not bitwise. Two of the
  # eight values come out one unit in the last place apart between this machine
  # and the H100 under R 4.5.3, because the matrix products and the
  # log/exp calls run through different BLAS and libm builds; the bitwise proof
  # for this change is the same-backend old-vs-new comparison recorded on the
  # H100, not a literal carried across machines. A relative tolerance of 1e-12
  # is four orders of magnitude above double epsilon and far below any change
  # of behaviour this reference sibling is meant to catch.
  comp <- .h6_components(.h6_fixture())
  model <- .h6_model(comp)
  # The three-cell slices carry the genotype names on their third axis and the
  # conflict entry does not; both shapes come from the old implementation
  # unchanged, so the literals carry the names rather than stripping them.
  expect_equal(
    model$predictive_obs[1, 1, ],
    c("0" = 0.00051110085693895297, "1" = 0.49974999876195558,
      "2" = 0.49973890038110508),
    tolerance = 1e-12
  )
  expect_equal(
    model$predictive_obs[2, 3, ],
    c("0" = 0.0005000001029351977, "1" = 0.00052004086083755634,
      "2" = 0.99897995903622705),
    tolerance = 1e-12
  )
  expect_equal(
    model$predictive_obs[5, 40, ],
    c("0" = 0.00050000045869075694, "1" = 0.00054241619854270863,
      "2" = 0.99895758334276652),
    tolerance = 1e-12
  )
  expect_equal(
    model$paternal_half_sib_obs[1, 1, ],
    c("0" = 0.12796805286071833, "1" = 0.49974993819580921,
      "2" = 0.37228200894347208),
    tolerance = 1e-12
  )
  expect_equal(
    model$paternal_half_sib_obs[3, 7, ],
    c("0" = 0.00066428585842910224, "1" = 0.77006163921659931,
      "2" = 0.22927407492497148),
    tolerance = 1e-12
  )
  expect_equal(
    model$maternal_half_sib_obs[3, 7, ],
    c("0" = 0.77016226132201226, "1" = 0.22933333213408136,
      "2" = 0.00050440654390623504),
    tolerance = 1e-12
  )
  expect_equal(
    model$maternal_half_sib_obs[6, 40, ],
    c("0" = 0.24863692250372579, "1" = 0.74639884500745157,
      "2" = 0.0049642324888226541),
    tolerance = 1e-12
  )
  expect_equal(
    model$conflict_probability[1, 1],
    0.00051110085693895297,
    tolerance = 1e-12
  )
})
