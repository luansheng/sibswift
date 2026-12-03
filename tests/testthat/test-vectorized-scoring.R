# Blockwise vectorisation of the scoring hot spots: must be **bit-for-bit
# unchanged**
#
# Background: `.score_tests()` and `.parent_predictive_loglik()` used
# to be a double loop over "test individual x family", with the inner body
# building an index with `cbind()` and calling `sum()` every time. An
# independent Rprof showed the former taking 67.6% of `predict()` and the latter
# 12.7%; both are pure R, call no kernel, and have no `threads` in their
# signature -- adding threads buys nothing, so vectorisation was the only route.
#
# After switching to "test individual x family blocks", this file pins three
# things:
#
#   1. **Bit-for-bit identical to the original implementation** (the original
#      double loop is inlined verbatim below as the reference);
#   2. **Independent of the block size** (blocking only bounds peak memory and
#      must not change any value);
#   3. NA positions match cell by cell (same numbers but different NA positions
#      is equally a defect).
#
# Discrimination: the fixture contains normal individuals, fully missing ones,
# single-marker and near-fully-missing ones, plus a family whose `informative`
# is all FALSE (`log_bf` must come out 0, not NA/NaN).

# The original implementation (verbatim, from before vectorisation), used only
# as the reference.
score_tests_reference <- function(test_genotype, predictive_obs,
                                  paternal_half_sib_obs,
                                  maternal_half_sib_obs, background_obs,
                                  informative, relationship_informative) {
  test_ids <- rownames(test_genotype)
  family_ids <- dimnames(predictive_obs)[[1L]]
  n_test <- nrow(test_genotype)
  n_family <- length(family_ids)
  log_bf <- matrix(0, n_test, n_family, dimnames = list(test_ids, family_ids))
  predictive_loglik <- log_bf
  paternal_half_sib_loglik <- log_bf
  maternal_half_sib_loglik <- log_bf
  effective <- matrix(0L, n_test, n_family, dimnames = list(test_ids, family_ids))
  relationship_effective <- effective
  background_loglik <- stats::setNames(numeric(n_test), test_ids)

  for (individual in seq_len(n_test)) {
    observed <- test_genotype[individual, ]
    observed_markers <- which(!is.na(observed))
    if (length(observed_markers) == 0L) {
      log_bf[individual, ] <- NA_real_
      predictive_loglik[individual, ] <- NA_real_
      paternal_half_sib_loglik[individual, ] <- NA_real_
      maternal_half_sib_loglik[individual, ] <- NA_real_
      background_loglik[[individual]] <- NA_real_
      next
    }
    background_probability <- background_obs[
      cbind(observed_markers, observed[observed_markers] + 1L)
    ]
    background_loglik[[individual]] <- sum(log(background_probability))
    for (family in seq_len(n_family)) {
      family_probability <- predictive_obs[cbind(
        rep.int(family, length(observed_markers)),
        observed_markers,
        observed[observed_markers] + 1L
      )]
      predictive_loglik[individual, family] <- sum(log(family_probability))
      paternal_probability <- paternal_half_sib_obs[cbind(
        rep.int(family, length(observed_markers)),
        observed_markers,
        observed[observed_markers] + 1L
      )]
      maternal_probability <- maternal_half_sib_obs[cbind(
        rep.int(family, length(observed_markers)),
        observed_markers,
        observed[observed_markers] + 1L
      )]
      paternal_half_sib_loglik[individual, family] <- sum(log(paternal_probability))
      maternal_half_sib_loglik[individual, family] <- sum(log(maternal_probability))
      evidence_markers <- observed_markers[informative[family, observed_markers]]
      effective[individual, family] <- length(evidence_markers)
      relationship_effective[individual, family] <- sum(
        relationship_informative[family, observed_markers]
      )
      if (length(evidence_markers) > 0L) {
        family_prob <- predictive_obs[cbind(
          rep.int(family, length(evidence_markers)),
          evidence_markers,
          observed[evidence_markers] + 1L
        )]
        background_prob <- background_obs[
          cbind(evidence_markers, observed[evidence_markers] + 1L)
        ]
        log_bf[individual, family] <- sum(log(family_prob) - log(background_prob))
      }
    }
  }
  list(
    log_bf = log_bf,
    predictive_loglik = predictive_loglik,
    paternal_half_sib_loglik = paternal_half_sib_loglik,
    maternal_half_sib_loglik = maternal_half_sib_loglik,
    effective = effective,
    relationship_effective = relationship_effective,
    background_loglik = background_loglik
  )
}

parent_predictive_loglik_ref <- function(genotype, probability) {
  result <- matrix(NA_real_, nrow(genotype), dim(probability)[1L])
  for (i in seq_len(nrow(genotype))) {
    markers <- which(!is.na(genotype[i, ]))
    if (!length(markers)) next
    for (family in seq_len(ncol(result))) {
      index <- cbind(family, markers, genotype[i, markers] + 1L)
      result[i, family] <- sum(log(probability[index]))
    }
  }
  result
}

score_tests <- getFromNamespace(".score_tests", test_pkg_name())
# The family blocking lives in `.score_tests_piece()`: the entry passes it
# the full set of `rows`, and the branch that blocks by individual row ranges
# passes to the same function. "The block size changes no value" pins that
# implementation, so the statement substitution below targets it (the entry
# itself only decides the backend and whether to block at all).
score_tests_piece <- getFromNamespace(".score_tests_piece", test_pkg_name())
parent_predictive_loglik <- getFromNamespace(".parent_predictive_loglik", test_pkg_name())
family_predictive <- getFromNamespace(".family_predictive_scores", test_pkg_name())

# Replace the `family_block <- ...` statement in the implementation with a
# constant, leaving everything else verbatim. Returns the number of statements
# hit so the caller can assert that "the substitution really happened" -- if the
# variable is renamed later, or moved into a deeper block, the substitution
# would quietly stop matching, and the assertion turns that failure into a test
# failure rather than a false pass (this assertion caught exactly one such move
# the first time it ran).
#
# The walk must be **recursive**: the assignment now sits inside the
# `if (length(scored))` block, and scanning only top-level statements would hit
# nothing.
with_family_block <- function(fn, blk) {
  hits <- 0L
  walk <- function(expr) {
    if (!is.call(expr)) return(expr)
    if (length(expr) == 3L && identical(expr[[1L]], as.name("<-")) &&
          identical(expr[[2L]], as.name("family_block"))) {
      hits <<- hits + 1L
      # `family_block <- B` is a template expression for `substitute()`, not an
      # assignment; static analysis reads it as "assigned an unused local
      # variable", which is a false positive.
      return(substitute(family_block <- B, list(B = blk))) # nolint: object_usage_linter.
    }
    for (i in seq_along(expr)) {
      # The empty subscript in `x[i, , , drop = FALSE]` is a **missing arg**:
      # evaluating `expr[[i]]` itself does not error, and the missing value only
      # blows up once it reaches `is.call()`. The type check must therefore stay
      # **inside** `tryCatch`, or the error is not caught.
      branch <- tryCatch({
        value <- expr[[i]]
        if (is.call(value) || is.name(value)) value else NULL
      }, error = function(e) NULL)
      if (!is.null(branch)) expr[[i]] <- walk(branch)
    }
    expr
  }
  body(fn) <- walk(body(fn))
  list(fn = fn, hits = hits)
}

# The rule by which `.score_tests()` picks the backend is repeated here:
# take `cpp` when the compiled kernel is available, and fall back to pure R when
# the evidence mask contains NA (the kernel tests evidence with `ci[f] != 0`,
# and the integer value of NA is non-zero so it would count as evidence, which
# is not the same as the R side returning NA for rows containing NA). Tests that
# call the blocking implementation directly must resolve the backend to what the
# entry would pick, so both sides are compared on the same backend.
resolved_score_backend <- function(model) {
  backend <- getFromNamespace(".score_backend", test_pkg_name())( # nolint: object_usage_linter. # helper fn
    "score_tests_block_cpp"
  )
  if (backend == "cpp" &&
    (anyNA(model$informative) || anyNA(model$relationship_informative))) {
    backend <- "R"
  }
  backend
}

# Synthetic fixture. `background_obs` must be a **matrix** (marker x 3
# genotypes): a plain vector makes `bg[cbind(marker, geno)]` flatten the index
# matrix and quietly return the wrong length.
synthetic_model <- function(markers = 60L, families = 6L, seed = 5L) {
  set.seed(seed)
  array_of <- function() {
    array(stats::runif(families * markers * 3, 1e-6, 1), c(families, markers, 3L))
  }
  predictive <- array_of()
  paternal <- array_of()
  maternal <- array_of()
  background <- matrix(stats::runif(markers * 3L, 1e-6, 1), markers, 3L)
  informative <- matrix(stats::runif(families * markers) < 0.5, families, markers)
  relationship_informative <- matrix(stats::runif(families * markers) < 0.7, families, markers)
  dimnames(predictive) <- list(sprintf("fam%02d", seq_len(families)), NULL, NULL)
  # Family 2 supplies no evidence at any marker: `log_bf` must come out 0.
  informative[2L, ] <- FALSE
  list(
    predictive_obs = predictive, paternal_half_sib_obs = paternal,
    maternal_half_sib_obs = maternal, background_obs = background,
    informative = informative, relationship_informative = relationship_informative
  )
}

synthetic_genotype <- function(markers = 60L, n = 9L, seed = 6L) {
  set.seed(seed)
  genotype <- matrix(
    sample(c(0L, 1L, 2L, NA), n * markers, replace = TRUE,
           prob = c(0.32, 0.32, 0.32, 0.04)),
    n, markers
  )
  rownames(genotype) <- sprintf("t%02d", seq_len(n))
  genotype[3L, ] <- NA                            # fully missing
  genotype[5L, ] <- NA
  genotype[5L, 7L] <- 1L                          # only one observed marker
  genotype[7L, -c(1L, 2L)] <- NA                  # only two observed markers
  genotype
}

test_that("the blockwise vectorisation matches the original bit for bit (synthetic fixture)", {
  model <- synthetic_model()
  genotype <- synthetic_genotype()
  args <- c(list(test_genotype = genotype), model)

  reference <- do.call(score_tests_reference, args)
  vectorized <- do.call(score_tests, args)

  for (name in names(reference)) {
    expect_identical(vectorized[[name]], reference[[name]])
  }
  # Discrimination: the values must not be constant or all NA, or "identical"
  # would prove nothing.
  # Individual 3 is the **fully missing** one and its whole row is NA by design,
  # so it has to be excluded from the comparison.
  expect_gt(stats::sd(as.vector(vectorized$predictive_loglik), na.rm = TRUE), 1)
  expect_true(all(is.na(vectorized$log_bf[3L, ])))
  # `effective` counts **evidence** markers (those where `informative` is true),
  # not observed markers: individual 5 observes only 1 marker, so the value can
  # only be 0 or 1, and family 2 must be 0 (that family supplies no evidence at
  # any marker).
  expect_true(all(vectorized$effective[5L, ] %in% 0:1))
  expect_identical(vectorized$effective[5L, 2L], 0L)
  # A family whose `informative` is all FALSE: `log_bf` is 0, not NA/NaN (the
  # fully missing individual excepted).
  expect_true(all(vectorized$log_bf[-3L, 2L] == 0))
  expect_identical(typeof(vectorized$effective), "integer")
  expect_identical(typeof(vectorized$relationship_effective), "integer")
})

test_that("NaN at non-evidence positions does not contaminate the log_bf sum", {
  # This is the subtlest spot in the vectorisation: the original implementation
  # extracts only the evidence_markers and sums them, never touching masked
  # positions; the vectorised one has to compute the log ratio for the whole
  # column first and then zero it out. Zeroing by "multiplying by a 0/1 mask"
  # would let a masked NaN through `0 * NaN = NaN` into `rowSums()` and poison
  # the whole row as NaN -- this test pins that trap.
  model <- synthetic_model()
  genotype <- synthetic_genotype()
  markers <- ncol(genotype)
  # The background probability at marker 4 is NaN (so the log ratio there is
  # necessarily NaN)
  model$background_obs[4L, ] <- NaN
  # Family 1 supplies no evidence at that marker -> the position must be
  # ignored entirely
  model$informative[1L, 4L] <- FALSE

  reference <- do.call(score_tests_reference, c(list(test_genotype = genotype), model))
  vectorized <- do.call(score_tests, c(list(test_genotype = genotype), model))

  expect_identical(vectorized$log_bf, reference$log_bf)
  # Individual 3 is fully missing and its whole row is NA by design, so exclude
  # it before asserting "not contaminated by NaN".
  expect_false(anyNA(vectorized$log_bf[-3L, 1L]))
  # Reverse control: make that marker **supply evidence** and the NaN must show
  # up -- otherwise the check above would pass falsely because "this column was
  # never computed".
  model$informative[1L, 4L] <- TRUE
  reference2 <- do.call(score_tests_reference, c(list(test_genotype = genotype), model))
  vectorized2 <- do.call(score_tests, c(list(test_genotype = genotype), model))
  expect_identical(vectorized2$log_bf, reference2$log_bf)
  expect_true(anyNA(vectorized2$log_bf[-3L, 1L]))
})

test_that("the block size changes no value", {
  model <- synthetic_model()
  genotype <- synthetic_genotype()
  args <- c(list(test_genotype = genotype), model)
  base <- do.call(score_tests, args)

  # The substitution targets the blocking implementation (see the note above),
  # which takes two more formals than the entry: `rows` (the global row numbers
  # in this stretch of `test_genotype`; the serial branch takes the full set)
  # and `score_backend` (resolved by the entry in the main process from kernel
  # availability plus the fall-back when the evidence mask contains NA, then
  # passed in). Resolve the backend here under the same rule so both sides are
  # compared on the same backend.
  piece_args <- c(
    list(
      rows = seq_len(nrow(genotype)),
      score_backend = resolved_score_backend(model)
    ),
    args
  )

  for (blk in c(1L, 2L, 3L, 7L, 1000L)) {
    swapped <- with_family_block(score_tests_piece, blk)
    expect_identical(swapped$hits, 1L)   # the substitution really hit; otherwise this test passes falsely
    candidate <- do.call(swapped$fn, piece_args)
    for (name in names(base)) {
      expect_identical(candidate[[name]], base[[name]])
    }
  }
})

test_that("parent_predictive_loglik matches the original bit for bit and is block independent", {
  model <- synthetic_model()
  genotype <- synthetic_genotype()
  probability <- model$predictive_obs
  # The first dimension has one family more than the scoring matrix: `predict()`
  # calls this on its own, and the family count need not equal that of
  # `predictive_obs` (in a real model the extra one is the UNKNOWN state).
  probability <- probability[c(seq_len(dim(probability)[1L]), 1L), , , drop = FALSE]

  reference <- parent_predictive_loglik_ref(genotype, probability)
  vectorized <- parent_predictive_loglik(genotype, probability)
  expect_identical(vectorized, reference)
  expect_identical(is.na(vectorized), is.na(reference))
  expect_identical(dim(vectorized), c(nrow(genotype), dim(probability)[1L]))
  # The fully missing individual has an all-NA row; individuals with
  # observations must have no NA.
  expect_true(all(is.na(vectorized[3L, ])))
  expect_false(anyNA(vectorized[1L, ]))

  for (blk in c(1L, 3L, 1000L)) {
    swapped <- with_family_block(parent_predictive_loglik, blk)
    expect_identical(swapped$hits, 1L)
    expect_identical(swapped$fn(genotype, probability), reference)
  }
})

test_that("scoring on a real Static model matches the per-family loop bit for bit", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 8L,
    n_snps = 150L,
    n_offspring_per_family = 8L,
    n_ref_sibs_per_family = 3L,
    n_unknown = 6L,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = 31L
  ))
  offspring_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  unknown_ids <- grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  fit <- family_predictive(
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    test_ids = offspring_ids,
    backend = "R",
    return_model = TRUE
  )
  model <- fit$joint_model
  newdata <- sim$genotype[
    c(offspring_ids[seq_len(3L)], unknown_ids[seq_len(3L)]),
    ,
    drop = FALSE
  ]
  args <- list(
    test_genotype = newdata,
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative
  )

  reference <- do.call(score_tests_reference, args)
  vectorized <- do.call(score_tests, args)
  for (name in names(reference)) {
    expect_identical(vectorized[[name]], reference[[name]])
  }
  # A Static model has no parent_obs table; `predictive_obs` is a probability
  # table of the same shape (family, marker, genotype), so the paternal scoring
  # kernel is still compared against the original implementation on a real
  # model.
  expect_identical(
    parent_predictive_loglik(newdata, model$predictive_obs),
    parent_predictive_loglik_ref(newdata, model$predictive_obs)
  )
  # Families are distinguishable in a real model: the evidence ratio (log_bf)
  # must not degenerate into a constant.
  expect_gt(stats::sd(as.vector(vectorized$log_bf), na.rm = TRUE), 1)
})

# ---------------------------------------------------------------------------
# Compiled-kernel backend: bit-for-bit identical to pure R, and **the comparison
# must really have switched backend**
#
# The point of these two tests is not the two "identical" assertions but the
# `backend_of()` self-checks in front of them. Development of this repository had
# one incident: a switch was renamed during a refactor and the comparison script
# was not updated, so both calls landed on the same backend -- the bit-for-bit
# comparison **passed completely** (the same backend called twice is necessarily
# identical), the timing readings looked perfectly normal, and nothing had been
# proved. So "the backend actually in effect is the one that was set" is written
# as an assertion here, making that failure impossible to hide.
# ---------------------------------------------------------------------------

test_that("scoring backend R and cpp agree bit for bit (and the comparison really switched backend)", {
  skip_if_not(is.loaded("score_tests_block_cpp", PACKAGE = test_pkg_name()),
              "this installation did not compile the scoring kernel")
  backend_of <- getFromNamespace(".score_backend", test_pkg_name())
  model <- synthetic_model()
  genotype <- synthetic_genotype()
  args <- c(list(test_genotype = genotype), model)

  old <- options(sibswift.score_backend = "R")
  on.exit(options(old), add = TRUE)
  expect_identical(backend_of("score_tests_block_cpp"), "R")
  res_r <- do.call(score_tests, args)

  options(sibswift.score_backend = "cpp")
  expect_identical(backend_of("score_tests_block_cpp"), "cpp")
  res_cpp <- do.call(score_tests, args)

  for (name in names(res_r)) {
    expect_identical(res_cpp[[name]], res_r[[name]])
  }
  # Discrimination: "identical" proves nothing on a degenerate fixture.
  expect_gt(stats::sd(as.vector(res_r$predictive_loglik), na.rm = TRUE), 1)
  expect_true(all(is.na(res_r$log_bf[3L, ])))
})

test_that("paternal scoring backend R and cpp agree bit for bit (and the comparison really switched backend)", {
  skip_if_not(is.loaded("parent_loglik_block_cpp", PACKAGE = test_pkg_name()),
              "this installation did not compile the paternal scoring kernel")
  backend_of <- getFromNamespace(".score_backend", test_pkg_name())
  model <- synthetic_model()
  genotype <- synthetic_genotype()
  probability <- model$predictive_obs
  # As in the paternal test above: the first dimension has one family more than
  # the scoring matrix.
  probability <- probability[c(seq_len(dim(probability)[1L]), 1L), , , drop = FALSE]

  old <- options(sibswift.score_backend = "R")
  on.exit(options(old), add = TRUE)
  expect_identical(backend_of("parent_loglik_block_cpp"), "R")
  res_r <- parent_predictive_loglik(genotype, probability)

  options(sibswift.score_backend = "cpp")
  expect_identical(backend_of("parent_loglik_block_cpp"), "cpp")
  res_cpp <- parent_predictive_loglik(genotype, probability)

  expect_identical(res_cpp, res_r)
  expect_identical(is.na(res_cpp), is.na(res_r))
})

test_that("cpp errors when the kernel is unavailable; R remains", {
  # Both branches of `.score_backend()`. Use a kernel name that certainly
  # does not exist, so the test does not depend on whether this installation
  # compiled the kernel.
  backend_of <- getFromNamespace(".score_backend", test_pkg_name())
  missing_kernel <- "missing_kernel_cpp"

  old <- options(sibswift.score_backend = "cpp")
  on.exit(options(old), add = TRUE)
  expect_error(backend_of(missing_kernel), "symbol is not loaded")

  options(sibswift.score_backend = "R")
  expect_identical(backend_of(missing_kernel), "R")
})

test_that("score backend rejects auto and treats a named R request as R", {
  backend_of <- getFromNamespace(".score_backend", test_pkg_name())
  admit_option <- getFromNamespace(
    ".native_fp_admit_score_option", test_pkg_name()
  )
  missing_kernel <- "missing_kernel_cpp"

  withr::local_options(sibswift.score_backend = "auto")
  expect_error(backend_of(missing_kernel), "must be one of")
  expect_error(admit_option("scoring"), "must be one of")

  withr::local_options(sibswift.score_backend = c(backend = "R"))
  expect_identical(backend_of(missing_kernel), "R")
  expect_true(admit_option("scoring"))
})
