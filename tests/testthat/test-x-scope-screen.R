testthat::skip_on_cran()
# Design section 4.6.5: the internal scope switch, the full-marker single-parent
# PO ordering, and the loose first-round retention rule.

x_scope <- getFromNamespace(".x_scope", test_pkg_name())
x_screen_settings <- getFromNamespace(".x_screen_settings", test_pkg_name())
x_screen <- getFromNamespace(".x_screen", test_pkg_name())
parent_po <- getFromNamespace(".parent_po_matrix", test_pkg_name())
po_retention <- getFromNamespace(".po_retention", test_pkg_name())
pseudo_family_ids <- getFromNamespace(".x_pseudo_family_ids", test_pkg_name())

# Frozen fixed top-K counterexample (design section 4.6.5.4): 1000 markers,
# AF = 0.49, error rate 0.001; true sire all 0, true dam all 2, offspring all
# 1, plus 12 heterozygous interfering sires. The true sire's PO is
# -19.7442189 and ranks 13th; the 12 interferers tie at 0.3992797 for rank 1.
make_po_counterexample <- function(n_marker = 1000L, n_interference = 12L) {
  ids <- c(
    "TRUE_SIRE", "TRUE_DAM",
    paste0("INTERFERENCE_", seq_len(n_interference)),
    "OFFSPRING", "OFFSPRING_2"
  )
  genotype <- matrix(
    NA_real_, nrow = length(ids), ncol = n_marker,
    dimnames = list(ids, paste0("m", seq_len(n_marker)))
  )
  genotype["TRUE_SIRE", ] <- 0
  genotype["TRUE_DAM", ] <- 2
  genotype[paste0("INTERFERENCE_", seq_len(n_interference)), ] <- 1
  genotype[c("OFFSPRING", "OFFSPRING_2"), ] <- 1
  genotype
}

interference_ids <- paste0("INTERFERENCE_", seq_len(12))
test_ids <- c("OFFSPRING", "OFFSPRING_2")

test_that("the scope switch defaults to full and accepts only known values", {
  old <- getOption("sibswift.x_scope")
  on.exit(options(sibswift.x_scope = old), add = TRUE)

  options(sibswift.x_scope = NULL)
  expect_identical(x_scope(), "full")
  expect_identical(x_scope("screened"), "screened")

  options(sibswift.x_scope = "screened")
  expect_identical(x_scope(), "screened")
  expect_identical(x_scope("full"), "full")

  options(sibswift.x_scope = "narrow")
  expect_error(x_scope(), "must be one of")
  expect_error(x_scope(NA_character_), "must be one of")
  expect_error(x_scope(c("full", "screened")), "must be one of")
})

test_that("the screen settings keep candidate defaults and reject bad values", {
  old <- options(
    sibswift.x_screen_top = NULL,
    sibswift.x_screen_slack = NULL,
    sibswift.x_screen_batch = NULL
  )
  on.exit(options(old), add = TRUE)

  defaults <- x_screen_settings()
  expect_identical(defaults$top, 10L)
  expect_identical(defaults$slack, 1)
  expect_identical(defaults$batch, 512L)

  options(sibswift.x_screen_top = 25L, sibswift.x_screen_slack = 0, sibswift.x_screen_batch = 32L)
  pinned <- x_screen_settings()
  expect_identical(pinned$top, 25L)
  expect_identical(pinned$slack, 0)
  expect_identical(pinned$batch, 32L)

  expect_error(x_screen_settings(top = 0L))
  expect_error(x_screen_settings(slack = -1))
  expect_error(x_screen_settings(batch = 0L))
})

test_that("single-parent PO reproduces the frozen counterexample ranks", {
  genotype <- make_po_counterexample()
  po <- parent_po(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", interference_ids),
    dam_ids = "TRUE_DAM",
    test_ids = test_ids,
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype)),
    backend = "R"
  )

  expect_equal(
    unname(po$sire["OFFSPRING", "TRUE_SIRE"]),
    -19.7442189,
    tolerance = 1e-8
  )
  expect_equal(
    unname(po$sire["OFFSPRING", interference_ids]),
    rep(0.3992797, 12),
    tolerance = 1e-8
  )
  # The dam side is the mirror image: all-2 dam against an all-1 offspring.
  expect_equal(
    unname(po$dam["OFFSPRING", "TRUE_DAM"]),
    20.1411040,
    tolerance = 1e-8
  )

  ranks <- rank(-po$sire["OFFSPRING", ], ties.method = "min")
  expect_equal(unname(ranks["TRUE_SIRE"]), 13)
  expect_true(all(ranks[interference_ids] == 1))
  expect_equal(unname(ranks[interference_ids]), rep(1, 12))
  expect_identical(rownames(po$sire), test_ids)
})

test_that("the compiled kernel agrees with the pure-R PO reference", {
  testthat::skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "compiled kernel not available"
  )
  genotype <- make_po_counterexample()
  arguments <- list(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", interference_ids),
    dam_ids = "TRUE_DAM",
    test_ids = test_ids,
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype))
  )
  reference <- do.call(parent_po, c(arguments, list(backend = "R")))
  compiled <- do.call(parent_po, c(arguments, list(backend = "cpp")))
  expect_equal(compiled$sire, reference$sire, tolerance = 1e-10)
  expect_equal(compiled$dam, reference$dam, tolerance = 1e-10)
})

test_that("an unobserved parent is left unrankable instead of scored as zero", {
  genotype <- make_po_counterexample()
  genotype <- rbind(genotype, UNOBSERVED_SIRE = rep(NA_real_, ncol(genotype)))
  po <- parent_po(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", "UNOBSERVED_SIRE"),
    dam_ids = "TRUE_DAM",
    test_ids = "OFFSPRING",
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype)),
    backend = "R"
  )
  expect_true(is.na(po$sire["OFFSPRING", "UNOBSERVED_SIRE"]))
  expect_true(is.finite(po$sire["OFFSPRING", "TRUE_SIRE"]))
})

test_that("retention keeps the top band, boundary ties, and unclear scores", {
  band <- matrix(
    c(10, 9, 8, 7.5, 6, 5),
    nrow = 1,
    dimnames = list("t1", paste0("p", 1:6))
  )
  retained <- po_retention(band, "sire", list(top = 2L, slack = 1.5, batch = 1L))
  expect_setequal(retained$rows$parent_id, paste0("p", 1:4))
  expect_identical(retained$summary$n_expanded, 2L)
  expect_equal(retained$summary$cutoff, 9)
  expect_equal(retained$summary$best_omitted, 6)
  expect_false("p5" %in% retained$rows$parent_id)

  ties <- matrix(
    c(5, 4, 4, 4, 3),
    nrow = 1,
    dimnames = list("t1", paste0("p", 1:5))
  )
  tied <- po_retention(ties, "sire", list(top = 2L, slack = 0, batch = 1L))
  expect_setequal(tied$rows$parent_id, paste0("p", 1:4))
  expect_equal(tied$rows$rank[tied$rows$parent_id %in% paste0("p", 2:4)], rep(2, 3))

  unclear <- matrix(
    c(Inf, 3, -Inf, NaN, 2, 1),
    nrow = 1,
    dimnames = list("t1", paste0("p", 1:6))
  )
  guarded <- po_retention(unclear, "sire", list(top = 1L, slack = 0, batch = 1L))
  expect_setequal(guarded$rows$parent_id, c("p1", "p2", "p3", "p4"))
  expect_identical(guarded$summary$n_unrankable, 3L)
  expect_equal(guarded$summary$best_omitted, 2)
  expect_true(all(guarded$rows$reason[guarded$rows$parent_id %in% c("p1", "p3", "p4")] == "unrankable"))
})

test_that("the first-round start alone omits the counterexample true sire", {
  genotype <- make_po_counterexample()
  settings <- list(top = 10L, slack = 1, batch = 512L)
  screened <- x_screen(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", interference_ids),
    dam_ids = "TRUE_DAM",
    test_ids = "OFFSPRING",
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype)),
    backend = "R",
    settings = settings
  )
  sire_rows <- screened$retained[screened$retained$role == "sire", ]
  expect_false("TRUE_SIRE" %in% sire_rows$parent_id)
  expect_setequal(sire_rows$parent_id, interference_ids)
  expect_identical(screened$summary$n_kept[screened$summary$role == "sire"], 12L)
  expect_equal(screened$summary$best_omitted[screened$summary$role == "sire"], -19.7442189, tolerance = 1e-8)

  wider <- x_screen(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", interference_ids),
    dam_ids = "TRUE_DAM",
    test_ids = "OFFSPRING",
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype)),
    backend = "R",
    settings = list(top = 20L, slack = 1, batch = 512L)
  )
  wider_rows <- wider$retained[wider$retained$role == "sire", ]
  expect_true("TRUE_SIRE" %in% wider_rows$parent_id)
  expect_identical(wider$summary$n_kept[wider$summary$role == "sire"], 13L)
})

test_that("batching tests does not change the retained rows", {
  genotype <- make_po_counterexample()
  arguments <- list(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", interference_ids),
    dam_ids = "TRUE_DAM",
    test_ids = test_ids,
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype)),
    backend = "R"
  )
  one <- do.call(x_screen, c(arguments, list(
    settings = list(top = 10L, slack = 1, batch = 512L)
  )))
  split <- do.call(x_screen, c(arguments, list(
    settings = list(top = 10L, slack = 1, batch = 1L)
  )))
  expect_identical(split$retained, one$retained)
  expect_identical(split$summary, one$summary)
  expect_identical(
    split$params[setdiff(names(split$params), "screen_batch")],
    one$params[setdiff(names(one$params), "screen_batch")]
  )
  expect_identical(split$params$screen_batch, 1L)
  expect_identical(one$params$screen_batch, 512L)
})

test_that("an unobserved parent stays in the retained rows of the screen", {
  genotype <- make_po_counterexample()
  genotype <- rbind(genotype, UNOBSERVED_SIRE = rep(NA_real_, ncol(genotype)))
  screened <- x_screen(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", "UNOBSERVED_SIRE"),
    dam_ids = "TRUE_DAM",
    test_ids = "OFFSPRING",
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype)),
    backend = "R",
    settings = list(top = 10L, slack = 1, batch = 512L)
  )
  rows <- screened$retained[
    screened$retained$role == "sire" & screened$retained$parent_id == "UNOBSERVED_SIRE",
  ]
  expect_identical(nrow(rows), 1L)
  expect_identical(rows$reason, "unrankable")
  expect_true(is.na(rows$score))
})

test_that("pseudo family IDs move aside when a reserved name collides", {
  ids <- pseudo_family_ids(
    c("s1", "s2"), "d1",
    reserved = c(".x_screen_sire:s1", ".x_screenx_sire:s1")
  )
  expect_false(any(ids %in% c(".x_screen_sire:s1", ".x_screenx_sire:s1")))
  expect_identical(anyDuplicated(ids), 0L)
  expect_length(ids, 3L)
})
