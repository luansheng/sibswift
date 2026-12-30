.fs_test_genotype <- function() {
  matrix(rep(c(0L, 0L, 0L, 2L, 2L, 2L), 40L), 6L,
    dimnames = list(c('z,"', "a", "b", "d", "e", "c"), sprintf("M%02d", 1:40))
  )
}

.fs_test_without_pairs <- function(x) {
  x$pairs <- NULL
  x$params$pairs <- NULL
  x$params$capacity <- NULL
  x
}

.fs_test_exact <- function(a, b) {
  identical(a, b, num.eq = FALSE, single.NA = FALSE) &&
    identical(serialize(a, NULL, version = 2L), serialize(b, NULL, version = 2L))
}

test_that("the unified public API preserves science across pair choices", {
  g <- .fs_test_genotype()
  results <- lapply(c("fs", "fs_hs", "all", "none"), function(scope) {
    reconstruct_sibships(g, pairs = scope, verbose = FALSE)
  })
  for (i in 2:4) {
    expect_true(.fs_test_exact(.fs_test_without_pairs(results[[1]]), .fs_test_without_pairs(results[[i]])))
  }
  expect_s3_class(results[[1]], "sibswift_fs_reconstruction")
  expect_identical(names(results[[1]]), c(
    "schema_version", "package_version", "membership", "fs_groups",
    "hs_groups", "family_partition", "pairs", "diagnostics", "params"
  ))
  expect_identical(
    names(results[[1]]$membership),
    c("individual_id", "fs_group_id", "fs_status", "reason", "hs_group_id", "hs_status")
  )
  expect_identical(results[[1]]$membership$individual_id, rownames(g))
  expect_identical(nrow(results[[1]]$fs_groups), 2L)
  expect_identical(nrow(results[[1]]$hs_groups), 0L)
  expect_identical(results[[1]]$pairs, results[[2]]$pairs)
  expect_identical(nrow(results[[2]]$pairs), 6L)
  expect_identical(nrow(results[[3]]$pairs), 15L)
  expect_null(results[[4]]$pairs)
  expect_identical(sum(results[[3]]$pairs$relation_status == "FS"), 6L)
  expect_identical(sum(results[[3]]$pairs$relation_status == "NOT_ASSERTED"), 9L)
  expect_false(any(results[[3]]$pairs$relation_status == "HS"))
  fs_subset <- results[[3]]$pairs[results[[3]]$pairs$relation_status == "FS", ]
  rownames(fs_subset) <- NULL
  expect_identical(results[[1]]$pairs, fs_subset)
  canonical <- sort(rownames(g))
  index <- .fs_pair_index(length(canonical))
  expect_identical(results[[3]]$pairs$id1, canonical[index$i])
  expect_identical(results[[3]]$pairs$id2, canonical[index$j])
  expect_identical(results[[1]]$schema_version, 1L)
  expect_false(any(c("schema_version", "package_version") %in% names(results[[1]]$params)))
  expect_identical(
    results[[1]]$params$control,
    list(exact_max = 7L, split_exact_max = 16L, search = "unscreened", backend = "cpp")
  )
  expect_identical(results[[1]]$params$model$closure_policy, "exhaustive")
  expect_identical(results[[1]]$params$n_cores_requested, 2L)
  expect_identical(results[[1]]$params$n_cores, 1L)
  expect_output(
    print(results[[1]]),
    "2 model-accepted FS groups, 0 block-inferred shared-parent groups",
    fixed = TRUE
  )
  expect_identical(summary(results[[1]])$n_fs_groups, 2L)
  expect_identical(summary(results[[1]])$n_hs_groups, 0L)
})

test_that("explicit defaults and screened search are independent of pairs and workers", {
  g <- .fs_test_genotype()
  omitted <- reconstruct_sibships(g, verbose = FALSE)
  explicit <- reconstruct_sibships(
    g, pairs = "fs", control = list(search = "unscreened"), n_cores = 2L, verbose = FALSE
  )
  expect_true(.fs_test_exact(omitted, explicit))
  screened <- reconstruct_sibships(g, control = list(search = "screened"), verbose = FALSE)
  expect_identical(screened$params$control$search, "screened")
  expect_identical(screened$params$model$closure_policy, "screened")
  withr::local_options(sibswift.parallel_backend = "serial")
  for (workers in c(1L, 2L, 3L, 4L, 8L)) {
    requested <- reconstruct_sibships(g, n_cores = workers, verbose = FALSE)
    expect_identical(requested$params$n_cores_requested, workers)
    expect_identical(requested$params$n_cores, 1L)
  }
})

test_that("serial, fork and PSOCK preserve the five FS result fields", {
  set.seed(283)
  n <- 8L
  m <- 40L
  family <- rep_len(c(1L, 2L), n)
  p <- stats::runif(m, 0.22, 0.65)
  sire <- stats::rbinom(m, 2L, p)
  dams <- matrix(stats::rbinom(2L * m, 2L, rep(p, each = 2L)), 2L, m)
  g <- matrix(
    stats::rbinom(n * m, 1L, rep(sire / 2, each = n)) +
      matrix(stats::rbinom(n * m, 1L, as.vector(dams[family, ] / 2)), n),
    n
  )
  dimnames(g) <- list(sprintf("I%02d", seq_len(n)), sprintf("M%02d", seq_len(m)))
  p <- stats::setNames(p, colnames(g))
  core <- function(x) x[c("membership", "fs_groups", "hs_groups", "pairs", "diagnostics")]
  run <- function(backend, cores) {
    old <- options(sibswift.parallel_backend = backend)
    on.exit(options(old), add = TRUE)
    suppressWarnings(reconstruct_sibships(
      g, population_af = p, pairs = "all", n_cores = cores, verbose = FALSE
    ))
  }
  serial <- run("serial", 1L)
  # This public fixture has one effective closure task and compares values only.
  # Actual multi-worker execution is asserted in test-fs-closure.R.
  if (.parallel_can_fork()) {
    forked <- run("fork", 4L)
    expect_true(identical(core(serial), core(forked),
                          num.eq = FALSE, single.NA = FALSE))
  }
  psock <- run("psock", 4L)
  expect_true(identical(core(serial), core(psock),
                        num.eq = FALSE, single.NA = FALSE))
})

test_that("frequency alignment and realized model controls are explicit", {
  g <- .fs_test_genotype()
  p <- stats::setNames(rep(.5, ncol(g)), colnames(g))
  a <- reconstruct_sibships(g, p, verbose = FALSE)
  b <- reconstruct_sibships(g, rev(p), verbose = FALSE)
  expect_identical(a, b)
  estimated <- reconstruct_sibships(g, verbose = FALSE)
  expect_identical(a$membership, estimated$membership)
  expect_identical(estimated$params$population_af, colMeans(g) / 2)
  expect_identical(a$params$population_af_source, "supplied")
  expect_identical(estimated$params$population_af_source, "offspring_estimate")
  expect_identical(a$params$model$e, .01)
  expect_identical(a$params$model$delta, .001)
  expect_identical(a$params$model$floor_bits, 996)
  expect_identical(a$params$model$k_max, 1024L)
  expect_equal(nrow(a$params$model$cells), 7L)
  expect_identical(
    reconstruct_sibships(g, control = list(exact_max = 0), verbose = FALSE)$params$control,
    list(exact_max = 0L, split_exact_max = 16L, search = "unscreened", backend = "cpp")
  )
  expect_identical(reconstruct_sibships(g[1, , drop = FALSE],
    control = list(exact_max = 9), verbose = FALSE
  )$params$control$exact_max, 9L)
  for (bad in list(
    unname(p), p[-1], c(p, extra = .5), stats::setNames(p, rep("M01", length(p))),
    stats::setNames(p, c("", names(p)[-1])), stats::setNames(p, c(NA, names(p)[-1])),
    replace(p, 1, Inf), replace(p, 1, NA), replace(p, 1, NaN), replace(p, 1, -.1),
    replace(p, 1, 1.1), as.character(p), matrix(p, 1L)
  )) {
    expect_error(reconstruct_sibships(g, bad, verbose = FALSE), "population_af")
  }
  boundary <- matrix(c(0L, 0L, 2L, 2L), 2L, dimnames = list(c("01", "02"), c("a", "b")))
  expect_no_error(reconstruct_sibships(boundary, c(b = 1, a = 0), verbose = FALSE))
})

test_that("a one-row genotype with missing markers can be filtered for SINGLE_INDIVIDUAL", {
  g <- matrix(
    c(NA, 0L, 2L, NA, 1L, NA), 1L,
    dimnames = list("one", paste0("M", 1:6))
  )
  af <- stats::setNames(rep(0.5, ncol(g)), colnames(g))
  keep <- !is.na(g[1, ])
  x <- reconstruct_sibships(
    g[, keep, drop = FALSE],
    af[keep],
    pairs = "none",
    n_cores = 1L,
    verbose = FALSE
  )
  expect_identical(x$membership$reason, "SINGLE_INDIVIDUAL")
  expect_identical(x$membership$fs_status, "NOT_ASSERTED")
  expect_identical(x$membership$hs_status, "NOT_ASSERTED")
})

test_that("split_exact_max is recorded, defaults to 16, and supports disable or cap", {
  g <- .fs_test_genotype()
  default <- reconstruct_sibships(g, verbose = FALSE)
  expect_identical(default$params$control$split_exact_max, 16L)
  expect_identical(default$params$model$split_exact_max, 16L)
  explicit <- reconstruct_sibships(
    g, control = list(split_exact_max = 16L), verbose = FALSE
  )
  expect_true(.fs_test_exact(default, explicit))

  disabled <- reconstruct_sibships(
    g, control = list(split_exact_max = 0L), verbose = FALSE
  )
  expect_identical(disabled$params$control$split_exact_max, 0L)
  expect_identical(disabled$params$model$split_exact_max, 0L)

  capped <- reconstruct_sibships(
    g, control = list(split_exact_max = 8L), verbose = FALSE
  )
  expect_identical(capped$params$control$split_exact_max, 8L)
  expect_identical(capped$params$model$split_exact_max, 8L)

  for (bad in list(-1, 1, 3, 17, NA, Inf, .5, TRUE, "16", c(16, 8))) {
    expect_error(
      reconstruct_sibships(g, control = list(split_exact_max = bad), verbose = FALSE),
      "split_exact_max"
    )
  }
})

test_that("split_exact_max caps the exhaustive family split", {
  set.seed(1)
  p <- stats::runif(96L, 0.2, 0.8)
  sire <- stats::rbinom(96L, 2L, p)
  dam <- stats::rbinom(96L, 2L, p)
  codes <- t(vapply(1:12, function(i) {
    1L + stats::rbinom(96L, 1L, sire / 2) + stats::rbinom(96L, 1L, dam / 2)
  }, integer(96L)))
  cfg8 <- .fs_config(split_exact_max = 8L)
  tab <- .fs_stirling_table(12L, cfg8$k_max)
  kern <- .fs_kernels(p, 12L, cfg8$e, cfg8$delta, cfg8$floor_bits, codes)
  block <- list(members = 1:12, families = list(1:12), nb = 12L, kb = 1L, bits = 0)
  expect_null(.fs_best_family_split(kern, block, 1L, tab, cfg8))

  cfg16 <- .fs_config(split_exact_max = 16L)
  expect_false(is.null(.fs_best_family_split(kern, block, 1L, tab, cfg16)))
})

test_that("invalid inputs and obsolete controls fail clearly", {
  g <- .fs_test_genotype()
  expect_false(exists("sibswift_reconstruct_fs", envir = asNamespace("sibswift"), inherits = FALSE))
  expect_error(reconstruct_sibships(g, mating_system = "one_to_many", verbose = FALSE), "unused argument")
  expect_error(reconstruct_sibships(g, pairs = "confirmed", verbose = FALSE))
  expect_error(reconstruct_sibships(g, control = list(closure_policy = "screened"), verbose = FALSE), "control")
  expect_error(reconstruct_sibships(g, control = list(closure_workers = 2), verbose = FALSE), "control")
  for (workers in list(0, -1, .5, NA, Inf, TRUE, "2", c(1, 2), NULL)) {
    expect_error(reconstruct_sibships(g, n_cores = workers, verbose = FALSE), "n_cores")
  }
  for (search in list("exhaustive", "other", NA, TRUE, c("screened", "unscreened"))) {
    expect_error(reconstruct_sibships(g, control = list(search = search), verbose = FALSE), "search")
  }
  for (control in list(
    list(other = 1), list(7), list(exact_max = 7, exact_max = 7),
    list(exact_max = NULL), list(exact_max = .5), list(exact_max = -1),
    list(exact_max = 10), list(exact_max = NA), list(exact_max = Inf),
    list(exact_max = TRUE), list(exact_max = c(1, 2)), list(exact_max = "7"), 7
  )) {
    expect_error(reconstruct_sibships(g, control = control, verbose = FALSE), "control")
  }
  for (choice in list("FS", "other", NA, c("fs", "all"))) {
    expect_error(reconstruct_sibships(g, pairs = choice, verbose = FALSE))
  }
  expect_error(reconstruct_sibships(g, verbose = NA))
  for (value in c(-1, .5, 3, Inf, -Inf, NaN)) {
    bad <- g
    bad[1, 1] <- value
    expect_error(reconstruct_sibships(bad, verbose = FALSE))
  }
  for (bad in list(unname(g), as.data.frame(g), matrix("0", 2, 2), matrix(0, 0, 1), matrix(0, 1, 0))) {
    expect_error(reconstruct_sibships(bad, verbose = FALSE))
  }
  too_large <- matrix(
    0, 10000L, 1L,
    dimnames = list(paste0("I", seq_len(10000L)), "M1")
  )
  expect_error(
    reconstruct_sibships(
      too_large, control = list(max_individuals = 9999L), verbose = FALSE
    ),
    "capacity preflight"
  )
})

test_that("single individuals and zero-group results have stable empty types", {
  g <- matrix(c(0L, 2L), 1L, dimnames = list('A""B', c("M,1", 'M"2')))
  for (scope in c("fs", "fs_hs", "all", "none")) {
    x <- reconstruct_sibships(g, pairs = scope, n_cores = 2L, verbose = FALSE)
    expect_identical(x$membership$individual_id, rownames(g))
    expect_identical(x$membership$fs_status, "NOT_ASSERTED")
    expect_identical(x$membership$hs_status, "NOT_ASSERTED")
    expect_identical(x$membership$reason, "SINGLE_INDIVIDUAL")
    expect_identical(x$params$n_cores_requested, 2L)
    expect_identical(x$params$n_cores, 1L)
    expect_identical(nrow(x$fs_groups), 0L)
    expect_identical(x$fs_groups$n_members, integer())
    expect_identical(x$hs_groups$hs_group_id, character())
    expect_identical(x$hs_groups$n_members, integer())
    if (scope == "none") {
      expect_null(x$pairs)
    } else {
      expect_identical(x$pairs$id1, character())
      expect_identical(x$pairs$relation_status, character())
    }
  }
  two <- g[c(1, 1), , drop = FALSE]
  rownames(two) <- c("001", "002")
  expect_warning(z <- reconstruct_sibships(two, verbose = FALSE), "Allele frequencies")
  expect_identical(nrow(z$fs_groups), 0L)
  expect_identical(z$pairs$relation_status, character())
  expect_identical(z$diagnostics$block_certificates, list())
  expect_identical(z$diagnostics$closure$log$iteration, integer())
})

test_that("HS projection requires confirmed pairs and never promotes unresolved comparisons", {
  g <- matrix(rep(c(0L, 1L, 2L), 4L), 3L, dimnames = list(c("A", "B", "C"), paste0("M", 1:4)))
  prepared <- .fs_prepare(g, stats::setNames(rep(.5, 4L), colnames(g)), list())
  b1 <- list(members = 1:2, nb = 2L, kb = 2L, families = list(1L, 2L))
  b2 <- list(members = 3L, nb = 1L, kb = 1L, families = list(3L))
  core <- list(
    membership = data.frame(
      individual_id = c("A", "B", "C"), fs_group_id = c("", "", ""),
      hs_group_id = c("HSG-0001", "HSG-0001", "HSG-0002"),
      fs_status = c("U", "U", "UNRESOLVED"), hs_status = c("HS", "HS", "UNRESOLVED"),
      stringsAsFactors = FALSE
    ),
    relations = c("HS", "UNRESOLVED", "UNRESOLVED"), pair_index = .fs_pair_index(3L),
    reasons = c("SINGLETON_WITHIN_BLOCK", "SINGLETON_WITHIN_BLOCK", "BLOCK_ABSTAINED"),
    blocks = list(b1, b2),
    confirmation = list(
      abstained = c(FALSE, TRUE), family_status = list(c(TRUE, TRUE), TRUE),
      block_status = list(list(margin = 0), list(margin = 0))
    ),
    diagnostics = list()
  )
  x <- .fs_public_result(prepared, core, "fs_hs")
  expect_identical(validate_result_object(x), x)
  expect_identical(x$pairs, data.frame(id1 = "A", id2 = "B", relation_status = "HS", stringsAsFactors = FALSE))
  expect_identical(x$hs_groups, data.frame(hs_group_id = "HSG-0001", n_members = 2L, stringsAsFactors = FALSE))
  expect_identical(x$membership$hs_status, c("HS", "HS", "UNRESOLVED"))
  expect_identical(x$membership$hs_group_id, c("HSG-0001", "HSG-0001", ""))
  all <- .fs_public_result(prepared, core, "all")
  expect_identical(all$pairs$relation_status, c("HS", "UNRESOLVED", "UNRESOLVED"))
  core$relations <- c("FS", "UNRESOLVED", "UNRESOLVED")
  lone <- .fs_public_result(prepared, core, "all")
  expect_identical(nrow(lone$hs_groups), 0L)
  expect_false(any(lone$membership$hs_status == "HS"))
  expect_false(any(lone$pairs$relation_status == "HS"))
})

test_that("lazy HS projection matches the full pair-relation path on random memberships", {
  reference <- function(mem) {
    index <- .fs_pair_index(nrow(mem))
    relations <- .fs_derive_relations(mem, index$i, index$j)
    hs <- relations == "HS"
    participants <- unique(c(index$i[hs], index$j[hs]))
    group_id <- rep("", nrow(mem))
    group_id[participants] <- mem$hs_group_id[participants]
    groups <- data.frame(hs_group_id = character(), n_members = integer(), stringsAsFactors = FALSE)
    for (label in unique(group_id[participants])) {
      groups[nrow(groups) + 1L, ] <- list(label, sum(group_id == label))
    }
    list(participants = participants, groups = groups)
  }
  for (n in 1:12) {
    for (seed in 1:20) {
      set.seed(seed)
      mem <- data.frame(
        fs_group_id = ifelse(
          stats::runif(n) < .25, "",
          paste0("F", sample.int(3L, n, replace = TRUE))
        ),
        hs_group_id = ifelse(
          stats::runif(n) < .2, "",
          paste0("H", sample.int(3L, n, replace = TRUE))
        ),
        fs_status = sample(c("FS", "U", "UNRESOLVED"), n, replace = TRUE),
        hs_status = sample(c("HS", "U", "UNRESOLVED"), n, replace = TRUE),
        stringsAsFactors = FALSE
      )
      expected <- reference(mem)
      actual <- .fs_hs_public_groups(mem)
      expect_identical(sort(actual$participants), sort(expected$participants))
      expect_identical(actual$groups, expected$groups)
    }
  }
})

test_that("lazy HS projection scales to many small groups without changing row order", {
  n <- 9998L
  mem <- data.frame(
    fs_group_id = "",
    hs_group_id = paste0("H", rep(seq_len(n / 2L), each = 2L)),
    fs_status = "U",
    hs_status = "HS",
    stringsAsFactors = FALSE
  )
  value <- .fs_hs_public_groups(mem)
  expect_identical(value$participants, seq_len(n))
  expect_identical(value$groups$hs_group_id, paste0("H", seq_len(n / 2L)))
  expect_identical(value$groups$n_members, rep(2L, n / 2L))
  expect_identical(names(attributes(value$groups)), c("names", "row.names", "class"))
})

test_that("lazy and explicit relations are interchangeable for every pair mode", {
  g <- .fs_test_genotype()
  prepared <- .fs_prepare(g, NULL, list(), pairs = "all", n_cores = 1L)
  core <- .fs_reconstruct_core(prepared, g)
  expect_null(core$relations)
  expect_null(core$pair_index)
  index <- .fs_pair_index(nrow(g))
  explicit <- core
  explicit$pair_index <- index
  explicit$relations <- .fs_derive_relations(core$membership, index$i, index$j)
  for (scope in c("none", "fs", "fs_hs", "all")) {
    lazy <- .fs_public_result(prepared, core, scope)
    full <- .fs_public_result(prepared, explicit, scope)
    expect_true(.fs_test_exact(lazy, full), info = paste("pair mode", scope))
  }
})

test_that("nested requests fail before core while serial routes and scope cleanup remain valid", {
  g <- .fs_test_genotype()
  single <- g[1L, , drop = FALSE]
  ns <- asNamespace("sibswift")
  original_marker <- .parallel_state$in_worker
  original_workers <- .parallel_state$workers
  on.exit({
    assign("in_worker", original_marker, envir = .parallel_state)
    assign("workers", original_workers, envir = .parallel_state)
  }, add = TRUE)
  original_core <- get(".fs_core", ns)
  restore_core <- function() {
    unlockBinding(".fs_core", ns)
    assign(".fs_core", original_core, ns)
    lockBinding(".fs_core", ns)
  }
  on.exit(restore_core(), add = TRUE)
  unlockBinding(".fs_core", ns)
  assign(".fs_core", function(...) stop("core work was reached"), ns)
  lockBinding(".fs_core", ns)
  assign("in_worker", TRUE, envir = .parallel_state)
  for (input in list(g, single)) {
    for (workers in c(2L, 4L)) {
      expect_error(
        reconstruct_sibships(input, n_cores = workers, verbose = FALSE),
        "n_cores = 1L", fixed = TRUE
      )
    }
  }
  restore_core()
  assign("in_worker", FALSE, envir = .parallel_state)
  serial <- reconstruct_sibships(g, n_cores = 1L, verbose = FALSE)
  expect_identical(serial$params$n_cores, 1L)
  assign("workers", 8L, envir = .parallel_state)
  one <- reconstruct_sibships(single, n_cores = 2L, verbose = FALSE)
  expect_identical(one$params$n_cores, 1L)
  expect_identical(.parallel_state$workers, 8L)
  expect_error(reconstruct_sibships(g, population_af = rep(0.5, ncol(g)), n_cores = 2L, verbose = FALSE))
  expect_identical(.parallel_state$workers, 8L)
})

test_that("permutation, double input and legacy saved-object methods remain deterministic", {
  g <- .fs_test_genotype()
  result <- reconstruct_sibships(g, pairs = "all", verbose = FALSE)
  permutation <- c(6L, 1L, 4L, 3L, 2L, 5L)
  permuted <- reconstruct_sibships(g[permutation, ], pairs = "all", verbose = FALSE)
  expect_identical(permuted$membership, result$membership[permutation, ] |> `rownames<-`(NULL))
  expect_identical(permuted$fs_groups, result$fs_groups)
  expect_identical(permuted$hs_groups, result$hs_groups)
  expect_identical(permuted$pairs, result$pairs)
  expect_identical(permuted$diagnostics, result$diagnostics)
  double <- g
  storage.mode(double) <- "double"
  expect_identical(reconstruct_sibships(double, pairs = "all", verbose = FALSE), result)

  old <- result
  old$groups <- old$fs_groups
  old$fs_groups <- NULL
  old$hs_groups <- NULL
  old$membership <- old$membership[1:4]
  old$schema_version <- NULL
  old$package_version <- NULL
  old$params$mating_system <- NULL
  expect_output(print(old), "sibswift full-sib reconstruction", fixed = TRUE)
  expect_identical(names(summary(old)), c(
    "n_individuals", "n_groups", "status_counts", "group_sizes", "stage_dl_bits", "frequency_source"
  ))
  legacy <- summary(old)
  expect_s3_class(legacy, "sibswift_reconstruction_summary")
  expect_null(legacy$n_fs_groups)
  expect_identical(legacy$n_groups, nrow(result$fs_groups))
  legacy_output <- capture.output(print(legacy))
  expect_true(any(grepl(
    sprintf(
      "%d model-accepted FS groups, 0 block-inferred shared-parent groups",
      legacy$n_groups
    ),
    legacy_output,
    fixed = TRUE
  )))
  expect_false(any(grepl("NULL", legacy_output, fixed = TRUE)))

  old$params$mating_system <- "one_to_many"
  old$groups <- result$fs_groups
  old$hs_groups <- result$hs_groups
  expect_output(print(old), "sibswift one-to-many reconstruction", fixed = TRUE)
  expect_identical(names(summary(old)), c(
    "n_individuals", "n_groups", "status_counts", "group_sizes", "stage_dl_bits", "frequency_source",
    "n_hs_groups", "hs_status_counts", "hs_group_sizes"
  ))
  legacy_many <- summary(old)
  expect_s3_class(legacy_many, "sibswift_reconstruction_summary")
  expect_identical(legacy_many$n_groups, nrow(result$fs_groups))
  expect_identical(legacy_many$n_hs_groups, nrow(result$hs_groups))
  expect_true(any(grepl(
    sprintf(
      "%d model-accepted FS groups, %d block-inferred shared-parent groups",
      legacy_many$n_groups, legacy_many$n_hs_groups
    ),
    capture.output(print(legacy_many)),
    fixed = TRUE
  )))
})

test_that("saved schema-2 objects use the current group-table methods", {
  g <- .fs_test_genotype()
  result <- suppressWarnings(reconstruct_sibships(g, verbose = FALSE))
  schema2 <- result
  schema2$schema_version <- NULL
  schema2$package_version <- NULL
  schema2$params$schema_version <- 2L
  schema2$params$mating_system <- NULL
  expect_output(
    print(schema2),
    "sibswift sibship reconstruction: 6 individuals, 2 model-accepted FS groups, 0 block-inferred shared-parent groups",
    fixed = TRUE
  )
  s <- summary(schema2)
  expect_identical(s$schema_version, 2L)
  expect_identical(s$n_individuals, 6L)
  expect_identical(s$n_fs_groups, nrow(result$fs_groups))
  expect_identical(s$n_hs_groups, nrow(result$hs_groups))
  expect_identical(s$fs_group_sizes, result$fs_groups$n_members)
  expect_identical(s$hs_group_sizes, result$hs_groups$n_members)
  expect_output(
    print(s),
    "sibswift reconstruction summary: 6 individuals, 2 model-accepted FS groups, 0 block-inferred shared-parent groups",
    fixed = TRUE
  )
  expect_false(any(grepl("NULL", capture.output(print(s)), fixed = TRUE)))
})

test_that("reconstruction records its reduction backend and realizes the stage-1 budget", {
  g <- .fs_test_genotype()
  x <- suppressWarnings(reconstruct_sibships(g, verbose = FALSE))
  expect_true(x$params$reduction_backend %in% c("R", "cpp_fs_reduction"))
  expect_identical(x$params$backend_requested, "cpp")
  expect_identical(x$params$native_status$requested, "cpp")
  expect_identical(x$params$native_status$dispatch, x$params$reduction_backend)
  expect_named(
    x$params$native_status$components$pair,
    c("eligible", "reason", "dispatch", "calls", "fallback")
  )
  expect_named(
    x$params$native_status$components$split,
    c("eligible", "reason", "dispatch", "calls", "fallback")
  )
  expect_named(x$params$native_status$calls,
               c("reduction", "pair", "split"))
  expect_true(is.integer(x$params$native_status$calls$reduction))
  expect_true(nzchar(x$params$native_status$reason))
  r <- suppressWarnings(reconstruct_sibships(g, control = list(backend = "R"), verbose = FALSE))
  expect_identical(r$params$reduction_backend, "R")
  expect_identical(r$params$backend_requested, "R")
  expect_identical(r$params$native_status$reason, "backend_requested_R")
  expect_identical(r$params$control$backend, "R")
  expect_error(
    reconstruct_sibships(g, control = list(backend = "gpu"), verbose = FALSE),
    "backend"
  )
  expect_identical(.fs_config(7L, 1024L)$block_eval_budget, 20480L)
  expect_identical(.fs_config(7L)$block_eval_budget, 15000L)
  y <- suppressWarnings(reconstruct_sibships(g, control = list(block_eval_budget = 100L), verbose = FALSE))
  expect_identical(y$params$control$block_eval_budget, 100L)
  expect_error(
    reconstruct_sibships(g, control = list(block_eval_budget = 0L), verbose = FALSE),
    "control"
  )
})

test_that("pairs = 'fs_hs' follows the public relation and membership states", {
  cfg <- .fs_config()
  tab <- .fs_stirling_table(14L, 1024L)
  codes <- matrix(1L, 14L, 50L)
  codes[2L, ] <- 3L
  codes[c(3L, 5L, 7L, 9L, 11L, 13L), ] <- 2L
  block <- list(members = 1:14, nb = 14L, kb = 2L,
                families = list(1:2, 3:14))
  kernels <- c(
    list(.fs_kernels(rep(.5, 50L), 14L, .001, .001, 996, codes)),
    lapply(seq_len(nrow(cfg$cells)), function(i) {
      .fs_kernels(rep(.5, 50L), 14L, cfg$cells$e[i],
                  cfg$cells$delta[i], Inf, codes)
    })
  )
  confirmed <- .fs_confirm_blocks(
    list(block), kernels, tab, cfg, 14L, sprintf("I%02d", 1:14)
  )
  g <- matrix(rep(c(0, 1, 2), length.out = 14L * 50L), 14L, 50L,
              dimnames = list(sprintf("I%02d", 1:14),
                              sprintf("M%02d", 1:50)))
  prepared <- .fs_prepare(g, NULL, list(), pairs = "fs", n_cores = 1L)
  pi <- .fs_pair_index(14L)
  relations <- .fs_derive_relations(
    confirmed$membership, pi$i, pi$j
  )
  core <- list(
    membership = confirmed$membership, relations = relations,
    pair_index = pi, reasons = rep("", 14L), blocks = list(block),
    confirmation = confirmed, diagnostics = list()
  )
  fs_hs <- .fs_public_result(prepared, core, "fs_hs")
  all <- .fs_public_result(prepared, core, "all")
  filtered <- all$pairs[all$pairs$relation_status %in% c("FS", "HS"), ,
                        drop = FALSE]
  rownames(filtered) <- NULL
  expect_identical(fs_hs$pairs, filtered)
  expect_identical(fs_hs$membership, all$membership)
  expect_identical(fs_hs$hs_groups, all$hs_groups)
  expect_identical(nrow(fs_hs$pairs), 0L)
  expect_identical(validate_result_object(fs_hs), fs_hs)
})

test_that("reconstruction uses the supplied error rate and evaluates distinct confirmation models", {
  genotype <- .fs_test_genotype()
  af <- stats::setNames(rep(0.5, ncol(genotype)), colnames(genotype))
  fit <- function(...) {
    reconstruct_sibships(genotype, af, "all", list(backend = "R"), FALSE, 1L, ...)
  }
  default <- fit()
  expect_identical(default, fit(error_rate = 0.01))
  expect_equal(nrow(default$diagnostics$confirmation_models), 6)
  explicit <- fit(error_rate = 0.03)
  expect_identical(explicit$params$model$e, 0.03)
  expect_identical(explicit$params$error_rate, 0.03)
  expect_identical(explicit$diagnostics$confirmation_models$e[[1L]], 0.03)
  expect_false(anyDuplicated(explicit$diagnostics$confirmation_models[c("e", "delta", "floor_bits")]) > 0L)
  for (bad in list(NULL, -0.01, 1, Inf, c(0.01, 0.03))) {
    expect_error(fit(error_rate = bad), "error_rate")
  }
  fs_test_require_reduction()
  fs_test_require_pair()
  expect_no_warning(
    native <- reconstruct_sibships(genotype, af, "all", verbose = FALSE, n_cores = 1L, error_rate = 0.03)
  )
  expect_identical(native$params$native_status$components$pair$dispatch, "cpp_fs_pair")
  expect_identical(native$params$native_status$components$pair$fallback, NA_character_)
  expect_identical(native$membership, explicit$membership)
  expect_identical(native$pairs, explicit$pairs)
})


test_that("family_partition separates family assignment from confirmation", {
  g <- .fs_test_genotype()
  scopes <- c("fs", "fs_hs", "none", "all")
  fits <- lapply(scopes, function(sc) {
    reconstruct_sibships(g, pairs = sc, verbose = FALSE, n_cores = 1L)
  })
  fp <- fits[[1]]$family_partition
  expect_identical(names(fp), c(
    "individual_id", "inferred_family_id", "family_sample_size",
    "evidence_status", "internal_block_id"
  ))
  expect_identical(fp$individual_id, fits[[1]]$membership$individual_id)
  for (f in fits[-1L]) expect_identical(f$family_partition, fp)

  mem <- fits[[1]]$membership
  conf <- mem$fs_status == "FS"
  expect_true(all(!is.na(fp$inferred_family_id[conf])))
  # Public FSG and inferred family ID form a strict bijection on FS rows.
  conf_fp <- unique(fp[conf, c("inferred_family_id")])
  expect_length(conf_fp, nrow(fits[[1]]$fs_groups))

  # Two different singleton rows never share one family ID.
  sgl <- fp$evidence_status %in% c("singleton_in_block", "singleton_unplaced")
  sgl_ids <- fp$inferred_family_id[sgl]
  expect_identical(anyDuplicated(sgl_ids), 0L)
  expect_true(all(fp$family_sample_size[sgl] == 1L))

  # Permuting input rows permutes family_partition identically to membership.
  perm <- rev(seq_len(nrow(g)))
  pfit <- reconstruct_sibships(g[perm, , drop = FALSE], pairs = "none", verbose = FALSE, n_cores = 1L)
  expect_identical(
    pfit$family_partition,
    fp[match(pfit$membership$individual_id, fp$individual_id), ] |>
      `rownames<-`(NULL)
  )
})

.fp_edge_core <- function(pairs = "none") {
  ids <- sprintf("E%02d", seq_len(8L))
  g <- matrix(rep(c(0L, 1L, 2L), length.out = 8L * 30L), 8L, 30L,
              dimnames = list(ids, sprintf("M%02d", 1:30)))
  prepared <- .fs_prepare(g, stats::setNames(rep(0.5, 30L), colnames(g)), list(),
                          pairs = pairs, n_cores = 1L)
  # Block 1 (non-abstained): singleton row 1 + failed family rows 2:3 (public HSG empty).
  b1 <- list(members = 1:3, nb = 3L, kb = 2L, families = list(1L, 2:3))
  # Block 2 (non-abstained): confirmed pair rows 4:5, lone-FS block (public hs_group_id empty).
  b2 <- list(members = 4:5, nb = 2L, kb = 1L, families = list(4:5))
  # Block 3 (abstained): unresolved pair rows 6:7.
  b3 <- list(members = 6:7, nb = 2L, kb = 1L, families = list(6:7))
  mem <- data.frame(
    individual_id = ids,
    fs_group_id = c("", "", "", "FSG-0001", "FSG-0001", "", "", ""),
    hs_group_id = c("H1", "H1", "H1", "H2", "H2", "H3", "H3", ""),
    fs_status = c("U", "UNRESOLVED", "UNRESOLVED", "FS", "FS", "UNRESOLVED", "UNRESOLVED", "U"),
    hs_status = c("HS", "HS", "HS", "HS", "HS", "UNRESOLVED", "UNRESOLVED", "U"),
    stringsAsFactors = FALSE
  )
  core <- list(
    membership = mem,
    relations = NULL, pair_index = NULL,
    reasons = c(
      "SINGLETON_WITHIN_BLOCK", "FAMILY_FAIL", "FAMILY_FAIL", "CONFIRMED_FS",
      "CONFIRMED_FS", "BLOCK_FAIL", "BLOCK_FAIL", "NO_SELECTED_BLOCK"
    ),
    blocks = list(b1, b2, b3),
    confirmation = list(
      abstained = c(FALSE, FALSE, TRUE),
      family_status = list(c(TRUE, FALSE), TRUE, FALSE),
      block_status = list(
        list(margin = 20, all_fam_margins = c(NA_real_, NA_real_)),
        list(margin = 30, all_fam_margins = 25),
        list(margin = NA_real_, all_fam_margins = NA_real_)
      )
    ),
    diagnostics = list()
  )
  list(prepared = prepared, core = core)
}

.fp_edge_core_result <- function(pairs = "none") {
  x <- .fp_edge_core(pairs)
  .fs_public_result(x$prepared, x$core, pairs)
}

test_that("family_partition handles edge blocks without splitting unresolved candidates", {
  res <- .fp_edge_core_result()
  expect_identical(validate_result_object(res), res)
  fp <- res$family_partition
  # Row 1: block singleton with public HSG hidden ("").
  expect_identical(res$membership$hs_group_id[1], "")
  expect_identical(fp$evidence_status[1], "singleton_in_block")
  expect_identical(fp$inferred_family_id[1], "FAM-000001")
  expect_false(is.na(fp$internal_block_id[1]))
  # Rows 2:3: unresolved candidate family is not split into singleton FAM IDs.
  expect_true(all(fp$evidence_status[2:3] == "unresolved"))
  expect_true(all(is.na(fp$inferred_family_id[2:3])))
  # Lone FS block has public hs_group_id "" but non-NA internal_block_id.
  expect_identical(res$membership$hs_group_id[4:5], c("", ""))
  expect_true(all(fp$evidence_status[4:5] == "model_accepted_FS"))
  expect_false(any(is.na(fp$internal_block_id[4:5])))
  # Row 8: unplaced singleton gets its own family ID and NA block ID.
  expect_identical(fp$evidence_status[8], "singleton_unplaced")
  expect_identical(fp$family_sample_size[8], 1L)
  expect_true(is.na(fp$internal_block_id[8]))

  one <- reconstruct_sibships(
    matrix(c(0L, 1L, 2L), 1L, dimnames = list("S1", c("M1", "M2", "M3"))),
    population_af = c(M1 = 0.5, M2 = 0.5, M3 = 0.5), verbose = FALSE, n_cores = 1L
  )
  expect_identical(nrow(one$family_partition), 1L)
  expect_identical(one$family_partition$evidence_status, "singleton_unplaced")
  expect_identical(one$family_partition$family_sample_size, 1L)
  expect_false(is.na(one$family_partition$inferred_family_id))
  expect_identical(validate_result_object(one), one)
})

test_that("family_partition validator rejects broken assignments and legacy missing field", {
  res <- .fp_edge_core_result()
  no_fp <- res
  no_fp$family_partition <- NULL
  expect_error(validate_result_object(no_fp), "family_partition")

  cases <- list()
  bad <- res
  bad$family_partition$family_sample_size[4] <- 5L
  cases[[length(cases) + 1L]] <- bad
  bad <- res
  bad$family_partition$inferred_family_id[2] <- "FAM-000099"
  cases[[length(cases) + 1L]] <- bad
  bad <- res
  bad$family_partition$inferred_family_id[1] <- bad$family_partition$inferred_family_id[8]
  cases[[length(cases) + 1L]] <- bad
  bad <- res
  bad$family_partition <- bad$family_partition[rev(seq_len(nrow(bad$family_partition))), ]
  cases[[length(cases) + 1L]] <- bad
  bad <- res
  bad$family_partition$evidence_status[8] <- "other"
  cases[[length(cases) + 1L]] <- bad
  bad <- res
  fp_size_num <- as.numeric(bad$family_partition$family_sample_size)
  bad$family_partition$family_sample_size <- fp_size_num
  cases[[length(cases) + 1L]] <- bad
  bad <- res
  bad$family_partition$extra <- 1L
  cases[[length(cases) + 1L]] <- bad
  for (obj in cases) expect_error(validate_result_object(obj), "family_partition")
})

test_that("family_partition rejects same-status singleton sharing and order stays fixed", {
  # Same-status block singletons sharing one family ID must be rejected.
  res <- .fp_edge_core_result()
  bad <- res
  # Make row 8 a block singleton in the same internal block as row 1.
  bad$family_partition$evidence_status[8] <- "singleton_in_block"
  bad$family_partition$internal_block_id[8] <- bad$family_partition$internal_block_id[1]
  bad$family_partition$inferred_family_id[8] <- bad$family_partition$inferred_family_id[1]
  bad$family_partition$family_sample_size[1] <- 2L
  bad$family_partition$family_sample_size[8] <- 2L
  bad$membership$reason[8] <- "SINGLETON_WITHIN_BLOCK"
  expect_error(validate_result_object(bad), "family_partition")

  # Same for singleton_unplaced units sharing one family ID (both size 2, block NA).
  res2 <- reconstruct_sibships(.fs_test_genotype(), pairs = "none", verbose = FALSE, n_cores = 1L)
  fp2 <- res2$family_partition
  u_idx <- which(fp2$evidence_status == "singleton_unplaced")
  if (length(u_idx) >= 2L) {
    b2 <- res2
    b2$family_partition$inferred_family_id[u_idx[2]] <-
      b2$family_partition$inferred_family_id[u_idx[1]]
    b2$family_partition$family_sample_size[u_idx] <- 2L
    expect_error(validate_result_object(b2), "family_partition")
  }

  # Reversing block order and family order in core does not change FAM/BLK labels.
  x <- .fp_edge_core()
  out1 <- .fs_family_partition_table(x$core, seq_len(nrow(x$core$membership)))
  core_rev <- x$core
  core_rev$blocks <- rev(core_rev$blocks)
  core_rev$confirmation$abstained <- rev(core_rev$confirmation$abstained)
  core_rev$confirmation$family_status <- rev(core_rev$confirmation$family_status)
  core_rev$confirmation$block_status <- rev(core_rev$confirmation$block_status)
  out2 <- .fs_family_partition_table(core_rev, seq_len(nrow(x$core$membership)))
  expect_identical(out1, out2)
})
