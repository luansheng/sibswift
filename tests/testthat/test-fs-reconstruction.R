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
    sibswift_reconstruct_sibs(g, pairs = scope, verbose = FALSE)
  })
  for (i in 2:4) {
    expect_true(.fs_test_exact(.fs_test_without_pairs(results[[1]]), .fs_test_without_pairs(results[[i]])))
  }
  expect_s3_class(results[[1]], "sibswift_fs_reconstruction")
  expect_identical(names(results[[1]]), c(
    "schema_version", "package_version", "membership", "fs_groups",
    "hs_groups", "pairs", "diagnostics", "params"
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
    list(exact_max = 7L, split_exact_max = 16L, search = "unscreened", backend = "auto")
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
  omitted <- sibswift_reconstruct_sibs(g, verbose = FALSE)
  explicit <- sibswift_reconstruct_sibs(
    g, pairs = "fs", control = list(search = "unscreened"), n_cores = 2L, verbose = FALSE
  )
  expect_true(.fs_test_exact(omitted, explicit))
  screened <- sibswift_reconstruct_sibs(g, control = list(search = "screened"), verbose = FALSE)
  expect_identical(screened$params$control$search, "screened")
  expect_identical(screened$params$model$closure_policy, "screened")
  withr::local_options(sibswift.parallel_backend = "serial")
  for (workers in c(1L, 2L, 4L)) {
    requested <- sibswift_reconstruct_sibs(g, n_cores = workers, verbose = FALSE)
    expect_identical(requested$params$n_cores_requested, workers)
    expect_identical(requested$params$n_cores, 1L)
  }
})

test_that("frequency alignment and realized model controls are explicit", {
  g <- .fs_test_genotype()
  p <- stats::setNames(rep(.5, ncol(g)), colnames(g))
  a <- sibswift_reconstruct_sibs(g, p, verbose = FALSE)
  b <- sibswift_reconstruct_sibs(g, rev(p), verbose = FALSE)
  expect_identical(a, b)
  estimated <- sibswift_reconstruct_sibs(g, verbose = FALSE)
  expect_identical(a$membership, estimated$membership)
  expect_identical(estimated$params$population_af, colMeans(g) / 2)
  expect_identical(a$params$population_af_source, "supplied")
  expect_identical(estimated$params$population_af_source, "offspring_estimate")
  expect_identical(a$params$model$e, .001)
  expect_identical(a$params$model$delta, .001)
  expect_identical(a$params$model$floor_bits, 996)
  expect_identical(a$params$model$k_max, 1024L)
  expect_equal(nrow(a$params$model$cells), 7L)
  expect_identical(
    sibswift_reconstruct_sibs(g, control = list(exact_max = 0), verbose = FALSE)$params$control,
    list(exact_max = 0L, split_exact_max = 16L, search = "unscreened", backend = "auto")
  )
  expect_identical(sibswift_reconstruct_sibs(g[1, , drop = FALSE],
    control = list(exact_max = 9), verbose = FALSE
  )$params$control$exact_max, 9L)
  for (bad in list(
    unname(p), p[-1], c(p, extra = .5), stats::setNames(p, rep("M01", length(p))),
    stats::setNames(p, c("", names(p)[-1])), stats::setNames(p, c(NA, names(p)[-1])),
    replace(p, 1, Inf), replace(p, 1, NA), replace(p, 1, NaN), replace(p, 1, -.1),
    replace(p, 1, 1.1), as.character(p), matrix(p, 1L)
  )) {
    expect_error(sibswift_reconstruct_sibs(g, bad, verbose = FALSE), "population_af")
  }
  boundary <- matrix(c(0L, 0L, 2L, 2L), 2L, dimnames = list(c("01", "02"), c("a", "b")))
  expect_no_error(sibswift_reconstruct_sibs(boundary, c(b = 1, a = 0), verbose = FALSE))
})

test_that("a one-row genotype with missing markers can be filtered for SINGLE_INDIVIDUAL", {
  g <- matrix(
    c(NA, 0L, 2L, NA, 1L, NA), 1L,
    dimnames = list("one", paste0("M", 1:6))
  )
  af <- stats::setNames(rep(0.5, ncol(g)), colnames(g))
  keep <- !is.na(g[1, ])
  x <- sibswift_reconstruct_sibs(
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
  default <- sibswift_reconstruct_sibs(g, verbose = FALSE)
  expect_identical(default$params$control$split_exact_max, 16L)
  expect_identical(default$params$model$split_exact_max, 16L)
  explicit <- sibswift_reconstruct_sibs(
    g, control = list(split_exact_max = 16L), verbose = FALSE
  )
  expect_true(.fs_test_exact(default, explicit))

  disabled <- sibswift_reconstruct_sibs(
    g, control = list(split_exact_max = 0L), verbose = FALSE
  )
  expect_identical(disabled$params$control$split_exact_max, 0L)
  expect_identical(disabled$params$model$split_exact_max, 0L)

  capped <- sibswift_reconstruct_sibs(
    g, control = list(split_exact_max = 8L), verbose = FALSE
  )
  expect_identical(capped$params$control$split_exact_max, 8L)
  expect_identical(capped$params$model$split_exact_max, 8L)

  for (bad in list(-1, 1, 3, 17, NA, Inf, .5, TRUE, "16", c(16, 8))) {
    expect_error(
      sibswift_reconstruct_sibs(g, control = list(split_exact_max = bad), verbose = FALSE),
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
  expect_error(sibswift_reconstruct_sibs(g, mating_system = "one_to_many", verbose = FALSE), "unused argument")
  expect_error(sibswift_reconstruct_sibs(g, pairs = "confirmed", verbose = FALSE))
  expect_error(sibswift_reconstruct_sibs(g, control = list(closure_policy = "screened"), verbose = FALSE), "control")
  expect_error(sibswift_reconstruct_sibs(g, control = list(closure_workers = 2), verbose = FALSE), "control")
  for (workers in list(0, 3, 5, 7, 8, 15, 16, 17, 32, .5, NA, Inf, TRUE, "2", c(1, 2), NULL)) {
    expect_error(sibswift_reconstruct_sibs(g, n_cores = workers, verbose = FALSE), "n_cores")
  }
  for (search in list("exhaustive", "other", NA, TRUE, c("screened", "unscreened"))) {
    expect_error(sibswift_reconstruct_sibs(g, control = list(search = search), verbose = FALSE), "search")
  }
  for (control in list(
    list(other = 1), list(7), list(exact_max = 7, exact_max = 7),
    list(exact_max = NULL), list(exact_max = .5), list(exact_max = -1),
    list(exact_max = 10), list(exact_max = NA), list(exact_max = Inf),
    list(exact_max = TRUE), list(exact_max = c(1, 2)), list(exact_max = "7"), 7
  )) {
    expect_error(sibswift_reconstruct_sibs(g, control = control, verbose = FALSE), "control")
  }
  for (choice in list("FS", "other", NA, c("fs", "all"))) {
    expect_error(sibswift_reconstruct_sibs(g, pairs = choice, verbose = FALSE))
  }
  expect_error(sibswift_reconstruct_sibs(g, verbose = NA))
  for (value in c(-1, .5, 3, Inf, -Inf, NaN)) {
    bad <- g
    bad[1, 1] <- value
    expect_error(sibswift_reconstruct_sibs(bad, verbose = FALSE))
  }
  for (bad in list(unname(g), as.data.frame(g), matrix("0", 2, 2), matrix(0, 0, 1), matrix(0, 1, 0))) {
    expect_error(sibswift_reconstruct_sibs(bad, verbose = FALSE))
  }
  too_large <- matrix(
    0, 10000L, 1L,
    dimnames = list(paste0("I", seq_len(10000L)), "M1")
  )
  expect_error(sibswift_reconstruct_sibs(too_large), "capacity preflight")
})

test_that("single individuals and zero-group results have stable empty types", {
  g <- matrix(c(0L, 2L), 1L, dimnames = list('A""B', c("M,1", 'M"2')))
  for (scope in c("fs", "fs_hs", "all", "none")) {
    x <- sibswift_reconstruct_sibs(g, pairs = scope, n_cores = 2L, verbose = FALSE)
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
  expect_warning(z <- sibswift_reconstruct_sibs(two, verbose = FALSE), "Allele frequencies")
  expect_identical(nrow(z$fs_groups), 0L)
  expect_identical(z$pairs$relation_status, character())
  expect_identical(z$diagnostics$block_certificates, list())
  expect_identical(z$diagnostics$closure$log$iteration, integer())
})

test_that("HS projection requires confirmed pairs and never promotes unresolved comparisons", {
  g <- matrix(rep(c(0L, 1L, 2L), 4L), 3L, dimnames = list(c("A", "B", "C"), paste0("M", 1:4)))
  prepared <- .fs_prepare(g, stats::setNames(rep(.5, 4L), colnames(g)), list())
  core <- list(
    membership = data.frame(
      individual_id = c("A", "B", "C"), fs_group_id = c("FSG-0001", "", ""),
      hs_group_id = c("HSG-0001", "HSG-0001", "HSG-0002"),
      fs_status = c("FS", "U", "UNRESOLVED"), hs_status = c("HS", "HS", "UNRESOLVED"),
      stringsAsFactors = FALSE
    ),
    relations = c("HS", "UNRESOLVED", "UNRESOLVED"), pair_index = .fs_pair_index(3L),
    reasons = c("CONFIRMED_FS", "SINGLETON_WITHIN_BLOCK", "BLOCK_ABSTAINED"),
    blocks = list(), confirmation = list(block_status = list()), diagnostics = list()
  )
  x <- .fs_public_result(prepared, core, "fs_hs")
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
        sibswift_reconstruct_sibs(input, n_cores = workers, verbose = FALSE),
        "n_cores = 1L", fixed = TRUE
      )
    }
  }
  restore_core()
  assign("in_worker", FALSE, envir = .parallel_state)
  serial <- sibswift_reconstruct_sibs(g, n_cores = 1L, verbose = FALSE)
  expect_identical(serial$params$n_cores, 1L)
  assign("workers", 8L, envir = .parallel_state)
  one <- sibswift_reconstruct_sibs(single, n_cores = 2L, verbose = FALSE)
  expect_identical(one$params$n_cores, 1L)
  expect_identical(.parallel_state$workers, 8L)
  expect_error(sibswift_reconstruct_sibs(g, population_af = rep(0.5, ncol(g)), n_cores = 2L, verbose = FALSE))
  expect_identical(.parallel_state$workers, 8L)
})

test_that("permutation, double input and legacy saved-object methods remain deterministic", {
  g <- .fs_test_genotype()
  result <- sibswift_reconstruct_sibs(g, pairs = "all", verbose = FALSE)
  permutation <- c(6L, 1L, 4L, 3L, 2L, 5L)
  permuted <- sibswift_reconstruct_sibs(g[permutation, ], pairs = "all", verbose = FALSE)
  expect_identical(permuted$membership, result$membership[permutation, ] |> `rownames<-`(NULL))
  expect_identical(permuted$fs_groups, result$fs_groups)
  expect_identical(permuted$hs_groups, result$hs_groups)
  expect_identical(permuted$pairs, result$pairs)
  expect_identical(permuted$diagnostics, result$diagnostics)
  double <- g
  storage.mode(double) <- "double"
  expect_identical(sibswift_reconstruct_sibs(double, pairs = "all", verbose = FALSE), result)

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
  result <- suppressWarnings(sibswift_reconstruct_sibs(g, verbose = FALSE))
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
  x <- suppressWarnings(sibswift_reconstruct_sibs(g, verbose = FALSE))
  expect_true(x$params$reduction_backend %in% c("R", "cpp_fs_reduction"))
  expect_identical(x$params$backend_requested, "auto")
  expect_identical(x$params$native_status$requested, "auto")
  expect_identical(x$params$native_status$dispatch, x$params$reduction_backend)
  expect_null(x$params$native_status$probes$pair$pointer)
  expect_null(x$params$native_status$probes$pair$key)
  expect_null(x$params$native_status$probes$split$pointer)
  expect_true(nzchar(x$params$native_status$reason))
  r <- suppressWarnings(sibswift_reconstruct_sibs(g, control = list(backend = "R"), verbose = FALSE))
  expect_identical(r$params$reduction_backend, "R")
  expect_identical(r$params$backend_requested, "R")
  expect_identical(r$params$native_status$reason, "backend_requested_R")
  expect_identical(r$params$control$backend, "R")
  expect_error(
    sibswift_reconstruct_sibs(g, control = list(backend = "gpu"), verbose = FALSE),
    "backend"
  )
  expect_identical(.fs_config(7L, 1024L)$block_eval_budget, 20480L)
  expect_identical(.fs_config(7L)$block_eval_budget, 15000L)
  y <- suppressWarnings(sibswift_reconstruct_sibs(g, control = list(block_eval_budget = 100L), verbose = FALSE))
  expect_identical(y$params$control$block_eval_budget, 100L)
  expect_error(
    sibswift_reconstruct_sibs(g, control = list(block_eval_budget = 0L), verbose = FALSE),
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
  expect_identical(validate_sibswift_result(fs_hs), fs_hs)
})
