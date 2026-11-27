# FS-060: coordinate fixed-snapshot prefetch regressions.

.fs_coordinate_fixture <- function() {
  readRDS(testthat::test_path("fixtures", "fs-coordinate-reference.rds"))
}

.fs_coordinate_run <- function(case, workers, backend, use_memo = case$memo) {
  old <- options(sibswift.parallel_backend = backend)
  on.exit(options(old), add = TRUE)
  prepared <- .fs_prepare(
    case$g, case$p, list(search = "screened"), pairs = "fs_hs", n_cores = 1L
  )
  cfg <- case$cfg
  cfg$closure_workers <- as.integer(workers)
  tab <- .fs_stirling_table(nrow(case$g), cfg$k_max)
  kern <- .fs_kernels(
    prepared$p, nrow(case$g), cfg$e, cfg$delta, cfg$floor_bits, prepared$codes
  )
  kern$max_individuals <- cfg$max_individuals
  pm <- .fs_pair_lookup(kern)
  pool <- list(i = case$pool_i, j = case$pool_j)
  single <- .fs_single_ll(kern)
  sub_set <- function(g) pm$llFS[g, g, drop = FALSE] - pm$llHS[g, g, drop = FALSE]
  blocks <- lapply(
    seq_len(nrow(case$g)),
    function(i) .fs_refine(kern, i, sub_set(i), cfg, tab)
  )
  memo <- if (isTRUE(use_memo)) .fs_refinement_memo(kern, cfg, tab, sub_set) else NULL
  .fs_coordinate(
    blocks, kern, pool, sub_set, cfg, tab, nrow(case$g), single,
    refine_memo = memo
  )
}

.fs_coordinate_bytes <- function(x) writeBin(serialize(x, NULL, version = 3L), raw())

test_that("coordinate serial and prefetch paths match the accepted object", {
  fixtures <- .fs_coordinate_fixture()
  for (nm in names(fixtures)) {
    case <- fixtures[[nm]]
    got <- .fs_coordinate_run(case, 1L, "serial")
    expect_fs_coord(got, case$result, info = paste(nm, "serial"))
  }
})

test_that("coordinate prefetch preserves accepted moves and early stops", {
  skip_without_fork()
  fixtures <- .fs_coordinate_fixture()
  for (workers in c(2L, 4L)) {
    for (nm in c("accepted", "accepted_memo", "guard", "repeated", "missing_fixed")) {
      case <- fixtures[[nm]]
      got <- .fs_coordinate_run(case, workers, "fork")
      expect_fs_coord(
        got, case$result, info = paste(nm, "fork", workers)
      )
    }
  }
  expect_identical(fixtures$guard$result$stop_reason, "guard_cap")
})

test_that("coordinate prefetch is called only with a worker budget", {
  skip_without_fork()
  case <- .fs_coordinate_fixture()$accepted
  original <- getFromNamespace(".fs_coordinate_prefetch", test_pkg_name())
  calls <- 0L
  testthat::local_mocked_bindings(
    .fs_coordinate_prefetch = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = test_pkg_name()
  )
  serial <- .fs_coordinate_run(case, 1L, "serial")
  expect_identical(calls, 0L)
  expect_fs_coord(serial, case$result, info = "serial")
  forked <- .fs_coordinate_run(case, 4L, "fork")
  expect_gte(calls, 1L)
  expect_fs_coord(forked, case$result, info = "fork 4")
})

test_that("coordinate prefetch stays serial under PSOCK", {
  case <- .fs_coordinate_fixture()$accepted
  original <- getFromNamespace(".fs_coordinate_prefetch", test_pkg_name())
  calls <- 0L
  testthat::local_mocked_bindings(
    .fs_coordinate_prefetch = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = test_pkg_name()
  )
  withr::local_options(sibswift.parallel_backend = "psock")
  got <- .fs_coordinate_run(case, 4L, "psock")
  expect_identical(calls, 0L)
  expect_fs_coord(got, case$result, info = "psock 4")
})

test_that("coordinate prefetch negative control detects a real-path change", {
  fixtures <- .fs_coordinate_fixture()
  altered <- .fs_coordinate_run(fixtures$guard, 1L, "serial")
  expect_false(identical(
    altered, fixtures$accepted$result, num.eq = FALSE, single.NA = FALSE
  ))
  bad <- fixtures$accepted$result
  bad$moves[[1L]]$delta <- bad$moves[[1L]]$delta +
    abs(bad$moves[[1L]]$delta) * .Machine$double.eps
  expect_false(identical(bad, fixtures$accepted$result, num.eq = FALSE, single.NA = FALSE))
  expect_false(identical(
    .fs_coordinate_bytes(bad), .fs_coordinate_bytes(fixtures$accepted$result)
  ))
})

test_that("coordinate fixture contract is strict except bounded numeric leaves", {
  reference <- .fs_coordinate_fixture()$accepted$result
  expect_null(.fs_coord_diff(reference, reference))

  bad_index <- reference
  bad_index$blocks[[1L]]$nb <- bad_index$blocks[[1L]]$nb + 1L
  expect_match(
    .fs_coord_diff(bad_index, reference),
    "blocks[[1]]$nb is not identical",
    fixed = TRUE
  )

  bad_structure <- reference
  names(bad_structure$blocks[[1L]])[[1L]] <- "member_ids"
  expect_match(
    .fs_coord_diff(bad_structure, reference),
    "blocks[[1]] field names differ",
    fixed = TRUE
  )

  bad_path_kb <- reference
  bad_path_kb$blocks[[1L]]$path$kb[[1L]] <-
    bad_path_kb$blocks[[1L]]$path$kb[[1L]] + 1L
  expect_match(
    .fs_coord_diff(bad_path_kb, reference),
    "blocks[[1]]$path$kb is not identical",
    fixed = TRUE
  )

  bad_leaf <- reference
  leaf_scale <- max(1, abs(reference$blocks[[1L]]$ll))
  bad_leaf$blocks[[1L]]$ll <- bad_leaf$blocks[[1L]]$ll +
    65 * .Machine$double.eps * leaf_scale
  leaf_message <- .fs_coord_diff(bad_leaf, reference)
  expect_match(leaf_message, "blocks[[1]]$ll differs by", fixed = TRUE)
  expect_match(leaf_message, "ULP:", fixed = TRUE)
  expect_match(leaf_message, " vs ", fixed = TRUE)

  bad_dl <- reference
  bad_dl$DL <- bad_dl$DL + 1e-9
  expect_match(.fs_coord_diff(bad_dl, reference), "DL differs by", fixed = TRUE)

  bad_move <- reference
  bad_move$moves[[1L]]$decision <- "reject"
  expect_match(.fs_coord_diff(bad_move, reference),
               "decision")

  bad_delta <- reference
  delta_scale <- max(1, abs(reference$moves[[1L]]$delta))
  bad_delta$moves[[1L]]$delta <- bad_delta$moves[[1L]]$delta +
    129 * .Machine$double.eps * delta_scale
  expect_match(.fs_coord_diff(bad_delta, reference), "delta")

  observed_delta <- reference
  observed_delta$moves[[1L]]$delta <- observed_delta$moves[[1L]]$delta +
    92 * .Machine$double.eps * delta_scale
  expect_null(.fs_coord_diff(observed_delta, reference))
})

test_that("coordinate fixture accepts observed Mac leaf and final DL ULPs", {
  reference <- .fs_coordinate_fixture()$accepted$result
  observed <- reference
  bump <- function(x, ulps) {
    x + ulps * .Machine$double.eps * pmax(1, abs(x))
  }
  block <- observed$blocks[[1L]]
  block$ll <- bump(block$ll, 1.679)
  block$bits <- bump(block$bits, 1.626)
  block$ll_hs <- bump(block$ll_hs, 1.679)
  block$bits_hs <- bump(block$bits_hs, 1.626)
  block$ll_fs <- bump(block$ll_fs, 1.679)
  block$bits_fs <- bump(block$bits_fs, 1.626)
  block$path$ll[[1L]] <- bump(block$path$ll[[1L]], 1.679)
  block$path$bits[[1L]] <- bump(block$path$bits[[1L]], 1.626)
  observed$blocks[[1L]] <- block
  observed$DL <- bump(observed$DL, 1.592)
  expect_null(.fs_coord_diff(observed, reference))
})
