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
    expect_true(
      identical(got, case$result, num.eq = FALSE, single.NA = FALSE),
      info = paste(nm, "serial")
    )
    expect_identical(
      .fs_coordinate_bytes(got), .fs_coordinate_bytes(case$result),
      info = paste(nm, "serial bytes")
    )
  }
})

test_that("coordinate prefetch preserves accepted moves and early stops", {
  skip_without_fork()
  fixtures <- .fs_coordinate_fixture()
  for (workers in c(2L, 4L)) {
    for (nm in c("accepted", "accepted_memo", "guard", "repeated", "missing_fixed")) {
      case <- fixtures[[nm]]
      got <- .fs_coordinate_run(case, workers, "fork")
      expect_true(
        identical(got, case$result, num.eq = FALSE, single.NA = FALSE),
        info = paste(nm, "fork", workers)
      )
      expect_identical(
        .fs_coordinate_bytes(got), .fs_coordinate_bytes(case$result),
        info = paste(nm, "fork", workers, "bytes")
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
  expect_true(identical(serial, case$result, num.eq = FALSE, single.NA = FALSE))
  forked <- .fs_coordinate_run(case, 4L, "fork")
  expect_gte(calls, 1L)
  expect_true(identical(forked, case$result, num.eq = FALSE, single.NA = FALSE))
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
