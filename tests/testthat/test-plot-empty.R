# ============================================================================
# test-plot-empty.R — base plotting contract for empty scores (CXR-5, P2)
#
# Empty scores = no finite value in the score vector that plotting consumes: the
# score matrix is N x 0, making each topk element a zero-row table, or rejected
# individuals make top1_log_bf / family_gap_log_score all NA. In that case the base
# branches of the three plotting functions must really draw to the device and
# return normally, not abort inside hist() / barplot() / plot() on range(). The
# cases assert the result of **real plotting calls** (errors, warnings, recorded
# plots on the device), not function objects or return-value types.
#
# The path where ggplot2 is unavailable is forced on machines that have ggplot2
# installed by mocking `.has_ggplot2()` (the same approach
# test-reconstruction.R uses for `.pair_openmp`), so CI really runs it
# without uninstalling ggplot2.
# ============================================================================

# Empty-score counterexample: 3 recorded families, 1 reference sibling each, 6 individuals
# of unknown origin. Result shape = score_matrix 21 x 0, each topk element with
# 0 rows, assignment all REJECT with all scores NA.
#
# After the 2026-10-10 ruling (design §2.5), empty scores have only one source
# left: "no scoreable candidate at all". Here `0P+1O` records are used (no known
# parent in the record, offspring with a reference sibling); they fall outside the
# research candidates of design §4.6.3, so the scoring set is empty. This used
# to use the counterexample "three `2P+0O` records, 0 reference siblings" -- those are
# scored for diagnostics as usual now (the matrix has 3 columns) and no longer
# give empty scores, so it was replaced.
.plot_empty_result <- function() {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3, n_snps = 160, n_offspring_per_family = 5,
    n_ref_sibs_per_family = 1, n_unknown = 6, n_unknown_families = 2, seed = 202
  ))
  test_ids <- c(
    grep("_OFF", rownames(sim$genotype), value = TRUE),
    grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  )
  list(
    result = suppressMessages(sibswift_assign(
      sim$genotype,
      parents = NULL, ref_sibs = sim$ref_sibs,
      test_ids = test_ids, backend = "R"
    )),
    test_ids = test_ids
  )
}

# Hand-built results covering score shapes beyond the real counterexample:
# zero-row assignment (n_rows = 0), rows present but all scores NA, and only one
# group with scores. n_topk controls the number of rows of the topk elements,
# so that plot_topk also has input.
.plot_fake_result <- function(n_rows, score = NA_real_, n_topk = 0L,
                              status = "REJECT") {
  ids <- if (n_rows > 0L) sprintf("T%02d", seq_len(n_rows)) else character(0)
  assignment <- data.frame(
    individual_id = ids,
    top1_log_bf = rep(score, length.out = n_rows),
    family_gap_log_score = rep(score, length.out = n_rows),
    status = rep(status, length.out = n_rows),
    stringsAsFactors = FALSE
  )
  topk <- stats::setNames(lapply(ids, function(id) {
    data.frame(
      family_id = if (n_topk > 0L) sprintf("FAM%03d", seq_len(n_topk)) else character(0),
      score = rep(score, length.out = n_topk),
      conflict = rep(0, length.out = n_topk),
      stringsAsFactors = FALSE
    )
  }), ids)
  structure(
    list(
      assignment = assignment, topk = topk,
      params = list(tau_known_bf = 1, tau_gap_bf = 0.5)
    ),
    class = "sibswift_result"
  )
}

# Call each plotting function in turn on a real pdf device, collecting errors /
# warnings / messages / recorded plots for each figure.
.plot_on_pdf <- function(calls, path) {
  grDevices::pdf(path, compress = FALSE)
  grDevices::dev.control("enable")
  on.exit(grDevices::dev.off(), add = TRUE)
  out <- lapply(calls, function(call) {
    errors <- NULL
    warnings <- messages <- character(0)
    record <- tryCatch(
      withCallingHandlers(
        {
          target <- asNamespace(test_pkg_name()) # nolint: object_usage_linter. # test helper in helper-package.R.
          do.call(get(call$fn, envir = target), call$args)
          grDevices::recordPlot()
        },
        warning = function(cnd) {
          warnings <<- c(warnings, conditionMessage(cnd))
          invokeRestart("muffleWarning")
        },
        message = function(cnd) {
          messages <<- c(messages, conditionMessage(cnd))
          invokeRestart("muffleMessage")
        }
      ),
      error = function(cnd) {
        errors <<- conditionMessage(cnd)
        NULL
      }
    )
    list(error = errors, warnings = warnings, messages = messages, record = record)
  })
  names(out) <- vapply(calls, function(call) call$fn, character(1))
  out
}

# The device really has this many pages (even an empty figure is one page).
.pdf_page_count <- function(path) {
  raw <- readBin(path, "raw", file.size(path))
  txt <- rawToChar(raw)
  length(regmatches(
    txt,
    gregexpr("/Type /Page[^s]", txt, useBytes = TRUE)
  )[[1L]])
}

# The three assertions for an empty figure, the same for all three functions: no
# error, no warning, one explanatory message, and "No plottable data" really
# drawn into the recorded plot on the device.
# nolint start: object_usage_linter. -- the assertions are only available at run
# time inside test_that; static analysis cannot see them
.expect_empty_plots <- function(out) {
  for (nm in names(out)) {
    expect_null(out[[nm]]$error)
    expect_length(out[[nm]]$warnings, 0L)
    expect_match(out[[nm]]$messages, "No finite score to plot", all = FALSE)
    expect_true(any(grepl(
      "No plottable data",
      paste(deparse(out[[nm]]$record), collapse = " "),
      fixed = TRUE
    )))
  }
}
# nolint end

test_that("the real empty-score result draws an empty figure on the base path", {
  fixture <- .plot_empty_result()
  # Preconditions of the counterexample (0-column score matrix / 0-row top-k /
  # all scores NA)
  expect_identical(
    dim(fixture$result$score_matrix), c(length(fixture$test_ids), 0L)
  )
  expect_identical(nrow(fixture$result$topk[[fixture$test_ids[1L]]]), 0L)
  expect_true(all(is.na(fixture$result$assignment$top1_log_bf)))

  local_mocked_bindings(.has_ggplot2 = function() FALSE, .package = test_pkg_name())
  path <- tempfile(fileext = ".pdf")
  on.exit(unlink(path), add = TRUE)
  out <- .plot_on_pdf(
    list(
      list(fn = "plot_score_distribution", args = list(fixture$result)),
      list(fn = "plot_topk", args = list(fixture$result, fixture$test_ids[1L])),
      list(fn = "plot_rejection_diagnostics", args = list(fixture$result))
    ),
    path
  )
  .expect_empty_plots(out)
  expect_identical(.pdf_page_count(path), 3L)
})

test_that("distribution and rejection-diagnostic plots with zero-row assignment do not error", {
  result <- .plot_fake_result(n_rows = 0L)
  local_mocked_bindings(.has_ggplot2 = function() FALSE, .package = test_pkg_name())
  path <- tempfile(fileext = ".pdf")
  on.exit(unlink(path), add = TRUE)
  # A zero-row result has no individuals, so plot_topk has no IDs to take; test
  # only these two functions
  out <- .plot_on_pdf(
    list(
      list(fn = "plot_score_distribution", args = list(result)),
      list(fn = "plot_rejection_diagnostics", args = list(result))
    ),
    path
  )
  .expect_empty_plots(out)
  expect_identical(.pdf_page_count(path), 2L)
})

test_that("with all scores NA (including top-k rows whose scores are NA), all three functions draw an empty figure", {
  result <- .plot_fake_result(n_rows = 4L, n_topk = 3L)
  local_mocked_bindings(.has_ggplot2 = function() FALSE, .package = test_pkg_name())
  path <- tempfile(fileext = ".pdf")
  on.exit(unlink(path), add = TRUE)
  out <- .plot_on_pdf(
    list(
      list(fn = "plot_score_distribution", args = list(result)),
      list(fn = "plot_topk", args = list(result, "T01")),
      list(fn = "plot_rejection_diagnostics", args = list(result))
    ),
    path
  )
  .expect_empty_plots(out)
  expect_identical(.pdf_page_count(path), 3L)
})

test_that("with only one group carrying scores, draw that group instead of degrading to an empty figure", {
  # Neither group is empty-scored: the assigned group has values, and the
  # rejected group is respectively "zero rows" and "rows present but all NA".
  # The latter also aborted in the old implementation on hist(NA, add = TRUE),
  # so pin it as well.
  cases <- list(
    list(
      fn = "plot_score_distribution",
      args = list(.plot_fake_result(3L, score = c(1, 2, 3), status = "ASSIGNED"))
    ),
    list(
      fn = "plot_score_distribution",
      args = list(.plot_fake_result(3L,
        score = c(1, 2, NA), status = c("ASSIGNED", "ASSIGNED", "REJECT")
      ))
    )
  )
  local_mocked_bindings(.has_ggplot2 = function() FALSE, .package = test_pkg_name())
  path <- tempfile(fileext = ".pdf")
  on.exit(unlink(path), add = TRUE)
  out <- .plot_on_pdf(cases, path)
  for (nm in names(out)) {
    expect_null(out[[nm]]$error)
    expect_length(out[[nm]]$warnings, 0L)
    expect_false(any(grepl(
      "No plottable data",
      paste(deparse(out[[nm]]$record), collapse = " "),
      fixed = TRUE
    )))
  }
  expect_identical(.pdf_page_count(path), 2L)
})

test_that("the three functions still return ggplot objects when ggplot2 is available", {
  skip_if_not_installed("ggplot2")
  has_ggplot2 <- getFromNamespace(".has_ggplot2", test_pkg_name())
  # The mock only takes effect inside the previous case's scope and should be
  # restored here
  expect_true(has_ggplot2())
  fixture <- .plot_empty_result()
  expect_s3_class(plot_score_distribution(fixture$result), "ggplot")
  expect_s3_class(plot_topk(fixture$result, fixture$test_ids[1L]), "ggplot")
  expect_s3_class(plot_rejection_diagnostics(fixture$result), "ggplot")
})
