# Load the sibswift package for testing
library(sibswift)

# The package name is written once in the tests. `test_check()` sets
# `TESTTHAT_PKG`; direct runs from a source tree fall back to the package name
# the helper file itself loads.
test_pkg_name <- function() {
  Sys.getenv("TESTTHAT_PKG", "sibswift")
}

test_pkg_ns <- function() {
  asNamespace(test_pkg_name())
}

# Native FS tests must distinguish a standard target from an environment that
# cannot run the compiled code at all. On Linux, macOS and Windows a failed
# admission, a missing pointer or a zero call count is an acceptance failure,
# not a green skip. Only a non-target platform or a test that deliberately
# mocks a missing capability may skip.
fs_test_target <- function() {
  sys <- Sys.info()[["sysname"]]
  length(sys) == 1L && !is.na(sys) && sys %in% c("Linux", "Darwin", "Windows")
}

fs_test_require <- function(ok, component, reason = NULL) {
  if (isTRUE(ok)) return(invisible(TRUE))
  detail <- if (length(reason) == 1L && !is.na(reason) && nzchar(reason)) {
    paste0(": ", reason)
  } else {
    ""
  }
  message <- paste0(
    "native ", component, " admission failed", detail
  )
  if (fs_test_target()) {
    testthat::fail(paste0(message, " (standard target platform)"))
  } else {
    testthat::skip(paste0(message, " (non-target platform)"))
  }
  invisible(FALSE)
}

fs_test_require_reduction <- function(check = .fs_fused_check()) {
  fs_test_require(isTRUE(check$eligible), "FS reduction", check$reason)
}

fs_test_require_pair <- function(capability = .fs_pair_capability()) {
  fs_test_require(isTRUE(capability$eligible), "FS pair", capability$reason)
}

fs_test_require_split <- function(capability = .fs_split_capability()) {
  fs_test_require(
    isTRUE(capability$eligible) && !is.null(capability$pointer),
    "FS split",
    capability$reason
  )
}

# The reduction tests exercise the native reduction independently of the pair
# and split kernels. Force the component statuses so the scope and public status
# are deterministic even when a caller runs a focused test outside the full
# top-level admission path.
force_native_siblings <- function(.env = parent.frame(), split = TRUE) {
  split_pointer <- tryCatch(
    getNativeSymbolInfo("fs_split_cpp", PACKAGE = test_pkg_name())$address,
    error = function(e) NULL
  )
  pair_status <- function() {
    list(eligible = TRUE, reason = "test_forced_pair", certified = TRUE,
         info = NULL, capability = NULL)
  }
  if (split) {
    testthat::local_mocked_bindings(
      .fs_pair_capability = pair_status,
      .fs_split_capability = function(info = NULL) {
        list(eligible = TRUE, reason = "test_forced_split", certified = TRUE,
             pointer = split_pointer, info = info, capability = NULL)
      },
      .package = "sibswift",
      .env = .env
    )
  } else {
    testthat::local_mocked_bindings(
      .fs_pair_capability = pair_status,
      .package = "sibswift",
      .env = .env
    )
  }
}

make_parents_object <- function(genotype, parents_df) {
  parents <- lapply(seq_len(nrow(parents_df)), function(i) {
    list(
      family_id = parents_df$family_id[i],
      sire_id = parents_df$sire_id[i],
      dam_id = parents_df$dam_id[i],
      sire_geno = genotype[parents_df$sire_id[i], ],
      dam_geno = genotype[parents_df$dam_id[i], ]
    )
  })

  names(parents) <- parents_df$family_id
  class(parents) <- "sibswift_parents"
  parents
}

make_registered_parents <- function(genotype) {
  make_parents_object(genotype, data.frame(
    family_id = c("FAM001", "FAM002"),
    sire_id = c("SIRE1", "SIRE2"),
    dam_id = c("DAM1", "DAM2"),
    stringsAsFactors = FALSE
  ))
}

make_ref_sibs_object <- function(genotype, ref_sibs_df) {
  structure(
    ref_sibs_df,
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = genotype[ref_sibs_df$individual_id, , drop = FALSE]
  )
}

compute_allowed_genotypes <- getFromNamespace(".compute_allowed_genotypes", test_pkg_name())

# The candidate and H3 call counters describe how much native work one
# assignment call performed. They are runtime diagnostics, not assignment
# results: equivalent layouts may legitimately perform different numbers of
# reductions or builds. Comparisons that require bitwise equality across
# layouts drop only these counters and keep every stable status field
# (requested, dispatch, eligibility, reason, probes, `counts_scope`). Repeated
# identical calls are checked separately: their run-scoped counters must be
# identical.
strip_native_counts_status <- function(status) {
  if (is.list(status) && is.list(status$candidate)) {
    status$candidate$cpp_calls <- NULL
    status$candidate$batch_calls <- NULL
  }
  if (is.list(status) && is.list(status$h3)) {
    for (name in c("builds", "assembly", "full", "fallback", "r")) {
      status$h3[[name]] <- NULL
    }
  }
  status
}

strip_native_call_counts <- function(x) {
  if (is.list(x) && is.list(x$params)) {
    x$params$native_status <- strip_native_counts_status(
      x$params$native_status
    )
  }
  x
}

# The package supports fork on Unix except macOS, where Accelerate can crash in
# a forked R child. Other platforms run the socket backend instead, and a test
# that watches the dispatch by standing in for `.parallel_fork()` has nothing
# to watch there. The capability is asked at call time, through the package's own entry,
# so the guard follows whatever the package believes rather than a second
# platform test written here. The socket backend is watched from its own file,
# test-parallel-backend.R, which also runs where forking does not exist.
skip_without_fork <- function() {
  can_fork <- getFromNamespace(".parallel_can_fork", test_pkg_name())
  testthat::skip_if_not(
    can_fork(),
    "this test watches a fork backend that is unsupported on this platform"
  )
}

# A socket worker is a fresh R session, and a fresh R session can only load a
# package that is installed on its library paths. This suite is run from the
# package's source tree, where nothing is installed, so the first socket test
# installs the package once into a temporary library and adds it to this
# session's paths -- the master hands its paths to the workers as it starts
# them (design 10.5.5, item 8). Under `R CMD check` the package is installed
# already and this does nothing.
#
# This function is also where a coverage run stops asking the socket tests, so
# every socket test calls it first and `testthat::skip_on_covr()` stands at its
# head. A cluster is a set of sessions that each load a coverage build, run
# slowly while they do, and write out their own counters at exit, and this file
# starts one cluster per test. Measured on one tree, changing nothing but that
# one line: this file's own run takes 137.7 s with the clusters and 48.0 s
# without, and leaves 24 counter files behind against 2. What skipping gives up
# is known and small: a coverage run does add up what a worker counts, each
# session writing its counters into the run's own directory, so the few lines
# only a cluster worker reaches go uncounted -- in this file's own run,
# thirty-six counters over thirty-five lines of R/parallel.R, against 7,577
# counted in all. Every socket test is asked in full wherever coverage is not
# being read, `R CMD check` included.
#
# Returns the library it installed into, or `NULL` when there was nothing to
# install. A failed install stops the test rather than leaving the socket
# backend silently untested.
.test_ensure_installed_lib <- local({
  installed <- NULL
  attempted <- FALSE
  function() {
    if (attempted) {
      return(installed)
    }
    attempted <<- TRUE
    root <- getNamespaceInfo(asNamespace(test_pkg_name()), "path")
    # An installed package keeps its R code in a lazy-load database; a source
    # tree keeps it in files.
    if (file.exists(file.path(root, "R", paste0(test_pkg_name(), ".rdb")))) {
      return(invisible(NULL))
    }
    lib <- file.path(tempdir(), paste0(test_pkg_name(), "-socket-lib"))
    dir.create(lib, showWarnings = FALSE, recursive = TRUE)
    log <- system2(
      file.path(R.home("bin"), "R"),
      c(
        "CMD", "INSTALL", "--no-docs", "--no-help", "--no-demo", "--no-html",
        paste0("--library=", lib), root
      ),
      stdout = TRUE,
      stderr = TRUE
    )
    if (!file.exists(file.path(lib, test_pkg_name(), "DESCRIPTION"))) {
      stop(
        paste(
          c(
            "the package could not be installed into a temporary library, so",
            "child-process tests cannot be run from a source tree:",
            utils::tail(log, 20)
          ),
          collapse = "\n"
        ),
        call. = FALSE
      )
    }
    .libPaths(c(lib, .libPaths()))
    installed <<- lib
    installed
  }
})

test_socket_library <- function() {
  testthat::skip_on_covr()
  .test_ensure_installed_lib()
}

test_installed_package_path <- function() {
  lib <- .test_ensure_installed_lib()
  root <- if (is.null(lib)) {
    getNamespaceInfo(asNamespace(test_pkg_name()), "path")
  } else {
    file.path(lib, test_pkg_name())
  }
  normalizePath(root, winslash = "/")
}

# R's check environment caps simultaneous children at two: `R CMD check
# --as-cran` sets `_R_CHECK_LIMIT_CORES_`, and `parallel::mclapply()` -- which
# the dispatch calls -- stops rather than warns when asked for more. The cap is
# read here with R's own predicate, so a test asking for more lanes than this
# session may run would fail inside the dispatch instead of testing anything.
# Lane counts and the run records they produce are therefore derived through
# `test_lanes()`: the dispatch at `n_cores` over `tasks` tasks forks
# `min(n_cores, tasks)` workers, and no more than the cap. It reduces element by
# element, so a sweep asking for several lane counts gets each of them reduced
# rather than collapsed to the smallest -- `unique()` around the call then folds
# together only the counts the cap has actually brought together.
test_core_limit <- function() {
  chk <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
  if (nzchar(chk) && chk != "false") 2L else Inf
}

test_lanes <- function(n_cores, tasks = Inf) {
  as.integer(pmin(n_cores, tasks, test_core_limit()))
}

# For a test whose subject *is* a lane count above the cap -- capping a request
# by the task count, say -- reducing the request would leave the subject
# untested, so the test reports itself as unrunnable here rather than passing
# for a different reason. `testthat::skip_if()` reads `message` before it looks
# at the condition, so the text is built whatever the session allows -- hence
# `format()` for the limit rather than `%d`, which `Inf` would stop.
skip_beyond_core_limit <- function(n_cores) {
  testthat::skip_if(
    test_core_limit() < n_cores,
    sprintf(
      paste(
        "this session allows %s simultaneous child processes, so a dispatch of",
        "%d lanes is not one it can run"
      ),
      format(test_core_limit()), as.integer(n_cores)
    )
  )
  invisible(n_cores)
}

# The four matrices, the two effective-marker counts and the background vector
# of one scoring result: the comparison surface the design names for this stage.
# Shared because two files compare across it -- test-parallel-scoring.R across
# lane counts inside this session, test-parallel-backend.R across backends.
.scoring_surface <- function(scored) {
  scored[c(
    "log_bf_matrix", "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix", "maternal_half_sib_loglik_matrix",
    "effective_marker_count", "relationship_effective_marker_count",
    "background_loglik"
  )]
}
