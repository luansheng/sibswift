# Optional process-level parallelism (design sibswift-X section 10.5).
#
# Every parallel stage dispatches through `.parallel_map()`: it is the one
# place that hands work to worker processes, and the one place that carries the
# worker marker used to refuse nested calls. Two backends can carry that work
# (design 10.5.5, item 8): forking, where a child inherits the master's memory,
# and a PSOCK cluster, where every worker is a fresh R session that receives its
# input and sends its results over a socket. Which one runs is decided inside the
# dispatch entry, so stages and callers see no branch: `options(sibswift.parallel_backend = )`
# chooses "auto" (the default -- fork on Unix except macOS, PSOCK elsewhere),
# "fork", "psock" or "serial". Serial is reached by declining to dispatch,
# never by an unavailable fork backend: those platforms run PSOCK.
#
# Stages reach the dispatch in one of two shapes. A stage whose loop
# does not move keeps its original expression and puts the dispatch in an
# `if (n_cores > 1L)` branch beside it. A stage whose loop does move is
# refactored into a piece function, and the dispatch and the serial path both
# call that one function -- the serial path with the whole index range, so the
# two paths cannot drift apart. Either way `n_cores = 1L` -- the default --
# dispatches nothing and returns what this feature never changed.
#
# Blocking is positional: `parallel::splitIndices()` cuts the index into
# contiguous blocks, every worker returns its own block's results in index
# order, and the master merges by position. Nothing is placed by completion
# order.
#
# Workers run the same R code the serial path runs. What reaches them differs by
# backend: a forked child inherits the master's memory, while a socket worker is
# a fresh R session that is sent its input. The socket transport follows design
# 10.5.5 item 8 -- the cluster is started once for the top-level call and the
# stage's context is exported to it explicitly, once, with `clusterCall()`; a
# dispatch that follows carries only the block's own indices and the name of the
# context to read them against. A context that changes between dispatches (the
# reference-sibling leave-one-out stage rebuilds its family models and its cache every
# round) is a context the workers have not seen, so it is exported once for that
# round -- the per-round transmission the design names as this backend's cost.
#
# Forking is not a read-only guarantee: a child copies what it writes to, and
# the copy need not stop at the object that was written. Workers here therefore
# build only their own local results and never write to a frozen input -- no
# attributes, no reordering, no `data.table::set*` -- and the master dispatches
# and thereafter only merges.

# Worker marker, plus the widest dispatch the running call has made so far.
# A forked child inherits the marker its worker sets, so a nested parallel entry
# inside a worker sees it and refuses; the master's copy is untouched because
# the write happens after the fork.
.parallel_state <- new.env(parent = emptyenv())
.parallel_state$in_worker <- FALSE
.parallel_state$workers <- 0L
# Nesting depth of the entry scopes, and the PSOCK cluster those scopes share.
# The cluster outlives a dispatch on purpose: starting one costs seconds, and
# the reference-sibling leave-one-out stage dispatches once per round (design 10.5.5,
# item 8), so a cluster per dispatch would eat the gain it was built for. It is
# started once per top-level call and never rebuilt: its size is the widest
# dispatch the call declared it may make (see `.parallel_scope_begin()`),
# and a dispatch that needs fewer lanes simply uses fewer workers.
.parallel_state$depth <- 0L
.parallel_state$cluster <- NULL
.parallel_state$cluster_size <- 0L
# The widest dispatch the running top-level call may make: `min(n_cores, the
# largest task axis this call can hand to a stage)`, as declared by the entry
# that opened the outermost scope. The cluster is sized to it at its first use.
.parallel_state$lane_budget <- 1L
# Whether the running call has already told the caller that outer parallelism
# cannot be detected. One top-level call gets one such message even when its
# stages are entered through more than one public entry (a `strict` assignment
# runs the reference check from inside the assignment call).
.parallel_state$hinted_outer <- FALSE
# Socket transport, master side: the last context exported to the workers and
# the key it was filed under, plus the key counter. Only the most recently
# exported context is remembered -- a dispatch that hands over the same closure
# again sends only indices, and anything else is filed under a new key (so the
# previous context's memory is released at that point rather than held).
.parallel_state$psock_export <- NULL
.parallel_state$psock_key <- 0L
# Socket transport, worker side: the one context this worker was last sent,
# filed under its key. One, not a growing list: the master only ever names the
# context it sent last, and a worker that kept every round's context would hold
# the whole call's per-round state.
.parallel_state$psock_contexts <- list()
# The scoring backend this worker was told to use. A socket worker is a fresh R
# session and does not inherit the caller's `options()`, so the choice made in
# the master travels with the dispatch and is read from here inside a worker
# (see `.parallel_score_backend()`).
.parallel_state$score_backend <- NULL
# Why no cluster could be started, if that has already been discovered in this
# call. Starting one is expensive to attempt and the answer does not change
# mid-call, so it is tried once per call: the first dispatch that fails records
# the reason here, later dispatches read it, and the caller is told once.
.parallel_state$cluster_failure <- NULL
.parallel_state$warned_no_backend <- FALSE

# Process forking needs a Unix-alike system. macOS is excluded because a forked
# R process can crash when Accelerate starts worker threads in the child; PSOCK
# provides process parallelism without inheriting that state. This capability
# is asked at every entry so the choice between backends stays explicit rather
# than implicit. It does not decide whether the call can run in parallel --
# a platform without the fork backend runs PSOCK (design 10.5.5, item 8).
.parallel_can_fork <- function(sysname = Sys.info()[["sysname"]],
                               os_type = .Platform$OS.type) {
  identical(os_type, "unix") && !identical(sysname, "Darwin")
}

# How a value is named in a message about a dispatch -- an option's value, a
# block's warning tag, a row's individual: an empty one (absent, or length zero)
# is called "nothing" rather than shown as a blank, and anything else is its own
# printed form.
#
# It is a function rather than an expression written at each site because the
# call site is inside a glue string, and a local that appears only inside one is
# a local the linters cannot see: they would read it as unused and fail the
# check. Calls to it are written `{(.parallel_show(x))}` -- the extra
# parentheses are what `cli` needs to read a name that starts with a dot as an
# expression: without them it takes the dot for the start of a style class and
# refuses the string.
.parallel_show <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    "nothing"
  } else {
    paste(format(value), collapse = ", ")
  }
}

# Which backend may carry a dispatch (design 10.5.5, item 8). Read from the
# option in one place, the way `sibswift.score_backend` is read; no public argument
# is added. A value outside the table is refused rather than read as "auto".
.parallel_backend <- function() {
  value <- getOption(.pkg_opt("parallel_backend"), "auto")
  allowed <- c("auto", "fork", "psock", "serial")
  if (!is.character(value) || length(value) != 1L || is.na(value) || !value %in% allowed) {
    cli::cli_abort(c(
      paste0("{.code options(", .pkg_opt("parallel_backend"), " = )} must be one of {.val {allowed}}."),
      "x" = "It is {.val {(.parallel_show(value))}}.",
      "i" = "An unknown value is refused rather than read as {.val auto}."
    ))
  }
  value
}

.parallel_worker_active <- function() {
  isTRUE(.parallel_state$in_worker)
}

# The scoring backend a dispatch carries to its workers: read here, in the
# master, before any worker starts. A socket worker is a fresh R session that
# never saw the caller's `options()`, so left to itself it would resolve
# `sibswift.score_backend` from its own default and could run a different kernel
# from the one the caller chose -- the two paths would then be free to disagree.
# The value travels with the dispatch and the worker reads it back through
# `.score_backend()`; nothing is decided worker-side.
.parallel_score_backend <- function() {
  getOption(.pkg_opt("score_backend"), "auto")
}

# The candidate-scoring kernel's switches, read in the master for the same
# reason as the scoring backend above: a socket worker never saw the caller's
# `options()`. The `kernel` value decides the arithmetic, so a call that turned
# the compiled kernel off would otherwise have its workers decide from their
# own defaults -- and the serial and parallel paths would be free to reduce the
# same cache through different routes. The `record` value travels for status
# and reproduction consistency only; it takes no part in candidate admission.
# Both values are put back in the worker's `options()` before its first task.
# `record` is carried as the master holds it, including `NULL` for "not set", so
# the worker is left with no record option rather than with one of its own.
.parallel_candidate <- function() {
  list(
    kernel = getOption(.pkg_opt("candidate_kernel"), "auto"),
    record = getOption(.pkg_opt("candidate_kernel_record"), NULL)
  )
}

# Put the switches the master read into this worker's `options()`. Only the two
# names the dispatch carries are touched; the rest of the worker's options stay
# as they were. A switch the master did not set travels as `NULL`, and setting
# an option to `NULL` removes it, so the worker ends up in the master's state
# rather than in its own default state -- which is the point: the serial and
# parallel paths have to reduce the same cache with the same kernel.
.parallel_set_candidate <- function(candidate) {
  if (is.null(candidate)) {
    return(invisible(NULL))
  }
  switches <- list(candidate$kernel, candidate$record)
  names(switches) <- c(
    .pkg_opt("candidate_kernel"),
    .pkg_opt("candidate_kernel_record")
  )
  do.call(options, switches)
  invisible(NULL)
}

# Refuse nested parallelism before any work starts (design 10.5.5, item 6).
# The marker lives on the dispatch entry, so any new parallel entry inherits the
# check. `n_cores = 1L` is how the package pins its own inner calls, so it is
# allowed inside a worker.
#
# Every entry asks this first, before it looks at anything else -- including
# before it decides whether there is any work to split. An entry that checked
# later would accept the request on the inputs that return early and refuse it
# on the ones that do not, which is the opposite of a rule.
.parallel_guard <- function(n_cores, caller) {
  request <- suppressWarnings(as.integer(n_cores))
  if (length(request) != 1L || is.na(request)) {
    cli::cli_abort(c(
      "{.arg n_cores} must be a single number.",
      "x" = "{.val {n_cores}} cannot be read as a number of lanes."
    ))
  }
  if (request > 1L && .parallel_worker_active()) {
    cli::cli_abort(c(
      paste0("{caller} cannot run in parallel from inside an ", .brand(), " worker."),
      "x" = paste(
        paste(.brand(), "is already computing this call in worker processes, and a second"),
        "round of processes inside one of them would multiply workers and take",
        "the results out of the caller's control."
      ),
      "i" = "Inside a worker, call {caller} with {.code n_cores = 1L}."
    ))
  }
  invisible(n_cores)
}

# Resolve a requested core count at one entry. Returns the number of lanes the
# call may use and leaves the requested value to be recorded beside it.
#
# A platform without fork is no longer a reason to shrink to `1L`: the dispatch
# falls to the PSOCK backend there (design 10.5.5, item 8). Two cases do resolve
# to `1L` here, and both are the caller's own doing: the plain `n_cores = 1L`,
# and `options(sibswift.parallel_backend = "serial")`, which is the diagnostic
# opt-out and dispatches nothing.
#
# Asking for an unsupported fork backend is a contradiction the package will
# not resolve on the caller's behalf, so it is refused here, before any work
# starts, rather than silently rerouted to PSOCK or serial.
.resolve_cores <- function(n_cores) {
  if (n_cores <= 1L) {
    return(1L)
  }
  backend <- .parallel_backend()
  if (identical(backend, "serial")) {
    return(1L)
  }
  if (identical(backend, "fork") && !.parallel_can_fork()) {
    cli::cli_abort(c(
      paste0(
        "{.code options(", .pkg_opt("parallel_backend"),
        " = \"fork\")} requests a backend that is not supported on this platform."
      ),
      "i" = paste(
        "Use {.val auto} to let the package pick the backend, or {.val psock}",
        "to name the one that works here."
      )
    ))
  }
  n_cores
}

# Entries that record `n_cores` open a scope here: `n_cores` records the widest
# dispatch that call actually made, so a run that never fills a second lane
# records `1L` rather than the request. A scope hands its own widest dispatch
# back to the scope it was opened inside, so a stage that ran within this call
# counts towards this call's record (design 10.5.5, item 1: the assignment
# object reports the widest of the stages the call ran -- the stages never run
# at once, so the wider one is the accurate reading). An entry that records only
# its own run reads it before its scope closes, which is what keeps the
# reference check's own record its own.
# `axis_bound` is the largest task axis the entry can hand to any of its stages
# -- the number of test individuals, of families, of reference siblings, whichever is
# largest. The socket cluster is sized to `min(n_cores, axis_bound)` and kept for
# the whole call, so an entry that let a request of 64 lanes build a cluster on
# an axis of 3 families would pay 61 idle worker sessions (about 140 MB each,
# measured) for the rest of the call. The bound is what the entry knows at its
# own start; a stage that turns out wider than the bound still runs correctly on
# fewer workers.
.parallel_scope_begin <- function(n_cores = 1L, axis_bound = Inf) {
  saved <- .parallel_state$workers
  .parallel_state$workers <- 0L
  .parallel_state$depth <- .parallel_state$depth + 1L
  bound <- if (is.finite(axis_bound)) {
    as.integer(axis_bound)
  } else {
    .Machine$integer.max
  }
  lanes <- min(suppressWarnings(as.integer(n_cores)), bound)
  if (is.na(lanes)) {
    lanes <- 1L
  }
  if (.parallel_state$depth == 1L) {
    # A new top-level call: nothing is known about a cluster yet, and the
    # caller has not been told anything about this call.
    .parallel_state$cluster_failure <- NULL
    .parallel_state$warned_no_backend <- FALSE
    .parallel_state$hinted_outer <- FALSE
    .parallel_state$lane_budget <- max(1L, lanes)
  } else {
    # A stage reached through a second entry (a `strict` assignment runs the
    # reference check from inside the assignment call) may declare a wider
    # axis than the outermost entry saw. The cluster is built once, so it is
    # sized to the wider of the two.
    .parallel_state$lane_budget <- max(
      .parallel_state$lane_budget, max(1L, lanes)
    )
  }
  saved
}

# Closing the outermost scope closes the call, so that is where a PSOCK cluster
# is stopped (design 10.5.5, item 8: one cluster per top-level call, not one per
# dispatch). Entries register this on exit, so the cluster is released whether
# the call returns or aborts.
.parallel_scope_end <- function(saved) {
  .parallel_state$workers <- max(saved, .parallel_state$workers)
  .parallel_state$depth <- max(0L, .parallel_state$depth - 1L)
  if (.parallel_state$depth == 0L) {
    .parallel_release_cluster()
  }
  invisible(NULL)
}

.parallel_workers_used <- function() {
  max(1L, .parallel_state$workers)
}

# Warn once that the package cannot see outer parallelism, so the caller has to
# confirm there is none (design 10.5.5, item 6). Both entries that take
# `n_cores` emit it, and it goes out once per top-level call: a `strict`
# assignment reaches the reference check through the assignment entry, where the same
# request would otherwise be announced twice with nothing to tell the two
# messages apart. The scope is what makes them the same call, so the entries open
# theirs before asking.
.parallel_outer_hint <- function(n_cores) {
  if (n_cores <= 1L || isTRUE(.parallel_state$hinted_outer)) {
    return(invisible(NULL))
  }
  .parallel_state$hinted_outer <- TRUE
  cli::cli_alert_info(paste(
    "This call was given {.code n_cores = {n_cores}}. Confirm that no outer",
    "parallelism (another parallel framework, a multi-threaded BLAS, or a batch",
    paste("scheduler) is stacked on it --", .brand(), "cannot detect that and does not try to.")
  ))
  invisible(NULL)
}

.parallel_hint_cores <- function(n_cores) {
  detected <- suppressWarnings(parallel::detectCores(logical = TRUE))
  if (length(detected) == 1L && is.finite(detected) && n_cores > detected) {
    cli::cli_alert_info(paste(
      "Requested {.code n_cores = {n_cores}} but this machine reports {detected}",
      "logical cores. The request is used as given: oversubscribing is the",
      "caller's choice, and the package does not rewrite the argument."
    ))
  }
  invisible(NULL)
}

# The dispatch entry. `index` holds the tasks; `fun` is applied to one element
# at a time and must return one value per element, in index order. Results come
# back as a list shaped exactly like `lapply(index, fun)`.
#
# `n_cores` is the value resolved at the entry: `1L` wherever the call may not
# dispatch at all -- the plain `n_cores = 1L`, or the "serial" backend named in
# the option (design 10.5.5, items 1 and 8).
#
# `task_sizes` is the number of tasks each block carries, for the caller whose
# blocks are not one task each (see `.parallel_map_blocks()`). It reaches
# the failure report only -- result counting still goes by results.
#
# `wrap` says the caller's function already takes a whole block and its result
# must ride back inside a one-element list, which is how
# `.parallel_map_blocks()` keeps this entry's one-value-per-task shape. The
# wrapping is applied here, at the point the function is applied, and never to
# the function the master hands to a backend: what the backend is given -- and
# what the socket transport recognises as a context it has already sent -- has to
# be the caller's own object, not a wrapper freshly built around it.
.parallel_map <- function(index, fun, n_cores, task_sizes = NULL,
                               wrap = FALSE) {
  n <- length(index)
  if (n == 0L) {
    return(list())
  }
  n_cores <- as.integer(n_cores)
  if (n_cores < 2L || n < 2L) {
    # One lane, or one task: nothing to split, so nothing is forked. Callers
    # reach this only through their serial branch.
    return(lapply(index, .parallel_wrap(fun, wrap)))
  }
  .parallel_guard(n_cores, paste0(.brand(), "'s parallel dispatch"))
  blocks <- parallel::splitIndices(n, min(n_cores, n))
  jobs <- lapply(seq_along(blocks), function(b) {
    list(block = b, values = index[blocks[[b]]])
  })
  # R switches the JIT off inside every forked child (`parallel:::mcfork()`
  # calls `compiler::enableJIT(0)`), because each child would otherwise compile
  # the same closures again for itself. That trade is made for one-shot tasks: a
  # worker here runs a whole block and reaches the same closures thousands of
  # times, so one compilation is amortized, while a reference check loop left interpreted
  # costs 1.6-1.8x the CPU of the same loop in the master. The level is read
  # here, in the master before any worker starts, and each worker sets it again,
  # so a worker runs the code the way the caller's session runs it -- a session
  # that turned the JIT off gets workers with it off. The socket backend has no
  # such switch to undo, but it reads the same level here so both backends run
  # the block the same way.
  #
  # The level is bound to a value here and not passed as a call: an argument is
  # a promise, and a promise goes on being one until something forces it, which
  # for the fork below would happen in the child -- where the level is already
  # 0, and the reading would be of the switch-off it was meant to undo.
  jit_level <- compiler::enableJIT(-1L)
  dispatched <- .parallel_dispatch(jobs, fun, jit_level, n_cores, wrap)
  if (is.null(dispatched)) {
    # No backend could take the work -- PSOCK could not start a cluster, which
    # is the only route back to serial (design 10.5.5, items 4 and 8). The
    # warning has already been emitted; nothing was dispatched, so the run
    # record keeps reading the serial `1L`.
    return(lapply(index, .parallel_wrap(fun, wrap)))
  }
  # A dispatch did happen, so this call's widest lane count is this one's.
  if (dispatched$workers > .parallel_state$workers) {
    .parallel_state$workers <- dispatched$workers
  }
  .parallel_collect(dispatched$value, lengths(blocks), index, task_sizes)
}

# The one place `wrap` is turned into behaviour, so the serial path here, the
# serial path in the caller and the workers all agree on what a wrapped result
# is: `list(value)`, which keeps the place of a value that is itself `NULL`.
#
# The context is bound to `target` before the wrapper closes over it, and that
# line carries the weight: the caller is `.parallel_worker()`, which writes
# the wrapper back into the very name it read the context from. A wrapper that
# closed over the caller's promise instead of its value would look that name up
# again when it ran, find the wrapper, and call it -- the whole block spent on a
# stack that overflows rather than on a result.
.parallel_wrap <- function(fun, wrap) {
  if (isTRUE(wrap)) {
    target <- fun
    function(x) list(target(x))
  } else {
    fun
  }
}

# Choose the backend for this dispatch and run it (design 10.5.5, item 8). The
# rules are ordered, and `"auto"` is the only one that looks at the platform:
# fork where supported, PSOCK elsewhere. The returned value is either
# `list(value = <block results>, workers = <lanes that ran>)` or `NULL`, the
# latter meaning PSOCK could not start and the caller runs the work serially --
# after the warning below, never silently.
#
# The scoring backend is read here, once, in the master, and travels with the
# dispatch to both backends: a worker runs the kernel the caller chose, and a
# socket worker -- which never saw the caller's `options()` -- does not decide
# for itself (design 10.5.5, item 8). The candidate-scoring kernel's switches
# travel the same way and for the same reason.
.parallel_dispatch <- function(jobs, fun, jit_level, n_cores, wrap = FALSE) {
  backend <- .parallel_backend()
  if (identical(backend, "serial")) {
    cli::cli_abort(c(
      "The serial backend was selected and a dispatch was attempted anyway.",
      "i" = "This is an internal inconsistency: {.code n_cores} reaches a dispatch only when the call may dispatch."
    ))
  }
  # Internal callers also pass through here, so an explicit unsupported fork
  # request cannot bypass the public entries' early validation.
  .resolve_cores(n_cores)
  score_backend <- .parallel_score_backend()
  candidate <- .parallel_candidate()
  if (identical(backend, "fork") || (identical(backend, "auto") && .parallel_can_fork())) {
    return(.parallel_fork(
      jobs, fun, jit_level, score_backend, wrap, candidate
    ))
  }
  failure <- .parallel_state$cluster_failure
  if (is.null(failure)) {
    results <- .parallel_psock(
      jobs, fun, jit_level, score_backend, wrap, candidate
    )
    if (!inherits(results, "condition")) {
      return(results)
    }
    failure <- results
    .parallel_state$cluster_failure <- failure
  }
  # One warning per call: a call dispatches once per stage and once per reference-sibling
  # round, and the reason does not change between them.
  if (!.parallel_state$warned_no_backend) {
    .parallel_state$warned_no_backend <- TRUE
    cli::cli_warn(
      c(
        "Parallel execution is unavailable in this session; the call continues serially.",
        "i" = "Requested {.code n_cores = {n_cores}}.",
        "i" = "The forking backend did not run: {(.parallel_fork_reason())}.",
        "i" = "The socket backend could not start a cluster: {conditionMessage(failure)}",
        "i" = paste(
          "The result records {.code params$n_cores = 1L} beside",
          "{.code params$n_cores_requested = {n_cores}}, so the request is kept."
        )
      ),
      class = "sibswift_parallel_unavailable"
    )
  }
  NULL
}

# Why the forking backend did not run, as a plain sentence -- it is interpolated
# into the message above, and markup inside an interpolated value is not
# processed again. Reaching the point that asks means the forking backend either
# was not available or was not asked for, and the two read differently to whoever
# has to fix the call.
.parallel_fork_reason <- function() {
  if (.parallel_can_fork()) {
    paste0("the socket backend was named with options(", .pkg_opt("parallel_backend"), " = )")
  } else {
    "the package does not support the fork backend on this platform"
  }
}

# The second dispatch shape. `.parallel_map()` splits its `index` into
# `k = min(n_cores, length(index))` blocks and applies `fun` once per ELEMENT, so
# the number of calls equals the number of tasks. Kernels that are cheap per
# call invert that trade -- one per-individual scoring call measured 0.0039 s,
# so on a few thousand test individuals the calls themselves cost seconds -- and
# there the caller pre-splits its tasks into contiguous blocks (the same
# `parallel::splitIndices()` shape it would use serially) and hands the list
# over: `fun` runs once per block, on that whole block.
#
# Splitting the tasks is still the caller's job and still by task position, so
# the contract above is unchanged; only the call shape differs. The result
# carries one element per block, in block order.
.parallel_map_blocks <- function(blocks, fun, n_cores) {
  n <- length(blocks)
  if (n == 0L) {
    return(list())
  }
  if (as.integer(n_cores) < 2L || n < 2L) {
    return(lapply(blocks, fun))
  }
  # One block per task only holds while the caller's split is no wider than the
  # lanes: a wider one would be split a second time, and the place that comes
  # back would be a caller block's wrapper holding several blocks rather than
  # one. Every caller splits its axis by `min(n_cores, axis)`, so this is an
  # internal invariant -- and it is asked here, where the two counts are both in
  # hand, rather than left to surface as an integer comparison deeper in.
  if (n > as.integer(n_cores)) {
    cli::cli_abort(c(
      "A block dispatch was given {n} block{?s} for {as.integer(n_cores)} lane{?s}.",
      "x" = paste(
        "This entry takes whole blocks, one per task, so the caller's split must",
        "not be wider than the lanes it dispatches into."
      ),
      "i" = "Every caller splits its axis by {.code min(n_cores, axis)}."
    ))
  }
  # `.parallel_map()` promises exactly one returned element per task, so a
  # block result rides through it wrapped in a one-element list and is unwrapped
  # here. Everything else -- ordering, the size check, per-block failure,
  # warnings -- is that entry's, not a second copy of it. `wrap = TRUE` asks for
  # that wrapping without building a new function around `fun`: a wrapper would
  # be a fresh object on every dispatch, and the socket transport would then have
  # to send the stage's context again every time (see `.parallel_map()`).
  #
  # `task_sizes` carries the block's own task count down to the failure report,
  # so a block that dies is named by how many tasks it was carrying and not by
  # the single wrapper it was dispatched as. The two splits line up block for
  # block: `length(blocks) <= n_cores` here, so the inner cut of that many
  # blocks is one apiece.
  lapply(
    .parallel_map(
      blocks,
      fun,
      n_cores,
      task_sizes = lengths(blocks),
      wrap = TRUE
    ),
    `[[`,
    1L
  )
}

# The one forking call in the package. It is a separate function so tests can
# stand in for it and prove that `n_cores = 1L` never reaches it.
#
# `mc.set.seed = FALSE`: no lane consumes random numbers, and this keeps any
# that ever appear identical across lane counts instead of depending on how the
# work was split.
.parallel_fork <- function(jobs, fun, jit_level, score_backend = NULL,
                                wrap = FALSE, candidate = NULL) {
  list(
    value = parallel::mclapply(
      jobs,
      function(job) {
        .parallel_worker(
          job, fun, jit_level, score_backend, wrap, candidate
        )
      },
      mc.cores = length(jobs),
      mc.preschedule = TRUE,
      mc.set.seed = FALSE,
      mc.silent = FALSE,
      mc.cleanup = TRUE,
      mc.allow.recursive = FALSE
    ),
    # One forked child per block, all of them running at once.
    workers = length(jobs)
  )
}

# The PSOCK backend (design 10.5.5, item 8). Every worker is a fresh R session:
# the same jobs, the same worker function and the same envelope, sent over a
# socket instead of reached by inheritance. The returned value is either
# `list(value = <block results>, workers = <lanes>)` or a condition, which the
# caller reads as "no cluster here".
#
# What travels, and how often -- the contract the design states for this
# backend, and how it is kept here:
#
#   * The stage's context goes to the workers through `clusterCall()` when it
#     is a context they have not been sent yet, and is otherwise not sent at
#     all. The master remembers the one it sent last; a dispatch that hands over
#     the same object sends only indices, a dispatch that hands over a different
#     one is a context the workers have not seen and is filed under a new key.
#   * A dispatch therefore sends: the key, the JIT level, the frozen scoring
#     backend, the wrap flag, and the block's own values. That is what
#     `parLapply()` sees as its `...`, and each of those is a scalar or a short
#     vector -- no stage context is repeated per dispatch, and none is repeated
#     per worker.
#   * The per-round state the iterative stages rebuild (responsibility, the
#     family models, the leave-one-out cache) is a different closure each round,
#     so it is sent again on each of those rounds. That is the cost the design
#     names for this backend, and it is bounded by "once per context" rather
#     than "once per dispatch per worker": it is paid whether or not the round's
#     own reference siblings are many.
#
# One thing has to hold for that keying to be sound, and it holds by
# construction: a backend is handed the caller's own function object, never a
# wrapper built here around it. `map_blocks()` asks for its block-wrapping with
# the `wrap` flag instead of closing over `fun`, and the worker-side entry point
# is a top-level function rather than a closure written in the dispatching frame
# -- a closure carries its frame, which would put the whole index and the stage's
# context on the wire again on every dispatch.
#
# A worker that dies -- killed, out of memory -- is the one failure the two
# backends report differently, and the difference is not papered over: the
# socket backend's remote error check throws for the whole call, so the master
# never learns which block it lost. Ordinary errors stay inside the envelope and
# keep their block number; this branch is for the ones that do not.
.parallel_psock <- function(jobs, fun, jit_level, score_backend = NULL,
                                 wrap = FALSE, candidate = NULL) {
  cl <- .parallel_cluster(length(jobs))
  if (inherits(cl, "condition")) {
    return(cl)
  }
  # The extra arguments are named `key`, `level`, `backend`, `wrapped` and
  # `candidate` on purpose: everything after `parLapply()`'s third argument
  # reaches the worker's `lapply()` as `...`, and a name that collides with one
  # of `parLapply()`'s own formals -- `fun`, say -- is taken by that formal
  # instead, leaving the wrapper to be passed on as a task argument.
  results <- tryCatch(
    {
      key <- .psock_export_context(cl, fun)
      parallel::parLapply(
        cl,
        jobs,
        .psock_dispatch,
        key = key,
        level = jit_level,
        backend = score_backend,
        wrapped = wrap,
        candidate = candidate
      )
    },
    error = function(e) e
  )
  if (inherits(results, "condition")) {
    cli::cli_abort(c(
      "A PSOCK worker did not return a result, and this backend reports the failure for the call, not for a block.",
      "x" = "{conditionMessage(results)}",
      "i" = paste(
        "Which of the {length(jobs)} block{?s} failed cannot be told from this",
        "message: a forked worker that dies leaves its block in place, a PSOCK",
        "worker that dies takes the answering socket with it."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  # A dispatch wider than the cluster is scheduled over the workers the cluster
  # has, two blocks to a worker rather than two workers to a block.
  list(value = results, workers = min(length(jobs), .parallel_state$cluster_size))
}

# Hand the stage's context to every worker of the cluster, once per context, and
# return the key it was filed under (design 10.5.5, item 8). The master keeps
# only the most recently exported context, so the memory it holds is one
# context rather than the call's worth of them: a stage that builds a new
# closure each round (the reference-sibling leave-one-out stage does) releases the
# previous round's by making it no longer the last one.
#
# The comparison is `identical()`, which asks whether the dispatch is handing
# over the same object the workers already have: two closures built from the
# same code in different frames are not identical, and that is exactly the line
# between "the workers have this context" and "they do not".
.psock_export_context <- function(cl, fun) {
  remembered <- .parallel_state$psock_export
  if (!is.null(remembered) && identical(remembered$fun, fun)) {
    return(remembered$key)
  }
  key <- .parallel_state$psock_key + 1L
  parallel::clusterCall(cl, .psock_context_register, key, fun)
  .parallel_state$psock_key <- key
  .parallel_state$psock_export <- list(key = key, fun = fun)
  key
}

# Runs in the socket worker: file the context the master just sent under its
# key. One context is kept, not a list of them -- the master names only the one
# it sent last, and a worker holding every round's would hold the whole call's
# per-round state. This is the worker-side half of the one-time export; the
# registration happens when the master exports, never on a dispatch.
.psock_context_register <- function(key, fun) {
  .parallel_state$psock_context <- list(key = key, fun = fun)
  invisible(NULL)
}

# Runs in the socket worker: the context filed under `key`. The key the master
# names and the one a worker holds have to agree -- if they do not, the worker
# was never sent this context, and running the block against a context it does
# have would silently score against the wrong inputs.
.psock_context_get <- function(key) {
  held <- .parallel_state$psock_context
  if (is.null(held) || !identical(held$key, key)) {
    cli::cli_abort(c(
      "A socket worker was asked for a context it was not sent.",
      "x" = "The dispatch names context {key}; this worker holds {(.parallel_show(held$key))}.",
      "i" = "The call aborts rather than running a block against the wrong inputs."
    ))
  }
  held$fun
}

# Runs in the socket worker: the dispatch's own entry point. It is a top-level
# function on purpose -- a closure written inside the dispatching frame would
# carry that frame with it, which means the whole index and the stage's context
# on the wire again on every dispatch, which is the cost this transport exists
# to avoid. Nothing here is worker-side policy: the JIT level, the scoring
# backend and the wrap flag were all decided in the master and arrive as
# arguments.
.psock_dispatch <- function(job, key, level, backend, wrapped,
                                 candidate = NULL) {
  .parallel_worker(
    job,
    .psock_context_get(key),
    level,
    backend,
    wrapped,
    candidate
  )
}

# The cluster a call shares across its dispatches (design 10.5.5, item 8).
# Starting one costs seconds, and the reference-sibling leave-one-out stage dispatches once
# per round, so it is built lazily at the first dispatch that wants it and then
# kept for the rest of the call.
#
# One top-level call gets one cluster, and it is never rebuilt. Its size is the
# lane budget the entry declared when it opened the call (see
# `.parallel_scope_begin()`), so an early stage with few tasks does not
# leave a later, wider stage dispatching into a cluster too small for it; and
# `workers` here is a floor, not a re-size: a dispatch that turns out wider than
# the budget still runs correctly on the cluster there is, with `parLapply()`
# scheduling more blocks than workers. What would have been a rebuild is instead
# read as fewer lanes - which is what `.parallel_psock()` records.
#
# At most one cluster is alive at any time. It is stopped when the outermost
# entry scope closes, which is the end of the top-level call, including on
# error.
.parallel_cluster <- function(n_workers) {
  cl <- .parallel_state$cluster
  if (!is.null(cl)) {
    return(cl)
  }
  n_workers <- max(as.integer(n_workers), .parallel_state$lane_budget)
  cl <- tryCatch(
    parallel::makeCluster(n_workers, type = "PSOCK"),
    error = function(e) e
  )
  if (inherits(cl, "condition")) {
    return(cl)
  }
  ready <- tryCatch(
    {
      # A worker is a fresh R session: it needs this session's library paths to
      # find the package at all, and the package itself before a job arrives.
      parallel::clusterCall(cl, eval, call(".libPaths", .libPaths()))
      .parallel_cluster_init(cl)
      TRUE
    },
    error = function(e) e
  )
  if (inherits(ready, "condition")) {
    try(parallel::stopCluster(cl), silent = TRUE)
    return(ready)
  }
  .parallel_state$cluster <- cl
  .parallel_state$cluster_size <- n_workers
  cl
}

# Load this package into every worker of a fresh cluster. `loadNamespace()`,
# not `library()`: the workers need the code, not a search path. A package that
# was never installed cannot be found this way -- tests that run the package
# from its source tree install it into a temporary library first (design 10.5.5,
# item 7).
.parallel_cluster_init <- function(cl) {
  parallel::clusterCall(cl, function(package) loadNamespace(package), .pkg_name())
  invisible(NULL)
}

# Forgetting the exported context goes with stopping the cluster: the workers
# that hold it are gone, so the next call's cluster starts with workers that have
# none, and the master must not believe otherwise.
.parallel_release_cluster <- function() {
  cl <- .parallel_state$cluster
  .parallel_state$cluster <- NULL
  .parallel_state$cluster_size <- 0L
  .parallel_state$psock_export <- NULL
  if (!is.null(cl)) {
    try(parallel::stopCluster(cl), silent = TRUE)
  }
  invisible(NULL)
}

# Runs in the worker -- the forked child, or the socket session. Warnings are
# captured, not printed: a worker's warning does not reach the master on its
# own, and the master has to re-emit it with its content and class intact.
#
# Capture is one task at a time, and every warning is tagged with the position
# of the task that raised it (`sibswift_task`, 1..length(job$values) within the
# block). The master re-emits warnings after the block has come back, out of
# the call that raised them, so nothing in the re-emitted warning would else
# say which task it came from -- and the contract requires content, class and
# the task it belongs to. The tag is the block-local position because a worker
# does not know where its block starts; .parallel_collect() turns it into
# the position in the axis this dispatch was given as it re-emits. For the
# stages that hand whole blocks over instead of one element per task (see
# `.parallel_map_blocks()`), the block is the unit the dispatch was given,
# so the position a caller reads there is the block's place in the split that
# stage built -- which is what maps back to the rows the block covers. This is
# the parallel path only: at one lane a warning is signalled inside its own
# task's call and needs no tag.
#
# Errors become a value the master can report with the failing block's position,
# which is also what keeps the block number alive on the socket backend, where
# an uncaught error would take the whole call down instead.
#
# `score_backend` is the master's choice of scoring kernel, handed over with the
# dispatch rather than left to the worker's own `options()`, and `wrap` is the
# same wrapping `.parallel_map()` applies on its serial path -- both are
# decisions made in the master, which is the only place they can be made once
# for the whole call. `candidate` carries the candidate kernel's switches for
# the same reason (see `.parallel_candidate()`).
.parallel_worker <- function(job, fun, jit_level, score_backend = NULL,
                                  wrap = FALSE, candidate = NULL) {
  # First thing in the worker: set the JIT level to the one the caller's session
  # runs -- forking has just taken it away, and a socket worker was never told.
  compiler::enableJIT(jit_level)
  .parallel_state$in_worker <- TRUE
  .parallel_state$score_backend <- score_backend
  .parallel_set_candidate(candidate)
  fun <- .parallel_wrap(fun, wrap)
  captured <- list()
  value <- tryCatch(
    {
      out <- vector("list", length(job$values))
      for (i in seq_along(job$values)) {
        # `out[i] <- list(...)`, not `out[[i]] <- ...`: a task whose value is
        # NULL keeps its place, as it does under the serial `lapply()` the
        # result has to match -- `[[<-` would drop the element and shift the
        # rest, which is a place the two paths would then disagree on.
        out[i] <- list(withCallingHandlers(
          fun(job$values[[i]]),
          warning = function(w) {
            attr(w, "sibswift_task") <- i
            captured[[length(captured) + 1L]] <<- w
            invokeRestart("muffleWarning")
          }
        ))
      }
      # `lapply()` would have carried the names of the values it walked onto the
      # list it returned; the loop above is what tags each warning with the task
      # that raised it, so the names are put back by hand rather than left
      # behind. A named index is how a caller reads its results back -- the
      # merge checks them against the index it split, and a block that came home
      # anonymous would be refused there.
      names(out) <- names(job$values)
      out
    },
    error = function(e) e
  )
  list(block = job$block, value = value, warnings = captured)
}

# Merge by position, after checking every way a set of block results can be
# incomplete, duplicated, out of order, or the wrong size. Any of them aborts
# the whole call: a partial result is never returned, and a failed block is
# never read as "this individual was not scored".
#
# A block that failed takes the whole call down with it (item 2), so the
# warnings captured before the failing task are not re-emitted: the caller acts
# on the error, and there is no order to match anyway -- which of them the
# serial path would have reached depends on where the cut put the failing task.
.parallel_collect <- function(results, sizes, index, task_sizes = NULL) {
  n_blocks <- length(sizes)
  if (is.null(task_sizes)) {
    task_sizes <- sizes
  }
  stopifnot(length(task_sizes) == n_blocks)
  if (length(results) != n_blocks) {
    cli::cli_abort(c(
      "The dispatch returned {length(results)} block result{?s} for {n_blocks} block{?s}.",
      "x" = "Merging is positional, so a missing or duplicated block misplaces results.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  out <- vector("list", sum(sizes))
  at <- 0L
  for (b in seq_len(n_blocks)) {
    size <- sizes[[b]]
    piece <- results[[b]]
    value <- .parallel_check_piece(piece, b, n_blocks, size, task_sizes[[b]])
    .parallel_reemit_warnings(piece$warnings, b, n_blocks, size, at)
    positions <- at + seq_len(size)
    out[positions] <- value
    # `[<-` drops the names of the right-hand side, and block order must not
    # depend on them being carried by the assignment itself.
    if (!is.null(names(value))) {
      names(out)[positions] <- names(value)
    }
    at <- at + size
  }
  if (!is.null(names(index)) && !identical(names(out), names(index))) {
    cli::cli_abort(c(
      "The merged results do not carry the names of the index they were split from.",
      "x" = "The call aborts rather than returning mislabelled results."
    ))
  }
  out
}

# What one block's piece has to be for its values to be merged into place. Each
# check is a way the piece can fail to be what the merge is about to assume it
# is, and each aborts the whole call rather than letting a wrong reading through.
# Returns the piece's value once it is known to be a value and not a failure.
.parallel_check_piece <- function(piece, b, n_blocks, size, tasks) {
  if (is.null(piece)) {
    cli::cli_abort(c(
      "Block {b} of {n_blocks} (size {tasks}) did not return a result.",
      "x" = paste(
        "Its worker process is gone -- killed, or out of memory -- so the",
        "block's results are lost."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  if (inherits(piece, "try-error")) {
    cli::cli_abort(c(
      "Block {b} of {n_blocks} (size {tasks}) failed.",
      "x" = "{conditionMessage(attr(piece, 'condition'))}"
    ))
  }
  if (!is.list(piece) || !identical(piece$block, b)) {
    cli::cli_abort(c(
      "Block {b} of {n_blocks} came back out of order or malformed.",
      "x" = "The merge is positional; a block that does not identify itself as block {b} is refused.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  value <- piece$value
  if (inherits(value, "condition")) {
    # A stage whose task carries its own block identity (the X candidate blocks
    # do) tags the condition in the worker. The block number reported below is
    # the dispatch's position, which restarts with every batch; the tag is the
    # block's number across the whole scan, and its column range says exactly
    # which candidate columns the worker was given.
    block <- attr(value, "sibswift_block")
    first <- attr(value, "sibswift_block_first_column")
    last <- attr(value, "sibswift_block_last_column")
    lines <- c(
      "Block {b} of {n_blocks} (size {tasks}) failed.",
      "x" = "{conditionMessage(value)}"
    )
    if (is.numeric(block) && length(block) == 1L && !is.na(block)) {
      if (is.numeric(first) && length(first) == 1L &&
            is.numeric(last) && length(last) == 1L) {
        lines <- c(
          lines,
          "i" = paste(
            "The failing block is candidate block {block},",
            "candidate columns {first}-{last}."
          )
        )
      } else {
        lines <- c(
          lines,
          "i" = "The failing block is candidate block {block}."
        )
      }
    }
    cli::cli_abort(lines)
  }
  if (length(value) != size) {
    cli::cli_abort(c(
      "Block {b} of {n_blocks} returned {length(value)} result{?s} for {size} task{?s}.",
      "x" = "Every task must produce exactly one element, in index order.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  value
}

# Re-emit a block's warnings, in task order, each carrying `sibswift_task`: the
# position, in the task axis this dispatch was given, of the task that raised
# it. The tag a worker attaches is the position within its own block; the
# block's offset is what makes it a position in the dispatch's axis, and it is
# added here because the worker cannot know it. The re-emitted warning thus
# names its own task rather than relying on the order it happens to arrive in.
.parallel_reemit_warnings <- function(warnings, b, n_blocks, size, offset) {
  for (w in warnings) {
    task <- attr(w, "sibswift_task")
    placed <- is.numeric(task) && length(task) == 1L && !is.na(task) &&
      task >= 1L && task <= size
    # A warning that names no task of this block is a malformed piece:
    # re-emitting it would present the worker's block-local position as one of
    # the dispatch's.
    if (!placed) {
      cli::cli_abort(c(
        "Block {b} of {n_blocks} came back with a warning that names no task in it.",
        "x" = paste(
          "Every warning a worker sends is tagged with the position of the task",
          "that raised it, 1 to {size}; this one carries {(.parallel_show(task))}."
        ),
        "i" = "The call aborts rather than re-emitting a warning it cannot place."
      ))
    }
    attr(w, "sibswift_task") <- offset + task
    warning(w)
  }
  invisible(NULL)
}
