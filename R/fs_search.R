# Pure serial offspring reconstruction search; all replacements require strict improvement.

.fs_stop <- function(code, fmt, ...) stop(sprintf(paste0("[", code, "] ", fmt), ...), call. = FALSE)

# Scale the relocation self-check with the description length. Eight ulps
# leaves room for the two arithmetic paths while remaining far below any
# meaningful model difference.
.fs_dl_tolerance <- function(...) {
  values <- c(...)
  8 * .Machine$double.eps * max(1, abs(values))
}

.fs_refine_exact_cap <- function(cfg) cfg$exact_max

.fs_partition_cache <- new.env(parent = emptyenv())

.fs_incidence_bits <- function(sizes, kb) ifelse(kb > 1L, sizes * log2(pmax(kb, 1)), 0)

.fs_block_bits <- function(stirling, nb, kb) .fs_log2_stirling(stirling, nb, kb) + .fs_incidence_bits(nb, kb)

.fs_structure_bits <- function(stirling, n, sizes, kb, kmax) {
  log2(kmax) +
    .fs_log2_stirling(stirling, n, length(sizes)) +
    sum(
      .fs_log2_stirling(stirling, sizes, kb) +
        .fs_incidence_bits(sizes, kb)
    )
}

.fs_log2_add <- function(a, b) {
  mx <- pmax(a, b)
  out <- mx
  ok <- is.finite(mx)
  if (any(ok)) {
    out[ok] <- mx[ok] + log2(1 + 2^(pmin(a, b)[ok] - mx[ok]))
  }
  out
}

# Only the active reconstruction scope may hold a native pointer; nested scopes restore their caller.
.fs_fused_state <- new.env(parent = emptyenv())
.fs_fused_state$pointer <- NULL
.fs_fused_state$status <- NULL
.fs_fused_state$pair_status <- NULL
.fs_fused_state$split_status <- NULL
.fs_fused_state$calls <- list(reduction = 0L, pair = 0L, split = 0L)
.fs_fused_state$fallbacks <- list()

.fs_count_call <- function(component) {
  calls <- .fs_fused_state$calls
  calls[[component]] <- calls[[component]] + 1L
  .fs_fused_state$calls <- calls
  invisible(NULL)
}

# Largest marker count the compiled pair and split kernels accept; it mirrors
# the literal bound in src/fs_pair.cpp and src/fs_split.cpp.
.fs_native_max_markers <- 100000L

# Native admission is decided on a small probe, so a component that was
# admitted can still meet an input outside its contract (for example more
# markers than the kernel accepts). The pure-R result is kept, but the switch
# is never silent: warn once per reconstruction scope and keep the first reason
# for the published status.
.fs_note_fallback <- function(component, reason) {
  fallbacks <- .fs_fused_state$fallbacks
  if (!is.null(fallbacks[[component]])) return(invisible(NULL))
  fallbacks[[component]] <- reason
  .fs_fused_state$fallbacks <- fallbacks
  if (!.parallel_worker_active()) {
    cli::cli_warn(c(
      "Native {component} scoring cannot take this input; pure-R {component} scoring is used instead.",
      "x" = "Reason: {reason}.",
      "i" = "The pure-R path can be orders of magnitude slower on large inputs.",
      "i" = "Use `control$backend = \"R\"` to select the pure-R path explicitly."
    ))
  }
  invisible(NULL)
}

.fs_fallback_reason <- function(kern, default) {
  if (isTRUE(kern$m > .fs_native_max_markers)) {
    return(paste0(
      "the marker count ", format(kern$m, scientific = FALSE, trim = TRUE),
      " exceeds the native limit of ", .fs_native_max_markers
    ))
  }
  default
}

.fs_native_backends <- c("cpp", "R")

# The exact environment is the certified reproduction profile, recorded only
# for diagnostics. General C++ use is decided by symbol availability and the
# compile-time floating-point safety flag.
.fs_reproduction_profile <- function() {
  list(
    r_version = "4.5.3",
    r_svn = "89597",
    r_platform = "x86_64-pc-linux-gnu",
    gcc_major = 13L,
    gcc_minor = 3L,
    libc_version = "2.39"
  )
}

.fs_backend_request <- function(control) {
  if (!is.list(control) || is.object(control) || !"backend" %in% names(control)) {
    return("cpp")
  }
  backend <- control$backend
  if (!is.character(backend) || length(backend) != 1L || is.na(backend) ||
      !backend %in% .fs_native_backends) {
    cli::cli_abort(c(
      "`control$backend` must be one of \"cpp\" or \"R\".",
      "x" = "It is {.val {backend}}."
    ))
  }
  backend
}

.fs_capability_check <- function(info) {
  fail <- function(reason) list(eligible = FALSE, reason = reason, info = info)
  if (is.null(info)) return(fail("native_symbol_unavailable"))
  if (!isTRUE(info$safe_build)) return(fail("unsafe_native_build"))
  list(eligible = TRUE, reason = "symbol_and_build_ready", info = info)
}

.fs_profile_same_environment <- function(info, profile) {
  identical(as.character(getRversion()), profile$r_version) &&
    identical(as.character(R.version$`svn rev`), profile$r_svn) &&
    identical(R.version$platform, profile$r_platform) &&
    identical(
      c(info$gcc_major, info$gcc_minor),
      c(profile$gcc_major, profile$gcc_minor)
    ) &&
    identical(info$libc_version, profile$libc_version)
}

.fs_profile_certified <- function(info) {
  profile <- .fs_reproduction_profile()
  if (is.null(info)) return(FALSE)
  .fs_profile_same_environment(info, profile)
}

.fs_fused_info <- function() {
  tryCatch(.Call("fs_reduction_info_cpp", PACKAGE = "sibswift"), error = function(e) NULL)
}

.fs_fused_check <- function(.symbol = "fs_reduction_cpp") {
  info <- .fs_fused_info()
  capability <- .fs_capability_check(info)
  fail <- function(reason) {
    list(eligible = FALSE, reason = reason, info = info, pointer = NULL,
         certified = FALSE, capability = capability)
  }
  if (!isTRUE(capability$eligible)) return(fail(capability$reason))
  pointer <- tryCatch(
    getNativeSymbolInfo(.symbol, PACKAGE = "sibswift")$address,
    error = function(e) NULL
  )
  if (is.null(pointer)) return(fail("native_symbol_unavailable"))
  certified <- .fs_profile_certified(info)
  list(
    eligible = TRUE,
    reason = if (certified) "certified_profile" else "symbol_and_build_ready",
    info = info,
    pointer = pointer,
    certified = certified,
    capability = capability
  )
}

.fs_native_abort <- function(components, failed) {
  labels <- c(
    reduction = "reduction",
    pair = "pair scoring",
    split = "split scoring"
  )
  details <- vapply(failed, function(component) {
    paste0(labels[[component]], ": ", components[[component]]$reason)
  }, character(1L))
  .native_cpp_abort(
    "sibship reconstruction",
    reason = paste(details, collapse = "; "),
    pure_r = "`control$backend = \"R\"`"
  )
}

.fs_native_admission <- function(backend = "cpp") {
  backend <- match.arg(backend, .fs_native_backends)
  profile <- .fs_reproduction_profile()
  if (identical(backend, "R")) {
    return(list(
      requested = backend, use_cpp = FALSE, reason = "backend_requested_R",
      warning = NULL, certified = FALSE, reduction = NULL, pair = NULL,
      split = NULL, profile = profile
    ))
  }

  reduction <- tryCatch(.fs_fused_check(), error = function(e) {
    list(eligible = FALSE, reason = paste0("reduction_check_error: ", conditionMessage(e)),
         info = NULL, pointer = NULL, certified = FALSE)
  })
  pair <- tryCatch(.fs_pair_capability(), error = function(e) {
    list(eligible = FALSE, reason = paste0("pair_check_error: ", conditionMessage(e)))
  })
  split <- tryCatch(.fs_split_capability(), error = function(e) {
    list(eligible = FALSE, reason = paste0("split_check_error: ", conditionMessage(e)))
  })
  # Evaluate every component before failing so the error names every missing
  # kernel. Component status remains independent in the returned object.
  components <- list(
    reduction = reduction, pair = pair, split = split
  )
  failed <- names(components)[!vapply(
    components, function(component) isTRUE(component$eligible), logical(1L)
  )]
  if (length(failed)) {
    .fs_native_abort(components, failed)
  }

  certified <- isTRUE(reduction$certified) && isTRUE(pair$certified) &&
    isTRUE(split$certified)
  list(
    requested = backend,
    use_cpp = TRUE,
    reason = if (certified) "certified_profile" else "symbol_and_build_ready",
    warning = NULL,
    certified = certified,
    reduction = reduction,
    pair = pair,
    split = split,
    profile = profile
  )
}

# A PSOCK worker starts as a fresh R session and therefore has no inherited
# native pointer. Resolve the same component selection the master used, once
# per worker process, so closure scoring can use the C++ kernels where the
# master did. Fork workers inherit a non-NULL status and skip this step.
.fs_worker_native_begin <- function(backend = "cpp") {
  if (!is.null(.fs_fused_state$status)) return(invisible(NULL))
  status <- .fs_native_admission(backend)
  .fs_fused_state$status <- status
  .fs_fused_state$pointer <- if (isTRUE(status$use_cpp)) {
    status$reduction$pointer
  } else {
    NULL
  }
  .fs_fused_state$pair_status <- status$pair
  .fs_fused_state$split_status <- status$split
  .fs_fused_state$calls <- list(reduction = 0L, pair = 0L, split = 0L)
  .fs_fused_state$fallbacks <- list()
  invisible(status)
}

.fs_native_public_status <- function(status) {
  calls <- .fs_fused_state$calls
  fallbacks <- .fs_fused_state$fallbacks
  # `dispatch` names the kernel only while it can still be the one that ran: a
  # component that fell back to R without any native call is reported as R.
  component <- function(value, dispatch) {
    name <- sub("^cpp_fs_", "", dispatch)
    fallback <- fallbacks[[name]]
    ran_native <- isTRUE(value$eligible) &&
      (is.null(fallback) || calls[[name]] > 0L)
    list(
      eligible = isTRUE(value$eligible),
      reason = if (is.null(value$reason)) "not_evaluated" else value$reason,
      dispatch = if (ran_native) dispatch else "R",
      calls = calls[[name]],
      fallback = if (is.null(fallback)) NA_character_ else fallback
    )
  }
  if (is.null(status)) {
    return(list(
      requested = "cpp", dispatch = "R", reason = "no_native_scope",
      certified = FALSE, warning = NULL,
      compile_fp_safe = .sibswift_compile_fp_safe(),
      components = list(
        reduction = list(eligible = FALSE, reason = "no_native_scope",
                         dispatch = "R", calls = calls$reduction,
                         fallback = NA_character_),
        pair = list(eligible = FALSE, reason = "no_native_scope",
                    dispatch = "R", calls = calls$pair,
                    fallback = NA_character_),
        split = list(eligible = FALSE, reason = "no_native_scope",
                     dispatch = "R", calls = calls$split,
                     fallback = NA_character_)
      ),
      calls = calls
    ))
  }
  list(
    requested = status$requested,
    dispatch = if (isTRUE(status$use_cpp)) "cpp_fs_reduction" else "R",
    reason = status$reason,
    certified = isTRUE(status$certified),
    warning = status$warning,
    compile_fp_safe = .sibswift_compile_fp_safe(),
    components = list(
      reduction = component(status$reduction, "cpp_fs_reduction"),
      pair = component(status$pair, "cpp_fs_pair"),
      split = component(status$split, "cpp_fs_split")
    ),
    calls = calls
  )
}

.fs_fused_scope <- function(code, backend = "cpp") {
  backend <- match.arg(backend, .fs_native_backends)
  previous_pointer <- .fs_fused_state$pointer
  previous_status <- .fs_fused_state$status
  previous_pair <- .fs_fused_state$pair_status
  previous_split <- .fs_fused_state$split_status
  previous_calls <- .fs_fused_state$calls
  previous_fallbacks <- .fs_fused_state$fallbacks
  on.exit({
    .fs_fused_state$pointer <- previous_pointer
    .fs_fused_state$status <- previous_status
    .fs_fused_state$pair_status <- previous_pair
    .fs_fused_state$split_status <- previous_split
    .fs_fused_state$calls <- previous_calls
    .fs_fused_state$fallbacks <- previous_fallbacks
  })
  .fs_fused_state$pointer <- NULL
  .fs_fused_state$status <- NULL
  .fs_fused_state$pair_status <- NULL
  .fs_fused_state$split_status <- NULL
  .fs_fused_state$calls <- list(reduction = 0L, pair = 0L, split = 0L)
  .fs_fused_state$fallbacks <- list()
  status <- .fs_native_admission(backend)
  .fs_fused_state$status <- status
  if (isTRUE(status$use_cpp)) .fs_fused_state$pointer <- status$reduction$pointer
  .fs_fused_state$pair_status <- status$pair
  .fs_fused_state$split_status <- status$split
  force(code)
}

.fs_logsumexp2 <- function(la) {
  pointer <- .fs_fused_state$pointer
  if (!is.null(pointer) && is.matrix(la) && is.double(la) && !is.object(la) && ncol(la) %in% c(3L, 9L)) {
    .fs_count_call("reduction")
    # Use the registered string entry: `.Call(pointer, ...)` bypasses the
    # registration check and is reported by `R CMD check`.
    result <- .Call("fs_reduction_cpp", la, PACKAGE = .pkg_name())
    if (is.null(result)) {
      cli::cli_abort(c(
        "Native reduction returned no result after native dispatch.",
        "i" = "No pure-R retry is performed after a native computation failure."
      ))
    }
    names(result) <- names(la[, 1L])
    return(result)
  }
  .fs_logsumexp2_r(la)
}

.fs_logsumexp2_r <- function(la) {
  if (is.null(dim(la))) {
    mx <- max(la)
    if (!is.finite(mx)) {
      return(mx)
    }
    return(mx + log2(sum(2^(la - mx))))
  }
  q <- ncol(la)
  mx <- la[, 1L]
  if (q > 1L) {
    for (j in 2:q) mx <- pmax(mx, la[, j])
  }
  out <- mx
  ok <- is.finite(mx)
  if (any(ok)) {
    sub <- la[ok, , drop = FALSE] - mx[ok]
    out[ok] <- mx[ok] + log2(rowSums(2^sub))
  }
  out
}

# Exact second-kind Stirling recurrence in log2 space; tables are local to the analysis.
# The initial partition has n_blocks singleton blocks, so the recurrence must reach
# K = n_blocks even when the label bound is smaller.  The stored rectangle covers
# 0 <= n <= n_blocks and 0 <= k <= k_groups; entries outside the mathematical triangle
# k <= i remain -Inf (a zero count).  Table coverage is separate: a valid
# request k <= n beyond the rectangle is uncomputed and is an error in
# .fs_log2_stirling(), never a zero count.
.fs_stirling_table <- function(n_max, k_max) {
  n_blocks <- as.integer(n_max)
  k_groups <- max(as.integer(k_max), n_blocks)
  if (length(n_blocks) != 1L || is.na(n_blocks) || n_blocks < 0L ||
      length(k_groups) != 1L || is.na(k_groups) || k_groups < 1L) {
    cli::cli_abort("Stirling dimensions must be non-negative whole numbers.")
  }
  log_stirling <- matrix(-Inf, n_blocks + 1L, k_groups + 1L)
  log_stirling[1L, 1L] <- 0
  for (i in seq_len(n_blocks)) {
    prev <- log_stirling[i, ]
    kk <- seq_len(min(i, k_groups))
    a <- rep(-Inf, k_groups + 1L)
    b <- rep(-Inf, k_groups + 1L)
    a[kk + 1L] <- log2(kk) + prev[kk + 1L]
    b[kk + 1L] <- prev[kk]
    log_stirling[i + 1L, ] <- .fs_log2_add(a, b)
  }
  log_stirling
}

.fs_log2_stirling <- function(stirling, n, k) {
  if (length(dim(stirling)) != 2L) {
    cli::cli_abort("`TAB` must be a two-dimensional Stirling table.")
  }
  n <- as.integer(n)
  k <- as.integer(k)
  out <- rep(-Inf, length(n))
  n_max <- nrow(stirling) - 1L
  k_max <- ncol(stirling) - 1L
  # k > n is mathematical zero; n < 0 and k < 1 are the existing
  # out-of-domain conventions.  None of these asks for an uncomputed positive
  # value, so they keep the -Inf result.
  valid <- !is.na(n) & !is.na(k) & n >= 0L & k >= 1L & k <= n
  uncovered <- valid & (n > n_max | k > k_max)
  if (any(uncovered)) {
    first <- which(uncovered)[[1L]]
    first_n <- n[[first]]
    first_k <- k[[first]]
    cli::cli_abort(c(
      "The Stirling table does not cover a requested positive value.",
      "i" = paste0("Requested n = ", first_n, ", k = ", first_k, "."),
      "i" = paste0(
        "Table covers n <= ", n_max, " and k <= ", k_max,
        "; k > n is mathematical zero."
      )
    ))
  }
  covered <- valid & n <= n_max & k <= k_max
  if (any(covered)) {
    out[covered] <- stirling[cbind(n[covered] + 1L, k[covered] + 1L)]
  }
  out
}

.fs_screen_edges <- function(pm, cfg) {
  n_individuals <- nrow(pm$llFS)
  block_cols <- 128L
  has_support <- logical(n_individuals)
  chunks <- vector("list", (n_individuals + block_cols - 1L) %/% block_cols)
  for (block in seq_along(chunks)) {
    lo <- (block - 1L) * block_cols + 1L
    cols <- seq.int(lo, min(n_individuals, lo + block_cols - 1L))
    unrelated <- outer(pm$llU, pm$llU[cols], "+")
    fs <- pm$llFS[, cols, drop = FALSE] - unrelated
    hs <- pm$llHS[, cols, drop = FALSE] - unrelated

    # A row enters the tail only if every off-diagonal score is known and
    # nonpositive. Both TRUE and NA are excluded by which(!has_support).
    support <- fs > 0 | hs > 0
    support[cbind(cols, seq_along(cols))] <- FALSE
    has_support <- has_support | rowSums(support) > 0

    hits <- which(fs > cfg$screen_fs | hs > cfg$screen_hs, arr.ind = TRUE)
    hits[, 2L] <- cols[hits[, 2L]]
    chunks[[block]] <- hits[hits[, 1L] < hits[, 2L], , drop = FALSE]
  }

  u_tail <- which(!has_support)
  keep_rows <- setdiff(seq_len(n_individuals), u_tail)
  edges <- if (length(chunks)) do.call(rbind, chunks) else matrix(integer(), 0L, 2L)
  edges <- edges[edges[, 1L] %in% keep_rows & edges[, 2L] %in% keep_rows, , drop = FALSE]
  list(edges = edges, u_tail = u_tail)
}

.fs_hs_screen <- function(pm, cfg) {
  n_individuals <- nrow(pm$llFS)
  screen <- .fs_screen_edges(pm, cfg)
  u_tail <- screen$u_tail
  ut <- screen$edges
  rm(screen)
  gc(FALSE)

  # Use the same addition and subtraction as the screen, on retained indices.
  ll_u2 <- unname(pm$llU[ut[, 1L]] + pm$llU[ut[, 2L]])
  pe <- pm$llHS[ut] - ll_u2
  ord <- order(-pe, ut[, 1L], ut[, 2L])
  ut <- ut[ord, , drop = FALSE]
  pe <- pe[ord]
  n_candidates_before_cap <- nrow(ut)
  capped <- FALSE
  n_global_kept <- nrow(ut)
  n_per_individual_added <- 0L
  if (nrow(ut) > cfg$pool_cap) {
    capped <- TRUE
    ll_u2 <- ll_u2[ord]
    ord2 <- order(-pmax(pm$llFS[ut], pm$llHS[ut]) + ll_u2, ut[, 1L], ut[, 2L])
    keep <- rep(FALSE, nrow(ut))
    global <- ord2[seq_len(cfg$pool_cap)]
    keep[global] <- TRUE
    n_global_kept <- length(global)
    if (identical(cfg$closure_policy, "screened")) {
      fs_limit <- as.integer(cfg$screen_fs_per_individual)
      hs_limit <- as.integer(cfg$screen_hs_per_individual)
      fs_e <- pm$llFS[ut] - ll_u2
      hs_e <- pe
      ord_fs <- ord_hs <- integer(0)
      add <- integer(0)
      add_n <- 0L
      if (fs_limit > 0L) {
        eligible <- which(fs_e > cfg$screen_fs)
        if (length(eligible)) {
          ord_fs <- eligible[order(-fs_e[eligible], ut[eligible, 1L], ut[eligible, 2L])]
          length(add) <- length(ord_fs)
          slots <- integer(n_individuals)
          for (idx in ord_fs) {
            i <- ut[idx, 1L]
            j <- ut[idx, 2L]
            take_i <- slots[i] < fs_limit
            take_j <- slots[j] < fs_limit
            if (!take_i && !take_j) next
            add_n <- add_n + 1L
            add[add_n] <- idx
            if (take_i) slots[i] <- slots[i] + 1L
            if (take_j) slots[j] <- slots[j] + 1L
          }
        }
      }
      if (hs_limit > 0L) {
        eligible <- which(hs_e > cfg$screen_hs)
        if (length(eligible)) {
          ord_hs <- eligible[order(-hs_e[eligible], ut[eligible, 1L], ut[eligible, 2L])]
          length(add) <- length(add) + length(ord_hs)
          slots <- integer(n_individuals)
          for (idx in ord_hs) {
            i <- ut[idx, 1L]
            j <- ut[idx, 2L]
            take_i <- slots[i] < hs_limit
            take_j <- slots[j] < hs_limit
            if (!take_i && !take_j) next
            add_n <- add_n + 1L
            add[add_n] <- idx
            if (take_i) slots[i] <- slots[i] + 1L
            if (take_j) slots[j] <- slots[j] + 1L
          }
        }
      }
      add <- add[seq_len(add_n)]
      add <- unique(add[!keep[add]])
      keep[add] <- TRUE
      n_per_individual_added <- length(add)
    }
    # Return the retained subset in the established ord2 order.  This covers
    # the global cap and the screened per-individual/supplemental additions;
    # the retained set and all cap counters are unchanged.
    retained_order <- ord2[keep[ord2]]
    ut <- ut[retained_order, , drop = FALSE]
    pe <- pe[retained_order]
  }
  retained <- unique(c(ut[, 1L], ut[, 2L]))
  no_retained <- setdiff(seq_len(n_individuals), retained)
  list(
    i = ut[, 1L], j = ut[, 2L], pe = pe, n_pairs_screened = nrow(ut), n_candidates_before_cap = n_candidates_before_cap,
    capped = capped, u_tail = u_tail,
    n_global_kept = n_global_kept, n_per_individual_added = n_per_individual_added,
    n_no_retained = length(no_retained), no_retained = no_retained
  )
}

.fs_stage1_pair_key <- function(a, b) paste0(min(a, b), "-", max(a, b))

.fs_stage1_heap_state <- function(e0, cap, less) {
  h_id <- integer(cap)
  heap_n <- e0
  if (e0) h_id[seq_len(e0)] <- seq_len(e0)
  sift_up <- function(i) {
    while (i > 1L) {
      p <- i %/% 2L
      if (!less(h_id[i], h_id[p])) break
      tmp <- h_id[i]
      h_id[i] <<- h_id[p]
      h_id[p] <<- tmp
      i <- p
    }
  }
  sift_down <- function(i) {
    repeat {
      l <- 2L * i
      if (l > heap_n) break
      r <- l + 1L
      best <- l
      if (r <= heap_n && less(h_id[r], h_id[l])) best <- r
      if (!less(h_id[best], h_id[i])) break
      tmp <- h_id[i]
      h_id[i] <<- h_id[best]
      h_id[best] <<- tmp
      i <- best
    }
  }
  push <- function(id) {
    heap_n <<- heap_n + 1L
    if (heap_n > length(h_id)) length(h_id) <<- max(heap_n, 2L * length(h_id))
    h_id[heap_n] <<- id
    sift_up(heap_n)
  }
  pop <- function() {
    root <- h_id[1L]
    h_id[1L] <<- h_id[heap_n]
    heap_n <<- heap_n - 1L
    if (heap_n > 0L) sift_down(1L)
    root
  }
  n <- function() heap_n
  if (e0 > 1L) for (i in floor(e0 / 2L):1L) sift_down(i)
  list(push = push, pop = pop, n = n)
}

.fs_stage1_edge_store <- function(pi, pj, n) {
  if (length(pi) && length(pj)) {
    key0 <- paste0(pmin(pi, pj), "-", pmax(pi, pj))
    keep0 <- !duplicated(key0)
  } else {
    key0 <- character(0)
    keep0 <- logical(0)
  }
  ex <- pi[keep0]
  ey <- pj[keep0]
  et <- as.numeric(which(keep0))
  ekey <- key0[keep0]
  e0 <- length(ex)
  edge_cap <- max(1024L, e0 + 8L * n)
  ex <- as.integer(c(ex, rep(NA_integer_, edge_cap - e0)))
  ey <- as.integer(c(ey, rep(NA_integer_, edge_cap - e0)))
  et <- as.numeric(c(et, rep(NA_real_, edge_cap - e0)))
  ekey <- c(ekey, rep(NA_character_, edge_cap - e0))
  eactive <- c(rep(TRUE, e0), rep(FALSE, edge_cap - e0))
  edge_n <- e0
  n_active <- e0
  inc <- vector("list", max(2L * n, 1L))
  if (e0) {
    ids <- c(seq_len(e0), seq_len(e0))
    sp <- split(ids, c(ex[seq_len(e0)], ey[seq_len(e0)]))
    inc[as.integer(names(sp))] <- sp
  }
  for (i in seq_len(n)) if (is.null(inc[[i]])) inc[[i]] <- integer(0)
  less <- function(a, b) {
    if (et[a] != et[b]) return(et[a] < et[b])
    ekey[a] < ekey[b]
  }
  grow_edges <- function() {
    new_cap <- max(edge_n + 1L, 2L * length(ex))
    length(ex) <<- new_cap
    length(ey) <<- new_cap
    length(et) <<- new_cap
    length(ekey) <<- new_cap
    length(eactive) <<- new_cap
  }
  edge_add <- function(a, b, t, heap_push) {
    edge_n <<- edge_n + 1L
    if (edge_n > length(ex)) grow_edges()
    ex[edge_n] <<- a
    ey[edge_n] <<- b
    et[edge_n] <<- t
    ekey[edge_n] <<- .fs_stage1_pair_key(a, b)
    eactive[edge_n] <<- TRUE
    inc[[a]] <<- c(inc[[a]], edge_n)
    inc[[b]] <<- c(inc[[b]], edge_n)
    n_active <<- n_active + 1L
    heap_push(edge_n)
  }
  incident <- function(x, y) {
    out <- unique(c(inc[[x]], inc[[y]]))
    out <- out[eactive[out]]
    if (length(out)) {
      eactive[out] <<- FALSE
      n_active <<- n_active - length(out)
    }
    inc[[x]] <<- integer(0)
    inc[[y]] <<- integer(0)
    out
  }
  list(e0 = e0, cap = edge_cap, less = less, edge_add = edge_add,
       incident = incident, at = function(ids) list(ex = ex[ids], ey = ey[ids], et = et[ids]),
       is_active = function(ids) eactive[ids], times = function(ids) et[ids],
       active = function() n_active)
}

.fs_stage1_found <- function(limit, heap, is_active) {
  found_ids <- integer(limit)
  n_found <- 0L
  while (n_found < limit && heap$n() > 0L) {
    id <- heap$pop()
    if (is_active(id)) {
      n_found <- n_found + 1L
      found_ids[n_found] <- id
    }
  }
  if (n_found) found_ids[seq_len(n_found)] else integer()
}

.fs_stage1_neighbours <- function(out, x, y, ex, ey, et) {
  zs <- integer(0)
  ts <- numeric(0)
  for (e in out) {
    a <- ex[e]
    b <- ey[e]
    z <- if (a == x) b else if (b == x) a else if (a == y) b else a
    if (z == x || z == y) next
    pos <- match(z, zs)
    if (is.na(pos)) {
      zs <- c(zs, z)
      ts <- c(ts, et[e])
    } else if (et[e] < ts[pos]) {
      ts[pos] <- et[e]
    }
  }
  list(zs = zs, ts = ts)
}

.fs_stage1_edges_state <- function(pi, pj, n) {
  store <- .fs_stage1_edge_store(pi, pj, n)
  heap <- .fs_stage1_heap_state(store$e0, store$cap, store$less)
  list(add = function(a, b, t) store$edge_add(a, b, t, heap$push),
       found = function(limit) .fs_stage1_found(limit, heap, store$is_active),
       incident = store$incident,
       neighbours = function(out, x, y) {
         v <- store$at(out)
         .fs_stage1_neighbours(seq_along(out), x, y, v$ex, v$ey, v$et)
       },
       times = store$times,
       active = store$active,
       push = heap$push)
}

.fs_stage1_state <- function(pi, pj, n, kern, stirling, cfg, kmax, edges) {
  cnt <- vector("list", 2L * n)
  ll <- numeric(2L * n)
  memb <- vector("list", 2L * n)
  for (i in seq_len(n)) {
    cnt[[i]] <- .fs_counts(kern$codes, i)
    ll[i] <- .fs_ll_hs(kern, cnt[[i]])
    memb[[i]] <- i
  }
  of <- seq_len(n)
  live <- seq_len(n)
  nextid <- n + 1L
  incsum <- 0
  inc <- vapply(0:n, function(size) if (size > 1L) size * log2(size) else 0, numeric(1))
  k_groups <- n
  dl <- -sum(ll[live]) + log2(kmax) + .fs_log2_stirling(stirling, n, k_groups) + incsum
  hist_dl <- numeric(n)
  hist_k <- integer(n)
  hist_n <- 1L
  hist_dl[1L] <- dl
  hist_k[1L] <- k_groups
  best_dl <- dl
  best_of <- list(of)
  score_cache <- vector("list", 2L * n)
  score <- function(found, evals) {
    best <- Inf
    bi <- NA_integer_
    best_newll <- NA_real_
    k <- length(live)
    stirling_delta <- .fs_log2_stirling(stirling, n, k - 1L) -
      .fs_log2_stirling(stirling, n, k)
    for (t in found) {
      x <- of[pi[t]]
      y <- of[pj[t]]
      if (identical(x, y)) next
      na <- length(memb[[x]])
      nb2 <- length(memb[[y]])
      lo <- min(x, y)
      hi <- max(x, y)
      cache <- score_cache[[lo]]
      if (is.null(cache)) {
        cache <- new.env(parent = emptyenv())
        score_cache[[lo]] <<- cache
      }
      key <- as.character(hi)
      newll <- get0(key, cache, inherits = FALSE)
      if (is.null(newll)) {
        newll <- .fs_ll_hs(kern, cnt[[x]] + cnt[[y]])
        assign(key, newll, envir = cache)
      }
      evals <- evals + 1L
      dd <- (ll[x] + ll[y]) - newll
      dstruct <- stirling_delta +
        (inc[na + nb2 + 1L] - inc[na + 1L] - inc[nb2 + 1L])
      tot <- dd + dstruct
      if (!is.finite(tot)) next
      if (tot < best) {
        best <- tot
        bi <- t
        best_newll <- newll
      }
      if (evals >= cfg$block_eval_budget) break
    }
    list(best = best, bi = bi, evals = evals, newll = best_newll)
  }
  merge <- function(bi, found_ids, newll) {
    x <- of[pi[bi]]
    y <- of[pj[bi]]
    na <- length(memb[[x]])
    nb2 <- length(memb[[y]])
    cid <- nextid
    nextid <<- nextid + 1L
    zlive <- live[live != x & live != y]
    out <- edges$incident(x, y)
    nb <- edges$neighbours(out, x, y)
    for (q in seq_along(nb$zs)) edges$add(cid, nb$zs[q], nb$ts[q])
    cnt[[cid]] <<- cnt[[x]] + cnt[[y]]
    ll[cid] <<- newll
    memb[[cid]] <<- sort(c(memb[[x]], memb[[y]]))
    of[memb[[cid]]] <<- cid
    cnt[[x]] <<- matrix(0, 0L, 0L)
    cnt[[y]] <<- matrix(0, 0L, 0L)
    memb[[x]] <<- integer(0)
    memb[[y]] <<- integer(0)
    ll[x] <<- NA_real_
    ll[y] <<- NA_real_
    for (id in found_ids) edges$push(id)
    live <<- c(zlive, cid)
    incsum <<- incsum + inc[na + nb2 + 1L] - inc[na + 1L] - inc[nb2 + 1L]
    k_groups <<- k_groups - 1L
    dl <<- -sum(ll[live]) + log2(kmax) + .fs_log2_stirling(stirling, n, k_groups) + incsum
    hist_n <<- hist_n + 1L
    hist_dl[hist_n] <<- dl
    hist_k[hist_n] <<- k_groups
    if (!is.na(dl) && (is.na(best_dl) || dl < best_dl)) {
      best_dl <<- dl
      best_of[[1L]] <<- of
    }
    invisible(NULL)
  }
  list(score = score, merge = merge, n_live = function() length(live),
       hist_dl = function() hist_dl[seq_len(hist_n)],
       hist_k = function() hist_k[seq_len(hist_n)],
       hist_of = function() best_of)
}

.fs_stage1 <- function(kern, pool, cfg, stirling, n) {
  kmax <- cfg$k_max
  pi <- pool$i
  pj <- pool$j
  edges <- .fs_stage1_edges_state(pi, pj, n)
  state <- .fs_stage1_state(pi, pj, n, kern, stirling, cfg, kmax, edges)
  evals <- 0L
  rounds <- 0L
  stop_reason <- "none"
  repeat {
    if (state$n_live() <= 1L) {
      stop_reason <- "one_block"
      break
    }
    if (evals >= cfg$block_eval_budget) {
      stop_reason <- "budget"
      break
    }
    if (edges$active() <= 0L) {
      stop_reason <- "pool_exhausted"
      break
    }
    found_ids <- edges$found(cfg$candidates_per_sweep)
    if (!length(found_ids)) {
      stop_reason <- "pool_exhausted"
      break
    }
    found <- as.integer(edges$times(found_ids))
    rounds <- rounds + 1L
    scored <- state$score(found, evals)
    evals <- scored$evals
    if (is.na(scored$bi) || !is.finite(scored$best)) {
      stop_reason <- "no_candidate"
      break
    }
    if (scored$best >= 0) {
      stop_reason <- "no_improving_merge"
      break
    }
    state$merge(scored$bi, found_ids, scored$newll)
  }
  hist_dl <- state$hist_dl()
  hist_k <- state$hist_k()
  hist_of <- state$hist_of()
  ai <- which.min(hist_dl)
  snap <- if (length(ai)) hist_of[[1L]] else hist_of[[ai]]
  groups <- split(seq_len(n), snap)
  groups <- groups[order(vapply(groups, min, integer(1)))]
  list(groups = unname(groups), K = hist_k[ai], DL = hist_dl[ai],
       curve_K = hist_k, curve_DL = hist_dl, rounds = rounds, evals = evals,
       budget = cfg$block_eval_budget, stop_reason = stop_reason,
       argmin_index = ai, path_len = length(hist_dl))
}
# Data-free memoization is bounded to Bell partitions for sizes 1..9.
.fs_set_partitions <- function(nb) {
  if (length(nb) != 1L || !is.finite(nb) || nb != floor(nb) || nb < 1L || nb > 9L) {
    .fs_stop("PARTITIONS", "Set-partition enumeration requires an integer in 1..9.")
  }
  key <- as.character(nb)
  hit <- .fs_partition_cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  out <- list()
  a <- integer(nb)
  rec <- function(i, mx) {
    if (i > nb) {
      out[[length(out) + 1L]] <<- a
      return(invisible(NULL))
    }
    for (v in seq_len(mx + 1L)) {
      a[i] <<- v
      rec(i + 1L, max(mx, v))
    }
  }
  a[1L] <- 1L
  rec(2L, 1L)
  assign(key, out, envir = .fs_partition_cache)
  out
}

.fs_refine_exact <- function(kern, cnt1, nb, bits_of, glab) {
  parts <- .fs_set_partitions(nb)
  memo <- new.env(parent = emptyenv())
  log_a_of <- function(idx) {
    key <- as.character(sum(2^(idx - 1L)))
    v <- memo[[key]]
    if (is.null(v)) {
      v <- .fs_log_a_family(kern, Reduce(`+`, cnt1[idx]))
      assign(key, v, envir = memo)
    }
    v
  }
  best <- Inf
  bq <- NA_integer_
  bll <- NA_real_
  gb <- NA_real_
  for (q in seq_along(parts)) {
    lab <- parts[[q]]
    fams <- split(seq_len(nb), lab)
    ll <- .fs_ll_nested(kern, lapply(fams, log_a_of))
    b <- bits_of(length(fams), ll)
    if (identical(lab, glab)) {
      gb <- b
    }
    if (is.finite(b) && b < best) {
      best <- b
      bq <- q
      bll <- ll
    }
  }
  if (is.na(bq) || is.na(gb)) {
    .fs_stop("R16", "exact family search found no finite partition of %d members", nb)
  }
  fams <- unname(split(seq_len(nb), parts[[bq]]))
  list(fam = fams, kb = length(fams), ll = bll, bits = best, descent_bits = gb, n_partitions = length(parts))
}

# Divisive candidates for blocks larger than the exact-enumeration cap. The
# greedy ascent only merges, so it cannot recover a partition such as 8+8+8
# once two true families have been merged. Average-linkage cuts of the FS score
# matrix supply those splits; they are heuristics, and every candidate is
# priced with the same block description length before acceptance.
.fs_hclust_tree <- function(sub_matrix) {
  n <- nrow(sub_matrix)
  finite <- is.finite(sub_matrix)
  if (!any(finite)) {
    return(NULL)
  }
  lo <- min(sub_matrix[finite])
  hi <- max(sub_matrix[finite])
  if (!is.finite(lo) || !is.finite(hi)) {
    return(NULL)
  }
  s <- sub_matrix
  s[!finite] <- lo
  d <- hi - s
  diag(d) <- 0
  d[d < 0] <- 0
  hc <- tryCatch(stats::hclust(stats::as.dist(d), method = "average"), error = function(e) NULL)
  if (is.null(hc)) {
    return(NULL)
  }
  list(hc = hc, n = n)
}

.fs_hclust_groups_from_tree <- function(tree, k) {
  n <- tree$n
  k <- as.integer(k)
  if (k < 2L || k >= n) {
    return(NULL)
  }
  cl <- tryCatch(stats::cutree(tree$hc, k = k), error = function(e) NULL)
  if (is.null(cl) || length(unique(cl)) < k) {
    return(NULL)
  }
  groups <- unname(split(seq_len(n), cl))
  groups[order(vapply(groups, min, integer(1)))]
}

.fs_hclust_groups <- function(sub_matrix, k) {
  if (as.integer(k) < 2L || as.integer(k) >= nrow(sub_matrix)) {
    return(NULL)
  }
  tree <- .fs_hclust_tree(sub_matrix)
  if (is.null(tree)) {
    return(NULL)
  }
  .fs_hclust_groups_from_tree(tree, k)
}

# Require improvements beyond `.fs_dl_tolerance` so mathematically tied splits
# keep the canonical lowest-mask winner across BLAS/libm rounding differences.
.fs_split_improves <- function(bits, best) {
  is.finite(bits) &&
    (!is.finite(best) || bits < best - .fs_dl_tolerance(best, bits))
}

# Exhaustive binary split for a family small enough to enumerate. Fixing the
# first member removes the complementary duplicate; every non-trivial split is
# priced by the same block description length as the greedy path.
.fs_best_binary_split_r <- function(kern, f, other_fams, cnt1, stirling, nb, max_size = 16L) {
  m <- length(f)
  if (m < 4L || m > max_size) {
    return(NULL)
  }
  log_a_of <- function(g) .fs_log_a_family(kern, Reduce(`+`, cnt1[g]))
  la_other <- lapply(other_fams, log_a_of)
  acc_other <- if (length(la_other)) {
    Reduce(`+`, la_other)
  } else {
    matrix(0, kern$m, 3L)
  }
  rest <- f[-1L]
  nrest <- length(rest)
  # Every binary partition has the same family count and coding price.
  split_price <- .fs_block_bits(stirling, nb, length(other_fams) + 2L)
  best <- Inf
  best_g1 <- NULL
  best_g2 <- NULL
  best_ll <- NA_real_
  for (mask in seq_len(2^nrest - 2L)) {
    sel <- bitwAnd(mask, 2^(seq_len(nrest) - 1L)) > 0L
    g1 <- c(f[1L], rest[sel])
    g2 <- rest[!sel]
    if (length(g1) < 2L || length(g2) < 2L) {
      next
    }
    acc <- acc_other + log_a_of(sort(g1)) + log_a_of(g2)
    ll <- sum(.fs_logsumexp2(kern$lh + acc))
    bits <- -ll + split_price
    if (.fs_split_improves(bits, best)) {
      best <- bits
      best_g1 <- sort(g1)
      best_g2 <- g2
      best_ll <- ll
    }
  }
  if (is.null(best_g1)) {
    return(NULL)
  }
  list(g1 = best_g1, g2 = best_g2, ll = best_ll, bits = best)
}

# Keep the greedy path and replace it only for a strict decrease at the same price.
.fs_refine_candidates <- function(fam, ut, nb, limit, start = 1L) {
  fid <- integer(nb)
  for (j in seq_along(fam)) fid[fam[[j]]] <- j
  if (start > nrow(ut)) {
    return(list())
  }
  seen <- numeric(0)
  cand <- vector("list", limit)
  n_cand <- 0L
  stride <- as.double(nb) + 1
  for (first in seq.int(start, nrow(ut), by = 256L)) {
    idx <- first:min(first + 255L, nrow(ut))
    fa <- fid[ut[idx, 1L]]
    fb <- fid[ut[idx, 2L]]
    cross <- which(fa != fb)
    if (!length(cross)) {
      next
    }
    a <- pmin(fa[cross], fb[cross])
    b <- pmax(fa[cross], fb[cross])
    key <- a * stride + b
    keep <- !(key %in% seen) & !duplicated(key)
    if (any(keep)) {
      for (q in which(keep)) {
        n_cand <- n_cand + 1L
        cand[[n_cand]] <- c(a[[q]], b[[q]])
        if (n_cand >= limit) {
          break
        }
      }
      seen <- c(seen, key[keep])
    }
    if (n_cand >= limit) {
      break
    }
  }
  if (n_cand) cand[seq_len(n_cand)] else list()
}

.fs_refine_evaluate <- function(cand, cntf, log_a, kern, bits_of, fam,
                                prefix = NULL, cache = NULL, ids = NULL) {
  bestc <- Inf
  bi <- NA_integer_
  bestll <- NA_real_
  best_log_a <- NULL
  for (t in seq_along(cand)) {
    a <- cand[[t]][1L]
    b <- cand[[t]][2L]
    if (is.null(prefix) || is.null(cache) || is.null(ids)) {
      new_a <- .fs_log_a_family(kern, cntf[[a]] + cntf[[b]])
      lst <- log_a
      lst[[a]] <- new_a
      lst[[b]] <- NULL
      newll <- .fs_ll_nested(kern, lst)
    } else {
      lo <- min(ids[[a]], ids[[b]])
      hi <- max(ids[[a]], ids[[b]])
      key <- as.character(hi)
      new_a <- get0(key, cache[[lo]], inherits = FALSE)
      if (is.null(new_a)) {
        new_a <- .fs_log_a_family(kern, cntf[[a]] + cntf[[b]])
        assign(key, new_a, envir = cache[[lo]])
      }
      acc <- prefix[[a]] + new_a
      if (a < length(log_a)) {
        for (j in seq.int(a + 1L, length(log_a))) {
          if (j != b) acc <- acc + log_a[[j]]
        }
      }
      newll <- .fs_ll_nested_acc(kern, acc)
    }
    bts <- bits_of(length(fam) - 1L, newll)
    if (bts < bestc) {
      bestc <- bts
      bi <- t
      bestll <- newll
      best_log_a <- new_a
    }
  }
  list(bestc = bestc, bi = bi, bestll = bestll, best_log_a = best_log_a)
}

.fs_refine_scan_start <- function(fam, ut, nb, start) {
  fid <- integer(nb)
  for (j in seq_along(fam)) fid[fam[[j]]] <- j
  while (start <= nrow(ut) && fid[ut[start, 1L]] == fid[ut[start, 2L]]) {
    start <- start + 1L
  }
  start
}

.fs_refine_prefix <- function(log_a, m) {
  prefix <- vector("list", length(log_a) + 1L)
  prefix[[1L]] <- matrix(0, m, 3L)
  for (j in seq_along(log_a)) prefix[[j + 1L]] <- prefix[[j]] + log_a[[j]]
  prefix
}

.fs_refine_cache_drop <- function(cache, drop) {
  for (x in drop) {
    key <- as.character(x)
    for (other in cache) {
      if (exists(key, other, inherits = FALSE)) rm(list = key, envir = other)
    }
    cache[[x]] <- new.env(parent = emptyenv())
  }
  cache
}

.fs_refine_descent <- function(kern, sub_matrix, cfg, cntf, log_a, fam, llv, cur,
                               best, best_fam, best_kb, best_ll, path, bits_of, nb) {
  ut <- which(upper.tri(sub_matrix), arr.ind = TRUE)
  if (nrow(ut)) {
    subv <- sub_matrix[ut]
    ut <- ut[order(-subv, ut[, 1L], ut[, 2L]), , drop = FALSE]
  }
  steps <- 0L
  path_kb <- c(path$kb[[1L]], rep.int(NA_integer_, nb - 1L))
  path_ll <- c(path$ll[[1L]], rep.int(NA_real_, nb - 1L))
  path_bits <- c(path$bits[[1L]], rep.int(NA_real_, nb - 1L))
  ids <- as.list(seq_along(fam))
  next_id <- nb + 1L
  cache <- lapply(seq_len(2L * nb), function(i) new.env(parent = emptyenv()))
  scan_start <- 1L
  repeat {
    if (length(fam) <= 1L) {
      break
    }
    if (!nrow(ut)) {
      break
    }
    scan_start <- .fs_refine_scan_start(fam, ut, nb, scan_start)
    cand <- .fs_refine_candidates(fam, ut, nb, cfg$refine_candidates, start = scan_start)
    if (!length(cand)) {
      break
    }
    prefix <- .fs_refine_prefix(log_a, kern$m)
    ev <- .fs_refine_evaluate(cand, cntf, log_a, kern, bits_of, fam, prefix, cache, ids)
    if (is.na(ev$bi) || !is.finite(ev$bestc) || ev$bestc >= cur) {
      break
    }
    a <- cand[[ev$bi]][1L]
    b <- cand[[ev$bi]][2L]
    cache <- .fs_refine_cache_drop(cache, c(ids[[a]], ids[[b]]))
    cntf[[a]] <- cntf[[a]] + cntf[[b]]
    cntf[[b]] <- NULL
    log_a[[a]] <- ev$best_log_a
    log_a[[b]] <- NULL
    fam[[a]] <- sort(c(fam[[a]], fam[[b]]))
    fam[[b]] <- NULL
    ids[[a]] <- next_id
    ids[[b]] <- NULL
    next_id <- next_id + 1L
    llv <- ev$bestll
    cur <- ev$bestc
    steps <- steps + 1L
    path_kb[[steps + 1L]] <- length(fam)
    path_ll[[steps + 1L]] <- llv
    path_bits[[steps + 1L]] <- cur
    if (cur < best) {
      best <- cur
      best_fam <- fam
      best_kb <- length(fam)
      best_ll <- llv
    }
  }
  if (steps > 0L) {
    added <- seq.int(2L, steps + 1L)
    path <- rbind(path, data.frame(
      kb = path_kb[added], ll = path_ll[added], bits = path_bits[added]
    ))
  }
  list(
    cntf = cntf, log_a = log_a, fam = fam, llv = llv, cur = cur,
    best = best, best_fam = best_fam, best_kb = best_kb, best_ll = best_ll,
    path = path, steps = steps
  )
}

.fs_refine_exact_stage <- function(kern, cnt1, nb, bits_of, cap, best, best_fam,
                                   best_kb, best_ll, search) {
  if (!(cap > 0L && nb >= 2L)) {
    return(list(best = best, best_fam = best_fam, best_kb = best_kb,
                best_ll = best_ll, search = search))
  }
  if (nb <= cap) {
    gfam <- best_fam[order(vapply(best_fam, min, integer(1)))]
    glab <- integer(nb)
    for (j in seq_along(gfam)) glab[gfam[[j]]] <- j
    ex <- .fs_refine_exact(kern, cnt1, nb, bits_of, glab)
    if (ex$bits < ex$descent_bits) {
      best_fam <- ex$fam
      best_kb <- ex$kb
      best_ll <- ex$ll
      best <- ex$bits
      search <- "exact"
    }
  } else {
    llf <- .fs_ll_nested(kern, list(.fs_log_a_family(kern, Reduce(`+`, cnt1))))
    bf <- bits_of(1L, llf)
    if (is.finite(bf) && bf < best) {
      best_fam <- list(seq_len(nb))
      best_kb <- 1L
      best_ll <- llf
      best <- bf
      search <- "all_fs"
    }
  }
  list(best = best, best_fam = best_fam, best_kb = best_kb,
       best_ll = best_ll, search = search)
}

.fs_refine_hclust_stage <- function(kern, cnt1, sub_matrix, nb, cap, bits_of,
                                    best, best_fam, best_kb, best_ll, search) {
  if (!(nb >= 4L && nb <= 128L && (cap <= 0L || nb > cap))) {
    return(list(best = best, best_fam = best_fam, best_kb = best_kb,
                best_ll = best_ll, search = search))
  }
  tree <- .fs_hclust_tree(sub_matrix)
  if (is.null(tree)) {
    return(list(best = best, best_fam = best_fam, best_kb = best_kb,
                best_ll = best_ll, search = search))
  }
  cache <- new.env(parent = emptyenv())
  log_a_of <- function(g) {
    key <- paste(g, collapse = "-")
    value <- get0(key, cache, inherits = FALSE)
    if (is.null(value)) {
      value <- .fs_log_a_family(kern, Reduce(`+`, cnt1[g]))
      assign(key, value, envir = cache)
    }
    value
  }
  max_k <- min(nb, 8L)
  for (k in 2:max_k) {
    grp <- .fs_hclust_groups_from_tree(tree, k)
    if (is.null(grp) || length(grp) != k) {
      next
    }
    la <- lapply(grp, log_a_of)
    ll <- .fs_ll_nested(kern, la)
    bts <- bits_of(length(grp), ll)
    if (is.finite(bts) && bts < best) {
      best <- bts
      best_fam <- grp
      best_kb <- length(grp)
      best_ll <- ll
      search <- "hclust"
    }
  }
  list(best = best, best_fam = best_fam, best_kb = best_kb,
       best_ll = best_ll, search = search)
}

.fs_refine_split_stage <- function(kern, cnt1, stirling, nb, split_max,
                                   best, best_fam, best_kb, best_ll, search) {
  if (!(split_max >= 4L && nb <= 64L)) {
    return(list(best = best, best_fam = best_fam, best_kb = best_kb,
                best_ll = best_ll, search = search))
  }
  repeat {
    changed <- FALSE
    for (fi in seq_along(best_fam)) {
      f <- best_fam[[fi]]
      if (length(f) < 4L || length(f) > split_max) {
        next
      }
      sp <- .fs_best_binary_split(kern, f, best_fam[-fi], cnt1, stirling, nb, max_size = split_max)
      if (!is.null(sp) && is.finite(sp$bits) && sp$bits < best) {
        best <- sp$bits
        best_fam <- c(best_fam[-fi], list(sp$g1, sp$g2))
        best_fam <- best_fam[order(vapply(best_fam, min, integer(1)))]
        best_kb <- length(best_fam)
        best_ll <- sp$ll
        search <- "split_exact"
        changed <- TRUE
        break
      }
    }
    if (!changed) {
      break
    }
  }
  list(best = best, best_fam = best_fam, best_kb = best_kb,
       best_ll = best_ll, search = search)
}

.fs_refine <- function(kern, members, sub_matrix, cfg, stirling) {
  nb <- length(members)
  cntf <- lapply(members, function(i) .fs_counts(kern$codes, i))
  cnt1 <- cntf
  log_a <- lapply(cntf, function(c) .fs_log_a_family(kern, c))
  fam <- as.list(seq_along(members))
  llv <- .fs_ll_nested(kern, log_a)
  kb <- nb
  bits_of <- function(kb, ll) -ll + .fs_block_bits(stirling, nb, kb)
  cur <- bits_of(kb, llv)
  best <- cur
  best_fam <- fam
  best_kb <- kb
  best_ll <- llv
  path <- data.frame(kb = kb, ll = llv, bits = cur)
  descent <- .fs_refine_descent(
    kern, sub_matrix, cfg, cntf, log_a, fam, llv, cur, best, best_fam,
    best_kb, best_ll, path, bits_of, nb
  )
  best <- descent$best
  best_fam <- descent$best_fam
  best_kb <- descent$best_kb
  best_ll <- descent$best_ll
  path <- descent$path
  steps <- descent$steps
  cap <- .fs_refine_exact_cap(cfg)
  search <- "descent"
  exact <- .fs_refine_exact_stage(
    kern, cnt1, nb, bits_of, cap, best, best_fam, best_kb, best_ll, search
  )
  best <- exact$best
  best_fam <- exact$best_fam
  best_kb <- exact$best_kb
  best_ll <- exact$best_ll
  search <- exact$search
  hclust <- .fs_refine_hclust_stage(
    kern, cnt1, sub_matrix, nb, cap, bits_of, best, best_fam, best_kb, best_ll, search
  )
  best <- hclust$best
  best_fam <- hclust$best_fam
  best_kb <- hclust$best_kb
  best_ll <- hclust$best_ll
  search <- hclust$search
  # The divisive candidates above are heuristics. For a block small enough to
  # enumerate, exhaustively split each candidate family into two and keep any
  # strict description-length improvement; this recovers a hidden 8+8 inside a
  # 16-member family that greedy merging produced. `split_exact_max` is the
  # explicit family-size cap; 0 disables this enumeration.
  split_max <- if (is.null(cfg$split_exact_max)) 16L else as.integer(cfg$split_exact_max)
  split <- .fs_refine_split_stage(
    kern, cnt1, stirling, nb, split_max, best, best_fam, best_kb, best_ll, search
  )
  best <- split$best
  best_fam <- split$best_fam
  best_kb <- split$best_kb
  best_ll <- split$best_ll
  search <- split$search
  list(
    members = members, nb = nb, kb = best_kb, ll = best_ll, bits = best, search = search, families = lapply(
      best_fam,
      function(z) sort(members[z])
    ), path = path, steps = steps, kb_hs = nb, ll_hs = path$ll[1L], bits_hs = path$bits[1L],
    kb_fs = 1L, ll_fs = path$ll[nrow(path)], bits_fs = path$bits[nrow(path)]
  )
}

.fs_config_dl <- function(stirling, cfg, blocks, single_ll, n) {
  sizes <- vapply(blocks, function(b) as.numeric(b$nb), numeric(1))
  kb <- vapply(blocks, function(b) as.numeric(b$kb), numeric(1))
  covered <- unlist(lapply(blocks, function(b) b$members))
  free <- setdiff(seq_len(n), covered)
  data_tot <- sum(vapply(blocks, function(b) b$ll, numeric(1))) + sum(single_ll[free])
  if (length(free)) {
    sizes <- c(sizes, rep(1, length(free)))
    kb <- c(kb, rep(1, length(free)))
  }
  k_groups <- length(sizes)
  struct <- .fs_structure_bits(stirling, n, sizes, kb, cfg$k_max)
  list(DL = -data_tot + struct, data = data_tot, struct = struct, K = k_groups, n_free = length(free))
}

.fs_single_ll_of <- function(kernx, members) {
  v <- 0
  for (i in members) v <- v + sum(kernx$lp[cbind(seq_len(kernx$m), kernx$codes[i, ])])
  v
}

.fs_block_option_dl <- function(kernx, b, stirling, cfg, n, k_others) {
  cnt_all <- .fs_counts(kernx$codes, b$members)
  la <- lapply(b$families, function(f) .fs_log_a_family(kernx, .fs_counts(kernx$codes, f)))
  ll_c <- .fs_ll_nested(kernx, la)
  ll_h <- .fs_ll_hs(kernx, cnt_all)
  ll_f <- .fs_ll_fs(kernx, cnt_all)
  ll_d <- .fs_single_ll_of(kernx, b$members)
  base <- .fs_log2_stirling(stirling, n, k_others + 1L)
  out <- c(chosen = -ll_c + .fs_block_bits(stirling, b$nb, b$kb) + base, hs = -ll_h + .fs_block_bits(
    stirling,
    b$nb, b$nb
  ) + base, fs = -ll_f + .fs_block_bits(stirling, b$nb, 1L) + base, dissolve = -ll_d + .fs_log2_stirling(
    stirling,
    n, k_others + b$nb
  ))
  distinct <- c(chosen = TRUE, hs = b$kb != b$nb, fs = b$kb != 1L, dissolve = TRUE)
  out <- out[distinct]
  attr(out, "compared") <- names(out)
  attr(out, "finite") <- is.finite(out)
  out
}

# Signed support concerns the selected explanation. Numerical defects must not exclude a model.
.fs_confirm_options <- function(options_list, band_bits, family = FALSE) {
  model <- lapply(seq_along(options_list), function(i) {
    options <- options_list[[i]]
    bad <- is.na(options) | options == -Inf
    if (any(bad)) {
      stop(sprintf(
        "Invalid description length in confirmation model %d (%s): NA, NaN and -Inf are forbidden.",
        i, paste(names(options)[bad], collapse = ", ")
      ), call. = FALSE)
    }
    comparable <- any(is.finite(options))
    chosen_finite <- is.finite(options[["chosen"]])
    margin <- if (comparable) {
      min(options[names(options) != "chosen"]) - options[["chosen"]]
    } else {
      NA_real_
    }
    list(
      admissible = comparable, chosen_finite = chosen_finite, margin = unname(margin),
        best = if (comparable) names(options)[which.min(options)] else NA_character_,
      state = if (comparable) "COMPARABLE" else "ALL_EXPLANATIONS_IMPOSSIBLE", margin_state = if (!comparable) {
        "NOT_COMPARABLE"
      } else if (is.finite(margin)) {
        "FINITE"
      } else if (margin >
        0) {
        "POSITIVE_INFINITY"
      } else {
        "NEGATIVE_INFINITY"
      }
    )
  })
  adm <- vapply(model, `[[`, logical(1), "admissible")
  chosen_finite <- vapply(model, `[[`, logical(1), "chosen_finite")
  marg <- vapply(model, `[[`, numeric(1), "margin")
  dec <- vapply(model, `[[`, character(1), "best")
  grid <- which(adm & seq_along(adm) > 1L)
  flip <- adm[1L] && any(dec[grid] != dec[1L])
  reasons <- character(0)
  if (!adm[1L]) {
    reasons <- c(reasons, "DEFAULT_MODEL_INADMISSIBLE")
  }
  if (adm[1L]) {
    if (!chosen_finite[1L]) {
      reasons <- c(reasons, "CHOSEN_EXPLANATION_IMPOSSIBLE")
    }
    if (marg[1L] < 0) {
      reasons <- c(reasons, "CHOSEN_NOT_BEST")
    }
    if (marg[1L] == 0) {
      reasons <- c(reasons, "CHOSEN_TIED")
    }
    if (marg[1L] < band_bits) {
      reasons <- c(reasons, "MARGIN_BELOW_BAND")
    }
  }
  if (any(marg[grid] <= 0)) {
    reasons <- c(reasons, "GRID_DOES_NOT_SUPPORT_CHOSEN")
  }
  if (flip) {
    reasons <- c(reasons, "ARGMIN_FLIPS_ACROSS_ERROR_CELLS")
  }
  if (family && length(reasons)) {
    reasons <- ifelse(reasons == "ARGMIN_FLIPS_ACROSS_ERROR_CELLS", "FS_FAMILY_FLIPS_ACROSS_ERROR_CELLS",
      paste0("FS_FAMILY_", reasons)
    )
  }
  list(
    margin = marg[1L], best = dec[1L], reason = paste(reasons, collapse = "+"), reasons = reasons,
    decisions = dec, admissible = adm, margins = marg, options = options_list[[1L]],
      compared = names(options_list[[1L]]),
    flip = flip, confirmed = !length(reasons), chosen_finite = chosen_finite, model_reasons = vapply(
      model,
      `[[`, character(1), "state"
    ), margin_states = vapply(model, `[[`, character(1), "margin_state"),
    all_options = options_list
  )
}

.fs_certificate <- function(kernx_list, b, stirling, cfg, n, k_others) {
  options <- lapply(kernx_list, function(k) .fs_block_option_dl(k, b, stirling, cfg, n, k_others))
  .fs_confirm_options(options, cfg$band_bits)
}

.fs_family_option_dl <- function(kernx, b, fi, stirling, cfg, split = NULL) {
  f <- b$families[[fi]]
  k_split <- length(b$families) - 1L + length(f)
  log_a_of <- function(g) .fs_log_a_family(kernx, .fs_counts(kernx$codes, g))
  la_split <- c(lapply(f, log_a_of), lapply(b$families[setdiff(seq_along(b$families), fi)], log_a_of))
  ll_split <- .fs_ll_nested(kernx, la_split)
  ll_chosen <- .fs_ll_nested(kernx, lapply(b$families, log_a_of))
  out <- c(chosen = -ll_chosen + .fs_block_bits(stirling, b$nb, b$kb), split = -ll_split + .fs_block_bits(
    stirling,
    b$nb, k_split
  ))
  # The singleton split is not the only alternative: a family can also be two
  # or more FS families. Score the best binary split from the same exhaustive
  # candidate used by the search, so a spurious 16-family cannot be confirmed
  # merely because the 8+8 explanation was never priced.
  k_alt <- length(b$families) - 1L + 2L
  if (!is.null(split) && length(split$g1) >= 2L && length(split$g2) >= 2L) {
    la_alt <- c(
      list(log_a_of(split$g1), log_a_of(split$g2)),
      lapply(b$families[setdiff(seq_along(b$families), fi)], log_a_of)
    )
    ll_alt <- .fs_ll_nested(kernx, la_alt)
    out <- c(out, split_fs = -ll_alt + .fs_block_bits(stirling, b$nb, k_alt))
  } else if (length(f) >= 4L && length(f) <= 64L) {
    pm <- .fs_pair_matrices(kernx, f)
    grp <- .fs_hclust_groups(pm$llFS - pm$llHS, 2L)
    if (!is.null(grp) && length(grp) == 2L) {
      la_alt <- c(
        lapply(grp, function(g) log_a_of(f[g])),
        lapply(b$families[setdiff(seq_along(b$families), fi)], log_a_of)
      )
      ll_alt <- .fs_ll_nested(kernx, la_alt)
      out <- c(out, split_fs = -ll_alt + .fs_block_bits(stirling, b$nb, k_alt))
    }
  }
  out
}

.fs_best_family_split <- function(kernx, b, fi, stirling, cfg) {
  f <- b$families[[fi]]
  split_max <- if (is.null(cfg$split_exact_max)) 16L else as.integer(cfg$split_exact_max)
  if (split_max < 4L || length(f) < 4L || length(f) > split_max) {
    return(NULL)
  }
  members <- b$members
  idx <- match(f, members)
  if (anyNA(idx)) {
    return(NULL)
  }
  other <- lapply(b$families[setdiff(seq_along(b$families), fi)], function(g) match(g, members))
  if (any(vapply(other, anyNA, logical(1)))) {
    return(NULL)
  }
  cnt1 <- lapply(members, function(i) .fs_counts(kernx$codes, i))
  sp <- .fs_best_binary_split(kernx, idx, other, cnt1, stirling, b$nb, max_size = split_max)
  if (is.null(sp)) {
    return(NULL)
  }
  list(g1 = sort(members[sp$g1]), g2 = sort(members[sp$g2]))
}

.fs_family_certificate <- function(kernx_list, b, fi, stirling, cfg) {
  split <- .fs_best_family_split(kernx_list[[1L]], b, fi, stirling, cfg)
  options <- lapply(kernx_list, function(k) .fs_family_option_dl(k, b, fi, stirling, cfg, split))
  .fs_confirm_options(options, cfg$band_bits, family = TRUE)
}

.fs_confirmation_same <- function(a, z) identical(a, z, num.eq = FALSE, single.NA = FALSE)

.fs_confirmation_counts <- function(state, kern_list, model, g) {
  codes <- kern_list[[model]]$codes
  context <- which(vapply(state$groups, function(x) .fs_confirmation_same(x$codes, codes), logical(1)))
  if (!length(context)) {
    state$groups[[length(state$groups) + 1L]] <- list(
      codes = codes, values = new.env(hash = TRUE, parent = emptyenv())
    )
    context <- length(state$groups)
  }
  key <- paste(g, collapse = ",")
  if (nchar(key, type = "bytes") > 10000L) {
    return(.fs_counts(codes, g))
  }
  store <- state$groups[[context[1L]]]$values
  if (!exists(key, store, inherits = FALSE)) {
    store[[key]] <- .fs_counts(codes, g)
  }
  store[[key]]
}

.fs_confirmation_models_init <- function(state, kern_list, b) {
  for (model in seq_along(kern_list)) {
    k <- kern_list[[model]]
    .fs_confirmation_counts(state, kern_list, model, b$members)
    la <- lapply(b$families, function(g) .fs_log_a_family(k, .fs_confirmation_counts(state, kern_list, model, g)))
    state$models[[model]] <- list(la = la, ll = .fs_ll_nested(k, la))
  }
  invisible(NULL)
}

.fs_confirmation_block_options <- function(state, kern_list, b, stirling, model, n, k_others) {
  k <- kern_list[[model]]
  cnt_all <- .fs_confirmation_counts(state, kern_list, model, b$members)
  ll_c <- state$models[[model]]$ll
  ll_h <- .fs_ll_hs(k, cnt_all)
  ll_f <- .fs_ll_fs(k, cnt_all)
  ll_d <- .fs_single_ll_of(k, b$members)
  base <- .fs_log2_stirling(stirling, n, k_others + 1L)
  out <- c(
    chosen = -ll_c + .fs_block_bits(stirling, b$nb, b$kb) + base,
    hs = -ll_h + .fs_block_bits(stirling, b$nb, b$nb) + base,
    fs = -ll_f + .fs_block_bits(stirling, b$nb, 1L) + base,
    dissolve = -ll_d + .fs_log2_stirling(stirling, n, k_others + b$nb)
  )
  distinct <- c(chosen = TRUE, hs = b$kb != b$nb, fs = b$kb != 1L, dissolve = TRUE)
  out <- out[distinct]
  attr(out, "compared") <- names(out)
  attr(out, "finite") <- is.finite(out)
  out
}

.fs_confirmation_best_split <- function(state, kern_list, b, stirling, cfg, fi) {
  k <- kern_list[[1L]]
  f <- b$families[[fi]]
  split_max <- if (is.null(cfg$split_exact_max)) 16L else as.integer(cfg$split_exact_max)
  if (split_max < 4L || length(f) < 4L || length(f) > split_max) {
    return(NULL)
  }
  members <- b$members
  idx <- match(f, members)
  if (anyNA(idx)) {
    return(NULL)
  }
  other <- lapply(b$families[setdiff(seq_along(b$families), fi)], function(g) match(g, members))
  if (any(vapply(other, anyNA, logical(1)))) {
    return(NULL)
  }
  cnt1 <- lapply(members, function(i) .fs_confirmation_counts(state, kern_list, 1L, i))
  sp <- .fs_best_binary_split(k, idx, other, cnt1, stirling, b$nb, max_size = split_max)
  if (is.null(sp)) {
    return(NULL)
  }
  list(g1 = sort(members[sp$g1]), g2 = sort(members[sp$g2]))
}

.fs_confirm_family_opts <- function(state, kern_list, b, stirling, model, fi, split = NULL) {
  k <- kern_list[[model]]
  f <- b$families[[fi]]
  others <- setdiff(seq_along(b$families), fi)
  log_a <- function(g) {
    at <- which(vapply(b$families, function(z) .fs_confirmation_same(g, z), logical(1)))
    if (length(at)) {
      return(state$models[[model]]$la[[at[1L]]])
    }
    .fs_log_a_family(k, .fs_confirmation_counts(state, kern_list, model, g))
  }
  la_split <- c(lapply(f, log_a), state$models[[model]]$la[others])
  ll_split <- .fs_ll_nested(k, la_split)
  out <- c(
    chosen = -state$models[[model]]$ll + .fs_block_bits(stirling, b$nb, b$kb),
    split = -ll_split + .fs_block_bits(stirling, b$nb, length(b$families) - 1L + length(f))
  )
  k_alt <- length(b$families) - 1L + 2L
  if (!is.null(split) && length(split$g1) >= 2L && length(split$g2) >= 2L) {
    la_alt <- c(list(log_a(split$g1), log_a(split$g2)), state$models[[model]]$la[others])
    ll_alt <- .fs_ll_nested(k, la_alt)
    out <- c(out, split_fs = -ll_alt + .fs_block_bits(stirling, b$nb, k_alt))
  } else if (length(f) >= 4L && length(f) <= 64L) {
    pm <- .fs_pair_matrices(k, f)
    grp <- .fs_hclust_groups(pm$llFS - pm$llHS, 2L)
    if (!is.null(grp) && length(grp) == 2L) {
      la_alt <- c(lapply(grp, function(g) log_a(f[g])), state$models[[model]]$la[others])
      ll_alt <- .fs_ll_nested(k, la_alt)
      out <- c(out, split_fs = -ll_alt + .fs_block_bits(stirling, b$nb, k_alt))
    }
  }
  out
}

.fs_confirm_block_cert <- function(state, kern_list, b, stirling, cfg, n, k_others) {
  options <- lapply(seq_along(kern_list), function(model) {
    .fs_confirmation_block_options(state, kern_list, b, stirling, model, n, k_others)
  })
  .fs_confirm_options(options, cfg$band_bits)
}

.fs_confirm_family_cert <- function(state, kern_list, b, stirling, cfg, fi) {
  split <- .fs_confirmation_best_split(state, kern_list, b, stirling, cfg, fi)
  options <- lapply(seq_along(kern_list), function(model) {
    .fs_confirm_family_opts(state, kern_list, b, stirling, model, fi, split)
  })
  .fs_confirm_options(options, cfg$band_bits, family = TRUE)
}

.fs_confirmation_clear <- function(state) {
  if (!state$cleared) {
    state$groups <- list()
    state$models <- list()
    state$cleared <- TRUE
  }
  invisible(NULL)
}

.fs_confirmation_workspace <- function(kern_list, b, stirling, cfg) {
  state <- new.env(parent = emptyenv())
  state$groups <- list()
  state$models <- list()
  state$cleared <- FALSE
  .fs_confirmation_models_init(state, kern_list, b)
  block_options <- function(model, n, k_others) {
    .fs_confirmation_block_options(state, kern_list, b, stirling, model, n, k_others)
  }
  family_options <- function(model, fi, split = NULL) {
    .fs_confirm_family_opts(state, kern_list, b, stirling, model, fi, split)
  }
  best_split <- function(fi) {
    .fs_confirmation_best_split(state, kern_list, b, stirling, cfg, fi)
  }
  certificate <- function(n, k_others) {
    .fs_confirm_block_cert(state, kern_list, b, stirling, cfg, n, k_others)
  }
  family_certificate <- function(fi) {
    .fs_confirm_family_cert(state, kern_list, b, stirling, cfg, fi)
  }
  clear <- function() {
    .fs_confirmation_clear(state)
  }
  list(
    block_options = block_options, family_options = family_options, best_split = best_split,
    certificate = certificate, family_certificate = family_certificate, clear = clear
  )
}

# Enumerate every block pair in canonical order. Content-delta reuse is invocation-local.
.fs_closure_screen <- function(bs, pool, kern, stirling, n, k_groups, pa_i, pa_j, cache) {
  m <- length(bs)
  block_of <- integer(n)
  for (i in seq_len(m)) block_of[bs[[i]]$members] <- i
  a <- block_of[pool$i]
  b <- block_of[pool$j]
  cross <- which(a > 0L & b > 0L & a != b)
  projected <- matrix(FALSE, m, m)
  if (length(cross)) {
    projected[cbind(a[cross], b[cross])] <- TRUE
    projected[cbind(b[cross], a[cross])] <- TRUE
  }
  edge <- projected[cbind(pa_i, pa_j)]
  fs <- intact <- rep(NA_real_, length(pa_i))
  dtop <- .fs_log2_stirling(stirling, n, k_groups - 1L) - .fs_log2_stirling(stirling, n, k_groups)
  terms <- function(block) {
    key <- paste(vapply(block$families, function(f) paste(f, collapse = ","), character(1)), collapse = ";")
    if (nchar(key, type = "bytes") > 10000L) {
      fam_cnt <- lapply(block$families, function(f) .fs_counts(kern$codes, f))
      return(list(
        cnt = .fs_counts(kern$codes, block$members),
        logA = lapply(fam_cnt, function(cnt) .fs_log_a_family(kern, cnt)),
        fam_cnt = fam_cnt
      ))
    }
    if (!exists(key, cache, inherits = FALSE)) {
      fam_cnt <- lapply(block$families, function(f) .fs_counts(kern$codes, f))
      cache[[key]] <- list(
        cnt = .fs_counts(kern$codes, block$members),
        logA = lapply(fam_cnt, function(cnt) .fs_log_a_family(kern, cnt)),
        fam_cnt = fam_cnt
      )
    }
    cache[[key]]
  }
  # Proposals admit a pair; only full refinement can select an improving merge.
  # k_groups includes free singletons, and none of the proposals changes the current
  # families.  The third proposal merges one existing family from each block
  # and keeps every other family intact; this covers a split/merge that both
  # the single-family and intact-family proposals can miss.
  split_merge <- rep(NA_real_, length(pa_i))
  for (q in which(!edge)) {
    x <- bs[[pa_i[q]]]
    y <- bs[[pa_j[q]]]
    tx <- terms(x)
    ty <- terms(y)
    nb <- x$nb + y$nb
    ll_fs <- .fs_ll_nested(kern, list(.fs_log_a_family(kern, tx$cnt + ty$cnt)))
    ll_intact <- .fs_ll_nested(kern, c(tx$logA, ty$logA))
    fs[q] <- -ll_fs + .fs_block_bits(stirling, nb, 1L) - x$bits - y$bits + dtop
    intact[q] <- -ll_intact + .fs_block_bits(stirling, nb, x$kb + y$kb) - x$bits - y$bits + dtop
    kb_merge <- x$kb + y$kb - 1L
    best_split <- Inf
    for (ix in seq_along(tx$fam_cnt)) {
      for (iy in seq_along(ty$fam_cnt)) {
        merged_log <- .fs_log_a_family(kern, tx$fam_cnt[[ix]] + ty$fam_cnt[[iy]])
        ll <- .fs_ll_nested(
          kern,
          c(tx$logA[-ix], ty$logA[-iy], list(merged_log))
        )
        delta <- -ll + .fs_block_bits(stirling, nb, kb_merge) -
          x$bits - y$bits + dtop
        if (is.finite(delta) && delta < best_split) {
          best_split <- delta
        }
      }
    }
    split_merge[q] <- best_split
  }
  rescued <- !edge & ((!is.na(fs) & fs < 0) |
    (!is.na(intact) & intact < 0) |
    (!is.na(split_merge) & split_merge < 0))
  list(admitted = edge | rescued, edge = edge, rescued = rescued,
       delta_all_fs = fs, delta_intact = intact,
       delta_split_merge = split_merge, tested = sum(!edge))
}

.fs_closure_validate_eval <- function(z, q) {
  bad <- !is.list(z)
  if (!bad) bad <- !identical(z$q, q)
  if (!bad) bad <- !is.character(z$key)
  if (!bad) bad <- length(z$key) != 1L
  if (!bad) bad <- is.na(z$key)
  if (!bad) bad <- !nzchar(z$key)
  if (!bad) bad <- !is.numeric(z$dc)
  if (!bad) bad <- length(z$dc) != 1L
  if (!bad) bad <- is.na(z$dc)
  if (!bad) bad <- !is.integer(z$kb)
  if (!bad) bad <- length(z$kb) != 1L
  if (!bad) bad <- is.na(z$kb)
  if (!bad) bad <- z$kb < 1L
  if (!bad) bad <- is.null(z$mg)
  if (bad) stop("Malformed closure evaluation")
  invisible(NULL)
}

.fs_closure_worker <- function(job, eval_q, dtop, native_backend = "cpp") {
  tryCatch({
    if (.parallel_worker_active()) .fs_worker_native_begin(native_backend)
    scores <- vector("list", length(job))
    best <- Inf
    best_q <- NA_integer_
    best_mg <- NULL
    for (i in seq_along(job)) {
      q <- unname(job[i])
      z <- eval_q(q)
      .fs_closure_validate_eval(z, q)
      scores[[i]] <- z[c("q", "key", "dc", "kb")]
      d <- z$dc + dtop
      if (is.finite(d) && d < best) {
        best <- d
        best_q <- q
        best_mg <- z$mg
      }
    }
    list(ok = TRUE, scores = scores, best_q = best_q, best_mg = best_mg)
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
}

.fs_closure_gathered_ok <- function(gathered, jobs) {
  if (length(gathered) != length(jobs) || !all(vapply(gathered, function(z) {
    is.list(z) && isTRUE(z$ok) && is.list(z$scores)
  }, logical(1)))) {
    .fs_stop("C02", "Closure worker failed; no partial results applied")
  }
  invisible(NULL)
}

.fs_closure_scores_ok <- function(scores, ch) {
  if (!all(vapply(scores, function(z) {
    is.list(z) && is.integer(z$q) && length(z$q) == 1L && !is.na(z$q)
  }, logical(1)))) {
    .fs_stop("C02", "Closure returned malformed pairs; no partial results applied")
  }
  q <- vapply(scores, `[[`, integer(1), "q")
  if (length(q) != length(ch) || !identical(sort(q), as.integer(ch))) {
    .fs_stop("C02", "Closure returned incomplete or duplicated pairs; no partial results applied")
  }
  scores[order(q)]
}

.fs_closure_winner <- function(scores, dtop) {
  best <- Inf
  winner <- NA_integer_
  for (z in scores) {
    d <- z$dc + dtop
    if (is.finite(d) && d < best) {
      best <- d
      winner <- z$q
    }
  }
  list(best = best, winner = winner)
}

.fs_closure_dispatch <- function(ch, eval_q, dtop, workers = 1L) {
  if (!length(ch)) return(list())
  .parallel_guard(workers, "Closure dispatch")
  cores <- min(workers, length(ch))
  # The common resolver applies serial and platform backend rules before any
  # worker starts. Fork and PSOCK both carry the main process's native backend
  # choice; PSOCK workers resolve their own symbols in .fs_worker_native_begin().
  cores <- .resolve_cores(cores)
  native_backend <- .fs_fused_state$status$requested
  if (is.null(native_backend)) native_backend <- "cpp"
  jobs <- split(ch, rep_len(seq_len(cores), length(ch)))
  worker <- function(job) .fs_closure_worker(job, eval_q, dtop, native_backend)
  gathered <- tryCatch(.parallel_map_blocks(jobs, worker, cores), error = function(e) {
    .fs_stop("C02", "Closure worker failed; no partial results applied: %s", conditionMessage(e))
  })
  .fs_closure_gathered_ok(gathered, jobs)
  scores <- unname(unlist(lapply(gathered, `[[`, "scores"), recursive = FALSE))
  scores <- .fs_closure_scores_ok(scores, ch)
  selected <- .fs_closure_winner(scores, dtop)
  winner <- selected$winner
  if (!is.na(winner)) {
    owner <- which(vapply(gathered, function(z) identical(z$best_q, winner), logical(1)))
    if (length(owner) != 1L || is.null(gathered[[owner]]$best_mg)) {
      .fs_stop("C02", "Closure lost its winning refinement; no partial results applied")
    }
    scores[[match(winner, ch)]]$mg <- gathered[[owner]]$best_mg
  }
  scores
}

.fs_closure_refine <- function(kern, members, sub_fs, cfg, stirling, refine_memo) {
  sub_matrix <- sub_fs(members)
  if (is.null(refine_memo)) {
    .fs_refine(kern, members, sub_matrix, cfg, stirling)
  } else {
    refine_memo$run(kern, members, sub_matrix, cfg, stirling, sub_fs)
  }
}

.fs_closure_eval_q <- function(q, pa_i, pa_j, bs, keys, kern, sub_fs, cfg,
                                   stirling, refine_memo, bbits) {
  a <- pa_i[q]
  b <- pa_j[q]
  uu <- sort(c(bs[[a]]$members, bs[[b]]$members))
  mg <- .fs_closure_refine(kern, uu, sub_fs, cfg, stirling, refine_memo)
  list(q = q, key = keys[q], dc = mg$bits - bbits[a] - bbits[b],
       kb = as.integer(mg$kb), mg = mg)
}

.fs_closure_prepare <- function(blocks, stirling, cfg, single_ll, n) {
  ord <- order(vapply(blocks, function(b) min(b$members), numeric(1)))
  bs <- blocks[ord]
  m <- length(bs)
  nb_of <- vapply(bs, function(b) as.numeric(b$nb), numeric(1))
  kb_of <- vapply(bs, function(b) as.numeric(b$kb), numeric(1))
  bbits <- vapply(bs, function(b) b$bits, numeric(1))
  k_groups <- .fs_config_dl(stirling, cfg, bs, single_ll, n)$K
  dtop <- .fs_log2_stirling(stirling, n, k_groups - 1L) - .fs_log2_stirling(stirling, n, k_groups)
  bkey <- paste(vapply(bs, function(b) min(b$members), numeric(1)), nb_of, sep = "/")
  pa_i <- rep(seq_len(m - 1L), times = (m - 1L):1L)
  pa_j <- sequence((m - 1L):1L) + pa_i
  keys <- paste(bkey[pa_i], bkey[pa_j], sep = ":")
  list(
    ord = ord, bs = bs, m = m, nb_of = nb_of, kb_of = kb_of, bbits = bbits,
    k_groups = k_groups, dtop = dtop, pa_i = pa_i, pa_j = pa_j, keys = keys,
    np = length(keys)
  )
}

.fs_closure_gather <- function(admitted, keys, dcache) {
  np <- length(keys)
  dc_all <- stats::setNames(rep(NA_real_, np), keys)
  kb_all <- stats::setNames(rep(NA_integer_, np), keys)
  for (q in which(admitted)) {
    dc_all[q] <- dcache[[keys[q]]]$dc
    kb_all[q] <- dcache[[keys[q]]]$kb
  }
  list(dc_all = dc_all, kb_all = kb_all)
}

.fs_closure_choose <- function(d) {
  qbest <- NA_integer_
  best <- Inf
  for (q in seq_along(d)) {
    if (is.finite(d[q]) && d[q] < best) {
      best <- d[q]
      qbest <- q
    }
  }
  acc <- if (!is.na(qbest) && best < 0) {
    qbest
  } else {
    NA_integer_
  }
  list(best = best, qbest = qbest, acc = acc)
}

.fs_closure_log_round <- function(it, ord, pa_i, pa_j, nb_of, kb_of, d, kb_all, have, acc, np) {
  data.frame(
    iteration = rep.int(it, np), block_i = ord[pa_i], block_j = ord[pa_j],
    n_i = as.integer(nb_of[pa_i]), n_j = as.integer(nb_of[pa_j]), kb_i = as.integer(kb_of[pa_i]),
    kb_j = as.integer(kb_of[pa_j]), delta_dl = d, kb_union = kb_all, reused = have,
    decision = ifelse(!is.na(acc) & seq_len(np) == acc, "accept", "refuse"),
    reason = ifelse(
      !is.na(acc) & seq_len(np) == acc, "IMPROVING_MERGE_APPLIED",
      ifelse(is.finite(d) & d < 0, "IMPROVING_BUT_NOT_BEST", "DL_NOT_LOWER")
    ), stringsAsFactors = FALSE
  )
}

.fs_closure_decorate_log <- function(lg, admitted, proposal) {
  lg$decision[!admitted] <- "screened_out"
  lg$reason[!admitted] <- "NO_SCREEN_EDGE_OR_CHEAP_JOINT_GAIN"
  lg$screen_edge <- proposal$edge
  lg$rescued <- proposal$rescued
  lg$proposal_delta_all_fs <- proposal$delta_all_fs
  lg$proposal_delta_intact <- proposal$delta_intact
  lg$proposal_delta_split_merge <- proposal$delta_split_merge
  lg
}

.fs_closure_stop_reason <- function(acc, screened, admitted) {
  if (!is.na(acc)) {
    return(NULL)
  }
  if (!screened) {
    "no_improving_merge"
  } else if (any(admitted)) {
    "no_improving_admitted_merge"
  } else {
    "no_admitted_pairs"
  }
}

.fs_closure_workers <- function(cfg) {
  workers <- if (is.null(cfg$closure_workers)) 1L else cfg$closure_workers
  if (!is.numeric(workers) || length(workers) != 1L || !is.finite(workers) ||
      workers < 1 || workers != floor(workers) ||
      workers > .Machine$integer.max) {
    .fs_stop("C01", "Closure workers must be a positive whole number")
  }
  as.integer(workers)
}

.fs_closure_config <- function(cfg, pool) {
  policy <- if (is.null(cfg$closure_policy)) "exhaustive" else cfg$closure_policy
  if (!is.character(policy) || length(policy) != 1L || is.na(policy) ||
      !policy %in% c("exhaustive", "screened")) .fs_stop("C01", "Invalid closure policy")
  screened <- identical(policy, "screened")
  workers <- .fs_closure_workers(cfg)
  if (screened && is.null(pool)) .fs_stop("C01", "Screened closure requires the current pair pool")
  list(screened = screened, workers = workers)
}

.fs_closure_screen_apply <- function(screened, prep, bs, pool, kern, stirling, n, term_cache) {
  if (!screened) {
    return(list(admitted = rep(TRUE, prep$np), proposal = NULL,
                n_screened = 0L, n_rescued = 0L, n_edge = 0L, n_proposals = 0L))
  }
  proposal <- .fs_closure_screen(
    bs, pool, kern, stirling, n, prep$k_groups, prep$pa_i, prep$pa_j, term_cache
  )
  admitted <- proposal$admitted
  list(
    admitted = admitted, proposal = proposal, n_screened = sum(!admitted),
    n_rescued = sum(proposal$rescued), n_edge = sum(proposal$edge),
    n_proposals = proposal$tested
  )
}

.fs_closure_have <- function(keys, reuse, dcache, admitted) {
  have <- if (reuse) {
    vapply(keys, function(k) exists(k, envir = dcache, inherits = FALSE), logical(1))
  } else {
    rep(FALSE, length(keys))
  }
  have & admitted
}

.fs_closure_score_need <- function(need, save_every, eval_q, dtop, workers, dcache,
                                   admitted, keys) {
  best_eval <- Inf
  best_q <- NA_integer_
  best_mg <- NULL
  n_eval <- 0L
  chunks <- split(need, ceiling(seq_along(need) / max(1L, as.integer(save_every))))
  for (ch in chunks) {
    scored <- .fs_closure_dispatch(ch, eval_q, dtop, workers)
    for (z in scored) {
      q <- z$q
      if (inherits(z, "try-error") || is.null(z$dc)) {
        .fs_stop("C02", "%d closure pair evaluation(s) failed", 1L)
      }
      dcache[[z$key]] <- list(dc = z$dc, kb = z$kb)
      d_q <- z$dc + dtop
      if (is.finite(d_q) && d_q < best_eval) {
        best_eval <- d_q
        best_q <- q
        best_mg <- z$mg
      }
      n_eval <- n_eval + 1L
    }
  }
  if (length(need)) {
    measured <- vapply(keys, function(k) exists(k, envir = dcache, inherits = FALSE), logical(1))
    if (any(admitted & !measured)) {
      .fs_stop("C03", "%d admitted pair(s) still unmeasured after evaluation", sum(admitted & !measured))
    }
  }
  list(best_eval = best_eval, best_q = best_q, best_mg = best_mg, n_eval = n_eval)
}

.fs_closure_smallest <- function(smallest, d, screened) {
  if (!screened) {
    min(smallest, min(d))
  } else if (any(is.finite(d))) {
    min(smallest, d[is.finite(d)])
  } else {
    smallest
  }
}

.fs_closure_merged <- function(acc, best_q, best_mg, uu, refine) {
  if (!is.na(best_q) && acc == best_q) {
    best_mg
  } else {
    refine(uu)
  }
}

.fs_closure_result <- function(blocks, dl, dl_start, applied, logs, curve, it, stop_reason,
                               n_enum, n_eval, n_reuse, smallest, screened, n_screened,
                               n_rescued, n_edge, n_proposals, rounds, pool, cfg) {
  log <- if (length(logs)) {
    do.call(rbind, logs)
  } else {
    data.frame(
      iteration = integer(0), block_i = integer(0), block_j = integer(0), n_i = integer(0),
      n_j = integer(0), kb_i = integer(0), kb_j = integer(0), delta_dl = numeric(0), kb_union = integer(0),
      reused = logical(0), decision = character(0), reason = character(0), stringsAsFactors = FALSE
    )
  }
  rownames(log) <- NULL
  result <- list(
    blocks = blocks, DL = dl, DL_start = dl_start, applied = applied, log = log, curve = curve,
    iterations = it, stop_reason = stop_reason, n_enumerated = n_enum, n_evaluated = n_eval, n_reused = n_reuse,
    n_cache_loaded = 0L, n_applied = length(applied), smallest_delta = if (is.finite(smallest)) smallest else NA_real_,
    best_delta = if (length(applied)) vapply(applied, function(z) z$delta, numeric(1)) else numeric(0)
  )
  if (!screened) {
    return(result)
  }
  if (!length(logs)) {
    result$log$screen_edge <- logical()
    result$log$rescued <- logical()
    result$log$proposal_delta_all_fs <- numeric()
    result$log$proposal_delta_intact <- numeric()
    result$log$proposal_delta_split_merge <- numeric()
  }
  result$policy <- "supplement"
  result$n_screened_out <- n_screened
  result$n_rescued <- n_rescued
  result$n_screen_edge <- n_edge
  result$n_proposal_tested <- n_proposals
  result$screen_rounds <- rounds
  result$pool_state <- c(pool[c("n_pairs_screened", "n_candidates_before_cap",
    "capped", "n_global_kept", "n_per_individual_added", "n_no_retained",
    "no_retained")],
    list(pool_cap = cfg$pool_cap))
  result
}

.fs_closure_pass <- function(
  blocks, kern, sub_fs, cfg, stirling, n, single_ll, cap = 200L, reuse = TRUE,
  save_every = 200L, pool = NULL, refine_memo = NULL
) {
  # Private configuration only; the public entry retains exhaustive serial closure.
  config <- .fs_closure_config(cfg, pool)
  screened <- config$screened
  workers <- config$workers
  if (workers > 1L) {
    saved <- .parallel_scope_begin(workers)
    on.exit(.parallel_scope_end(saved), add = TRUE)
  }
  dcache <- new.env(parent = emptyenv())
  term_cache <- new.env(parent = emptyenv())
  refine <- function(members) {
    .fs_closure_refine(kern, members, sub_fs, cfg, stirling, refine_memo)
  }
  dl <- .fs_config_dl(stirling, cfg, blocks, single_ll, n)$DL
  dl_start <- dl
  applied <- list()
  logs <- list()
  curve <- data.frame(iteration = 0L, DL = dl, K = length(blocks))
  it <- 0L
  n_enum <- 0L
  n_eval <- 0L
  n_reuse <- 0L
  rounds <- list()
  n_screened <- n_rescued <- n_edge <- n_proposals <- 0L
  stop_reason <- "none"
  smallest <- Inf
  repeat {
    if (length(blocks) < 2L) {
      stop_reason <- "one_block"
      break
    }
    if (it >= cap) {
      stop_reason <- "iteration_cap"
      break
    }
    it <- it + 1L
    prep <- .fs_closure_prepare(blocks, stirling, cfg, single_ll, n)
    ord <- prep$ord
    bs <- prep$bs
    np <- prep$np
    pa_i <- prep$pa_i
    pa_j <- prep$pa_j
    keys <- prep$keys
    n_enum <- n_enum + np
    scr <- .fs_closure_screen_apply(screened, prep, bs, pool, kern, stirling, n, term_cache)
    admitted <- scr$admitted
    proposal <- scr$proposal
    n_screened <- n_screened + scr$n_screened
    n_rescued <- n_rescued + scr$n_rescued
    n_edge <- n_edge + scr$n_edge
    n_proposals <- n_proposals + scr$n_proposals
    bbits <- prep$bbits
    eval_env <- new.env(parent = baseenv())
    eval_env$.fs_closure_eval_q <- .fs_closure_eval_q
    eval_env$pa_i <- pa_i
    eval_env$pa_j <- pa_j
    eval_env$bs <- bs
    eval_env$keys <- keys
    eval_env$kern <- kern
    eval_env$sub_fs <- sub_fs
    eval_env$cfg <- cfg
    eval_env$stirling <- stirling
    eval_env$refine_memo <- refine_memo
    eval_env$bbits <- bbits
    eval_q <- function(q) {
      .fs_closure_eval_q(
        q, pa_i, pa_j, bs, keys, kern, sub_fs, cfg, stirling,
        refine_memo, bbits
      )
    }
    environment(eval_q) <- eval_env
    have <- .fs_closure_have(keys, reuse, dcache, admitted)
    need <- which(admitted & !have)
    if (screened) {
      rounds[[it]] <- list(iteration = it, enumerated = np, edge = sum(proposal$edge),
                          rescued = sum(proposal$rescued), screened_out = sum(!admitted),
                          proposal_tested = proposal$tested, new_admitted = length(need), reused = sum(have))
    }
    scored <- .fs_closure_score_need(
      need, save_every, eval_q, prep$dtop, workers, dcache, admitted, keys
    )
    n_eval <- n_eval + scored$n_eval
    n_reuse <- n_reuse + sum(have)
    gathered <- .fs_closure_gather(admitted, keys, dcache)
    dc_all <- gathered$dc_all
    kb_all <- gathered$kb_all
    d <- dc_all + prep$dtop
    smallest <- .fs_closure_smallest(smallest, d, screened)
    chosen <- .fs_closure_choose(d)
    best <- chosen$best
    acc <- chosen$acc
    logs[[it]] <- .fs_closure_log_round(
      it, ord, pa_i, pa_j, prep$nb_of, prep$kb_of, d, kb_all, have, acc, np
    )
    if (screened) {
      logs[[it]] <- .fs_closure_decorate_log(logs[[it]], admitted, proposal)
      rounds[[it]]$evaluated <- length(need)
      rounds[[it]]$applied <- as.integer(!is.na(acc))
    }
    stop_reason <- .fs_closure_stop_reason(acc, screened, admitted)
    if (!is.null(stop_reason)) {
      break
    }
    a <- pa_i[acc]
    b <- pa_j[acc]
    uu <- sort(c(bs[[a]]$members, bs[[b]]$members))
    # The winning pair evaluated in this pass already carries its refinement;
    # reuse it instead of paying for a second descent. Cached pairs have no
    # stored object and are refined here as before.
    best_q <- scored$best_q
    merged <- .fs_closure_merged(acc, best_q, best_mg = scored$best_mg, uu, refine)
    applied[[length(applied) + 1L]] <- list(
      iteration = it, delta = best, kb_union = as.integer(merged$kb),
      n_union = length(uu), members = uu, from_i = as.integer(ord[a]), from_j = as.integer(ord[b]),
      members_i = sort(bs[[a]]$members), members_j = sort(bs[[b]]$members), k_total_before = prep$k_groups,
      k_total_after = prep$k_groups - 1L
    )
    cand <- bs
    cand[[a]] <- merged
    cand[[b]] <- NULL
    blocks <- cand
    dl <- dl + best
    curve <- rbind(curve, data.frame(iteration = it, DL = dl, K = length(blocks)))
  }
  .fs_closure_result(
    blocks, dl, dl_start, applied, logs, curve, it, stop_reason, n_enum, n_eval,
    n_reuse, smallest, screened, n_screened, n_rescued, n_edge, n_proposals,
    rounds, pool, cfg
  )
}

.fs_atoms_of_block <- function(b) {
  if (is.null(b$families)) {
    .fs_stop("R06", "block has no family partition; stage 2.5 needs the refined FS boundary")
  }
  out <- list()
  for (f in b$families) {
    f <- sort(as.integer(f))
    if (length(f) >= 2L) {
      out[[length(out) + 1L]] <- f
    } else {
      for (i in f) out[[length(out) + 1L]] <- as.integer(i)
    }
  }
  if (!length(out)) {
    out <- list(sort(as.integer(b$members)))
  }
  out[order(vapply(out, min, numeric(1)))]
}

.fs_hs_pair_count <- function(nb, fam_sizes) {
  nb <- as.numeric(nb)
  if (!length(nb)) {
    return(numeric(0))
  }
  vapply(seq_along(nb), function(k) {
    fs <- as.numeric(fam_sizes[[k]])
    nb[k] * (nb[k] - 1) / 2 - sum(fs * (fs - 1) / 2)
  }, numeric(1))
}

.fs_ll_nested_acc <- function(kern, acc) {
  m <- kern$m
  la <- matrix(0, m, 3)
  for (a in 1:3) la[, a] <- kern$lh[, a] + acc[, a]
  sum(.fs_logsumexp2(la))
}

.fs_reloc_block <- function(kern, atoms, acc, cfg, stirling) {
  atoms <- lapply(atoms, function(a) sort(as.integer(a)))
  atoms <- atoms[order(vapply(atoms, min, numeric(1)))]
  members <- sort(unlist(atoms))
  nb <- length(members)
  kb <- length(atoms)
  ll <- .fs_ll_nested_acc(kern, acc)
  bits <- -ll + .fs_block_bits(stirling, nb, kb)
  list(
    members = members, nb = nb, kb = kb, ll = ll, bits = bits, families = atoms, frozen_atom_partition = TRUE,
    path = data.frame(kb = kb, ll = ll, bits = bits), steps = 0L, kb_hs = nb, ll_hs = NA_real_, bits_hs = NA_real_,
    kb_fs = 1L, ll_fs = NA_real_, bits_fs = NA_real_
  )
}

.fs_cfg_hs_pairs <- function(bs) {
  if (!length(bs)) {
    return(0)
  }
  nb <- vapply(bs, function(b) as.numeric(b$nb), numeric(1))
  fam <- lapply(bs, function(b) vapply(b$families, length, numeric(1)))
  sum(.fs_hs_pair_count(nb, fam))
}

# Relocate frozen FS atoms without refining them. Sources retaining fewer than two members
# are excluded before pricing, retaining the accepted reference candidate set.
.fs_reloc_log_a <- function(acache, kern, a) {
  key <- paste(sort(as.integer(a)), collapse = ",")
  value <- acache[[key]]
  if (is.null(value)) {
    value <- .fs_log_a_family(kern, .fs_counts(kern$codes, sort(as.integer(a))))
    assign(key, value, envir = acache)
  }
  value
}

.fs_reloc_acc <- function(acache, kern, atoms) {
  acc <- 0
  for (a in atoms) acc <- acc + .fs_reloc_log_a(acache, kern, a)
  acc
}

.fs_reloc_enumerate <- function(bs, atoms, accs, nbs, bits_of, kern, stirling, n,
                                k_cur, top_cur, single_ll, acache, ord, it) {
  n_atoms <- vapply(atoms, length, integer(1))
  ncand <- sum(n_atoms) * (length(bs) - 1L)
  v_si <- integer(ncand)
  v_ti <- integer(ncand)
  v_q <- integer(ncand)
  v_d <- numeric(ncand)
  v_sz <- integer(ncand)
  v_am <- character(ncand)
  v_hpa <- integer(ncand)
  v_hpr <- integer(ncand)
  v_hpd <- integer(ncand)
  v_nsa <- integer(ncand)
  v_nta <- integer(ncand)
  kk <- 0L
  n_excluded <- 0L
  source_bits <- lapply(n_atoms, numeric)
  source_ready <- lapply(n_atoms, function(z) rep(FALSE, z))
  for (ti in seq_along(bs)) {
    ka <- length(atoms[[ti]]) + 1L
    acc_ti <- accs[[ti]]
    nb_ti <- nbs[ti]
    bits_ti <- bits_of[ti]
    for (si in seq_along(bs)) {
      if (si == ti) {
        next
      }
      if (!n_atoms[si]) {
        next
      }
      acc_si <- accs[[si]]
      nb_si <- nbs[si]
      bits_si <- bits_of[si]
      kat_si <- length(atoms[[si]])
      for (q in seq_along(atoms[[si]])) {
        x <- atoms[[si]][[q]]
        s_ <- length(x)
        n_rest <- nb_si - s_
        if (n_rest < 2L) {
          n_excluded <- n_excluded + 1L
          next
        }
        la_x <- .fs_reloc_log_a(acache, kern, x)
        ll_b <- .fs_ll_nested_acc(kern, acc_ti + la_x)
        nb_bn <- nb_ti + s_
        bits_b <- -ll_b + .fs_block_bits(stirling, nb_bn, ka)
        if (!source_ready[[si]][q]) {
          ll_a <- .fs_ll_nested_acc(kern, acc_si - la_x)
          source_bits[[si]][q] <- -ll_a + .fs_block_bits(stirling, n_rest, kat_si - 1L)
          source_ready[[si]][q] <- TRUE
        }
        bits_a <- source_bits[[si]][q]
        k_after <- k_cur
        free_delta <- 0
        d <- (bits_a - bits_si) + (bits_b - bits_ti) +
          (.fs_log2_stirling(stirling, n, k_after) - top_cur) + free_delta
        kk <- kk + 1L
        v_si[kk] <- si
        v_ti[kk] <- ti
        v_q[kk] <- q
        v_d[kk] <- d
        v_sz[kk] <- s_
        v_am[kk] <- paste(sort(x), collapse = ";")
        v_hpa[kk] <- s_ * nb_ti
        v_hpr[kk] <- s_ * max(n_rest, 0L)
        v_hpd[kk] <- s_ * nb_ti - s_ * max(n_rest, 0L)
        v_nsa[kk] <- n_rest
        v_nta[kk] <- nb_bn
      }
    }
  }
  if (kk == 0L) {
    return(list(lg = NULL, kk = 0L, n_excluded = n_excluded))
  }
  idx <- seq_len(kk)
  lg <- data.frame(
    iteration = rep.int(it, kk),
    source_block_pos = ord[v_si[idx]], target_block_pos = ord[v_ti[idx]],
    source_iter_pos = v_si[idx], target_iter_pos = v_ti[idx],
    n_source_before = as.integer(nbs[v_si[idx]]),
    n_target_before = as.integer(nbs[v_ti[idx]]), atom_index = v_q[idx],
    atom_size = v_sz[idx], atom_members = v_am[idx],
    n_source_after = v_nsa[idx], n_target_after = v_nta[idx],
    source_dissolved = v_nsa[idx] < 2L, hs_pairs_added = v_hpa[idx],
    hs_pairs_removed = v_hpr[idx], hs_pairs_delta = v_hpd[idx],
    delta_dl = v_d[idx], decision = "refuse",
    reason = ifelse(v_d[idx] < 0, "IMPROVING_BUT_NOT_BEST", "DL_NOT_LOWER"),
    stringsAsFactors = FALSE
  )
  list(lg = lg, kk = kk, n_excluded = n_excluded)
}

.fs_reloc_choose <- function(lg) {
  qbest <- NA_integer_
  best <- Inf
  for (q in seq_len(nrow(lg))) {
    if (is.finite(lg$delta_dl[q]) && lg$delta_dl[q] < best) {
      best <- lg$delta_dl[q]
      qbest <- q
    }
  }
  acc_q <- if (!is.na(qbest) && best < 0) {
    qbest
  } else {
    NA_integer_
  }
  if (!is.na(acc_q)) {
    lg$decision[acc_q] <- "accept"
    lg$reason[acc_q] <- "IMPROVING_RELOCATION_APPLIED"
  }
  list(lg = lg, acc_q = acc_q, best = best)
}

.fs_reloc_apply <- function(lg, acc_q, atoms, bs, nbs, accs, acache, kern, cfg, stirling,
                            cur, dl_of) {
  si_a <- lg$source_iter_pos[acc_q]
  ti_a <- lg$target_iter_pos[acc_q]
  q_a <- lg$atom_index[acc_q]
  x_a <- atoms[[si_a]][[q_a]]
  la_a <- .fs_reloc_log_a(acache, kern, x_a)
  new_b <- .fs_reloc_block(kern, c(atoms[[ti_a]], list(x_a)), accs[[ti_a]] + la_a, cfg, stirling)
  new_a <- if (nbs[si_a] - length(x_a) >= 2L) {
    .fs_reloc_block(kern, atoms[[si_a]][-q_a], accs[[si_a]] - la_a, cfg, stirling)
  } else {
    NULL
  }
  cand <- c(bs[-c(si_a, ti_a)], if (is.null(new_a)) list() else list(new_a), list(new_b))
  cand_ord <- cand[order(vapply(cand, function(b) min(b$members), numeric(1)))]
  occ <- dl_of(cand_ord)
  # Scale the self-check tolerance with the description length: an absolute
  # 1e-9 is below one double-precision ulp once dl reaches the 1e7-bit range.
  tol <- .fs_dl_tolerance(cur$DL, occ$DL)
  if (!isTRUE(abs((occ$DL - cur$DL) - lg$delta_dl[acc_q]) <= tol)) {
    .fs_stop("R14", paste(
      "the incremental delta %.9f disagrees with the global re-pricing",
      "%.9f (FATAL: the stage would be acting on a second arithmetic)"
    ), lg$delta_dl[acc_q], occ$DL - cur$DL)
  }
  entry <- list(
    iteration = lg$iteration[acc_q], delta_dl = lg$delta_dl[acc_q],
    atom_idx = as.integer(sort(as.integer(x_a))), atom_size = length(x_a),
    source_members = as.integer(sort(bs[[si_a]]$members)),
    source_after = if (is.null(new_a)) integer(0) else new_a$members,
    target_members = as.integer(sort(bs[[ti_a]]$members)), target_after = new_b$members,
    hs_pairs_delta = lg$hs_pairs_delta[acc_q],
    source_dissolved = nbs[si_a] - length(x_a) < 2L
  )
  list(entry = entry, blocks = cand_ord, cur = occ)
}

.fs_reloc_pass <- function(blocks, kern, cfg, stirling = NULL, n, single_ll, cap = 20L, tab = NULL) {
  if (is.null(stirling)) stirling <- tab
  acache <- new.env(parent = emptyenv())
  dl_of <- function(bs) .fs_config_dl(stirling, cfg, bs, single_ll, n)
  cur <- dl_of(blocks)
  dl0 <- cur$DL
  k0 <- cur$K
  p0 <- .fs_cfg_hs_pairs(blocks)
  applied <- list()
  logs <- list()
  it <- 0L
  n_enum <- 0L
  stop_reason <- "none"
  smallest <- Inf
  n_excluded <- 0L
  curve <- data.frame(iteration = 0L, DL = cur$DL, K_groups = cur$K, hs_pairs = p0, n_dissolved = 0L)
  repeat {
    if (length(blocks) < 2L) {
      stop_reason <- "fewer_than_two_blocks"
      break
    }
    if (it >= cap) {
      stop_reason <- "iteration_cap"
      break
    }
    it <- it + 1L
    k_cur <- cur$K
    top_cur <- .fs_log2_stirling(stirling, n, k_cur)
    ord <- order(vapply(blocks, function(b) min(b$members), numeric(1)))
    bs <- blocks[ord]
    atoms <- lapply(bs, .fs_atoms_of_block)
    accs <- lapply(atoms, function(a) .fs_reloc_acc(acache, kern, a))
    nbs <- vapply(bs, function(b) as.numeric(b$nb), numeric(1))
    bits_of <- vapply(
      bs, function(b) -as.numeric(b$ll) + .fs_block_bits(stirling, as.numeric(b$nb), as.numeric(b$kb)),
      numeric(1)
    )
    enum <- .fs_reloc_enumerate(
      bs, atoms, accs, nbs, bits_of, kern, stirling, n, k_cur, top_cur, single_ll, acache, ord, it
    )
    n_excluded <- n_excluded + enum$n_excluded
    n_enum <- n_enum + enum$kk
    if (enum$kk == 0L) {
      stop_reason <- "no_candidate"
      break
    }
    lg <- enum$lg
    smallest <- min(smallest, min(lg$delta_dl))
    chosen <- .fs_reloc_choose(lg)
    logs[[it]] <- chosen$lg
    if (is.na(chosen$acc_q)) {
      stop_reason <- "no_improving_relocation"
      break
    }
    ap <- .fs_reloc_apply(
      chosen$lg, chosen$acc_q, atoms, bs, nbs, accs, acache, kern, cfg, stirling, cur, dl_of
    )
    applied[[length(applied) + 1L]] <- ap$entry
    blocks <- ap$blocks
    cur <- ap$cur
    curve <- rbind(curve, data.frame(
      iteration = it, DL = cur$DL, K_groups = cur$K, hs_pairs = .fs_cfg_hs_pairs(blocks),
      n_dissolved = sum(vapply(applied, function(z) z$source_dissolved, logical(1)))
    ))
  }
  log <- if (length(logs)) {
    do.call(rbind, logs)
  } else {
    data.frame(
      iteration = integer(0), source_block_pos = integer(0), target_block_pos = integer(0),
      source_iter_pos = integer(0), target_iter_pos = integer(0), n_source_before = integer(0),
      n_target_before = integer(0),
      atom_index = integer(0), atom_size = integer(0), atom_members = character(0), n_source_after = integer(0),
      n_target_after = integer(0), source_dissolved = logical(0), hs_pairs_added = integer(0),
      hs_pairs_removed = integer(0),
      hs_pairs_delta = integer(0), delta_dl = numeric(0), decision = character(0), reason = character(0),
      stringsAsFactors = FALSE
    )
  }
  rownames(log) <- NULL
  if (length(blocks)) {
    blocks <- blocks[order(vapply(blocks, function(b) min(b$members), numeric(1)))]
  }
  fin <- dl_of(blocks)
  list(
    blocks = blocks, log = log, applied = applied, curve = curve, iterations = it, stop_reason = stop_reason,
    n_enumerated = n_enum, n_applied = length(applied), n_excluded_source_would_dissolve = n_excluded,
    DL_start = dl0, DL_end = fin$DL, K_start = k0, K_end = fin$K, hs_pairs_start = p0,
    hs_pairs_end = .fs_cfg_hs_pairs(blocks),
    smallest_delta = if (is.finite(smallest)) smallest else NA_real_, best_delta = if (length(applied)) {
      vapply(
        applied,
        function(z) z$delta_dl, numeric(1)
      )
    } else {
      numeric(0)
    }, n_dissolved = sum(vapply(
      applied, function(z) z$source_dissolved,
      logical(1)
    )), remaining_blocks = length(blocks)
  )
}

.fs_memo_same <- function(a, b) identical(a, b, num.eq = FALSE, single.NA = FALSE)

.fs_memo_matches <- function(state, kern, cfg, stirling, sub_fs) {
  b <- state$bound
  if (is.null(b)) {
    return(FALSE)
  }
  if (!.fs_memo_same(kern, b$kern)) {
    return(FALSE)
  }
  if (!.fs_memo_same(cfg, b$cfg)) {
    return(FALSE)
  }
  if (!.fs_memo_same(stirling, b$stirling)) {
    return(FALSE)
  }
  if (!.fs_memo_same(sub_fs, b$supplier)) {
    return(FALSE)
  }
  if (!.fs_memo_same(getOption("matprod"), b$matprod)) {
    return(FALSE)
  }
  .fs_memo_same(.fs_fused_state$pointer, b$reduction)
}

.fs_memo_compute <- function(kern, members, sub_matrix, cfg, stirling, precomputed) {
  if (is.null(precomputed)) {
    .fs_refine(kern, members, sub_matrix, cfg, stirling)
  } else {
    precomputed
  }
}

.fs_memo_run <- function(state, kern, members, sub_matrix, cfg, stirling, sub_fs,
                         precomputed, cap_bytes, cap_entries) {
  compute <- function() .fs_memo_compute(kern, members, sub_matrix, cfg, stirling, precomputed)
  writable <- state$mode == "coordinate" && Sys.getpid() == state$owner
  if (!writable && state$mode != "closure_readonly") {
    return(compute())
  }
  if (!.fs_memo_matches(state, kern, cfg, stirling, sub_fs)) {
    return(compute())
  }
  raw_key <- serialize(members, NULL, version = 2L)
  # Hex encoding doubles the length; R environment names allow at most 10,000 bytes.
  if (length(raw_key) > 5000L) {
    return(compute())
  }
  # A lossless key needs no hashing dependency and retains order, type and attributes.
  key <- paste(format(raw_key), collapse = "")
  slot <- state$store[[key]]
  if (!is.null(slot)) {
    if (.fs_memo_same(raw_key, slot$entry$raw_key) && .fs_memo_same(sub_matrix, slot$entry$subFS)) {
      return(slot$entry$result)
    }
    return(compute())
  }
  value <- compute()
  if (!writable) {
    return(value)
  }
  slot <- list(key = key, entry = list(raw_key = raw_key, members = members, subFS = sub_matrix, result = value))
  bytes <- as.double(utils::object.size(slot))
  if (state$entries >= cap_entries) {
    return(value)
  }
  if (state$payload + bytes > cap_bytes) {
    return(value)
  }
  state$store[[key]] <- slot
  state$entries <- state$entries + 1L
  state$payload <- state$payload + bytes
  value
}

.fs_memo_freeze <- function(state, kern, cfg, stirling, sub_fs) {
  if (Sys.getpid() == state$owner) {
    state$mode <- if (.fs_memo_matches(state, kern, cfg, stirling, sub_fs)) "closure_readonly" else "off"
  }
  invisible(NULL)
}

.fs_memo_clear <- function(state) {
  if (Sys.getpid() == state$owner) {
    state$store <- new.env(hash = TRUE, parent = emptyenv())
    state$bound <- NULL
    state$mode <- "off"
    state$entries <- 0L
    state$payload <- 0
  }
  invisible(NULL)
}

.fs_refinement_memo <- function(kern, cfg, stirling, sub_fs, cap_bytes = 32 * 1024^2, cap_entries = 4096L) {
  state <- new.env(parent = emptyenv())
  state$store <- new.env(hash = TRUE, parent = emptyenv())
  state$bound <- list(kern = kern, cfg = cfg, stirling = stirling, supplier = sub_fs,
                      matprod = getOption("matprod"), reduction = .fs_fused_state$pointer)
  state$owner <- Sys.getpid()
  state$mode <- "coordinate"
  state$entries <- 0L
  state$payload <- 0
  rm(kern, cfg, stirling, sub_fs)
  run <- function(kern, members, sub_matrix, cfg, stirling, sub_fs, precomputed = NULL) {
    .fs_memo_run(state, kern, members, sub_matrix, cfg, stirling, sub_fs, precomputed, cap_bytes, cap_entries)
  }
  freeze <- function(kern, cfg, stirling, sub_fs) {
    .fs_memo_freeze(state, kern, cfg, stirling, sub_fs)
  }
  clear <- function() {
    .fs_memo_clear(state)
  }
  list(run = run, freeze = freeze, clear = clear)
}

# Evaluate independent fixed-snapshot merge candidates with the existing lane
# budget. Fork and auto are used because the candidate closure is read-only.
# PSOCK and serial stay on the caller's serial path: each prefetched value is a
# complete refinement result, so the serialized payload and round-trip cost are
# larger than the work saved for the small candidate set this prefetch covers.
# A failure is returned as a condition and is re-run on the caller's path if
# that candidate is reached, so prefetch cannot turn an unused-candidate error
# into a run failure.
.fs_coordinate_prefetch <- function(unions, kern, sub_set, cfg, stirling, workers) {
  if (!length(unions)) {
    return(list())
  }
  evaluate <- function(g) {
    tryCatch(
      .fs_refine(kern, g, sub_set(g), cfg, stirling),
      error = function(e) e
    )
  }
  cores <- min(as.integer(workers), length(unions))
  can_fork <- cores > 1L && !.parallel_worker_active() && .parallel_can_fork() &&
    .parallel_backend() %in% c("auto", "fork")
  if (!can_fork) {
    return(lapply(unions, evaluate))
  }
  blocks <- parallel::splitIndices(length(unions), cores)
  work <- function(ix) lapply(unions[ix], evaluate)
  parts <- .parallel_map_blocks(blocks, work, cores)
  out <- vector("list", length(unions))
  for (k in seq_along(blocks)) {
    out[blocks[[k]]] <- parts[[k]]
  }
  out
}

.fs_coordinate_index <- function(blocks, pool, n) {
  block_of <- integer(n)
  for (k in seq_along(blocks)) block_of[blocks[[k]]$members] <- k
  pi <- pool$i
  pj <- pool$j
  bi <- block_of[pi]
  bj <- block_of[pj]
  cross <- which(bi > 0L & bj > 0L & bi != bj)
  counts <- tabulate(c(bi[cross], bj[cross]), nbins = length(blocks))
  cand <- vector("list", length(blocks))
  for (k in seq_along(cand)) cand[[k]] <- integer(counts[k])
  pos <- integer(length(blocks))
  for (t in cross) {
    a <- bi[t]
    b <- bj[t]
    pos[a] <- pos[a] + 1L
    cand[[a]][pos[a]] <- t
    pos[b] <- pos[b] + 1L
    cand[[b]][pos[b]] <- t
  }
  list(block_of = block_of, cand = cand)
}

.fs_coordinate_partner <- function(idx_data, pool, idx) {
  cc <- idx_data$cand[[idx]]
  if (!length(cc)) {
    return(NULL)
  }
  t <- cc[1L]
  bi <- idx_data$block_of[pool$i[t]]
  if (bi == idx) {
    other <- pool$j[t]
  } else {
    other <- pool$i[t]
  }
  k <- idx_data$block_of[other]
  if (k <= 0L) {
    return(NULL)
  }
  list(k = k, pair = c(if (bi == idx) pool$i[t] else pool$j[t], other))
}

.fs_coordinate_prefetch_key <- function(g) paste(g, collapse = ",")

.fs_coord_prefetch_snap <- function(blocks, kern, sub_set, cfg, stirling, workers,
                                              can_prefetch, idx_data, pool) {
  if (!can_prefetch) {
    return(NULL)
  }
  unions <- vector("list", length(blocks))
  for (j in seq_along(blocks)) {
    bp <- .fs_coordinate_partner(idx_data, pool, j)
    if (!is.null(bp)) {
      unions[[j]] <- sort(c(blocks[[j]]$members, blocks[[bp$k]]$members))
    }
  }
  keys <- vapply(
    unions,
    function(g) if (is.null(g)) "" else .fs_coordinate_prefetch_key(g),
    character(1L)
  )
  keep <- nzchar(keys) & !duplicated(keys)
  if (!any(keep)) {
    return(NULL)
  }
  values <- .fs_coordinate_prefetch(unions[keep], kern, sub_set, cfg, stirling, workers)
  env <- new.env(parent = emptyenv())
  keys <- keys[keep]
  for (q in seq_along(values)) {
    assign(keys[[q]], values[[q]], envir = env)
  }
  env
}

.fs_coordinate_try_merge <- function(state, idx, kern, pool, sub_set, cfg, stirling, n,
                                     refine_memo, dl_now) {
  b <- state$blocks[[idx]]
  bp <- .fs_coordinate_partner(state$idx_data, pool, idx)
  if (is.null(bp)) {
    return(state)
  }
  u <- state$blocks[[bp$k]]
  uu <- sort(c(b$members, u$members))
  sub_matrix <- sub_set(uu)
  value <- NULL
  if (!is.null(state$prefetch_env)) {
    key <- .fs_coordinate_prefetch_key(uu)
    if (exists(key, state$prefetch_env, inherits = FALSE)) {
      value <- get(key, state$prefetch_env, inherits = FALSE)
      if (inherits(value, "condition")) {
        value <- NULL
      }
    }
  }
  merged <- if (!is.null(value)) {
    if (is.null(refine_memo)) {
      value
    } else {
      refine_memo$run(kern, uu, sub_matrix, cfg, stirling, sub_set, precomputed = value)
    }
  } else if (is.null(refine_memo)) {
    .fs_refine(kern, uu, sub_matrix, cfg, stirling)
  } else {
    refine_memo$run(kern, uu, sub_matrix, cfg, stirling, sub_set)
  }
  cand <- state$blocks
  cand[[idx]] <- merged
  cand[[bp$k]] <- NULL
  d <- dl_now(cand) - state$dl_cur
  state$moves[[length(state$moves) + 1L]] <- list(
    kind = "merge", decision = if (d < 0) "accept" else "reject",
    delta = d, members = uu, nb = merged$nb, kb = merged$kb, others = u$members
  )
  if (d < 0) {
    state$blocks <- cand
    state$dl_cur <- state$dl_cur + d
    state$n_acc <- state$n_acc + 1L
    state$accepted <- TRUE
    state$idx_data <- .fs_coordinate_index(state$blocks, pool, n)
    state$prefetch_env <- NULL
  }
  state
}

.fs_coordinate_try_split <- function(state, idx, pool, n, dl_now) {
  b <- state$blocks[[idx]]
  cand <- state$blocks
  cand[[idx]] <- NULL
  d <- dl_now(cand) - state$dl_cur
  state$moves[[length(state$moves) + 1L]] <- list(
    kind = "split", decision = if (d < 0) "accept" else "reject",
    delta = d, members = b$members, nb = b$nb, kb = b$kb, others = integer(0)
  )
  if (d < 0) {
    state$blocks <- cand
    state$dl_cur <- state$dl_cur + d
    state$n_acc <- state$n_acc + 1L
    state$accepted <- TRUE
    state$idx_data <- .fs_coordinate_index(state$blocks, pool, n)
    state$prefetch_env <- NULL
  }
  state
}

.fs_coordinate_step <- function(state, idx, kern, pool, sub_set, cfg, stirling, n,
                                refine_memo, dl_now) {
  state$accepted <- FALSE
  state <- .fs_coordinate_try_merge(
    state, idx, kern, pool, sub_set, cfg, stirling, n, refine_memo, dl_now
  )
  if (!state$accepted) {
    state <- .fs_coordinate_try_split(state, idx, pool, n, dl_now)
  }
  state
}

.fs_coordinate <- function(blocks, kern, pool, sub_set, cfg, stirling, n, single_ll, refine_memo = NULL) {
  dl_now <- function(bs) .fs_config_dl(stirling, cfg, bs, single_ll, n)$DL
  dl_cur <- dl_now(blocks)
  moves <- list()
  # Rebuild the individual -> block map and each block's crossing candidate
  # list only when an accepted move changes the partition. Scanning the pool
  # once here replaces the per-block %in% scan and the inner member scan.
  idx_data <- .fs_coordinate_index(blocks, pool, n)
  # A fixed-snapshot prefetch is only a read-only cache over the snapshot's
  # independent merge refinements.  It is discarded at every accepted move and
  # the next sweep builds a new one; no candidate or score crosses a partition
  # change.
  workers <- if (is.null(cfg$closure_workers)) 1L else as.integer(cfg$closure_workers)
  can_prefetch <- workers > 1L && !.parallel_worker_active() && .parallel_can_fork() &&
    .parallel_backend() %in% c("auto", "fork")
  state <- list(
    blocks = blocks, dl_cur = dl_cur, moves = moves, idx_data = idx_data,
    n_acc = 0L, idx = 1L, guard = 0L, prefetch_env = NULL, accepted = FALSE
  )
  for (sweep in seq_len(cfg$coordinate_sweeps)) {
    state$n_acc <- 0L
    state$idx <- 1L
    state$guard <- 0L
    state$prefetch_env <- tryCatch(
      .fs_coord_prefetch_snap(
        state$blocks, kern, sub_set, cfg, stirling, workers, can_prefetch,
        state$idx_data, pool
      ),
      error = function(e) NULL
    )
    while (state$idx <= length(state$blocks) && state$guard < cfg$coordinate_guard) {
      state$guard <- state$guard + 1L
      state <- .fs_coordinate_step(
        state, state$idx, kern, pool, sub_set, cfg, stirling, n, refine_memo, dl_now
      )
      if (!state$accepted) {
        state$idx <- state$idx + 1L
      }
    }
    if (state$n_acc == 0L) {
      break
    }
  }
  blocks <- state$blocks
  dl_cur <- state$dl_cur
  moves <- state$moves
  list(
    blocks = blocks, DL = dl_cur, moves = moves, sweeps = sweep,
    last_guard = state$guard,
    stop_reason = if (state$guard >= cfg$coordinate_guard) {
      "guard_cap"
    } else if (state$n_acc == 0L) {
      "no_improving_move"
    } else {
      "sweep_cap"
    }
  )
}
