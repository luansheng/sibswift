.fs_pair_info <- function() {
  tryCatch(.Call("fs_pair_info_cpp", PACKAGE = "sibswift"), error = function(e) NULL)
}

.fs_pair_admitted <- function() {
  isTRUE(.fs_fused_state$pair_status$eligible)
}

.fs_pair_capability <- function() {
  info <- .fs_pair_info()
  capability <- .fs_capability_check(info)
  fail <- function(reason) {
    list(eligible = FALSE, reason = reason, info = info,
         certified = FALSE, capability = capability, pointer = NULL)
  }
  if (!isTRUE(capability$eligible)) return(fail(capability$reason))
  pointer <- tryCatch(
    getNativeSymbolInfo("fs_pairs_cpp", PACKAGE = "sibswift")$address,
    error = function(e) NULL
  )
  if (is.null(pointer)) return(fail("native_symbol_unavailable"))
  certified <- .fs_profile_certified(info)
  list(
    eligible = TRUE,
    reason = if (certified) "certified_profile" else "symbol_and_build_ready",
    info = info,
    certified = certified,
    capability = capability,
    pointer = pointer
  )
}

.fs_pair_layout <- function(n, max_individuals = .fs_capacity_max_individuals) {
  if (length(n) != 1L || is.na(n) || n < 1L || n > max_individuals ||
      n != as.integer(n)) {
    return(NULL)
  }
  blocks <- split(seq_len(n), ceiling(seq_len(n) / min(n, 256L)))
  edges <- lapply(blocks, function(b) utils::tail(b, length(b) %% 16L))
  list(blocks = blocks, edges = edges, rows = as.integer(unlist(edges, use.names = FALSE)), tile = 16L)
}

.fs_pair_prepare <- function(kern, layout) {
  m <- kern$m
  n <- kern$n
  sw <- sqrt(kern$h)
  w9 <- array(0, c(m, 3L, 3L))
  for (a in 1:3) for (b in 1:3) w9[, a, b] <- sw[, a] * sw[, b]
  te <- matrix(kern$TE, 4L, 9L)
  fs <- hs <- matrix(0, 16L, m)
  ff <- hf <- matrix(FALSE, 16L, m)
  rows <- layout$rows
  ne <- length(rows)
  ef <- eh <- matrix(0, ne, n)
  cf <- ch <- matrix(0, n, ne)
  if (ne) {
    # A right window one 16-column tile wider than the true tail reproduces
    # the full-block column rounding outside the tail rows. Only the true tail
    # is kept; the padding never enters the result. The tail-row write in
    # .fs_pair_lookup() owns the row/column intersection.
    window <- seq.int(max(1L, n - 16L - ne + 1L), n)
    take <- match(rows, window)
  }
  delta <- c(FS = 0, HS = 0)
  symmetric <- TRUE
  same <- function(a, b) identical(a, b, num.eq = FALSE, single.NA = FALSE)
  for (k in seq_len(m)) {
    vf <- te * rep(as.vector(w9[k, , ]), each = 4L)
    vh <- kern$giE[k, , ] * rep(sw[k, ], each = 4L)
    f <- tcrossprod(vf, vf)
    h <- tcrossprod(vh, vh)
    ck <- kern$codes[, k]
    ff[, k] <- f <= 0
    hf[, k] <- h <= 0
    fs[, k] <- log2(pmax(f, kern$tiny))
    hs[, k] <- log2(pmax(h, kern$tiny))
    symmetric <- symmetric && same(f, t(f)) && same(h, t(h))
    if (ne) {
      vfw <- vf[ck[window], , drop = FALSE]
      vhw <- vh[ck[window], , drop = FALSE]
      for (block in layout$blocks) {
        mfw <- tcrossprod(vf[ck[block], , drop = FALSE], vfw)
        mhw <- tcrossprod(vh[ck[block], , drop = FALSE], vhw)
        cf[block, ] <- cf[block, , drop = FALSE] +
          log2(pmax(mfw[, take, drop = FALSE], kern$tiny))
        ch[block, ] <- ch[block, , drop = FALSE] +
          log2(pmax(mhw[, take, drop = FALSE], kern$tiny))
      }
    }
    for (bi in seq_along(layout$blocks)) {
      block <- layout$blocks[[bi]]
      edge <- layout$edges[[bi]]
      if (!length(edge)) {
        next
      }
      mf <- tcrossprod(vf[ck[block], , drop = FALSE], vf[ck, , drop = FALSE])
      mh <- tcrossprod(vh[ck[block], , drop = FALSE], vh[ck, , drop = FALSE])
      local <- match(edge, block)
      at <- match(edge, layout$rows)
      mf <- mf[local, , drop = FALSE]
      mh <- mh[local, , drop = FALSE]
      ef[at, ] <- ef[at, , drop = FALSE] + log2(pmax(mf, kern$tiny))
      eh[at, ] <- eh[at, , drop = FALSE] + log2(pmax(mh, kern$tiny))
      cells <- outer(ck[edge], 4L * (ck - 1L), "+")
      delta <- delta + c(FS = sum(mf <= 0) - sum(ff[, k][cells]), HS = sum(mh <= 0) - sum(hf[, k][cells]))
    }
  }
  list(
    fs = fs, hs = hs, ff = ff, hf = hf, lp = t(kern$lp), symmetric = symmetric,
    ef = ef, eh = eh, cf = cf, ch = ch, delta = delta
  )
}

.fs_pair_fallback <- function(kern, idx, reason) {
  # A subset lookup is pure R by design, and a scope that did not admit the
  # pair kernel (`"R"`) never asked for it. Only a whole-cohort request that
  # native admission accepted but the input contract refused is reported.
  if (is.null(idx) && .fs_pair_admitted()) .fs_note_fallback("pair", reason) # nolint: object_usage_linter.
  .fs_pair_matrices(kern, idx)
}

.fs_pair_codes_valid <- function(codes, n, m) {
  if (isFALSE(all(c(
    is.matrix(codes), isFALSE(is.object(codes)),
    typeof(codes) == "integer"
  )))) {
    return(FALSE)
  }
  all(c(
    identical(dim(codes), c(as.integer(n), as.integer(m))),
    m >= 1L, m <= .fs_native_max_markers, isFALSE(anyNA(codes)), # nolint: object_usage_linter.
    all(codes >= 1L & codes <= 4L)
  ))
}

.fs_pair_kern_valid <- function(kern, m) {
  all(c(
    identical(kern$tiny, 2^-996),
    identical(dim(kern$h), c(as.integer(m), 3L)),
    identical(dim(kern$TE), c(4L, 3L, 3L)),
    identical(dim(kern$giE), c(as.integer(m), 4L, 3L)),
    identical(dim(kern$lp), c(as.integer(m), 4L)),
    all(is.finite(kern$h)), all(kern$h >= 0),
    all(is.finite(kern$TE)), all(is.finite(kern$giE)),
    all(is.finite(kern$lp))
  ))
}

.fs_pair_thread_count <- function(requested) {
  if (.parallel_worker_active() || isFALSE(.fs_fused_state$status$use_cpp)) {
    return(1L)
  }
  info <- .fs_pair_info()
  if (!isTRUE(info$openmp)) {
    return(1L)
  }
  as.integer(max(1L, min(as.integer(requested), info$num_procs)))
}

.fs_pair_lookup <- function(kern, idx = NULL) {
  if (!is.null(idx)) {
    return(.fs_pair_fallback(kern, idx, "subset pair lookup"))
  }
  if (!identical(kern$delta, .001) || !identical(kern$floor_bits, 996) ||
      !kern$e %in% c(.001, .01)) {
    return(.fs_pair_fallback(kern, idx, "non-default error grid or floor"))
  }
  if (!isTRUE(tryCatch(.fs_pair_admitted(), error = function(e) FALSE))) {
    return(.fs_pair_fallback(kern, idx, "pair backend not admitted"))
  }
  codes <- kern$codes
  m <- kern$m
  n <- kern$n
  max_individuals <- if (is.null(kern$max_individuals)) {
    .fs_capacity_max_individuals
  } else {
    as.integer(kern$max_individuals)
  }
  layout <- .fs_pair_layout(n, max_individuals)
  if (is.null(layout)) {
    return(.fs_pair_fallback(
      kern, idx, "individual count outside the native pair layout"
    ))
  }
  valid <- .fs_pair_codes_valid(codes, n, m) &&
    .fs_pair_kern_valid(kern, m)
  if (!isTRUE(valid)) {
    return(.fs_pair_fallback(
      kern, idx, .fs_fallback_reason(kern, "invalid pair input fields") # nolint: object_usage_linter.
    ))
  }
  tab <- .fs_pair_prepare(kern, layout)
  threads <- if (.parallel_worker_active() || is.null(kern$fs_pair_threads)) {
    1L
  } else {
    as.integer(kern$fs_pair_threads)
  }
  .fs_count_call("pair")
  value <- .Call("fs_pairs_cpp", codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp, tab$symmetric,
                 as.integer(max_individuals), threads, PACKAGE = "sibswift")
  if (is.null(value)) {
    cli::cli_abort(c(
      "Native pair scoring returned no result after native dispatch.",
      "i" = "No pure-R retry is performed after a native computation failure.",
      "i" = "Use `control$backend = \"R\"` to request the pure-R path explicitly."
    ))
  }
  if (length(layout$rows)) {
    # Write the directed tail columns first and the tail rows last. At their
    # intersection the row value comes from the full block-by-n tcrossprod and
    # is the bitwise reference cell; a windowed column value may differ there
    # on some BLAS kernels. The row write therefore owns the intersection.
    value$llFS[, layout$rows] <- tab$cf
    value$llHS[, layout$rows] <- tab$ch
    value$llFS[layout$rows, ] <- tab$ef
    value$llHS[layout$rows, ] <- tab$eh
  }
  hits <- as.double(value$floor_hits) + tab$delta
  if (any(hits < 0 | hits > .Machine$integer.max)) {
    cli::cli_abort(c(
      "Native pair scoring produced a hit count outside the integer range.",
      "i" = "No pure-R retry is performed after a native computation failure."
    ))
  }
  value$floor_hits[] <- as.integer(hits)
  value
}
