.fs_pair_info <- function() {
  tryCatch(.Call("fs_pair_info_cpp", PACKAGE = "sibswift"), error = function(e) NULL)
}

.fs_pair_backend <- function() {
  backend <- tryCatch(.Call("fs_pair_backend_cpp", PACKAGE = "sibswift"), error = function(e) NULL)
  if (is.null(backend)) {
    return(NULL)
  }
  tryCatch({
    backend$gemm_library <- normalizePath(backend$gemm_library, mustWork = TRUE)
    backend$backend_library <- normalizePath(backend$backend_library, mustWork = TRUE)
    backend$md5 <- unname(tools::md5sum(c(backend$gemm_library, backend$backend_library)))
    backend
  }, error = function(e) NULL)
}

.fs_pair_admitted <- function() {
  if (is.null(.fs_fused_state$pointer)) return(FALSE)
  if (!identical(getOption("matprod"), "default")) return(FALSE)
  info <- .fs_pair_info()
  key <- paste(.fs_native_info_key(info), getOption("matprod"), sep = "\x1f")
  cached <- .fs_fused_state$pair_cache
  if (!is.null(cached) && identical(cached$key, key)) {
    return(isTRUE(cached$status$eligible))
  }
  status <- tryCatch(.fs_pair_capability(), error = function(e) {
    list(eligible = FALSE, reason = conditionMessage(e))
  })
  .fs_fused_state$pair_cache <- list(key = key, status = status)
  isTRUE(status$eligible)
}

.fs_pair_probe_fixture <- function(seed, n, m, missing = 0, fixed = 0L) {
  set.seed(seed)
  p <- stats::runif(m, 0.22, 0.78)
  codes <- matrix(sample.int(4L, n * m, replace = TRUE), n, m)
  if (missing > 0) {
    codes[sample.int(length(codes), size = floor(missing * length(codes)))] <- 4L
  }
  if (fixed > 0L) {
    codes[, seq_len(fixed)] <- 1L
  }
  .fs_kernels(p, n, .001, .001, 996, codes)
}

.fs_pair_probe_native <- function(kern) {
  layout <- .fs_pair_layout(kern$n, kern$n)
  if (is.null(layout)) return(NULL)
  tab <- .fs_pair_prepare(kern, layout)
  value <- .Call(
    "fs_pairs_cpp", kern$codes, tab$fs, tab$hs, tab$ff, tab$hf,
    tab$lp, tab$symmetric, as.integer(kern$n), PACKAGE = "sibswift"
  )
  if (is.null(value)) return(NULL)
  if (length(layout$rows)) {
    value$llFS[layout$rows, ] <- tab$ef
    value$llHS[layout$rows, ] <- tab$eh
  }
  hits <- as.double(value$floor_hits) + tab$delta
  if (any(hits < 0 | hits > .Machine$integer.max)) return(NULL)
  value$floor_hits[] <- as.integer(hits)
  value
}

.fs_probe_bytes_same <- function(a, b) {
  identical(a, b, num.eq = FALSE, single.NA = FALSE) &&
    identical(writeBin(as.vector(a), raw(), size = 8L),
              writeBin(as.vector(b), raw(), size = 8L))
}

.fs_with_preserved_rng <- function(code) {
  rng_name <- ".Random.seed"
  had_seed <- exists(rng_name, envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(rng_name, envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_seed) {
      assign(rng_name, old_seed, envir = .GlobalEnv)
    } else if (exists(rng_name, envir = .GlobalEnv, inherits = FALSE)) {
      rm(list = rng_name, envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(code)
}

.fs_pair_probe <- function() {
  .fs_with_preserved_rng(.fs_pair_probe_impl())
}

.fs_pair_probe_impl <- function() {
  fixtures <- list(
    list(label = "base", seed = 17L, n = 8L, m = 17L),
    list(label = "missing_fixed", seed = 23L, n = 8L, m = 17L, missing = 0.25, fixed = 2L),
    list(label = "boundary_n2", seed = 31L, n = 2L, m = 9L),
    list(label = "boundary_n257", seed = 37L, n = 257L, m = 7L)
  )
  details <- character()
  native_null <- FALSE
  for (spec in fixtures) {
    args <- spec[c("seed", "n", "m")]
    if (!is.null(spec$missing)) args$missing <- spec$missing
    if (!is.null(spec$fixed)) args$fixed <- spec$fixed
    kern <- do.call(.fs_pair_probe_fixture, args)
    kern$max_individuals <- kern$n
    native <- .fs_pair_probe_native(kern)
    reference <- .fs_pair_matrices(kern)
    if (is.null(native)) {
      details <- c(details, paste0(spec$label, "=native_null"))
      native_null <- TRUE
      next
    }
    fields <- c("llU", "llFS", "llHS")
    same_fields <- all(vapply(fields, function(nm) {
      .fs_probe_bytes_same(native[[nm]], reference[[nm]])
    }, logical(1L)))
    same_hits <- identical(native$floor_hits, reference$floor_hits)
    details <- c(details, paste0(
      spec$label, "=", if (same_fields && same_hits) "ok" else "mismatch",
      "[", paste(fields, vapply(fields, function(nm) {
        .fs_probe_bytes_same(native[[nm]], reference[[nm]])
      }, logical(1L)), sep = ":", collapse = ";"),
      ";floor_hits:", same_hits, "]"
    ))
    if (!(same_fields && same_hits)) {
      return(list(eligible = FALSE, reason = "pair_numeric_probe_mismatch",
                  details = details))
    }
  }
  if (native_null) {
    return(list(eligible = FALSE, reason = "pair_native_null",
                details = details))
  }
  list(eligible = TRUE, reason = "pair_numeric_probe_ok", details = details)
}

.fs_pair_backend_reason <- function(backend) {
  if (!isTRUE(backend$same_library) && !isTRUE(backend$wrapper_library)) {
    return("dgemm_library_mismatch")
  }
  if (!identical(backend$threads, 1L) || !identical(backend$parallel, 1L)) {
    return("pair_backend_not_single_threaded")
  }
  if (!is.character(backend$config) || length(backend$config) != 1L ||
      !nzchar(backend$config)) {
    return("pair_backend_identity_unavailable")
  }
  if (!is.character(backend$core) || length(backend$core) != 1L ||
      !nzchar(backend$core)) {
    return("pair_backend_identity_unavailable")
  }
  NULL
}

.fs_pair_capability <- function() {
  info <- .fs_pair_info()
  backend <- NULL
  capability <- .fs_capability_check(info)
  fail <- function(reason) {
    list(eligible = FALSE, reason = reason, info = info,
         backend = backend, certified = FALSE, probe = NULL,
         capability = capability)
  }
  if (!isTRUE(capability$eligible)) return(fail(capability$reason))
  if (!identical(getOption("matprod"), "default")) {
    return(fail("matprod_not_default"))
  }
  backend <- .fs_pair_backend()
  if (is.null(backend)) return(fail("pair_backend_unavailable"))
  backend_reason <- .fs_pair_backend_reason(backend)
  if (!is.null(backend_reason)) return(fail(backend_reason))
  probe <- .fs_pair_probe()
  if (!isTRUE(probe$eligible)) return(fail(probe$reason))
  certified <- .fs_profile_certified(info, backend)
  list(
    eligible = TRUE,
    reason = if (certified) "certified_profile" else "capability_and_probes",
    info = info,
    backend = backend,
    certified = certified,
    probe = probe,
    capability = capability,
    key = paste(.fs_native_info_key(info), getOption("matprod"), sep = "\x1f")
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
  ef <- eh <- matrix(0, length(layout$rows), n)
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
  list(fs = fs, hs = hs, ff = ff, hf = hf, lp = t(kern$lp), symmetric = symmetric, ef = ef, eh = eh, delta = delta)
}

.fs_pair_fallback <- function(kern, idx, reason) {
  if (.fs_cpp_required()) {
    cli::cli_abort(c(
      "Native pair scoring is required by `control$backend = \"cpp\"` but this call cannot use it.",
      "x" = paste0("Reason: ", reason, "."),
      "i" = "Use `control$backend = \"auto\"` or `\"R\"` for the pure-R reference path."
    ))
  }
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
    m >= 1L, m <= 100000L, isFALSE(anyNA(codes)),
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

.fs_pair_lookup <- function(kern, idx = NULL) {
  if (!is.null(idx)) {
    return(.fs_pair_fallback(kern, idx, "subset pair lookup"))
  }
  if (!identical(kern$e, .001) || !identical(kern$delta, .001) || !identical(kern$floor_bits, 996)) {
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
    return(.fs_pair_fallback(kern, idx, "individual count outside the native pair layout"))
  }
  valid <- .fs_pair_codes_valid(codes, n, m) &&
    .fs_pair_kern_valid(kern, m)
  if (!isTRUE(valid)) {
    return(.fs_pair_fallback(kern, idx, "invalid pair input fields"))
  }
  tab <- .fs_pair_prepare(kern, layout)
  value <- .Call("fs_pairs_cpp", codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp, tab$symmetric,
                 as.integer(max_individuals), PACKAGE = "sibswift")
  if (is.null(value)) {
    cli::cli_abort(c(
      "Native pair scoring returned no result after native dispatch.",
      "i" = "No pure-R retry is performed after a native computation failure.",
      "i" = "Use `control$backend = \"R\"` to request the pure-R path explicitly."
    ))
  }
  if (length(layout$rows)) {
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
