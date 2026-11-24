.fs_split_info <- function() {
  tryCatch(.Call("fs_split_info_cpp", PACKAGE = "sibswift"), error = function(e) NULL)
}

.fs_split_probe_same_ll <- function(native, reference) {
  identical(native$all_ll, reference, num.eq = FALSE, single.NA = FALSE) &&
    identical(
      writeBin(as.vector(native$all_ll), raw(), size = 8L),
      writeBin(as.vector(reference), raw(), size = 8L)
    )
}

.fs_split_probe_same_best <- function(native, expected_mask, expected_ll,
                                      price, n_reference) {
  identical(native$mask, expected_mask) &&
    identical(native$ll, expected_ll, num.eq = FALSE, single.NA = FALSE) &&
    identical(
      native$bits, -expected_ll + price,
      num.eq = FALSE, single.NA = FALSE
    ) &&
    identical(native$evaluated, n_reference)
}

.fs_split_probe <- function() {
  .fs_with_preserved_rng(.fs_split_probe_impl())
}

.fs_split_probe_impl <- function() {
  set.seed(90210)
  n <- 10L
  m <- 7L
  p <- c(0.03, 0.12, 0.31, 0.50, 0.69, 0.88, 0.97)
  codes <- matrix(sample.int(4L, n * m, replace = TRUE), n, m)
  codes[, 1L] <- 1L
  codes[1L, 2L] <- 4L
  kern <- .fs_kernels(p, n, .001, .001, 996, codes)
  f <- 1:8
  other_fams <- list(9:10)
  cnt1 <- lapply(seq_len(n), function(i) .fs_counts(codes, i))
  stirling <- .fs_stirling_table(n, 1024L)
  prepared <- .fs_split_inputs(kern, f, other_fams, cnt1, stirling, n, 16L)
  if (is.null(prepared)) {
    return(list(eligible = FALSE, reason = "split_probe_input_unavailable", details = NULL))
  }
  pointer <- tryCatch(
    getNativeSymbolInfo("fs_split_cpp", PACKAGE = "sibswift")$address,
    error = function(e) NULL
  )
  if (is.null(pointer)) {
    return(list(eligible = FALSE, reason = "native_symbol_unavailable", details = NULL))
  }
  native <- .Call(
    pointer, prepared$codes, prepared$lh, prepared$other, prepared$dots,
    as.double(prepared$price), TRUE
  )
  if (is.null(native)) {
    return(list(eligible = FALSE, reason = "split_probe_native_null", details = NULL))
  }
  # Keep this reference independent of the admitted native reduction: the probe
  # compares the split kernel's arithmetic with the pure-R implementation.
  log_a <- function(g) {
    cntf <- Reduce(`+`, cnt1[g])
    out <- matrix(0, kern$m, 3L)
    for (a in 1:3) {
      la <- matrix(0, kern$m, 3L)
      for (b in 1:3) {
        la[, b] <- kern$lh[, b] +
          .fs_count_log_sum(cntf, kern$lTE[, a, b])
      }
      out[, a] <- .fs_logsumexp2_r(la)
    }
    out
  }
  other <- log_a(9:10)
  rest <- f[-1L]
  masks <- integer()
  reference <- numeric()
  for (mask in seq_len(2^length(rest) - 2L)) {
    selected <- bitwAnd(mask, 2^(seq_along(rest) - 1L)) > 0L
    g1 <- c(f[1L], rest[selected])
    g2 <- rest[!selected]
    if (length(g1) < 2L || length(g2) < 2L) next
    acc <- other + log_a(sort(g1)) + log_a(g2)
    reference <- c(reference, sum(.fs_logsumexp2_r(kern$lh + acc)))
    masks <- c(masks, mask)
  }
  same_ll <- .fs_split_probe_same_ll(native, reference)
  best_index <- which.min(-reference + prepared$price)
  expected_mask <- masks[[best_index]]
  expected_ll <- reference[[best_index]]
  same_best <- .fs_split_probe_same_best(
    native, expected_mask, expected_ll, prepared$price, length(reference)
  )
  list(
    eligible = same_ll && same_best,
    reason = if (same_ll && same_best) "split_numeric_probe_ok" else "split_numeric_probe_mismatch",
    details = paste0(
      "cases=", length(reference),
      ";all_ll=", same_ll, ";best=", same_best,
      ";mask=", native$mask, ";expected_mask=", expected_mask
    )
  )
}

.fs_split_capability <- function(info = .fs_split_info()) {
  capability <- .fs_capability_check(info)
  fail <- function(reason) {
    list(eligible = FALSE, reason = reason, info = info, certified = FALSE,
         pointer = NULL, probe = NULL, capability = capability,
         key = .fs_native_info_key(info))
  }
  if (!isTRUE(capability$eligible)) return(fail(capability$reason))
  if (!identical(getOption("matprod"), "default")) {
    return(fail("matprod_not_default"))
  }
  pointer <- tryCatch(
    getNativeSymbolInfo("fs_split_cpp", PACKAGE = "sibswift")$address,
    error = function(e) NULL
  )
  if (is.null(pointer)) return(fail("native_symbol_unavailable"))
  probe <- .fs_split_probe()
  if (!isTRUE(probe$eligible)) return(fail(probe$reason))
  certified <- .fs_profile_certified(info)
  list(
    eligible = TRUE,
    reason = if (certified) "certified_profile" else "capability_and_probes",
    info = info,
    certified = certified,
    pointer = pointer,
    probe = probe,
    capability = capability,
    key = .fs_native_info_key(info)
  )
}

.fs_split_pointer <- function(.symbol = "fs_split_cpp") {
  # The reference and candidate must use the same admitted reduction arithmetic.
  if (is.null(.fs_fused_state$pointer) || !identical(getOption("matprod"), "default")) return(NULL)
  if (!identical(.symbol, "fs_split_cpp")) {
    return(tryCatch(getNativeSymbolInfo(.symbol, PACKAGE = "sibswift")$address,
                    error = function(e) NULL))
  }
  info <- .fs_split_info()
  key <- .fs_native_info_key(info)
  cached <- .fs_fused_state$split_cache
  if (!is.null(cached) && identical(cached$key, key)) {
    return(if (isTRUE(cached$eligible)) cached$pointer else NULL)
  }
  status <- .fs_split_capability(info)
  .fs_fused_state$split_cache <- list(
    key = key,
    eligible = isTRUE(status$eligible),
    pointer = if (isTRUE(status$eligible)) status$pointer else NULL
  )
  if (isTRUE(status$eligible)) status$pointer else NULL
}

.fs_split_request_shape_valid <- function(f, cnt1, max_size) {
  size <- length(f)
  if (isFALSE(all(c(
    size >= 4L, size <= 16L, length(max_size) == 1L,
    is.finite(max_size), size <= max_size,
    is.numeric(f)
  )))) {
    return(FALSE)
  }
  all(c(
    isFALSE(anyNA(f)), all(f == as.integer(f)),
    anyDuplicated(f) == 0L, all(f >= 1L & f <= length(cnt1))
  ))
}

.fs_split_kern_valid <- function(kern) {
  all(c(
    identical(kern$e, .001), identical(kern$delta, .001),
    identical(kern$floor_bits, 996),
    is.matrix(kern$lh), typeof(kern$lh) == "double",
    identical(dim(kern$lh), c(as.integer(kern$m), 3L)),
    kern$m >= 1L, kern$m <= 100000L, all(is.finite(kern$lh)),
    identical(dim(kern$lTE), c(4L, 3L, 3L)),
    all(is.finite(kern$lTE))
  ))
}

.fs_split_code_row <- function(kern, cnt) {
  if (isFALSE(all(c(
    is.matrix(cnt), isFALSE(is.object(cnt)), is.numeric(cnt)
  )))) {
    return(NULL)
  }
  if (isFALSE(all(c(
    identical(dim(cnt), c(4L, as.integer(kern$m))),
    isFALSE(anyNA(cnt)), isFALSE(any(cnt != 0 & cnt != 1)),
    isFALSE(any(colSums(cnt) != 1))
  )))) {
    return(NULL)
  }
  max.col(t(cnt), ties.method = "first")
}

.fs_split_inputs <- function(kern, f, other_fams, cnt1, stirling, nb, max_size) {
  if (!.fs_split_request_shape_valid(f, cnt1, max_size)) return(NULL)
  if (!.fs_split_kern_valid(kern)) return(NULL)
  size <- length(f)
  codes <- matrix(0L, size, kern$m)
  for (i in seq_along(f)) {
    row <- .fs_split_code_row(kern, cnt1[[f[i]]])
    if (is.null(row)) return(NULL)
    codes[i, ] <- row
  }
  log_a_of <- function(g) .fs_log_a_family(kern, Reduce(`+`, cnt1[g]))
  la_other <- lapply(other_fams, log_a_of)
  acc_other <- if (length(la_other)) Reduce(`+`, la_other) else matrix(0, kern$m, 3L)
  if (!all(is.finite(acc_other))) return(NULL)
  # Four counts in 0..16 use a fixed base-17 key, independent of family labels.
  # Preserve the installed crossprod rounding for each of the nine emission terms.
  index <- 0:(17L^4L - 1L)
  counts <- vapply(0:3, function(j) (index %/% 17L^j) %% 17L, numeric(length(index)))
  counts <- t(counts)
  dots <- matrix(0, length(index), 9L)
  for (a in 1:3) for (b in 1:3) {
    dots[, (a - 1L) * 3L + b] <- .fs_count_log_sum(counts, kern$lTE[, a, b])
  }
  list(codes = codes, lh = kern$lh, other = acc_other, dots = dots,
    price = .fs_block_bits(stirling, nb, length(other_fams) + 2L))
}

.fs_best_binary_split <- function(kern, f, other_fams, cnt1, stirling, nb, max_size = 16L) {
  cpp_required <- .fs_cpp_required()
  pointer <- tryCatch(.fs_split_pointer(), error = function(e) NULL)
  if (is.null(pointer) && cpp_required) {
    cli::cli_abort(c(
      "Native split scoring is required by `control$backend = \"cpp\"` but was not admitted.",
      "i" = "Run with `control$backend = \"auto\"` for capability-based fallback or `\"R\"` for the reference path."
    ))
  }
  if (!is.null(pointer)) {
    input <- tryCatch(.fs_split_inputs(kern, f, other_fams, cnt1, stirling, nb, max_size), error = function(e) NULL)
    if (is.null(input) && cpp_required) {
      cli::cli_abort(c(
        "The split candidate is outside the native split input contract.",
        "i" = "No pure-R retry is performed when `control$backend = \"cpp\"`."
      ))
    }
    if (!is.null(input)) {
      result <- .Call(pointer, input$codes, input$lh, input$other, input$dots, as.double(input$price), FALSE)
      if (is.null(result)) {
        cli::cli_abort(c(
          "Native split scoring returned no result after native dispatch.",
          "i" = "No pure-R retry is performed after a native computation failure.",
          "i" = "Use `control$backend = \"R\"` to request the pure-R path explicitly."
        ))
      }
      if (is.na(result$mask)) return(NULL)
      rest <- f[-1L]
      selected <- bitwAnd(result$mask, 2^(seq_along(rest) - 1L)) > 0L
      return(list(g1 = sort(c(f[1L], rest[selected])), g2 = rest[!selected], ll = result$ll,
        bits = -result$ll + input$price))
    }
  }
  .fs_best_binary_split_r(kern, f, other_fams, cnt1, stirling, nb, max_size)
}
