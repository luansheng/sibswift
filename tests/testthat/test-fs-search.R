test_that("set partitions enumerate Bell counts and exact search escapes a merge local optimum", {
  expect_identical(
    vapply(1:7, function(n) length(.fs_set_partitions(n)), integer(1)),
    c(1L, 2L, 5L, 15L, 52L, 203L, 877L)
  )
  parts <- .fs_set_partitions(5L)
  expect_length(unique(vapply(parts, paste, character(1), collapse = ",")), 52L)
  expect_identical(parts[[1L]], rep(1L, 5L))
  expect_identical(parts[[52L]], 1:5)
  p <- c(
    0.150152893783525, 0.683510194323026, 0.528582624043338, 0.186785128409974,
    0.40888216458261, 0.36758533923421, 0.918594651878811, 0.444926574034616,
    0.250868707383052, 0.236403198353946, 0.921738722617738, 0.327771442499943,
    0.326649709790945, 0.655028360360302, 0.722167417965829, 0.714020838821307,
    0.944192271702923, 0.759733601333573, 0.145757839083672, 0.573166623525321
  )
  codes <- structure(c(
    2L, 2L, 2L, 3L, 3L, 2L, 3L, 2L, 2L, 1L, 2L, 1L, 1L,
    2L, 1L, 2L, 1L, 1L, 3L, 3L, 3L, 2L, 2L, 2L, 1L, 1L, 2L, 2L, 2L,
    2L, 3L, 3L, 3L, 2L, 3L, 2L, 2L, 3L, 1L, 2L, 2L, 2L, 2L, 3L, 2L,
    2L, 1L, 1L, 3L, 3L, 3L, 2L, 3L, 2L, 2L, 1L, 1L, 2L, 2L, 3L
  ), dim = c(
    3L,
    20L
  ))
  cfg <- .fs_config()
  tab <- .fs_stirling_table(3L, 1024L)
  kern <- .fs_kernels(p, 3L, .001, .001, 996, codes)
  bits <- function(parts) {
    -.fs_ll_nested(kern, lapply(parts, function(f) .fs_log_a_family(kern, .fs_counts(codes, f)))) +
      .fs_block_bits(tab, 3L, length(parts))
  }
  hs <- bits(list(1, 2, 3))
  expect_true(all(c(bits(list(1:2, 3)), bits(list(c(1, 3), 2)), bits(list(1, 2:3))) > hs))
  expect_lt(bits(list(1:3)), hs)
  scr <- matrix(0, 3L, 3L)
  scr[upper.tri(scr)] <- c(3, 2, 1)
  greedy <- cfg
  greedy$exact_max <- 0L
  descent <- .fs_refine(kern, 1:3, scr, greedy, tab)
  exact <- .fs_refine(kern, 1:3, scr, cfg, tab)
  expect_identical(descent$kb, 3L)
  expect_identical(exact$families, list(1:3))
  expect_identical(exact$search, "exact")
  expect_equal(exact$bits, bits(list(1:3)), tolerance = 1e-12)
  expect_identical(exact, .fs_refine(kern, 1:3, scr, cfg, tab))
})

test_that("refine caches preserve the accepted result and avoid repeated family likelihoods", {
  case <- readRDS(test_path("fixtures", "fs-refine-reuse-reference.rds"))
  withr::local_options(matprod = "default")
  original <- getFromNamespace(".fs_log_a_family", test_pkg_name())
  calls <- 0L
  local_mocked_bindings(
    .fs_log_a_family = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = test_pkg_name()
  )
  result <- .fs_refine(case$kern, case$members, case$sub_matrix, case$cfg, case$stirling)
  expect_equal(result, case$golden, tolerance = 1e-10)
  expect_identical(result$families, case$golden$families)
  expect_identical(result$steps, case$golden$steps)
  expect_identical(result$path$kb, case$golden$path$kb)
  expect_identical(calls, 277L)
})

test_that("refine hclust builds one tree and reuses nested cut likelihoods", {
  case <- readRDS(test_path("fixtures", "fs-refine-reuse-reference.rds"))
  original <- getFromNamespace(".fs_log_a_family", test_pkg_name())
  original_tree <- getFromNamespace(".fs_hclust_tree", test_pkg_name())
  calls <- trees <- 0L
  local_mocked_bindings(
    .fs_log_a_family = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .fs_hclust_tree = function(...) {
      trees <<- trees + 1L
      original_tree(...)
    },
    .package = test_pkg_name()
  )
  cnt1 <- lapply(case$members, function(i) .fs_counts(case$kern$codes, i))
  bits_of <- function(kb, ll) -ll + .fs_block_bits(case$stirling, 20L, kb)
  result <- .fs_refine_hclust_stage(
    case$kern, cnt1, case$sub_matrix, 20L, 7L, bits_of,
    Inf, list(1:20), 1L, NA_real_, "descent"
  )
  expect_identical(result$best_kb, 4L)
  expect_identical(trees, 1L)
  expect_identical(calls, 14L)
})

test_that("signed block and family support rejects selected explanations that lose", {
  cfg <- .fs_config()
  tab <- .fs_stirling_table(14L, 1024L)
  codes3 <- matrix(rep(1:3, 40L), 3L)
  k3 <- .fs_kernels(rep(.5, 40L), 3L, .001, .001, 996, codes3)
  b3 <- list(members = 1:3, nb = 3L, kb = 1L, families = list(1:3))
  losing <- .fs_certificate(list(k3), b3, tab, cfg, 3L, 0L)
  expect_lt(losing$margin, 0)
  expect_identical(losing$best, "dissolve")
  expect_false(losing$confirmed)
  codes <- matrix(1L, 14L, 50L)
  codes[2L, ] <- 3L
  codes[c(3L, 5L, 7L, 9L, 11L, 13L), ] <- 2L
  b <- list(members = 1:14, nb = 14L, kb = 2L, families = list(1:2, 3:14))
  kernels <- c(
    list(.fs_kernels(rep(.5, 50L), 14L, .001, .001, 996, codes)),
    lapply(seq_len(nrow(cfg$cells)), function(i) {
      .fs_kernels(rep(.5, 50L), 14L, cfg$cells$e[i], cfg$cells$delta[i], Inf, codes)
    })
  )
  result <- .fs_confirm_blocks(list(b), kernels, tab, cfg, 14L, sprintf("I%02d", 1:14))
  expect_true(result$block_status[[1]]$confirmed)
  family <- result$block_status[[1]]$family_certificates[[1]]
  expect_equal(family$margin, -34.65770, tolerance = 1e-5)
  expect_false(family$confirmed)
  expect_true(all(result$membership$fs_status[1:2] == "UNRESOLVED"))
  expect_true(all(result$membership$fs_group_id[1:2] == ""))
  expect_match(family$reason, "FS_FAMILY_CHOSEN_NOT_BEST")
})

test_that("confirmation preserves model validity, signed grids, ties and numerical errors", {
  cases <- list(
    list(c(chosen = 2, hs = 0), list(), FALSE, -2),
    list(c(chosen = 0, hs = 0), list(), FALSE, 0),
    list(c(chosen = 0, hs = .999), list(), FALSE, .999),
    list(c(chosen = 0, hs = 1), list(), TRUE, 1),
    list(c(chosen = 0, hs = 2), list(c(chosen = 0, hs = .01)), TRUE, 2),
    list(c(chosen = 0, hs = 2), list(c(chosen = 0, hs = 0)), FALSE, 2),
    list(c(chosen = 0, hs = 2), list(c(chosen = 1, hs = 0)), FALSE, 2),
    list(c(chosen = Inf, hs = 0), list(), FALSE, -Inf),
    list(c(chosen = 0, hs = Inf), list(), TRUE, Inf),
    list(c(chosen = Inf, hs = Inf), list(), FALSE, NA_real_),
    list(c(chosen = 0, hs = 2), list(c(chosen = Inf, hs = Inf)), TRUE, 2),
    list(c(chosen = 0, hs = 2), list(c(chosen = Inf, hs = 0)), FALSE, 2)
  )
  for (family in c(FALSE, TRUE)) {
    for (case in cases) {
      out <- .fs_confirm_options(c(list(case[[1]]), case[[2]]), 1, family)
      expect_identical(out$confirmed, case[[3]])
      expect_identical(out$margin, case[[4]])
      expect_false(any(is.nan(out$margins)))
    }
  }
  invalid <- .fs_confirm_options(list(c(chosen = 0, hs = 2), c(chosen = Inf, hs = Inf)), 1)
  expect_identical(invalid$admissible, c(TRUE, FALSE))
  expect_identical(invalid$model_reasons[2], "ALL_EXPLANATIONS_IMPOSSIBLE")
  for (bad in list(NA_real_, NaN, -Inf)) {
    expect_error(.fs_confirm_options(list(c(chosen = 0, hs = bad)), 1), "NA, NaN and -Inf")
    expect_error(
      .fs_confirm_options(list(c(chosen = 0, hs = 2), c(chosen = bad, hs = 1)), 1),
      "confirmation model 2"
    )
  }
})

test_that("closure caches are call-local and frozen-atom relocation preserves the priced structure", {
  cfg <- .fs_config()
  cfg$exact_max <- 0L
  codes <- matrix(rep(c(1L, 1L, 2L, 2L, 3L, 3L), 12L), 6L)
  tab <- .fs_stirling_table(6L, 1024L)
  exercise <- function(p, reuse) {
    k <- .fs_kernels(rep(p, 12L), 6L, .001, .001, 996, codes)
    sub <- function(g) matrix(0, length(g), length(g))
    bs <- lapply(list(1:2, 3:4, 5:6), function(g) .fs_refine(k, g, sub(g), cfg, tab))
    closure <- .fs_closure_pass(bs, k, sub, cfg, tab, 6L, .fs_single_ll(k), reuse = reuse)
    expect_equal(unname(closure$DL), .fs_config_dl(tab, cfg, closure$blocks, .fs_single_ll(k), 6L)$DL,
      tolerance = 1e-12
    )
    relocated <- .fs_reloc_pass(closure$blocks, k, cfg, tab, 6L, .fs_single_ll(k))
    expect_lte(relocated$DL_end, relocated$DL_start)
    expect_identical(sort(unlist(lapply(relocated$blocks, function(b) b$members))), 1:6)
    expect_true(all(vapply(relocated$blocks, function(b) b$nb >= 2L, logical(1))))
    closure
  }
  first <- exercise(.5, TRUE)
  uncached <- exercise(.5, FALSE)
  second <- exercise(.3, TRUE)
  second_uncached <- exercise(.3, FALSE)
  expect_identical(first$blocks, uncached$blocks)
  expect_identical(first$DL, uncached$DL)
  expect_identical(second$blocks, second_uncached$blocks)
  expect_identical(second$DL, second_uncached$DL)
  expect_identical(first$n_cache_loaded, 0L)
  expect_identical(second$n_cache_loaded, 0L)
})

test_that("screening reports the actual pre-cap count without changing retained candidate order", {
  cfg <- .fs_config()
  cfg$pool_cap <- 1L
  pm <- list(llU = numeric(3), llFS = matrix(20, 3, 3), llHS = matrix(10, 3, 3))
  pool <- .fs_hs_screen(pm, cfg)
  expect_identical(pool$n_candidates_before_cap, 3L)
  expect_identical(pool$n_pairs_screened, 1L)
  expect_identical(unname(pool$i), 1L)
  expect_identical(unname(pool$j), 2L)
  expect_true(pool$capped)
  expect_error(.fs_set_partitions(10L), "1..9")
})

test_that("description-length tolerance scales with the priced block", {
  expect_gte(.fs_dl_tolerance(3.7e7, 3.7e7), 8 * .Machine$double.eps * 3.7e7)
  expect_lte(abs(-21820.111364772 - -21820.111364767), .fs_dl_tolerance(3.7e7, 3.7e7))
})

test_that("divisive and exhaustive family splits recover block structure", {
  s <- matrix(0, 16, 16)
  s[1:8, 1:8] <- 10
  s[9:16, 9:16] <- 10
  grp <- .fs_hclust_groups(s, 2L)
  expect_equal(sort(lengths(grp)), c(8L, 8L))
  expect_true(all(vapply(grp, function(z) all(z <= 8L) || all(z >= 9L), logical(1))))

  set.seed(7)
  m <- 120L
  nf <- 4L
  sire <- stats::rbinom(m, 2, 0.5)
  dams <- lapply(1:2, function(i) stats::rbinom(m, 2, 0.5))
  g <- do.call(rbind, lapply(1:2, function(f) {
    paternal <- matrix(stats::rbinom(nf * m, 1, rep(sire / 2, each = nf)), nf, m)
    maternal <- matrix(stats::rbinom(nf * m, 1, rep(dams[[f]] / 2, each = nf)), nf, m)
    paternal + maternal
  }))
  rownames(g) <- sprintf("I%02d", 1:8)
  colnames(g) <- sprintf("M%03d", 1:m)
  prep <- .fs_prepare(g, stats::setNames(rep(0.5, m), colnames(g)), list())
  tab <- .fs_stirling_table(8L, prep$cfg$k_max)
  kern <- .fs_kernels(prep$p, 8L, prep$cfg$e, prep$cfg$delta, prep$cfg$floor_bits, prep$codes)
  cnt1 <- lapply(1:8, function(i) .fs_counts(kern$codes, i))
  sp <- .fs_best_binary_split(kern, 1:8, list(), cnt1, tab, 8L)
  expect_equal(sort(c(length(sp$g1), length(sp$g2))), c(4L, 4L))
  expect_true(all(sp$g1 <= 4L) || all(sp$g1 >= 5L))
  expect_true(all(sp$g2 <= 4L) || all(sp$g2 >= 5L))
})

.fs_split_price_reference <- function(kern, f, other, cnt1, tab, nb) {
  log_a <- function(g) .fs_log_a_family(kern, Reduce(`+`, cnt1[g]))
  acc_other <- if (length(other)) Reduce(`+`, lapply(other, log_a)) else matrix(0, kern$m, 3L)
  rest <- f[-1L]
  best <- Inf
  result <- NULL
  for (j in seq_along(rest)) {
    g1 <- sort(c(f[1L], rest[j]))
    g2 <- rest[-j]
    acc <- acc_other + log_a(g1) + log_a(g2)
    ll <- sum(.fs_logsumexp2(kern$lh + acc))
    bits <- -ll + .fs_block_bits(tab, nb, length(other) + 2L)
    if (is.finite(bits) && bits < best) {
      best <- bits
      result <- list(g1 = g1, g2 = g2, ll = ll, bits = bits)
    }
  }
  result
}

test_that("binary splits reuse only the fixed code price and preserve exact decisions", {
  for (native in c(FALSE, TRUE)) {
    for (impossible in c(FALSE, TRUE)) {
      codes <- matrix(if (impossible) 4L else 1L, 6L, 5L)
      kern <- .fs_kernels(rep(0.4, 5L), 6L, 0.001, if (impossible) 0 else 0.001, Inf, codes)
      cnt1 <- lapply(seq_len(6L), function(i) .fs_counts(codes, i))
      tab <- .fs_stirling_table(6L, 6L)
      run <- function() {
        original <- .fs_block_bits
        calls <- 0L
        local_mocked_bindings(.fs_block_bits = function(...) {
          calls <<- calls + 1L
          original(...)
        }, .package = "sibswift")
        for (f in list(1:4, c(4L, 2L, 1L, 3L))) {
          reference <- .fs_split_price_reference(kern, f, list(5:6), cnt1, tab, 6L)
          calls <- 0L
          actual <- .fs_best_binary_split(kern, f, list(5:6), cnt1, tab, 6L)
          expect_true(identical(actual, reference, num.eq = FALSE, single.NA = FALSE))
          expect_identical(calls, 1L)
          if (!impossible && identical(f, 1:4)) expect_identical(actual$g1, c(1L, 2L))
        }
      }
      if (native) .fs_fused_scope(run()) else run()
    }
  }
  expect_null(.fs_best_binary_split(NULL, 1:3, NULL, NULL, NULL, 3L))
  expect_null(.fs_best_binary_split(NULL, 1:17, NULL, NULL, NULL, 17L))
})

test_that("confirmation reuses identical counts and preserves every model option", {
  set.seed(33001L)
  m <- 32L
  p <- seq(0.18, 0.82, length.out = m)
  sire <- stats::rbinom(m, 2L, p)
  families <- list(1:4, 5:7, 8L)
  codes <- do.call(rbind, lapply(families, function(f) {
    dam <- stats::rbinom(m, 2L, p)
    paternal <- matrix(stats::rbinom(length(f) * m, 1L, rep(sire / 2, each = length(f))), length(f), m)
    maternal <- matrix(stats::rbinom(length(f) * m, 1L, rep(dam / 2, each = length(f))), length(f), m)
    paternal + maternal + 1L
  }))
  codes[stats::runif(length(codes)) < 0.05] <- 4L
  storage.mode(codes) <- "integer"
  cfg <- .fs_config()
  n <- nrow(codes)
  b <- list(members = seq_len(n), nb = n, kb = length(families), families = families)
  tab <- .fs_stirling_table(n, cfg$k_max)
  kernels <- c(
    list(.fs_kernels(p, n, cfg$e, cfg$delta, cfg$floor_bits, codes)),
    lapply(seq_len(nrow(cfg$cells)), function(i) {
      .fs_kernels(p, n, cfg$cells$e[i], cfg$cells$delta[i], Inf, codes)
    })
  )
  exact <- function(a, z) identical(a, z, num.eq = FALSE, single.NA = FALSE)
  for (changed_codes in c(FALSE, TRUE)) {
    local({
      if (changed_codes) {
        grid_codes <- codes
        grid_codes[1L, 1L] <- if (grid_codes[1L, 1L] == 1L) 3L else 1L
        kernels[[2L]] <- .fs_kernels(p, n, cfg$cells$e[1L], cfg$cells$delta[1L], Inf, grid_codes)
      }
      original_counts <- .fs_counts
      count_calls <- 0L
      local_mocked_bindings(.fs_counts = function(...) {
        count_calls <<- count_calls + 1L
        original_counts(...)
      }, .package = "sibswift")
      work <- .fs_confirmation_workspace(kernels, b, tab, cfg)
      expect_identical(count_calls, if (changed_codes) 8L else 4L)
      expect_true(exact(work$certificate(n, 0L), .fs_certificate(kernels, b, tab, cfg, n, 0L)))
      for (model in seq_along(kernels)) {
        expect_true(exact(
          work$block_options(model, n, 0L),
          .fs_block_option_dl(kernels[[model]], b, tab, cfg, n, 0L)
        ))
      }
      for (fi in seq_along(families)) {
        split <- .fs_best_family_split(kernels[[1L]], b, fi, tab, cfg)
        expect_true(exact(work$best_split(fi), split))
        expect_true(exact(work$family_certificate(fi), .fs_family_certificate(kernels, b, fi, tab, cfg)))
        for (model in seq_along(kernels)) {
          expect_true(exact(
            work$family_options(model, fi, split),
            .fs_family_option_dl(kernels[[model]], b, fi, tab, cfg, split)
          ))
        }
      }
      expect_null(work$clear())
      expect_null(work$clear())
    })
  }
})

test_that("confirmation shares each selected partition likelihood with family checks", {
  codes <- matrix(1L, 14L, 50L)
  codes[2L, ] <- 3L
  codes[c(3L, 5L, 7L, 9L, 11L, 13L), ] <- 2L
  cfg <- .fs_config()
  n <- nrow(codes)
  b <- list(members = seq_len(n), nb = n, kb = 2L, families = list(1:2, 3:14))
  tab <- .fs_stirling_table(n, cfg$k_max)
  kernels <- c(
    list(.fs_kernels(rep(0.5, ncol(codes)), n, cfg$e, cfg$delta, cfg$floor_bits, codes)),
    lapply(seq_len(nrow(cfg$cells)), function(i) {
      .fs_kernels(rep(0.5, ncol(codes)), n, cfg$cells$e[i], cfg$cells$delta[i], Inf, codes)
    })
  )
  original_nested <- .fs_ll_nested
  cached_calls <- 0L
  local_mocked_bindings(.fs_ll_nested = function(...) {
    cached_calls <<- cached_calls + 1L
    original_nested(...)
  }, .package = "sibswift")
  result <- .fs_confirm_blocks(list(b), kernels, tab, cfg, n, sprintf("I%02d", seq_len(n)))
  direct_calls <- 0L
  local_mocked_bindings(.fs_ll_nested = function(...) {
    direct_calls <<- direct_calls + 1L
    original_nested(...)
  }, .package = "sibswift")
  block <- .fs_certificate(kernels, b, tab, cfg, n, 0L)
  expect_identical(result$block_status[[1L]][names(block)], block)
  for (fi in seq_along(b$families)) {
    family <- .fs_family_certificate(kernels, b, fi, tab, cfg)
    expect_identical(result$block_status[[1L]]$family_certificates[[fi]], family)
  }
  expect_identical(direct_calls - cached_calls, length(kernels) * length(b$families))
})

test_that("confirmation counts bypass only oversized environment keys", {
  exact_key <- setdiff(1:2500, c(1L, 1000:1277))
  over_key <- setdiff(1:2500, c(1L, 100L, 1000:1276))
  expect_identical(nchar(paste(exact_key, collapse = ","), type = "bytes"), 10000L)
  expect_identical(nchar(paste(over_key, collapse = ","), type = "bytes"), 10001L)
  codes <- matrix(rep(1:3, length.out = 10000L), 10000L, 1L)
  cfg <- .fs_config()
  kern <- .fs_kernels(0.5, 10000L, cfg$e, cfg$delta, cfg$floor_bits, codes)
  original_counts <- .fs_counts
  exact <- function(a, z) identical(a, z, num.eq = FALSE, single.NA = FALSE)
  run_case <- function(g, models = 1L, initial_calls = 2L) {
    local({
      calls <- 0L
      local_mocked_bindings(
        .fs_counts = function(...) {
          calls <<- calls + 1L
          original_counts(...)
        },
        .fs_block_bits = function(...) 0,
        .fs_log2_stirling = function(...) 0,
        .package = "sibswift"
      )
      b <- list(members = g, nb = length(g), kb = 1L, families = list(g))
      work <- .fs_confirmation_workspace(rep(list(kern), models), b, NULL, cfg)
      env <- environment(work$clear)$state
      expect_identical(calls, initial_calls)
      expected_count <- original_counts(codes, g)
      expected_la <- .fs_log_a_family(kern, expected_count)
      expect_true(exact(env$models[[1L]]$la[[1L]], expected_la))
      expect_true(exact(env$models[[1L]]$ll, .fs_ll_nested(kern, list(expected_la))))
      cached <- initial_calls == 1L
      expect_identical(length(ls(env$groups[[1L]]$values)), if (cached) 1L else 0L)
      work$block_options(1L, 10000L, 0L)
      work$block_options(1L, 10000L, 0L)
      expect_identical(calls, initial_calls + if (cached) 0L else 2L)
      work$clear()
      expect_true(env$cleared)
      expect_length(env$groups, 0L)
      expect_length(env$models, 0L)
    })
  }
  run_case(exact_key, initial_calls = 1L)
  run_case(over_key)
  run_case(seq_len(2500L))
  named <- stats::setNames(seq_len(2500L), sprintf("member-%04d", seq_len(2500L)))
  run_case(named)
  run_case(seq_len(10000L))
  run_case(1:10, models = 2L, initial_calls = 1L)

  first <- seq_len(2500L)
  second <- first
  second[1L] <- 9999L
  members <- sort(unique(c(first, second)))
  b <- list(members = members, nb = length(members), kb = 2L, families = list(first, second))
  work <- .fs_confirmation_workspace(list(kern), b, NULL, cfg)
  env <- environment(work$clear)$state
  expected <- lapply(list(first, second), function(g) .fs_log_a_family(kern, original_counts(codes, g)))
  expect_true(exact(env$models[[1L]]$la, expected))
  expect_false(exact(expected[[1L]], expected[[2L]]))
  expect_length(ls(env$groups[[1L]]$values), 0L)
  work$clear()

  observed <- NULL
  original_workspace <- .fs_confirmation_workspace
  local_mocked_bindings(
    .fs_confirmation_workspace = function(...) {
      work <- original_workspace(...)
      observed <<- environment(work$clear)$state
      work
    },
    .fs_single_ll_of = function(...) stop("EXPECTED_COUNT_WORKSPACE_ERROR"),
    .package = "sibswift"
  )
  members <- seq_len(10000L)
  b <- list(members = members, nb = 10000L, kb = 1L, families = list(members))
  expect_error(
    .fs_confirm_blocks(list(b), list(kern), NULL, cfg, 10000L, sprintf("I%05d", members)),
    "EXPECTED_COUNT_WORKSPACE_ERROR"
  )
  expect_true(observed$cleared)
  expect_length(observed$groups, 0L)
  expect_length(observed$models, 0L)
})

test_that("relocation reuses source scores only within each enumeration round", {
  case <- function(parts, m = 12L, same = FALSE) {
    n <- max(unlist(parts))
    cfg <- .fs_config()
    tab <- .fs_stirling_table(n, cfg$k_max)
    codes <- if (same) matrix(2L, n, m) else matrix(sample.int(4L, n * m, replace = TRUE), n, m)
    kern <- .fs_kernels(rep(c(.12, .5, .86), length.out = m), n, cfg$e, cfg$delta, cfg$floor_bits, codes)
    blocks <- lapply(parts, function(atoms) {
      la <- lapply(atoms, function(a) .fs_log_a_family(kern, .fs_counts(codes, a)))
      acc <- 0
      for (x in la) acc <- acc + x
      .fs_reloc_block(kern, atoms, acc, cfg, tab)
    })
    list(blocks = blocks, kern = kern, cfg = cfg, tab = tab, n = n, single_ll = .fs_single_ll(kern))
  }
  run <- function(args, override = NULL) {
    local({
      calls <- 0L
      original <- .fs_ll_nested_acc
      local_mocked_bindings(.fs_ll_nested_acc = function(...) {
        calls <<- calls + 1L
        if (is.null(override)) original(...) else override
      }, .package = "sibswift")
      out <- .fs_fused_scope(do.call(.fs_reloc_pass, args))
      log <- out$log
      rounds <- split(log, log$iteration)
      avoided <- sum(vapply(rounds, function(z) {
        nrow(z) - nrow(unique(z[c("source_iter_pos", "atom_index")]))
      }, integer(1)))
      expected_calls <- 2L * nrow(log) - avoided + 2L * length(out$applied)
      expect_identical(calls, expected_calls)
      list(out = out, avoided = avoided, calls = calls)
    })
  }
  set.seed(3519)
  a <- case(list(list(1L, 2:3, 4L), list(5:6, 7L, 8L), list(9L, 10:11, 12L)))
  mixed <- run(a)
  expect_gt(mixed$avoided, 0L)
  expect_true(any(mixed$out$log$atom_size == 1L) && any(mixed$out$log$atom_size > 1L))
  expect_gt(mixed$out$n_applied, 0L)
  expect_gt(length(unique(mixed$out$log$iteration)), 1L)

  excluded_args <- case(list(list(1:2), list(3L, 4L), list(5:6)))
  excluded <- run(excluded_args)
  expect_gt(excluded$out$n_excluded_source_would_dissolve, 0L)
  expect_identical(nrow(excluded$out$log), 0L)
  expect_identical(excluded$calls, 0L)

  tied_args <- case(list(list(1L, 2L, 3L), list(4L, 5L, 6L), list(7L, 8L, 9L)), same = TRUE)
  tied <- run(tied_args)
  expect_true(anyDuplicated(tied$out$log$delta_dl) > 0L)
  expect_true(any(tied$out$log$delta_dl >= 0))
  expect_identical(tied$out$stop_reason, "no_improving_relocation")

  na_source <- run(a, NA_real_)
  inf_source <- run(a, Inf)
  expect_identical(na_source$out$stop_reason, "no_improving_relocation")
  expect_identical(inf_source$out$stop_reason, "no_improving_relocation")
  expect_identical(run(c(a, list(cap = 0L)))$out$stop_reason, "iteration_cap")
  single_args <- case(list(list(1L, 2:3)))
  expect_identical(run(single_args)$out$stop_reason, "fewer_than_two_blocks")

  parts <- list(list(1L, 2L, 4L), list(3L, 5L, 6L), list(7L, 8L, 9L))
  b <- case(parts, m = 40L)
  b$kern <- .fs_kernels(rep(.5, 40L), 9L, .001, .001, 996,
                        matrix(rep(c(1L, 3L, 2L), each = 120L), 9L, 40L, byrow = TRUE))
  b$single_ll <- .fs_single_ll(b$kern)
  b$blocks <- lapply(parts, function(atoms) {
    acc <- 0
    for (g in atoms) acc <- acc + .fs_log_a_family(b$kern, .fs_counts(b$kern$codes, g))
    .fs_reloc_block(b$kern, atoms, acc, b$cfg, b$tab)
  })
  accepted <- run(b)
  expect_gte(accepted$out$n_applied, 1L)
  expect_gte(length(unique(accepted$out$log$iteration)), 2L)
  expect_gt(accepted$avoided, 0L)
})

test_that("stage 1 uses the pool order, not the stored pair-evidence vector", {
  set.seed(34019)
  codes <- matrix(sample.int(4L, 6L * 12L, replace = TRUE), 6L, 12L)
  p <- rep(c(.05, .23, .41, .59, .77, .95), length.out = 12L)
  kern <- .fs_kernels(p, 6L, .001, .001, 996, codes)
  cfg <- .fs_config()
  tab <- .fs_stirling_table(6L, 1024L)
  pool <- .fs_hs_screen(.fs_pair_matrices(kern), cfg)
  without <- pool
  without$pe <- NULL
  expect_identical(
    .fs_stage1(kern, pool, cfg, tab, 6L),
    .fs_stage1(kern, without, cfg, tab, 6L)
  )
})

test_that("coordinate partner selects the other block from either pair endpoint", {
  blocks <- list(list(members = 1:2), list(members = 3:4))
  pool <- list(i = c(1L, 3L, 2L), j = c(3L, 1L, 4L))
  idx_data <- .fs_coordinate_index(blocks, pool, 4L)
  first <- .fs_coordinate_partner(idx_data, pool, 1L)
  expect_identical(first$k, 2L)
  expect_identical(first$pair, c(1L, 3L))
  second <- .fs_coordinate_partner(idx_data, pool, 2L)
  expect_identical(second$k, 1L)
  expect_identical(second$pair, c(3L, 1L))
})
