# R matrix dimensions and the native pair entry use signed 32-bit integers.
# The pair matrices are n x n R vectors, so their cell count must also fit
# R's long-vector limit (2^52 with long vectors; 2^31 - 1 without them).
# These are layout limits, not an algorithm or cohort-policy ceiling.
.fs_capacity_max_individuals <- .Machine$integer.max
.fs_capacity_xlen_max <- if (.Machine$sizeof.pointer >= 8) 2^52 else .Machine$integer.max

# No fixed development-machine byte budget. A finite `working_bytes` remains
# an optional early refusal; `Inf` only removes that optional check.
.fs_capacity_working_bytes <- Inf

# Every component is checked before it contributes to the total: a finite
# double that is not an exact integer is already beyond the range in which R
# can index or compare counts safely.
.fs_capacity_value <- function(value, what) {
  if (!is.finite(value) || value < 0 || value > 2^53) {
    cli::cli_abort("Capacity estimation overflowed while computing {what}.")
  }
  value
}

# Vector and matrix lengths have a tighter representation limit than byte
# estimates, which can exceed R_XLEN_T_MAX while still being exact doubles.
.fs_capacity_length <- function(value, what) {
  if (!is.finite(value) || value < 0 || value > .fs_capacity_xlen_max) {
    cli::cli_abort(
      "Capacity estimation exceeds R's vector length limit while computing {what}."
    )
  }
  value
}

.fs_pair_count <- function(n) {
  n <- as.double(n)
  value <- n * (n - 1) / 2
  .fs_capacity_length(value, "the number of unordered pairs")
  .fs_capacity_value(value, "the number of unordered pairs")
}

.fs_format_bytes <- function(bytes) {
  if (is.infinite(bytes)) {
    return("no fixed byte budget")
  }
  units <- c("B", "KiB", "MiB", "GiB", "TiB")
  value <- as.double(bytes)
  unit <- 1L
  while (value >= 1024 && unit < length(units)) {
    value <- value / 1024
    unit <- unit + 1L
  }
  if (unit == 1L) {
    sprintf("%.0f %s", value, units[[unit]])
  } else {
    sprintf("%.1f %s", value, units[[unit]])
  }
}

# One capacity decision for reconstruction, .fs_pair_within_capacity() and the compiled
# pair entry.  The estimate is a documented working-set budget, not a measured
# RSS limit; it covers the new genotype copies, internal pair matrices, pair
# index and relations, Stirling storage, diagnostics, stage-1 active-edge
# caches and per-worker candidate slices.  "all" carries its known full
# output up front; "fs" and "fs_hs" defer the unknown accepted output to an
# exact post-membership check before the public table is allocated; "none" has
# no public output.  `pairs = "none"` still pays for the internal pair matrices.
.fs_capacity_assert_count <- function(value, message, lower = 1, upper = Inf) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < lower || value != floor(value) || value > upper) {
    cli::cli_abort(message)
  }
  invisible(value)
}

.fs_capacity_assert_bytes <- function(value, message) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      value <= 0 ||
      (!is.infinite(value) && (value != floor(value) || value > 2^53))) {
    cli::cli_abort(message)
  }
  invisible(value)
}

.fs_capacity <- function(n, m, pairs = "fs",
                         max_individuals = .fs_capacity_max_individuals,
                         working_bytes = .fs_capacity_working_bytes,
                         n_cores = 1L, id_bytes = 8L, k_max = NULL) {
  .fs_capacity_assert_count(
    n, "`n` must be a positive whole number of individuals.",
    upper = .Machine$integer.max
  )
  .fs_capacity_assert_count(
    m, "`m` must be a positive whole number of markers.",
    upper = .Machine$integer.max
  )
  pairs <- match.arg(pairs, c("fs", "fs_hs", "all", "none"))
  .fs_capacity_assert_count(
    max_individuals,
    paste0(
      "`max_individuals` must be a positive whole number not exceeding ",
      .Machine$integer.max, "."
    ),
    upper = .Machine$integer.max
  )
  .fs_capacity_assert_bytes(
    working_bytes,
    paste0(
      "`working_bytes` must be `Inf` or a positive whole number of bytes ",
      "not exceeding 2^53."
    )
  )
  .fs_capacity_assert_count(
    n_cores, "`n_cores` must be a positive whole number."
  )
  .fs_capacity_assert_count(
    id_bytes, "`id_bytes` must be a positive whole number."
  )
  if (is.null(k_max)) {
    k_max <- max(1024L, as.integer(n))
  }
  .fs_capacity_assert_count(
    k_max, "`k_max` must be an integer at least max(1024, n).",
    lower = max(1024L, n)
  )

  n_d <- as.double(n)
  m_d <- as.double(m)
  pair_count <- .fs_pair_count(n_d)
  pair_cells <- .fs_capacity_length(
    n_d * n_d,
    "internal pair-matrix cells"
  )
  stirling_cells <- .fs_capacity_length(
    (n_d + 1) * (as.double(k_max) + 1),
    "Stirling table cells"
  )
  output_state <- switch(pairs,
    all = "upfront",
    none = "none",
    fs = "deferred",
    fs_hs = "deferred"
  )
  output_rows <- if (identical(pairs, "all")) pair_count else 0
  .fs_capacity_length(output_rows, "emitted pair rows")
  per_row_bytes <- 2 * (as.double(id_bytes) + 8) + 56
  components <- c(
    genotype = .fs_capacity_value(
      n_d * m_d * 32,
      "genotype working copies"
    ),
    pair_matrices = .fs_capacity_value(
      4 * pair_cells * 8 + n_d * 8 + 256 * n_d * 8 + n_d * m_d,
      "internal pair matrices"
    ),
    pair_index = .fs_capacity_value(
      16 * pair_count,
      "pair indices and relations"
    ),
    pair_output = .fs_capacity_value(
      output_rows * per_row_bytes,
      "emitted pair rows"
    ),
    stirling = .fs_capacity_value(
      stirling_cells * 8 + 4 * (as.double(k_max) + 1) * 8,
      "Stirling storage"
    ),
    diagnostics = .fs_capacity_value(
      n_d * (m_d + 64) * 8,
      "search diagnostics"
    ),
    stage1_cache = .fs_capacity_value(
      min(pair_count, 40000) * 96,
      "stage-1 active-edge caches"
    ),
    workers = .fs_capacity_value(
      as.double(n_cores) * n_d * (m_d + 64) * 8,
      "worker workspaces"
    )
  )
  estimated <- .fs_capacity_value(
    ceiling(sum(components) * 1.10 + 64 * 1024^2),
    "the total working estimate"
  )
  reasons <- character()
  if (n > max_individuals) {
    reasons <- c(
      reasons,
      "requested individuals exceed `control$max_individuals`"
    )
  }
  if (estimated > working_bytes) {
    reasons <- c(
      reasons,
      "estimated working bytes exceed `control$working_bytes`"
    )
  }
  list(
    n_individuals = as.integer(n),
    n_markers = as.integer(m),
    pairs = pairs,
    max_individuals = as.integer(max_individuals),
    working_bytes = as.double(working_bytes),
    estimated_bytes = estimated,
    pair_count = pair_count,
    output_state = output_state,
    output_rows = output_rows,
    per_row_bytes = per_row_bytes,
    id_bytes = as.integer(id_bytes),
    k_max = as.integer(k_max),
    label_bits = log2(as.double(k_max)),
    components = components,
    allowed = length(reasons) == 0L,
    reason = reasons
  )
}

# The deferred fs/fs_hs output check is deliberately separate from the
# pre-core estimate.  It runs after memberships are known, replaces only the
# pair_output component, and keeps the original initial record intact.
.fs_capacity_realized <- function(capacity, rows, phase = "post_membership") {
  if (!is.numeric(rows) || length(rows) != 1L || !is.finite(rows) ||
      rows < 0 || rows != floor(rows) || rows > 2^53) {
    cli::cli_abort("The realized pair-row count must be a non-negative whole number.")
  }
  .fs_capacity_length(rows, "the realized pair-row count")
  output_bytes <- .fs_capacity_value(
    as.double(rows) * capacity$per_row_bytes,
    "realized pair output"
  )
  components <- capacity$components
  components[["pair_output"]] <- output_bytes
  estimated <- .fs_capacity_value(
    ceiling(sum(components) * 1.10 + 64 * 1024^2),
    "the realized working estimate"
  )
  list(
    rows = as.double(rows),
    output_bytes = output_bytes,
    estimated_bytes = estimated,
    components = components,
    allowed = estimated <= capacity$working_bytes,
    phase = phase
  )
}

.fs_capacity_check <- function(...) {
  capacity <- .fs_capacity(...)
  if (!capacity$allowed) {
    budget_text <- .fs_format_bytes(capacity$working_bytes)
    estimate_text <- .fs_format_bytes(capacity$estimated_bytes)
    bound_text <- if (identical(
      capacity$max_individuals, .Machine$integer.max
    )) {
      "none (R layout limits apply)"
    } else {
      format(capacity$max_individuals, scientific = FALSE)
    }
    cli::cli_abort(c(
      "The reconstruction request exceeds its capacity preflight.",
      "i" = paste0(
        "Requested: {capacity$n_individuals} individuals, ",
        "{capacity$n_markers} markers, pairs = \"{capacity$pairs}\"."
      ),
      "i" = paste0("Effective individual bound: ", bound_text, "."),
      "i" = paste0(
        "Working budget: ", budget_text, "; ",
        "estimated requirement: ", estimate_text, "."
      ),
      "i" = "Reason: {paste(capacity$reason, collapse = '; ')}.",
      "i" = paste0(
        "Reduce the cohort, marker count or pair output, or raise ",
        "`control$working_bytes` or `control$max_individuals`."
      )
    ))
  }
  capacity
}

.fs_config <- function(exact_max = 7L, n = NULL, block_eval_budget = NULL,
                       split_exact_max = 16L,
                       max_individuals = .fs_capacity_max_individuals,
                       working_bytes = .fs_capacity_working_bytes,
                       e = 0.01, delta = 0.001) {
  # Stage 1 needs at most n - 1 merges and examines at most
  # candidates_per_sweep candidates per merge. The 15000 floor preserves the
  # previous small-cohort behaviour; the 20 * n term lets the advertised
  # capacity ceiling finish merging instead of dropping singleton clusters.
  budget <- if (!is.null(block_eval_budget)) {
    as.integer(block_eval_budget)
  } else {
    target <- if (is.null(n)) 15000 else max(15000, 20 * as.double(n))
    as.integer(min(target, .Machine$integer.max))
  }
  list(
    k_max = max(1024L, if (is.null(n)) 1024L else as.integer(n)),
    max_individuals = as.integer(max_individuals),
    working_bytes = as.double(working_bytes),
    screen_fs = 10, screen_hs = 5, screen_fs_per_individual = 12L,
    screen_hs_per_individual = 8L, pool_cap = 40000L, candidates_per_sweep = 20L,
    block_eval_budget = budget, refine_candidates = 8L, coordinate_sweeps = 8L, closure_iteration_cap = 200L,
    coordinate_guard = 500L, closure_batch_size = 200L, reloc_iteration_cap = 20L,
    band_bits = 1, floor_bits = 996, e = e, delta = delta, exact_max = exact_max,
    split_exact_max = split_exact_max,
    cells = data.frame(cell = c(
      "default", "corner_e_min_delta_min", "corner_e_max_delta_min", "corner_e_min_delta_max",
      "corner_e_max_delta_max", "axis_e_max_delta_default", "axis_delta_max_e_default"
    ), e = c(
      e,
      0, 0.01, 0, 0.01, 0.01, e
    ), delta = c(delta, 0, 0, 0.01, 0.01, delta, 0.01))
  )
}

.fs_prepare_genotype <- function(genotype) {
  if (!is.matrix(genotype) || !typeof(genotype) %in% c("integer", "double")) {
    cli::cli_abort("`genotype` must be a numeric base matrix of dosages.")
  }
  rownames(genotype) <- .sibswift_utf8(rownames(genotype))
  colnames(genotype) <- .sibswift_utf8(colnames(genotype))
  .validate_genotype_matrix(genotype)
  if (any(!nzchar(trimws(rownames(genotype), whitespace = "[\\h\\v]"))) ||
      any(!nzchar(trimws(colnames(genotype), whitespace = "[\\h\\v]")))) {
    cli::cli_abort("Sample and marker names must be nonblank.")
  }
  if (any(rowSums(!is.na(genotype)) == 0L) ||
      any(colSums(!is.na(genotype)) == 0L)) {
    cli::cli_abort(
      "All-missing individuals and markers are not supported; no filtering is applied."
    )
  }
  genotype
}

.fs_prepare_control_names <- function(control) {
  if (!is.list(control) || is.object(control)) {
    cli::cli_abort("`control` must be a named list.")
  }
  allowed_control <- c(
    "exact_max", "block_eval_budget", "search", "split_exact_max",
    "max_individuals", "working_bytes", "backend"
  )
  bad_names <- length(control) && (
    is.null(names(control)) || anyNA(names(control)) ||
      any(!nzchar(names(control))) || anyDuplicated(names(control)) ||
      any(!names(control) %in% allowed_control)
  )
  if (bad_names) {
    cli::cli_abort(paste0(
      "`control` accepts only `exact_max`, `block_eval_budget`, `search`, ",
      "`split_exact_max`, `max_individuals`, `working_bytes` and `backend` entries."
    ))
  }
  invisible(control)
}

.fs_prepare_control_values <- function(control) {
  backend <- .fs_backend_request(control)
  exact <- if ("exact_max" %in% names(control)) control$exact_max else 7L
  .fs_capacity_assert_count(
    exact, "`control$exact_max` must be an integer in 0..9.",
    lower = 0, upper = 9
  )
  split_exact <- if ("split_exact_max" %in% names(control)) {
    control$split_exact_max
  } else {
    16L
  }
  if (!is.numeric(split_exact) || length(split_exact) != 1L ||
      !is.finite(split_exact) || split_exact != floor(split_exact)) {
    cli::cli_abort(
      "`control$split_exact_max` must be 0 (disable) or an integer in 4..16."
    )
  }
  if (!(split_exact == 0L || (split_exact >= 4L && split_exact <= 16L))) {
    cli::cli_abort(
      "`control$split_exact_max` must be 0 (disable) or an integer in 4..16."
    )
  }
  search <- if ("search" %in% names(control)) control$search else "unscreened"
  checkmate::assert_choice(
    search, c("unscreened", "screened"), .var.name = "control$search"
  )
  block_budget <- control$block_eval_budget
  if (!is.null(block_budget)) {
    checkmate::assert_count(
      block_budget, positive = TRUE, .var.name = "control$block_eval_budget"
    )
    block_budget <- as.integer(block_budget)
  }
  max_individuals <- if ("max_individuals" %in% names(control)) {
    control$max_individuals
  } else {
    .fs_capacity_max_individuals
  }
  .fs_capacity_assert_count(
    max_individuals,
    paste0(
      "`control$max_individuals` must be a positive whole number not ",
      "exceeding ", .Machine$integer.max, "."
    ),
    upper = .Machine$integer.max
  )
  working_bytes <- if ("working_bytes" %in% names(control)) {
    control$working_bytes
  } else {
    .fs_capacity_working_bytes
  }
  .fs_capacity_assert_bytes(
    working_bytes,
    paste0(
      "`control$working_bytes` must be `Inf` or a positive whole number ",
      "of bytes not exceeding 2^53."
    )
  )
  list(
    backend = backend,
    exact = exact,
    split_exact = split_exact,
    search = search,
    block_budget = block_budget,
    max_individuals = max_individuals,
    working_bytes = working_bytes
  )
}

.fs_abort_bad_population_af <- function() {
  cli::cli_abort(
    "`population_af` must be a finite named numeric vector in [0,1] with exactly the marker names."
  )
}

.fs_prepare_frequencies <- function(population_af, canonical, markers) {
  if (is.null(population_af)) {
    p <- colMeans(canonical, na.rm = TRUE) / 2
    source <- "offspring_estimate"
  } else {
    nm <- names(population_af)
    if (isFALSE(all(c(
      is.numeric(population_af), is.null(dim(population_af)),
      length(population_af) == length(markers)
    )))) {
      .fs_abort_bad_population_af()
    }
    if (isFALSE(all(c(
      isFALSE(anyNA(population_af)),
      isFALSE(any(is.infinite(population_af))),
      all(population_af >= 0 & population_af <= 1)
    )))) {
      .fs_abort_bad_population_af()
    }
    if (isFALSE(all(c(
      isFALSE(is.null(nm)), isFALSE(anyNA(nm)),
      isFALSE(any(nchar(nm) == 0L)), anyDuplicated(nm) == 0L,
      setequal(nm, markers)
    )))) {
      .fs_abort_bad_population_af()
    }
    p <- population_af[match(markers, nm)]
    source <- "supplied"
  }
  names(p) <- markers
  list(p = p, source = source)
}

.fs_prepare <- function(genotype, population_af, control, pairs = "fs", n_cores = 1L, error_rate = 0.01) {
  genotype <- .fs_prepare_genotype(genotype)
  .fs_prepare_control_names(control)
  values <- .fs_prepare_control_values(control)
  checkmate::assert_number(error_rate, lower = 0, upper = 1, finite = TRUE)
  if (error_rate == 1) {
    cli::cli_abort("`error_rate` must be smaller than one.")
  }
  error_rate <- as.double(error_rate)
  id_bytes <- max(8L, max(nchar(rownames(genotype), type = "bytes")))
  capacity <- .fs_capacity_check(
    n = nrow(genotype), m = ncol(genotype), pairs = pairs,
    max_individuals = values$max_individuals,
    working_bytes = values$working_bytes,
    n_cores = n_cores, id_bytes = id_bytes
  )
  original_ids <- rownames(genotype)
  o <- order(original_ids, method = "radix")
  canonical <- genotype[o, , drop = FALSE]
  markers <- colnames(genotype)
  frequency <- .fs_prepare_frequencies(population_af, canonical, markers)
  p <- frequency$p
  af_source <- frequency$source
  codes <- canonical + 1L
  codes[is.na(canonical)] <- 4L
  storage.mode(codes) <- "integer"
  cfg <- .fs_config(
    as.integer(values$exact), n = nrow(canonical),
    block_eval_budget = values$block_budget,
    split_exact_max = as.integer(values$split_exact),
    max_individuals = as.integer(values$max_individuals),
    working_bytes = as.double(values$working_bytes),
    e = error_rate
  )
  cfg$closure_policy <- if (identical(values$search, "screened")) {
    "screened"
  } else {
    "exhaustive"
  }
  cfg$backend <- values$backend
  control_params <- list(
    exact_max = as.integer(values$exact),
    split_exact_max = as.integer(values$split_exact),
    search = values$search,
    backend = values$backend
  )
  if (!is.null(values$block_budget)) {
    control_params$block_eval_budget <- values$block_budget
  }
  if ("max_individuals" %in% names(control)) {
    control_params$max_individuals <- as.integer(values$max_individuals)
  }
  if ("working_bytes" %in% names(control)) {
    control_params$working_bytes <- as.double(values$working_bytes)
  }
  list(
    codes = codes, p = p, ids = original_ids[o], cfg = cfg,
    capacity = capacity,
    params = list(
      population_af = p,
      population_af_source = af_source,
      error_rate = error_rate,
      sample_order = original_ids,
      canonical_sample_order = original_ids[o],
      canonical_to_input = o,
      input_to_canonical = order(o),
      marker_order = markers,
      control = control_params,
      algorithm_version = "FS-005-parent/FS-007-r1"
    )
  )
}
.fs_pair_index <- function(n) {
  if (n < 2L) {
    return(list(i = integer(), j = integer()))
  }
  i <- rep(seq_len(n - 1L), times = (n - 1L):1L)
  list(i = i, j = sequence((n - 1L):1L) + i)
}

.fs_derive_relations <- function(mem, pi, pj) {
  same_fs <- nzchar(mem$fs_group_id[pi]) & nzchar(mem$fs_group_id[pj]) & mem$fs_group_id[pi] == mem$fs_group_id[pj] &
    mem$fs_status[pi] == "FS" & mem$fs_status[pj] == "FS"
  same_hs <- nzchar(mem$hs_group_id[pi]) & nzchar(mem$hs_group_id[pj]) & mem$hs_group_id[pi] == mem$hs_group_id[pj] &
    mem$hs_status[pi] == "HS" & mem$hs_status[pj] == "HS"
  resolved <- mem$fs_status[pi] != "UNRESOLVED" & mem$fs_status[pj] != "UNRESOLVED"
  rel <- rep("UNRESOLVED", length(pi))
  rel[resolved & !same_fs & !same_hs] <- "U"
  rel[resolved & same_hs & !same_fs] <- "HS"
  rel[same_fs] <- "FS"
  rel
}

.fs_core <- function(codes, p, ids, cfg) {
  n <- nrow(codes)
  stirling <- .fs_stirling_table(n, cfg$k_max)
  kern <- .fs_kernels(p, n, cfg$e, cfg$delta, cfg$floor_bits, codes)
  kern$max_individuals <- cfg$max_individuals
  kern$fs_pair_threads <- if (is.null(cfg$fs_pair_threads)) 1L else cfg$fs_pair_threads
  pm <- .fs_pair_lookup(kern)
  single_ll <- .fs_single_ll(kern)
  pool <- .fs_hs_screen(pm, cfg)
  # Search needs the pair matrices only through their difference.
  # Release the originals before stage-1 allocates its caches.
  pm$llU <- NULL
  gc(FALSE)
  pair_diff <- pm$llFS - pm$llHS
  pm$llFS <- NULL
  pm$llHS <- NULL
  gc(FALSE)
  st1 <- .fs_stage1(kern, pool, cfg, stirling, n)
  sub_set <- function(g) pair_diff[g, g, drop = FALSE]
  blocks <- lapply(Filter(function(g) length(g) >= 2L, st1$groups), function(g) {
    .fs_refine(kern, g, sub_set(g), cfg, stirling)
  })
  after_refine <- .fs_config_dl(stirling, cfg, blocks, single_ll, n)$DL
  refinement <- lapply(blocks, function(b) b[c("members", "kb", "search", "path", "steps")])
  refine_memo <- if (identical(cfg$closure_policy, "screened")) {
    .fs_refinement_memo(kern, cfg, stirling, sub_set)
  } else {
    NULL
  }
  if (!is.null(refine_memo)) on.exit(refine_memo$clear(), add = TRUE)
  coord <- .fs_coordinate(blocks, kern, pool, sub_set, cfg, stirling, n, single_ll, refine_memo = refine_memo)
  if (!is.null(refine_memo)) refine_memo$freeze(kern, cfg, stirling, sub_set)
  clo <- .fs_closure_pass(coord$blocks, kern, sub_set, cfg, stirling, n, single_ll, cap = cfg$closure_iteration_cap,
                          save_every = cfg$closure_batch_size, pool = pool, refine_memo = refine_memo)
  rlp <- .fs_reloc_pass(clo$blocks, kern, cfg, stirling, n, single_ll, cap = cfg$reloc_iteration_cap)
  blocks <- rlp$blocks
  cells <- cfg$cells[!duplicated(cfg$cells[c("e", "delta")]), , drop = FALSE]
  grid <- lapply(seq_len(nrow(cells)), function(i) {
    .fs_kernels(p, n, cells$e[i], cells$delta[i], Inf, codes)
  })
  confirmation <- .fs_confirm_blocks(blocks, c(list(kern), grid), stirling, cfg, n, ids)
  mem <- confirmation$membership
  reasons <- rep("NO_SELECTED_BLOCK", n)
  for (i in seq_along(blocks)) {
    b <- blocks[[i]]
    ct <- confirmation$block_status[[i]]
    for (j in seq_along(b$families)) {
      f <- b$families[[j]]
      reasons[f] <- if (confirmation$abstained[i]) {
        ct$reason
      } else if (mem$fs_status[f[1L]] == "FS") {
        "CONFIRMED_FS"
      } else if (identical(confirmation$family_status[[i]][j], FALSE)) {
        ct$family_certificates[[j]]$reason
      } else {
        "SINGLETON_WITHIN_BLOCK"
      }
    }
  }
  coord$blocks <- clo$blocks <- rlp$blocks <- NULL
  list(
    membership = mem, relations = NULL, pair_index = NULL, reasons = reasons, blocks = blocks,
    confirmation = confirmation, diagnostics = list(
      stage_dl_bits = c(
        stage1 = unname(st1$DL), refinement = unname(after_refine),
        coordinate = unname(coord$DL), closure = unname(clo$DL), final = unname(rlp$DL_end)
      ), floor_events = pm$floor_hits,
      confirmation_models = data.frame(model = c("default_floored", paste0("unfloored_", cells$cell)),
                                       e = c(cfg$e, cells$e), delta = c(cfg$delta, cells$delta),
                                       floor_bits = c(cfg$floor_bits, rep(Inf, nrow(cells)))),
      screening = pool[c("n_pairs_screened", "n_candidates_before_cap", "capped", "u_tail")], stage1 = st1,
      refinement = refinement, coordinate = coord, closure = clo, relocation = rlp,
        block_certificates = confirmation$block_status
    )
  )
}

.fs_empty_pair_table <- function() {
  data.frame(
    id1 = character(), id2 = character(), relation_status = character(),
    stringsAsFactors = FALSE
  )
}

.fs_pair_groups <- function(membership, group_column, status_column,
                            status_value) {
  keep <- nzchar(membership[[group_column]]) &
    membership[[status_column]] == status_value
  if (!any(keep)) {
    return(list())
  }
  groups <- split(
    seq_len(nrow(membership))[keep],
    membership[[group_column]][keep]
  )
  groups[nzchar(names(groups))]
}

.fs_group_pair_count <- function(groups) {
  if (!length(groups)) {
    return(0)
  }
  sum(vapply(groups, function(g) {
    size <- length(g)
    size * (size - 1) / 2
  }, numeric(1)))
}

.fs_group_pair_pieces <- function(groups) {
  pieces_i <- list()
  pieces_j <- list()
  for (g in groups) {
    g <- sort(as.integer(g))
    size <- length(g)
    if (size < 2L) {
      next
    }
    for (a in seq_len(size - 1L)) {
      pieces_i[[length(pieces_i) + 1L]] <- rep.int(g[[a]], size - a)
      pieces_j[[length(pieces_j) + 1L]] <- g[(a + 1L):size]
    }
  }
  if (!length(pieces_i)) {
    return(list(i = integer(), j = integer()))
  }
  list(
    i = unlist(pieces_i, use.names = FALSE),
    j = unlist(pieces_j, use.names = FALSE)
  )
}

.fs_pair_output_plan <- function(membership, pairs) {
  fs_groups <- .fs_pair_groups(membership, "fs_group_id", "fs_status", "FS")
  fs_count <- .fs_group_pair_count(fs_groups)
  if (identical(pairs, "fs")) {
    return(list(rows = fs_count, fs_count = fs_count, hs_count = 0))
  }
  hs_groups <- .fs_pair_groups(membership, "hs_group_id", "hs_status", "HS")
  hs_candidate <- .fs_group_pair_count(hs_groups)
  fs_member <- nzchar(membership$fs_group_id) &
    membership$fs_status == "FS"
  fs_within_hs <- 0
  for (g in hs_groups) {
    member <- g[fs_member[g]]
    if (length(member) < 2L) {
      next
    }
    sizes <- table(membership$fs_group_id[member])
    fs_within_hs <- fs_within_hs + sum(sizes * (sizes - 1) / 2)
  }
  hs_only <- hs_candidate - fs_within_hs
  if (!is.finite(hs_only) || hs_only < 0) {
    cli::cli_abort("Internal pair-output accounting is inconsistent.")
  }
  list(rows = fs_count + hs_only, fs_count = fs_count, hs_count = hs_only)
}

.fs_pair_vectors <- function(membership, pairs, plan) {
  fs_groups <- .fs_pair_groups(membership, "fs_group_id", "fs_status", "FS")
  fs_pairs <- .fs_group_pair_pieces(fs_groups)
  if (identical(pairs, "fs")) {
    if (length(fs_pairs$i) != plan$rows) {
      cli::cli_abort("Internal pair-output count mismatch.")
    }
    order <- order(fs_pairs$i, fs_pairs$j)
    return(list(
      i = fs_pairs$i[order], j = fs_pairs$j[order],
      status = rep("FS", length(fs_pairs$i))
    ))
  }
  hs_groups <- .fs_pair_groups(membership, "hs_group_id", "hs_status", "HS")
  hs_pairs <- .fs_group_pair_pieces(hs_groups)
  fs_member <- nzchar(membership$fs_group_id) &
    membership$fs_status == "FS"
  is_fs <- fs_member[hs_pairs$i] & fs_member[hs_pairs$j] &
    membership$fs_group_id[hs_pairs$i] ==
      membership$fs_group_id[hs_pairs$j] &
    nzchar(membership$fs_group_id[hs_pairs$i])
  i <- c(fs_pairs$i, hs_pairs$i[!is_fs])
  j <- c(fs_pairs$j, hs_pairs$j[!is_fs])
  status <- c(
    rep("FS", length(fs_pairs$i)),
    rep("HS", sum(!is_fs))
  )
  order <- order(i, j)
  if (length(i) != plan$rows) {
    cli::cli_abort("Internal pair-output count mismatch.")
  }
  list(i = i[order], j = j[order], status = status[order])
}

.fs_pair_table_from_vectors <- function(ids, i, j, status) {
  data.frame(
    id1 = ids[i], id2 = ids[j], relation_status = status,
    stringsAsFactors = FALSE
  )
}

.fs_all_pair_table <- function(ids, pair_index, relations,
                               chunk_size = 65536L) {
  n_rows <- length(relations)
  if (n_rows == 0L) {
    return(.fs_empty_pair_table())
  }
  status <- relations
  status[status == "U"] <- "NOT_ASSERTED"
  starts <- seq.int(1L, n_rows, by = chunk_size)
  chunks <- vector("list", length(starts))
  for (k in seq_along(starts)) {
    idx <- starts[[k]]:min(starts[[k]] + chunk_size - 1L, n_rows)
    chunks[[k]] <- .fs_pair_table_from_vectors(
      ids, pair_index$i[idx], pair_index$j[idx], status[idx]
    )
  }
  out <- do.call(rbind, chunks)
  rownames(out) <- NULL
  out
}

.fs_hs_public_groups <- function(mem) {
  eligible <- which(
    mem$hs_status == "HS" & nzchar(mem$hs_group_id) & mem$fs_status != "UNRESOLVED"
  )
  labels <- unique(mem$hs_group_id[eligible])
  members <- split(eligible, factor(mem$hs_group_id[eligible], levels = labels))
  keep <- vapply(members, function(g) {
    if (length(g) < 2L) {
      return(FALSE)
    }
    fs_marked <- mem$fs_status[g] == "FS" & nzchar(mem$fs_group_id[g])
    !(all(fs_marked) && length(unique(mem$fs_group_id[g])) == 1L)
  }, logical(1))
  participants <- if (any(keep)) unlist(members[keep], use.names = FALSE) else integer()
  if (any(keep)) {
    groups <- structure(
      list(hs_group_id = names(members)[keep], n_members = unname(lengths(members)[keep])),
      names = c("hs_group_id", "n_members"), row.names = seq_len(sum(keep)),
      class = "data.frame"
    )
  } else {
    groups <- data.frame(hs_group_id = character(), n_members = integer(), stringsAsFactors = FALSE)
  }
  list(participants = participants, groups = groups)
}

.fs_family_partition_table <- function(core, input_to_canonical) {
  # One family unit per resolved sub-family of non-abstained blocks plus each
  # singleton outside non-abstained blocks. UNRESOLVED rows get no unit ID.
  n <- nrow(core$membership)
  evidence_status <- rep("unresolved", n)
  unit_rows <- vector("list", n)
  unit_status <- character(n)
  unit_block <- rep(NA_character_, n)
  in_any_block <- rep(FALSE, n)
  for (b in core$blocks) {
    in_any_block[b$members] <- TRUE
  }
  u_k <- 0L
  add_unit <- function(idx, st, blk) {
    u_k <<- u_k + 1L
    unit_rows[[u_k]] <<- idx
    unit_status[u_k] <<- st
    unit_block[u_k] <<- blk
  }
  if (length(core$blocks)) {
    non_abst <- which(!core$confirmation$abstained)
    if (length(non_abst)) {
      mins <- vapply(non_abst, function(i) min(core$blocks[[i]]$members), integer(1L))
      block_order <- non_abst[order(mins, method = "radix")]
      for (pos in seq_along(block_order)) {
        bi <- block_order[pos]
        b <- core$blocks[[bi]]
        blk_id <- sprintf("BLK-%06d", pos)
        f_order <- order(vapply(b$families, min, integer(1L)), method = "radix")
        for (fi in f_order) {
          idx <- b$families[[fi]]
          fam_ok <- isTRUE(core$confirmation$family_status[[bi]][fi])
          if (length(idx) >= 2L && fam_ok) {
            add_unit(idx, "model_accepted_FS", blk_id)
          } else if (length(idx) == 1L) {
            add_unit(idx, "singleton_in_block", blk_id)
          }
        }
      }
    }
  }
  for (i in which(!in_any_block)) {
    add_unit(i, "singleton_unplaced", NA_character_)
  }
  inferred_family_id <- rep(NA_character_, n)
  family_sample_size <- rep(NA_integer_, n)
  internal_block_id <- rep(NA_character_, n)
  if (u_k > 0L) {
    for (u in seq_len(u_k)) {
      idx <- unit_rows[[u]]
      inferred_family_id[idx] <- sprintf("FAM-%06d", u)
      family_sample_size[idx] <- as.integer(length(idx))
      evidence_status[idx] <- unit_status[u]
      internal_block_id[idx] <- unit_block[u]
    }
  }
  out <- data.frame(
    individual_id = as.character(core$membership$individual_id),
    inferred_family_id = inferred_family_id,
    family_sample_size = family_sample_size,
    evidence_status = evidence_status,
    internal_block_id = internal_block_id,
    stringsAsFactors = FALSE
  )
  out <- out[input_to_canonical, , drop = FALSE]
  rownames(out) <- NULL
  out
}

.fs_public_result <- function(prepared, core, pairs) {
  mem <- core$membership
  public <- data.frame(individual_id = mem$individual_id, fs_group_id = mem$fs_group_id,
    fs_status = ifelse(mem$fs_status %in%
    c("HS", "U"), "NOT_ASSERTED", mem$fs_status), reason = core$reasons, stringsAsFactors = FALSE)
  relations <- core$relations
  pair_index <- core$pair_index
  if (is.null(relations) && identical(pairs, "all")) {
    pair_index <- .fs_pair_index(nrow(mem))
    relations <- .fs_derive_relations(mem, pair_index$i, pair_index$j)
  }
  hs_groups <- data.frame(hs_group_id = character(), n_members = integer(), stringsAsFactors = FALSE)
  if (is.null(relations)) {
    hs <- .fs_hs_public_groups(mem)
    participants <- hs$participants
    hs_groups <- hs$groups
  } else {
    hs_pair <- relations == "HS"
    participants <- unique(c(pair_index$i[hs_pair], pair_index$j[hs_pair]))
  }
  hs_group_id <- rep("", nrow(mem))
  hs_status <- ifelse(mem$hs_status == "UNRESOLVED", "UNRESOLVED", "NOT_ASSERTED")
  if (length(participants)) {
    hs_group_id[participants] <- mem$hs_group_id[participants]
    hs_status[participants] <- "HS"
    if (!is.null(relations)) {
      for (label in unique(hs_group_id[participants])) {
        hs_groups[nrow(hs_groups) + 1L, ] <- list(label, sum(hs_group_id == label))
      }
    }
  }
  public$hs_group_id <- hs_group_id
  public$hs_status <- hs_status
  public <- public[prepared$params$input_to_canonical, , drop = FALSE]
  rownames(public) <- NULL
  family_partition <- .fs_family_partition_table(
    core, prepared$params$input_to_canonical
  )
  # Pair construction must use the same relation-derived public states as
  # membership and pairs = "all".  Reorder the public rows back to the
  # canonical order used by prepared$ids and the pair index.
  pair_membership <- public[match(prepared$ids, public$individual_id), , drop = FALSE]
  rownames(pair_membership) <- NULL
  fs_groups <- data.frame(
    fs_group_id = character(), n_members = integer(), block_margin_bits = numeric(),
    family_margin_bits = numeric(), stringsAsFactors = FALSE
  )
  for (i in seq_along(core$blocks)) {
    b <- core$blocks[[i]]
    ct <- core$confirmation$block_status[[i]]
    for (j in seq_along(b$families)) {
      f <- b$families[[j]]
      label <- mem$fs_group_id[f[1L]]
      if (!nzchar(label)) {
        next
      }
      fs_groups[nrow(fs_groups) + 1L, ] <- list(label, length(f), ct$margin, ct$all_fam_margins[j])
    }
  }
  capacity <- prepared$capacity
  pair_table <- NULL
  if (pairs %in% c("fs", "fs_hs")) {
    plan <- .fs_pair_output_plan(pair_membership, pairs)
    realized <- .fs_capacity_realized(capacity, plan$rows)
    if (!realized$allowed) {
      budget_text <- .fs_format_bytes(capacity$working_bytes)
      output_text <- .fs_format_bytes(realized$output_bytes)
      estimate_text <- .fs_format_bytes(realized$estimated_bytes)
      cli::cli_abort(c(
        "The model-accepted pair output exceeds the working budget.",
        "i" = paste0(
          "Requested: {capacity$n_individuals} individuals, ",
          "{capacity$n_markers} markers, pairs = \"{pairs}\"."
        ),
        "i" = paste0(
          "Accepted output rows: ", plan$rows, "; output bytes: ",
          output_text, " (", realized$output_bytes, " bytes); ",
          "total estimated: ", estimate_text, " (",
          realized$estimated_bytes, " bytes)."
        ),
        "i" = paste0(
          "Working budget: ", budget_text, " (",
          capacity$working_bytes, " bytes)."
        ),
        "i" = paste0(
          "This post-inference check runs before the public pair table ",
          "is allocated."
        )
      ))
    }
    capacity$realized <- realized
    vectors <- .fs_pair_vectors(pair_membership, pairs, plan)
    pair_table <- .fs_pair_table_from_vectors(
      prepared$ids, vectors$i, vectors$j, vectors$status
    )
  } else if (identical(pairs, "all")) {
    capacity$realized <- .fs_capacity_realized(
      capacity, capacity$pair_count, phase = "upfront"
    )
    pair_table <- .fs_all_pair_table(
      prepared$ids, pair_index, relations
    )
  } else {
    capacity$realized <- .fs_capacity_realized(
      capacity, 0, phase = "none"
    )
  }
  params <- prepared$params
  params$pairs <- pairs
  params$hs_support_scope <- "one_to_one_no_true_HS_or_one_sided_parental_reuse"
  params$model <- prepared$cfg
  params$prices <- list(label_bits = log2(prepared$cfg$k_max),
                        structure = "log2 S(n,K_HS) + sum_b[log2 S(n_b,K_b) + n_b log2 K_b]",
                        confirmation_band_bits = prepared$cfg$band_bits)
  params$reduction_backend <- if (is.null(.fs_fused_state$pointer)) "R" else "cpp_fs_reduction"
  params$backend_requested <- if (is.null(.fs_fused_state$status$requested)) {
    "cpp"
  } else {
    .fs_fused_state$status$requested
  }
  params$native_status <- .fs_native_public_status(.fs_fused_state$status)
  params$fs_pair_threads <- if (is.null(prepared$cfg$fs_pair_threads)) {
    1L
  } else {
    prepared$cfg$fs_pair_threads
  }
  params$capacity <- capacity
  params$k_max <- prepared$cfg$k_max
  params$label_bits <- log2(prepared$cfg$k_max)
  structure(list(
    schema_version = .sibswift_schema_version,
    package_version = .pkg_version(),
    membership = public, fs_groups = fs_groups, hs_groups = hs_groups,
    family_partition = family_partition, pairs = pair_table,
    diagnostics = core$diagnostics, params = params
  ), class = "sibswift_fs_reconstruction")
}

.fs_validate_n_cores <- function(n_cores) {
  if (!is.numeric(n_cores) || length(n_cores) != 1L || !is.finite(n_cores) ||
      n_cores < 1 || n_cores != floor(n_cores) ||
      n_cores > .Machine$integer.max) {
    cli::cli_abort("`n_cores` must be a positive whole number.")
  }
  invisible(n_cores)
}

.fs_reconstruct_core <- function(prepared, genotype) {
  if (nrow(genotype) == 1L) {
    return(list(
      membership = data.frame(
        individual_id = prepared$ids, fs_group_id = "",
        hs_group_id = "", fs_status = "U", hs_status = "U"
      ),
      relations = character(), pair_index = .fs_pair_index(1L), reasons = "SINGLE_INDIVIDUAL",
      blocks = list(), diagnostics = list(reason = "SINGLE_INDIVIDUAL", block_certificates = list())
    ))
  }
  .fs_core(prepared$codes, prepared$p, prepared$ids, prepared$cfg)
}

.fs_finalize_reconstruction <- function(result, genotype, population_af, n_cores, verbose) {
  if (nrow(genotype) >= 2L && nrow(result$fs_groups) == 0L && is.null(population_af)) {
    cli::cli_warn(c(
      "No full-sib group met the model acceptance criterion.",
      "i" = paste0(
        "This is not evidence that every individual is unrelated. ",
        "Allele frequencies were estimated from the same offspring; ",
        "for a single family or a small cohort, supply `population_af`."
      )
    ))
  }
  result$params$n_cores_requested <- as.integer(n_cores)
  result$params$n_cores <- .parallel_workers_used()
  validate_result_object(result)
  if (verbose) {
    cli::cli_inform(paste0(
      "Model-accepted ", nrow(result$fs_groups),
      " full-sib groups and ", nrow(result$hs_groups),
      " block-inferred shared-parent groups."
    ))
  }
  result
}

.fs_reconstruct_scope <- function(genotype, population_af, pairs, control, verbose, n_cores, error_rate) {
  prepared <- .fs_prepare(
    genotype, population_af, control, pairs = pairs, n_cores = n_cores, error_rate = error_rate
  )
  prepared$cfg$closure_workers <- as.integer(n_cores)
  prepared$cfg$fs_pair_threads <- .fs_pair_thread_count(n_cores) # nolint: object_usage_linter.
  if (verbose) {
    cli::cli_inform("Reconstructing sibship groups for {nrow(genotype)} individuals.")
  }
  core <- .fs_reconstruct_core(prepared, genotype)
  result <- .fs_public_result(prepared, core, pairs)
  .fs_finalize_reconstruction(result, genotype, population_af, n_cores, verbose)
}

#' Reconstruct full-sib families and shared-parent groups
#'
#' Infer anonymous full-sib families and block-inferred, direction-independent
#' shared-parent groups from same-generation offspring genotypes without
#' registered parents or reference families. The R reference likelihood and
#' minimum description length
#' search are unchanged. The default `"cpp"` backend requires the native
#' reduction, whole-cohort pair lookup and exact split kernels; a missing
#' symbol or unsafe build stops the call with toolchain guidance. The explicit
#' `"R"` backend selects the pure-R reference path.
#'
#' @param genotype Named numeric base matrix of dosages `0`, `1`, `2`, or `NA`,
#'   with individuals in rows and markers in columns. Names must be unique and
#'   nonblank. All-missing rows/columns, NaN and cohorts above a user-supplied
#'   `control$max_individuals` error; without that optional cap, only the R
#'   matrix and native integer layout limits apply. Cohorts above 1024 are
#'   accepted when the capacity preflight fits the requested output and any
#'   explicit byte budget. The method supports diploid biallelic markers;
#'   validation does not infer ploidy, clones or mating design.
#' @param population_af NULL, or a finite named numeric vector of
#'   dosage-allele frequencies (the allele counted by dosage `2`) in `[0,1]`,
#'   with exactly one value per marker and the marker names. Values are aligned
#'   by name, not by position. This is not the `reference_allele` and not the
#'   folded minor-allele frequency. NULL estimates mean dosage divided by two
#'   from offspring. External frequencies are recommended for small related
#'   cohorts and single families because offspring estimates are confounded with
#'   the structure being tested. A result with no model-accepted FS group and
#'   NULL frequencies carries a warning. After QC, subset the vector by the
#'   retained marker names.
#' @param pairs One of `"fs"` (FS pair rows implied by membership in a
#'   model-accepted full-sib group), `"fs_hs"` (those FS membership rows plus
#'   block-inferred HS pair rows), `"all"` (all canonical unordered pairs), or
#'   `"none"` (NULL). An FS row is a group-membership row, not an independent
#'   pair-level test; FS takes precedence over HS within an accepted FS group.
#'   This filters only the returned pair table. It never changes inference,
#'   membership, family tables, diagnostics or internal pair scoring.
#' @param control Named list accepting `exact_max` (integer in 0..9, default 7),
#'   `split_exact_max` (0 to disable, or an integer in 4..16, default 16),
#'   `block_eval_budget` (positive integer), `max_individuals` (optional
#'   positive whole-number user cap; default none), `working_bytes` (optional
#'   `Inf` or positive whole number of bytes; default `Inf`, no fixed budget),
#'   `search` (`"unscreened"` or `"screened"`), and
#'   `backend` (`"cpp"` or `"R"`, default `"cpp"`).
#'   `backend = "cpp"` requires the native reduction, pair and split kernels.
#'   When any symbol is unavailable or the compile-time floating-point safety
#'   check fails, the call stops and names every unavailable component; it does
#'   not substitute the pure-R reference.
#'   `backend = "R"` selects the pure-R reference for small inputs, portability
#'   and numerical comparison. After a native computation error no late
#'   duplicate R computation is attempted, including for a working-memory
#'   refusal or hit-count overflow. The component admission is the same for
#'   every `pairs` mode; even `pairs = "none"` requires the reduction, pair and
#'   split kernels under `"cpp"`, because the internal pair-scoring contract is
#'   unchanged. The assumed error rate is used for reconstruction and the
#'   fitted settings of the confirmation grid. Repeated grid settings are
#'   evaluated once. Admission cannot see the real input size, so the compiled pair
#'   and split kernels also enforce an input contract: at most 100000 markers,
#'   the default dropout rate and floor, and (pair) an individual count within
#'   the native layout. The assumed `error_rate` may take any documented value
#'   because the native kernels receive precomputed emission tables. A
#'   whole-cohort input outside the remaining contract is not aborted: that
#'   component runs the pure-R reference, which can take orders of magnitude
#'   longer on large cohorts. The call warns once per component and records
#'   the reason in `params$native_status$components`; this is not a
#'   missing-symbol or unsafe-build fallback. Use `backend = "R"` to select the
#'   pure-R path explicitly.
#'   `max_individuals` is an optional user ceiling, not evidence that the
#'   ceiling has been validated; when omitted, only the R matrix and native
#'   integer layout limits apply. `working_bytes` optionally bounds the
#'   estimated new working set: genotype copies, internal pair matrices, pair
#'   indices and relations, Stirling storage, diagnostics and worker slices.
#'   Its default `Inf` removes the fixed development-machine budget but does
#'   not reduce the estimate or the quadratic memory requirement; supply a
#'   finite value for an early refusal. `"all"` includes its known full pair
#'   output in the pre-core check; `"none"` has no public pair output; `"fs"`
#'   and `"fs_hs"` defer the unknown emitted rows and check the exact output
#'   bytes after membership is known but before the public table is allocated.
#'   A pre-core request that exceeds a supplied bound or an R layout limit
#'   stops before those allocations; a deferred `"fs"`/`"fs_hs"` request can
#'   therefore reject after inference, with the realized row count and
#'   estimate reported.
#'   `exact_max` bounds full family-partition enumeration; it is
#'   not a unified bound on every exponential search. `split_exact_max` bounds
#'   the separate exhaustive binary split of a 4- to 16-member family during
#'   refinement and confirmation; the default 16 preserves the previous
#'   behaviour, and 0 disables that exhaustive split (the separate heuristic
#'   hclust alternative remains). The default `"unscreened"` retains the
#'   ordinary closure candidate set; it does not enumerate all pedigrees or
#'   guarantee global optimality. `"screened"` selects the accepted screened
#'   optimization, which uses the same scores and confirmation but may evaluate
#'   different candidates. It admits a block pair with a retained cross-block
#'   edge, or when one cheap joint proposal decreases the description length:
#'   the union as one family, all current families kept intact, or one existing
#'   family from each side merged while the others stay intact. When the global
#'   40,000-edge pool cap applies, it also retains up to 12 FS-favored and 8
#'   HS-favored eligible edges per individual in addition to the global
#'   high-scoring edges. The retained subset, including the per-individual
#'   additions, is returned in the established deterministic `ord2` order; the
#'   retained set and cap accounting are unchanged. These are coverage starting
#'   values, not a claim that every true pair is retained; retained and added
#'   counts and individuals without a retained edge are reported in
#'   `diagnostics$closure$pool_state`.
#' @param verbose Scalar logical controlling workflow messages.
#' @param n_cores Compute request for native whole-cohort pair scoring and
#'   closure candidate workers: any positive whole number, with default 2. Pair
#'   scoring uses up to this many OpenMP threads when supported; non-OpenMP
#'   builds, the pure-R backend and worker processes use one thread. The actual
#'   closure worker count is bounded by available candidates and the selected
#'   parallel backend; with no closure tasks the recorded actual count is 1.
#'   Other stages remain serial. `options(sibswift.parallel_backend = "auto")`
#'   (the default) uses fork on Unix except macOS and PSOCK on macOS and
#'   Windows. Fork is unavailable on macOS because
#'   Accelerate can crash in a forked child; explicitly requesting it there
#'   errors before core work. Nested worker requests also error. Each call
#'   records its own actual maximum.
#' @param error_rate Assumed genotyping-error probability, a scalar in
#'   `[0, 1)` with default `0.01`. The same rate applies to every marker.
#' @return A `sibswift_fs_reconstruction` object containing:
#'   \item{schema_version}{Integer output-structure version (`1L`).}
#'   \item{package_version}{Package version that produced the result.}
#'   \item{membership}{Input-order individual_id, fs_group_id, fs_status, reason,
#'     hs_group_id and hs_status. FS and HS statuses are FS/HS, NOT_ASSERTED or
#'     UNRESOLVED. FS status is membership in a model-accepted full-sib group
#'     under the fitted model and description-length criterion; it is not
#'     pedigree confirmation. HS status is block-inferred shared-parent
#'     membership, not an independently tested pair-level result. FS group IDs
#'     are assigned to model-accepted groups; HS group IDs and HS status are
#'     assigned to participants in accepted multi-family HS blocks. A singleton
#'     brood can have HS status without being an FS family. The historical
#'     `reason` token `CONFIRMED_FS` denotes membership in a model-accepted
#'     group; it does not mean pedigree confirmation. Empty `fs_group_id` and
#'     `hs_group_id` mean non-membership, not a group.}
#'   \item{fs_groups}{Model-accepted FS groups: fs_group_id, n_members,
#'     block_margin_bits and family_margin_bits. Margins are in log2 bits and
#'     skipped comparisons have NA margins.}
#'   \item{hs_groups}{Block-inferred shared-parent groups assembled from
#'     non-abstained HS blocks: hs_group_id and n_members. Group membership does
#'     not imply a pair-level test for every within-group pair. A lone
#'     model-accepted FS family does not create an HS group. Unresolved
#'     comparisons are never promoted to HS.}
#'   \item{family_partition}{Inferred family assignment units from the model
#'     partition: individual_id, inferred_family_id, family_sample_size,
#'     evidence_status and internal_block_id, in membership row order. Each
#'     resolved partition unit (including singleton families) receives a
#'     run-local `FAM-000001` identifier shared by its sampled members; internal
#'     block IDs cover non-abstained blocks including lone-FS blocks whose
#'     public hs_group_id may be empty. `evidence_status` is one of
#'     `model_accepted_FS`, `singleton_in_block`, `singleton_unplaced` or
#'     `unresolved`; it records evidence level rather than redefining family.
#'     `unresolved` rows have NA family ID, sample size and internal block ID.
#'     IDs are local to one run and are not pedigree confirmation or observed
#'     parent identities.}
#'   \item{pairs}{Canonical-ID-order id1, id2 and relation_status, or NULL.
#'     Status is FS, HS, NOT_ASSERTED or UNRESOLVED. An FS row means both
#'     individuals belong to the same model-accepted full-sib group; it is a
#'     group-membership row, not an independent pair-level test. An HS row means
#'     the two individuals are assigned to the same accepted HS block (for
#'     example, different predicted FS groups), not that the pair passed an
#'     independent pair-level test. FS takes precedence over HS within an
#'     accepted FS group. NOT_ASSERTED does not mean unrelated, and UNRESOLVED
#'     does not mean excluded.}
#'   \item{diagnostics}{Signed certificates, margins, model validity, description
#'     lengths, screening, search/closure/relocation counts and stop reasons.}
#'   \item{params}{Frequencies/source, the assumed `error_rate`, sample and marker mappings, resolved
#'     controls (`exact_max`, `split_exact_max`, `search`, `backend`), model,
#'     backend, `algorithm_version`, `hs_support_scope`, `n_cores_requested`,
#'     `n_cores` and `fs_pair_threads`. The first two core fields are the closure
#'     request and this call's actual maximum, respectively; they can differ under
#'     serial fallback or when no closure work is needed. `fs_pair_threads` is the
#'     resolved native pair-scoring thread count. `reduction_backend`
#'     reports the kernel that actually ran (`"cpp_fs_reduction"` or `"R"`);
#'     `backend_requested` is the resolved control value. `native_status` records
#'     the requested and dispatch backends, the status reason, the certified
#'     reproduction-profile result (diagnostic only), the legacy `warning`
#'     field (NULL under the required-native contract), the compile-time
#'     floating-point safety flag, each component's eligibility,
#'     reason, dispatch (`"R"` when the component fell back to R without a
#'     native call), the actual call counts and the first input-contract
#'     `fallback` reason (`NA` when none occurred). It does not expose
#'     runtime numerical-probe verdicts. `capacity` records the
#'     requested individuals/markers/output mode, effective individual bound
#'     (the R integer maximum when no user cap is supplied), optional byte
#'     budget (`Inf` when absent), initial estimate and components, and
#'     whether output is known up front, absent or deferred. Its `realized`
#'     entry records the
#'     exact emitted rows, output bytes, estimate and phase for the public
#'     pair table; for `"fs"` and `"fs_hs"` that check occurs after inference
#'     and before table allocation. `k_max` and
#'     `label_bits = log2(k_max)` are the resolved description-length label
#'     bounds; `k_max = max(1024, n)`, so all cohorts up to 1024 keep
#'     `k_max = 1024` and `label_bits = 10`.}
#'   `print()` returns the reconstruction object invisibly. `summary()` returns
#'   a `sibswift_reconstruction_summary` object with top-level schema/package
#'   versions, individual and group counts, status counts, group sizes, stage
#'   description lengths, the frequency source and requested/actual worker
#'   counts. `validate_result_object()` checks the structure, and
#'   `write_result_tables()` exports its public tables.
#' @details
#' Assumes HWE founders, Mendelian transmission, independent markers conditional
#' on parents, the supplied `error_rate` (default 0.01), dropout 0.001 and a
#' Stirling/label description length with label bound `k_max = max(1024, n)`.
#' Missing observations are marginalized without imputation. The inherited
#' finite floor (996 bits) is retained. The confirmation grid contains the
#' supplied error rate, zero error and 0.01 where distinct, crossed with the
#' supplied dropout rate, zero dropout and 0.01 where distinct. Repeated models
#' are evaluated once, so its size and upper error bound follow the supplied rate.
#' Model acceptance requires the
#' selected explanation to beat distinct alternatives by at least one bit in
#' the default model and remain strictly positive across comparable grid
#' models. All-impossible models are uninformative. Margins are in log2 bits
#' and are not posterior probabilities, confidence levels or error rates.
#'
#' Native use is selected by symbol availability, a compile-time safe
#' floating-point build, and the documented input contract. Runtime numerical
#' probes, `dgemm` comparisons, dynamic-library digests, BLAS provider names and
#' runtime floating-point state are not admission gates; their R/C++ numerical
#' comparisons belong to the package tests. The exact R 4.5.3/svn 89597 +
#' GCC 13.3 + glibc 2.39 profile is the certified reproduction profile for
#' formal benchmarks and is diagnostic only. An explicit
#' `OPENBLAS_CORETYPE=Cooperlake` record means the kernel was selected by the
#' runtime environment; it is not evidence of natural CPU detection.
#'
#' HS output is undirected and does not identify a sire, dam or parent direction.
#' It is block-inferred: the model accepts an HS block, not each pair. When a
#' block is not abstained and contains more than one inferred family
#' (a predicted FS group or a singleton brood), every member receives the same
#' `hs_group_id` and `hs_status = "HS"`, and every pair from different inferred
#' families of that block is reported as HS. A lone model-accepted FS family
#' creates no HS group and emits no HS rows. Because FS and HS labels come from
#' different evidence levels, a pair in one inferred family that is not accepted
#' as FS can also be reported as HS through block membership; such a row is not
#' evidence of a shared parent. More generally, a pair row can rest only on
#' block or connected-component membership; it can be transitive or otherwise
#' unsupported at pair level. Pairs within one model-accepted FS group are never
#' reported as HS.
#'
#' Supported evidence covers one-to-one mating with no true HS and nested
#' pedigrees with one repeatedly used parent side. Many-to-many mating is outside
#' current HS support. These are scope statements, not recall guarantees. A true
#' FS family can be fragmented into different predicted FS groups and then
#' reported as HS; singleton individuals or individuals with an UNKNOWN true
#' family can be overmerged into a shared-parent group when block evidence is
#' weak or the population structure is not represented; and one-sided parent
#' reuse can be missed. Complete HS recovery is not guaranteed. There is no calibrated HS
#' false-positive rate, and a one-bit block margin is a decision band, not a
#' posterior probability or an error rate. Review HS output with pedigree
#' records, marker-sharing summaries and population-structure diagnostics before
#' treating it as a shared-parent result. `NOT_ASSERTED` and `UNRESOLVED` are not
#' evidence of unrelatedness. The function does not detect or validate mating
#' design; `params$hs_support_scope` records this fixed scope, not an input
#' validation. Group labels are anonymous within one analysis and are not
#' registered family or parent IDs. A single individual returns NOT_ASSERTED
#' with reason SINGLE_INDIVIDUAL and typed empty tables. Complete recovery is not
#' claimed.
#'
#' Internal pair matrices and the internal pair index have quadratic cost even
#' with `pairs = "none"`; the requested `pairs` mode changes only the emitted
#' pair table. `"all"` checks its known full output before core inference;
#' `"none"` emits no public rows; `"fs"` and `"fs_hs"` check the exact emitted
#' rows after inference and before allocating the public table. A check stops
#' when a user-supplied `control$max_individuals` or finite
#' `control$working_bytes` is exceeded, so a deferred output request can reject
#' after inference. When both are omitted, the estimate still enforces R vector
#' length and arithmetic overflow limits, but no fixed development-machine
#' budget is applied; the quadratic memory requirement is unchanged.
#' Bounded search does not guarantee a global minimum. Current evidence is limited
#' to small fixed-seed pedigrees, clean and stressed settings, and singleton
#' broods. Other allele-frequency regimes and larger cohorts are not validated.
#'
#' Obsolete calls fail explicitly: use `reconstruct_sibships()` instead of
#' `sibswift_reconstruct_fs()`, `pairs = "fs_hs"` instead of `"confirmed"`,
#' `control$search` instead of `control$closure_policy`, and `n_cores` instead of
#' `control$closure_workers`. No mating-system declaration is accepted.
#' @family reconstruction
#' @examples
#' geno <- matrix(c(0L, 0L, 2L, 2L), 2L,
#'   dimnames = list(c("offspring1", "offspring2"), c("SNP1", "SNP2"))
#' )
#' af <- c(SNP1 = 0.5, SNP2 = 0.5)
#' fs <- reconstruct_sibships(geno, af, pairs = "fs", verbose = FALSE)
#' fs_hs <- reconstruct_sibships(geno, af, pairs = "fs_hs", verbose = FALSE)
#' membership_only <- reconstruct_sibships(geno, af, pairs = "none", verbose = FALSE)
#' fs$membership
#' fs_hs$pairs
#' @export
reconstruct_sibships <- function(
  genotype, population_af = NULL, pairs = "fs", control = list(), verbose = TRUE,
  n_cores = 2L, error_rate = 0.01
) {
  .fs_validate_n_cores(n_cores)
  checkmate::assert_choice(pairs, c("fs", "fs_hs", "all", "none"))
  checkmate::assert_flag(verbose)
  .parallel_guard(n_cores, "reconstruct_sibships()")
  saved_workers <- .parallel_scope_begin(n_cores)
  on.exit(.parallel_scope_end(saved_workers), add = TRUE)
  backend <- .fs_backend_request(control)
  .fs_fused_scope(
    .fs_reconstruct_scope(
      genotype, population_af, pairs, control, verbose, n_cores, error_rate
    ),
    backend = backend
  )
}

.fs_schema2_result <- function(x) {
  is.null(x$schema_version) &&
    !is.null(x$fs_groups) &&
    !is.null(x$hs_groups)
}

#' @rdname reconstruct_sibships
#' @param x,object A `sibswift_fs_reconstruction` object.
#' @param ... Additional arguments, currently unused.
#' @export
print.sibswift_fs_reconstruction <- function(x, ...) {
  if (!is.null(x$schema_version) || .fs_schema2_result(x)) {
    cat(sprintf(
      paste0(
        "sibswift sibship reconstruction: %d individuals, ",
        "%d model-accepted FS groups, %d block-inferred shared-parent groups\n"
      ),
      nrow(x$membership), nrow(x$fs_groups), nrow(x$hs_groups)
    ))
    print(table(factor(x$membership$fs_status, levels = c("FS", "NOT_ASSERTED", "UNRESOLVED"))))
    print(table(factor(x$membership$hs_status, levels = c("HS", "NOT_ASSERTED", "UNRESOLVED"))))
  } else {
    one_to_many <- identical(x$params$mating_system, "one_to_many")
    if (one_to_many) {
      cat(sprintf(
        paste0(
          "sibswift one-to-many reconstruction: %d individuals, ",
          "%d model-accepted FS groups, %d block-inferred shared-parent groups\n"
        ),
        nrow(x$membership), nrow(x$groups), nrow(x$hs_groups)
      ))
    } else {
      cat(sprintf(
        "sibswift full-sib reconstruction: %d individuals, %d model-accepted FS groups\n",
        nrow(x$membership), nrow(x$groups)
      ))
    }
    print(table(factor(x$membership$fs_status, levels = c("FS", "NOT_ASSERTED", "UNRESOLVED"))))
    if (one_to_many) {
      print(table(factor(x$membership$hs_status, levels = c("HS", "NOT_ASSERTED", "UNRESOLVED"))))
    }
  }
  invisible(x)
}

#' @rdname reconstruct_sibships
#' @export
summary.sibswift_fs_reconstruction <- function(object, ...) {
  if (!is.null(object$schema_version) || .fs_schema2_result(object)) {
    schema_version <- object$schema_version
    if (is.null(schema_version)) {
      schema_version <- object$params$schema_version
    }
    if (is.null(schema_version)) {
      schema_version <- 2L
    }
    return(structure(list(
      schema_version = schema_version,
      package_version = object$package_version,
      n_individuals = nrow(object$membership), n_fs_groups = nrow(object$fs_groups),
      n_hs_groups = nrow(object$hs_groups),
      fs_status_counts = table(factor(object$membership$fs_status, levels = c("FS", "NOT_ASSERTED", "UNRESOLVED"))),
      hs_status_counts = table(factor(object$membership$hs_status, levels = c("HS", "NOT_ASSERTED", "UNRESOLVED"))),
      fs_group_sizes = object$fs_groups$n_members, hs_group_sizes = object$hs_groups$n_members,
      stage_dl_bits = object$diagnostics$stage_dl_bits,
      frequency_source = object$params$population_af_source,
      n_cores_requested = object$params$n_cores_requested, n_cores = object$params$n_cores
    ), class = "sibswift_reconstruction_summary"))
  }
  result <- list(
    n_individuals = nrow(object$membership), n_groups = nrow(object$groups),
    status_counts = table(factor(object$membership$fs_status, levels = c("FS", "NOT_ASSERTED", "UNRESOLVED"))),
    group_sizes = object$groups$n_members, stage_dl_bits = object$diagnostics$stage_dl_bits,
    frequency_source = object$params$population_af_source
  )
  if (identical(object$params$mating_system, "one_to_many")) {
    result$n_hs_groups <- nrow(object$hs_groups)
    result$hs_status_counts <- table(factor(
      object$membership$hs_status, levels = c("HS", "NOT_ASSERTED", "UNRESOLVED")
    ))
    result$hs_group_sizes <- object$hs_groups$n_members
  }
  # Keep the legacy field names and values, but make the summary object use
  # the same print method as current and schema-2 summaries. The print method
  # reads `n_groups` when `n_fs_groups` is absent.
  structure(result, class = "sibswift_reconstruction_summary")
}

#' @rdname reconstruct_sibships
#' @export
print.sibswift_reconstruction_summary <- function(x, ...) { # nolint: object_length_linter.
  # Genuine legacy summaries carry `n_groups`; schema-2 and current summaries
  # carry `n_fs_groups`. Read the field that exists so the legacy print does
  # not silently drop the group count.
  n_fs_groups <- if (is.null(x$n_fs_groups)) x$n_groups else x$n_fs_groups
  n_hs_groups <- if (is.null(x$n_hs_groups)) 0L else x$n_hs_groups
  cat(sprintf(
    paste0(
      "sibswift reconstruction summary: %d individuals, ",
      "%d model-accepted FS groups, %d block-inferred shared-parent groups\n"
    ),
    x$n_individuals, n_fs_groups, n_hs_groups
  ))
  fs_status_counts <- if (is.null(x$fs_status_counts)) {
    x$status_counts
  } else {
    x$fs_status_counts
  }
  if (!is.null(fs_status_counts)) {
    print(fs_status_counts)
  }
  if (!is.null(x$hs_status_counts)) {
    print(x$hs_status_counts)
  }
  invisible(x)
}
.fs_confirm_family_certs <- function(work, b) {
  nf <- length(b$families)
  certificates <- vector("list", nf)
  margins <- rep(NA_real_, nf)
  statuses <- rep(TRUE, nf)
  reasons <- character()
  reason_margins <- numeric()
  error <- NULL
  for (fi in seq_len(nf)) {
    if (length(b$families[[fi]]) < 2L) {
      next
    }
    fc <- tryCatch(
      work$family_certificate(fi),
      error = function(err) {
        error <<- err
        NULL
      }
    )
    if (is.null(fc)) {
      break
    }
    certificates[[fi]] <- fc
    margins[fi] <- fc$margin
    statuses[fi] <- fc$confirmed
    if (!fc$confirmed) {
      reasons <- c(reasons, sprintf("fam%d: %s", fi, fc$reason))
      reason_margins <- c(reason_margins, fc$margin)
    }
  }
  list(
    certificates = certificates, margins = margins, statuses = statuses,
    reasons = reasons, reason_margins = reason_margins, error = error
  )
}

.fs_confirm_labels <- function(blocks, fam_status) {
  hs_id <- function(k) sprintf("HSG-%04d", k)
  fs_id <- function(k) sprintf("FSG-%04d", k)
  ordb <- order(vapply(blocks, function(b) min(b$members), integer(1)))
  hs_label <- character(length(blocks))
  fs_label <- vector("list", length(blocks))
  k_hs <- 0L
  k_fs <- 0L
  for (idx in ordb) {
    k_hs <- k_hs + 1L
    hs_label[idx] <- hs_id(k_hs)
    fs_label[[idx]] <- character(length(blocks[[idx]]$families))
    for (fi in seq_along(blocks[[idx]]$families)) {
      f <- blocks[[idx]]$families[[fi]]
      if (length(f) >= 2L && isTRUE(fam_status[[idx]][fi])) {
        k_fs <- k_fs + 1L
        fs_label[[idx]][fi] <- fs_id(k_fs)
      } else {
        fs_label[[idx]][fi] <- ""
      }
    }
  }
  list(hs_label = hs_label, fs_label = fs_label)
}

.fs_confirm_membership <- function(blocks, ids, abstained, hs_label, fs_label,
                                   fam_status) {
  mem <- data.frame(
    individual_id = ids, fs_group_id = "", hs_group_id = "",
    fs_status = "U", hs_status = "U", stringsAsFactors = FALSE
  )
  for (idx in seq_along(blocks)) {
    b <- blocks[[idx]]
    for (fi in seq_along(b$families)) {
      f <- b$families[[fi]]
      pos <- match(ids[f], mem$individual_id)
      if (abstained[idx]) {
        mem$fs_status[pos] <- "UNRESOLVED"
        mem$hs_status[pos] <- "UNRESOLVED"
        mem$fs_group_id[pos] <- ""
        mem$hs_group_id[pos] <- ""
      } else {
        mem$hs_status[pos] <- "HS"
        mem$hs_group_id[pos] <- hs_label[idx]
        if (nzchar(fs_label[[idx]][fi])) {
          mem$fs_status[pos] <- "FS"
          mem$fs_group_id[pos] <- fs_label[[idx]][fi]
        } else {
          mem$fs_status[pos] <- if (
            identical(fam_status[[idx]][fi], FALSE)
          ) {
            "UNRESOLVED"
          } else {
            "U"
          }
          mem$fs_group_id[pos] <- ""
        }
      }
    }
  }
  mem
}

.fs_confirm_blocks <- function(blocks, kern_list, stirling, cfg, n, ids) {
  k_of <- function(bs) length(bs) + (n - length(unique(unlist(lapply(bs, function(b) b$members)))))
  block_status <- vector("list", length(blocks))
  abstained <- logical(length(blocks))
  fam_status <- vector("list", length(blocks))
  pending_family_error <- NULL
  for (idx in seq_along(blocks)) {
    b <- blocks[[idx]]
    work <- .fs_confirmation_workspace(kern_list, b, stirling, cfg)
    tryCatch({
      ct <- work$certificate(n, k_of(blocks) - 1L)
      abstained[idx] <- !ct$confirmed
      block_status[[idx]] <- ct
      fam_status[[idx]] <- rep(!abstained[idx], length(b$families))
      block_status[[idx]]$all_fam_margins <- rep(NA_real_, length(b$families))
      block_status[[idx]]$family_certificates <- vector("list", length(b$families))
      if (!abstained[idx] && b$kb >= 2L && is.null(pending_family_error)) {
        fam <- .fs_confirm_family_certs(work, b)
        block_status[[idx]]$family_certificates <- fam$certificates
        block_status[[idx]]$all_fam_margins <- fam$margins
        fam_status[[idx]] <- fam$statuses
        if (length(fam$reasons)) {
          block_status[[idx]]$fam_reason <- c(
            block_status[[idx]]$fam_reason, fam$reasons
          )
          block_status[[idx]]$fam_margin <- c(
            block_status[[idx]]$fam_margin, fam$reason_margins
          )
        }
        if (!is.null(fam$error)) {
          pending_family_error <- fam$error
        }
      }
    }, finally = work$clear())
  }
  if (!is.null(pending_family_error)) {
    stop(pending_family_error)
  }
  labels <- .fs_confirm_labels(blocks, fam_status)
  hs_label <- labels$hs_label
  fs_label <- labels$fs_label
  mem <- .fs_confirm_membership(
    blocks, ids, abstained, hs_label, fs_label, fam_status
  )
  list(
    membership = mem, block_status = block_status,
    family_status = fam_status, abstained = abstained,
    block_labels = hs_label, family_labels = fs_label
  )
}
