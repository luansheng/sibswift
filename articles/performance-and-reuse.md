# Performance and Reuse

``` r

suppressPackageStartupMessages(library(sibswift))
```

## What this tutorial covers

This tutorial covers five operational questions:

1.  Do the `backend = "cpp"` and `backend = "R"` scoring routes produce
    the same decisions?
2.  How does `n_cores` change execution, and what does it not change?
3.  What does `control$store_full_matrices` keep, and what does it drop?
4.  When can one frozen check be reused across batches, and when is
    reuse refused?
5.  What did the FS-067 buffer-lifetime work change in screened
    reconstruction, and what did it not change?

The examples are small enough to run in a few seconds. The elapsed times
are illustrative only; production planning needs measurements on the
target machine and cohort size.

## A small reference set

The examples reuse one simulated reference set and one explicit test
cohort. The check is built once and then passed to the assignment calls.

``` r

sim <- simulate_sibship_data(
  n_families = 4,
  n_snps = 250,
  n_offspring_per_family = 4,
  n_ref_sibs_per_family = 3,
  n_unknown = 3,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)
#> ℹ Simulating data: 4 families, 250 SNPs
#> ✔ Simulated 39 individuals x 250 markers

test_ids <- c(
  grep("_OFF", rownames(sim$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)

error_fit <- estimate_marker_error(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs
)

check <- check_reference_records(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  error_rate = error_fit$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
```

``` r

assign_args <- list(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  test_ids = test_ids,
  reference_check = check,
  error_rate = error_fit$marker_error,
  control = list(
    cluster_self_only = FALSE,
    single_parent_cluster_check = FALSE
  )
)

decision_cols <- c(
  "individual_id",
  "assigned_family",
  "status",
  "reject_reason"
)
```

## Top-level scoring routes

`backend` selects the top-level posterior-predictive scoring route.
`"cpp"` (the default) requires the compiled whole-matrix route, and
`"R"` selects the R workflow. Independently selected inner kernels and
check optimisations have their own controls, so `backend = "R"` does not
by itself guarantee a fully uncompiled call. For a fully uncompiled
comparison, set the component options together:

``` r

options(
  sibswift.candidate_kernel = "R",
  sibswift.score_backend = "R",
  sibswift.h3_family_model = "r"
)
```

Pure R reference implementations remain available for numerical
comparison and controlled reproduction; they are not the automatic
fallback for a missing native kernel. The two routes are expected to
agree on decisions; their floating-point scores may differ by rounding.

``` r

time_cpp <- system.time(
  fit_cpp <- do.call(
    assign_families,
    c(assign_args, list(backend = "cpp"))
  )
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 16 assigned, 3 not assigned (REJECT)

time_r <- system.time(
  fit_r <- do.call(
    assign_families,
    c(assign_args, list(backend = "R"))
  )
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 16 assigned, 3 not assigned (REJECT)

data.frame(
  backend = c("cpp", "R"),
  elapsed_seconds = c(time_cpp[["elapsed"]], time_r[["elapsed"]])
)
#>   backend elapsed_seconds
#> 1     cpp           0.078
#> 2       R           0.261

identical(
  fit_cpp$assignment[, decision_cols],
  fit_r$assignment[, decision_cols]
)
#> [1] TRUE

max(
  abs(fit_cpp$score_matrix - fit_r$score_matrix),
  na.rm = TRUE
)
#> [1] 3.410605e-13
```

The decision table is identical, and the score matrices agree to
numerical tolerance. These timings compare the two `backend` settings,
not a fully uncompiled R run with an entirely compiled workflow. Use
`backend = "cpp"` in production; it requires the compiled route and
stops with toolchain guidance if the kernel is unavailable. Keep
`backend = "R"` for checks of the top-level R scoring workflow;
independently selected kernels still follow their own controls.

The compiled whole-matrix route accelerates its scoring stages. Neither
route changes the decision rules, thresholds, or output layout.

### Reading native status

Assignment `params$native_status` reports the compile-time
floating-point safety flag and the candidate/H3 dispatch decisions.
Candidate and H3 follow the classic R package pattern: the native entry
is called when its symbol is loaded and the package was compiled without
relaxed floating-point settings. Ordinary scoring does not run numerical
probes, inspect the shared library, read floating-point control state,
read `matprod` or BLAS state, or consult an install record. Numerical
agreement with the pure R reference is verified in the test suite.
`options(sibswift.candidate_kernel = "R")` requests the pure R path;
`"cpp"` (the default) requires the native kernel and stops with the
failed reason and toolchain guidance when the symbol or safe build is
unavailable. The call counters are runtime diagnostics. In
`params$native_status` they carry `counts_scope = "run"` and count only
that
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
call, so repeating the same call republishes the same counters; a direct
diagnostic query reports the `"session"` totals instead. The counters
are process-local: with forked workers, the parent reports its own
calls, not the workers’.

The H3 family-model kernel uses the same static dispatch contract. Its
first stage, reused base blocks, second stage and P13 product are
compared with the R reference in the test suite under both `matprod`
settings. Neither the R reference nor the kernel calls BLAS for these
products, so their bit-for-bit agreement does not depend on the BLAS
library. Runtime dispatch does not read `matprod` or re-check
floating-point controls during construction.
`options(sibswift.h3_family_model = )` accepts `"r"`, `"auto"` (the
default), `"assembly"` and `"full"`. `"auto"` and the two explicit
native stages require the native kernel and stop with toolchain guidance
when the native path is unavailable; they do not fall back to R. The
native stage is used by both the reference-check cached build and the
ordinary build. Empty family or marker axes and unaddressable dimensions
stop with supported-input guidance and the explicit `"r"` option; they
do not suggest reinstalling the toolchain. The default became `"auto"`
after the three-platform numerical matrix passed. The status reports
`eligible` from the symbol and build-safety checks. None of these
diagnostics changes `assignment`, `topk`, thresholds, or the explicit
`"r"` result.

Reconstruction has its own diagnostic record. `control$backend` selects
`"cpp"` or `"R"`. `"cpp"` (the default) requires the reduction, pair and
split kernels; a missing symbol or unsafe build stops the call and names
every unavailable component. `"R"` is the explicit pure-R reference.
`params$native_status` reports the requested and dispatch backends,
admission reason, certified-profile result, the legacy `warning` field
(NULL under the required-native contract), explicit `OPENBLAS_CORETYPE`,
the reproduction profile, and the reduction/pair/split eligibility,
dispatch and actual call counts. Relaxed floating-point build flags
disable the candidate and H3 entry points without preventing package
installation; the FS reduction keeps its separately compiled strict
flags.

### Platform verification status

This development candidate has actual test evidence on Linux x86_64 with
GCC 13.3.0. macOS arm64 and Windows have not been rerun for this
candidate. An untested platform is not a pass, and the three-platform
default-`auto` matrix must not be reported as complete.

| Platform | Evidence in this candidate |
|----|----|
| Linux x86_64 GCC 13.3.0 | Source installation and focused development tests, including direct native-entry safety checks; full package check pending. |
| macOS arm64 | Not verified in this candidate; earlier archive failures remain open until Q5. |
| Windows | Not verified in this candidate; Win-builder deferred to Q5. |

## A larger measured example

A local Linux replay of the 2,015-individual G07 dataset with sibswift
0.8.0.9000, an assumed error rate of 0.01, and eight forked lanes took
111.239 seconds. The main process high-water mark was 1,436.43 MiB. All
1,806 assigned individuals agreed with the registered pedigree. Six
individuals received a conflict review flag.

One release-candidate validation run on x86_64 Ubuntu used 2,015
genotyped individuals and 1,140 markers, including 1,810 test
individuals, 65 registered families, 135 candidate parents, and 4,493
examined new-cross candidates. With the compiled backend and eight
forked lanes, assignment including the reference check took 102.062
seconds. The process high-water mark was 993.5 MiB. Two independent
compiled runs produced identical assignments, top-k tables, and score
matrices.

These are measurements from one dataset and machine, not a runtime or
memory guarantee. A complete pure R run on the large dataset did not
finish within its four-hour limit, so we do not report a large-cohort
speedup ratio. The small example above is the numerical comparison; the
larger run demonstrates the compiled production workflow and its
measured scale.

## Parallel execution

`n_cores` is a request for additional lanes, not a promise that every
stage runs in parallel. The default is `n_cores = 1L`. Parallel work is
limited to stages that can be split without changing the result; the
compiled whole-matrix scoring stage remains a single lane.

The backend is selected with an option:

``` r

options(sibswift.parallel_backend = "serial")
```

`"auto"` is the default and uses process forking on Unix except macOS;
it uses PSOCK on macOS and Windows. `"fork"` and `"psock"` select a
backend explicitly, and `"serial"` declines parallel dispatch. Fork is
unavailable on macOS because a forked R process can crash when
Accelerate starts worker threads in the child. Asking for `"fork"` where
the package does not support it is an error; use `"auto"` or `"psock"`
there.

``` r

fit_serial <- do.call(
  assign_families,
  c(assign_args, list(backend = "R", n_cores = 1L))
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 16 assigned, 3 not assigned (REJECT)

fit_two <- do.call(
  assign_families,
  c(assign_args, list(backend = "R", n_cores = 2L))
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 16 assigned, 3 not assigned (REJECT)

data.frame(
  requested = c(
    fit_serial$params$n_cores_requested,
    fit_two$params$n_cores_requested
  ),
  used = c(
    fit_serial$params$n_cores,
    fit_two$params$n_cores
  )
)
#>   requested used
#> 1         1    1
#> 2         2    1

identical(
  fit_serial$assignment[, decision_cols],
  fit_two$assignment[, decision_cols]
)
#> [1] TRUE
```

With `options(sibswift.parallel_backend = "serial")`, the second call
still records `n_cores_requested = 2` but `n_cores = 1`: the request is
retained, while the serial choice means no additional lane was used. The
decisions are unchanged either way.

A socket backend is available for platforms without fork support,
including macOS and Windows:

``` r

options(sibswift.parallel_backend = "psock")

time_psock <- system.time(
  fit_psock <- do.call(
    assign_families,
    c(assign_args, list(backend = "R", n_cores = 2L))
  )
)
#> ℹ This call was given `n_cores = 2`. Confirm that no outer parallelism (another parallel framework, a multi-threaded BLAS, or a batch scheduler) is stacked on it -- sibswift cannot detect that and does not try to.
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 16 assigned, 3 not assigned (REJECT)

time_psock[["elapsed"]]
#> [1] 0.611

identical(
  fit_serial$assignment[, decision_cols],
  fit_psock$assignment[, decision_cols]
)
#> [1] TRUE
```

PSOCK starts fresh R workers. The result records the request and the
lanes actually used. Socket startup has a fixed cost, so a small cohort
may be faster in serial mode; the benefit appears only when the
per-individual work is large enough to dominate that startup cost.

Do not request multiple lanes again inside an sibswift worker. The
package detects its own worker marker and refuses that nested dispatch
rather than creating a second layer of workers. It cannot reliably
detect every external parallel framework, multi-threaded BLAS, or batch
scheduler. Control those outer layers yourself, set `n_cores = 1L`
inside an outer worker, and parallelise at only one level.

``` r

options(sibswift.parallel_backend = NULL)
```

## Screened reconstruction memory

[`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
has a separate memory profile from assignment. Its `search = "screened"`
path builds several full individual-by-individual pair matrices while
screening. FS-067 changed only the lifetime of those buffers: after
`.fs_hs_screen()` returns, `.fs_core()` releases `llU2`, `fsl`, `hsl`
and `llU` and keeps one `llFS - llHS` matrix for subgroup extraction;
`.fs_hs_screen()` releases the `best` row-maximum temporary before
applying the cap. Candidate scores, thresholds, MDL, the screened policy
and the result schema are unchanged. The five result fields and the
canonical TSV outputs are identical to the accepted baseline.

On the accepted SCALE-001 9,999-individual Dell campaign
(`pairs = "fs_hs"`, `search = "screened"`), all four runs completed with
a PASS monitor verdict under that campaign’s 8-GiB budget and the
900-second per-run cap. At m = 1,000 markers, wall times were 467.413
and 466.776 s with peak complete-sample PSS 4.48 and 4.05 GiB; at m =
2,000, 806.776 and 808.331 s with peaks 5.18 and 3.82 GiB. All runs
requested four cores and used one actual worker
(`n_cores_requested = 4`, `n_cores = 1`) on the single-threaded
`cpp_fs_reduction` backend. The same-code repeatability ranges were
0.136% and 0.193%. FS recovery was 161,667/161,667 pairs and 300/300
complete families, with zero false-positive and zero false-negative FS
calls. The four substantive public fields, canonical TSVs and truth were
exact to FS-061; diagnostics differed only in the F3 stage-1 curve and
evaluation counts on the capped screened path, with no membership, pair,
HS or table change.

Local Linux replays of the frozen SCALE-001 inputs with sibswift
0.8.0.9000 and an assumed error rate of 0.01 took 208.611 seconds at
1,000 SNPs and 344.074 seconds at 2,000 SNPs. Both runs recovered all
300 full-sib families and 161,667 true full-sib pairs. The original
campaign used a different hardware configuration and measured PSS. The
local peak process RSS measurements are in the benchmark summary.

A separate targeted pair-stage benchmark on Linux with R 4.5.3 and GCC
13.3 measured `fs_pairs_cpp()` directly at n = 9,999 and m = 1,000 with
fixed symmetric tables. The previous implementation took 154.806 s; the
optimized implementation took 68.732 s with one thread and 34.790 s with
two threads, speed-ups of 2.25x and 4.45x. A random-table run at n =
2,000 and m = 1,000 took 6.159, 2.788 and 1.391 s for the previous
implementation, one optimized thread and two optimized threads,
respectively. All result matrices and hit counts were bit-for-bit
identical. The new interleaved tables and per-thread index scratch add
`(384 + 4 * threads) * m` bytes, about 0.39 MB with two threads at m =
1,000; the quadratic output matrices are unchanged. These are direct
pair-stage measurements on a different host, not new end-to-end
SCALE-001 wall times or replacements for the accepted Dell campaign
above. The previous 154.806-second measurement is 33.2% of the
historical 467-second full-run record, but that ratio does not establish
a new full-run speed-up.

Refinement reuse was also measured with fixed-seed full-sib cohorts on
the same host, using screened search, two pair-scoring threads and
serial closure workers. At n = 3,000 and m = 1,000 (90 families), Rprof
total time in `.fs_refine()` decreased from 20.35 to 14.44 s (29.0%) and
wall time from 51.913 to 46.904 s (9.6%). At n = 5,000 and m = 200 (150
families), the corresponding measurements were 13.35 to 9.11 s (31.8%)
and 51.048 to 47.519 s (6.9%). Peak process RSS was approximately 1.52
GB before and 1.51 GB after, so this change is not a memory
optimization. Stable public fields were bit-for-bit identical; actual
native reduction call counters decreased as expected from the eliminated
repeated likelihood evaluations. These targeted measurements do not
substitute for a new full SCALE-001 campaign.

The stage-1, screened-edge and lazy-relation changes further reduced
wall time to 40.809 s at n = 3,000 and 36.758 s at n = 5,000. Relative
to the original implementation, total reductions were 21.4% and 28.0%,
respectively. Rprof stage-1 time decreased from 13.73 to 10.55 s and
from 19.78 to 14.68 s; `.fs_hs_screen()` decreased from 1.27 to 0.43 s
and from 3.50 to 1.20 s. Full relation derivation disappeared from both
non-`"all"` profiles, and peak process RSS decreased from approximately
1.52 to 1.43 GB. The stable public fields again remained bit-for-bit
identical, with only actual native reduction call counters differing.

The earlier FS-061/FS-067 32-GiB observation and the first 32-GiB
campaign are historical records, not part of this verdict. Their
steady-state memory and pre-fix wall figures must not be substituted for
the accepted SCALE-001 values, and the failed 32-GiB attempt remains
INCOMPLETE.

## Stored score matrices

With a candidate-parent catalog, the score matrix can carry
registered-family columns and temporary new-cross columns.
`control$store_full_matrices = FALSE` is the default: after the
decisions are made, the temporary X and L columns are removed from the
stored matrices, while the decision tables and summaries remain.

The example below builds a catalog, removes one registered family from
the reference tables, and compares the two storage settings.

``` r

parents_reg <- sim$parents[sim$parents$family_id != "FAM004", ]
ref_sibs_reg <- sim$ref_sibs[sim$ref_sibs$family_id != "FAM004", ]

roles <- data.frame(
  sample_id = c(sim$true_parents$sire_id, sim$true_parents$dam_id),
  role = rep(c("SIRE", "DAM"), each = nrow(sim$true_parents))
)

catalog_file <- tempfile(fileext = ".csv")
write.csv(roles, catalog_file, row.names = FALSE)
catalog <- read_candidate_parents(catalog_file, sim$genotype)
#> ℹ Reading candidate parents file: /tmp/Rtmp4FF6Mt/file210b50862ae1.csv
#> ✔ Read 8 candidate parents

error_fit_catalog <- estimate_marker_error(
  genotype = sim$genotype,
  parents = parents_reg,
  ref_sibs = ref_sibs_reg
)

check_catalog <- check_reference_records(
  genotype = sim$genotype,
  parents = parents_reg,
  ref_sibs = ref_sibs_reg,
  candidate_parents = catalog,
  error_rate = error_fit_catalog$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...

catalog_args <- list(
  genotype = sim$genotype,
  parents = parents_reg,
  ref_sibs = ref_sibs_reg,
  test_ids = test_ids,
  candidate_parents = catalog,
  reference_check = check_catalog,
  error_rate = error_fit_catalog$marker_error,
  control = list(
    cluster_self_only = FALSE,
    single_parent_cluster_check = FALSE
  ),
  backend = "cpp"
)

bounded_args <- catalog_args
bounded_args$control$store_full_matrices <- FALSE
full_args <- catalog_args
full_args$control$store_full_matrices <- TRUE

fit_bounded <- do.call(assign_families, bounded_args)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 12 assigned, 7 not assigned (REJECT)

fit_full <- do.call(assign_families, full_args)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 12 assigned, 7 not assigned (REJECT)
```

``` r

data.frame(
  setting = c("bounded (default)", "full"),
  score_rows = c(
    nrow(fit_bounded$score_matrix),
    nrow(fit_full$score_matrix)
  ),
  score_columns = c(
    ncol(fit_bounded$score_matrix),
    ncol(fit_full$score_matrix)
  ),
  stored = c(
    fit_bounded$params$store_full_matrices,
    fit_full$params$store_full_matrices
  )
)
#>             setting score_rows score_columns stored
#> 1 bounded (default)         19             3  FALSE
#> 2              full         19            16   TRUE

identical(
  fit_bounded$assignment[, decision_cols],
  fit_full$assignment[, decision_cols]
)
#> [1] TRUE

identical(names(fit_bounded$topk), names(fit_full$topk))
#> [1] TRUE
```

The bounded layout stores three registered-family columns; the full
layout stores the same three plus thirteen new-cross columns. The
assignment decisions and candidate-level tables are the same. Object
size can be similar at this small scale because other components
dominate; the saved space is the temporary score-matrix columns, not the
whole result.

Use `control = list(store_full_matrices = TRUE)` only when a downstream
calculation needs the complete X or L column layout. The summaries in
`new_mating_candidates` and `latent_parent_nodes` remain available under
the default.

`max_parent_pairs` in
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
limits parent comparisons within each family check; it is not a cap on
the total subsequent X scan. New inputs that exceed the check grid
precheck are stopped before expensive computation. Use the requirement
reported by that precheck when deciding whether to raise the limit.
Reusing a check that was already truncated is a different case: its
warning must be reviewed because incomplete competition can lead to
widespread rejection.

Assess the runtime and memory of the later X scan independently from
this check limit. Lowering `max_parent_pairs` does not time-limit or
subsample the X candidates.

## Error-consistency diagnostics

`control$error_consistency` controls work performed after assignment.
The default, `"summary"`, reports overall and per-family
observed-versus-expected conflict comparisons. `"marker"` additionally
requests a per-marker table, subject to the documented compute budget.
`"none"` omits this diagnostic and avoids accumulating its
expected-conflict mass during model construction.

This choice does not change the assignment decisions. Use `"none"` when
the diagnostic is not required and memory or runtime is constrained; use
`"summary"` or `"marker"` when its additional output justifies the cost.

## Reusing a frozen check

A check built with `candidate_parents` records the catalog as part of
its source. The same check can be reused across batches only when the
same catalog is supplied again.

``` r

omission <- tryCatch(
  assign_families(genotype = sim$genotype, parents = parents_reg, ref_sibs = ref_sibs_reg,
  test_ids = test_ids, reference_check = check_catalog, error_rate = error_fit_catalog$
    marker_error, backend = "cpp", control = list(cluster_self_only = FALSE,
    single_parent_cluster_check = FALSE)),
  error = function(e) conditionMessage(e)
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...

writeLines(omission)
#> `reference_check` was built with a candidate catalog; pass that same
#> catalog to `assign_families()`.
#> ✖ Without `candidate_parents`, the candidate (X) competition would be switched
#>   off and the reuse would not reproduce the checked analysis.
#> ℹ Pass `candidate_parents = <the catalog checked>`; its source record is
#>   checked before scoring.
```

The call stops before any scoring. Dropping the catalog would switch off
the new-cross competition, so the assignment would not reproduce the
checked analysis. The same rule applies to a different catalog: the
source check compares the roster, IDs, roles, and catalog genotypes
before scoring.

The next example compares four decision columns between a one-shot call
and a batch split. It does not assume that every cohort-dependent field
is identical:

``` r

options(sibswift.parallel_backend = "serial")

one_shot <- do.call(
  assign_families,
  c(catalog_args, list(n_cores = 1L))
)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 12 assigned, 7 not assigned (REJECT)

batches <- split(test_ids, rep(1:2, length.out = length(test_ids)))

batch_results <- lapply(batches, function(ids) {
  do.call(
    assign_families,
    c(
      catalog_args[setdiff(names(catalog_args), "test_ids")],
      list(test_ids = ids, n_cores = 1L)
    )
  )$assignment
})
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 6 assigned, 4 not assigned (REJECT)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 6 assigned, 3 not assigned (REJECT)

batched <- do.call(rbind, batch_results)
batched <- batched[
  match(one_shot$assignment$individual_id, batched$individual_id),
]

one_shot_decisions <- one_shot$assignment[, decision_cols]
batched_decisions <- batched[, decision_cols]
rownames(one_shot_decisions) <- NULL
rownames(batched_decisions) <- NULL

identical(one_shot_decisions, batched_decisions)
#> [1] TRUE

support_cols <- c(
  "individual_id", "n_candidate_support", "cohort_supported"
)
x_rows <- one_shot$assignment$assigned_node_type == "new_mating_candidate"
x_rows[is.na(x_rows)] <- FALSE
one_shot$assignment[x_rows, support_cols]
#>    individual_id n_candidate_support cohort_supported
#> 13   FAM004_OFF1                   4             TRUE
#> 14   FAM004_OFF2                   4             TRUE
#> 15   FAM004_OFF3                   4             TRUE
#> 16   FAM004_OFF4                   4             TRUE
#> 17    UNKNOWN001                   0            FALSE
#> 18    UNKNOWN002                   0            FALSE
#> 19    UNKNOWN003                   0            FALSE
batched[x_rows, support_cols]
#>      individual_id n_candidate_support cohort_supported
#> 1.7    FAM004_OFF1                   2             TRUE
#> 2.7    FAM004_OFF2                   2             TRUE
#> 1.8    FAM004_OFF3                   2             TRUE
#> 2.8    FAM004_OFF4                   2             TRUE
#> 1.9     UNKNOWN001                   0            FALSE
#> 2.9     UNKNOWN002                   0            FALSE
#> 1.10    UNKNOWN003                   0            FALSE

table(one_shot$assignment$status)
#> 
#> ASSIGNED   REJECT 
#>       12        7

table(one_shot$assignment$assigned_node_type, useNA = "ifany")
#> 
#> new_mating_candidate     registered_cross 
#>                    7                   12
```

The four decision columns are identical in this example after aligning
by `individual_id` and resetting row names. The X support fields need
not match: `n_candidate_support` and `cohort_supported` are calculated
from the tests in each call, so splitting the cohort changes their
meaning. Candidate summary tables are likewise per-call outputs, not
fragments that can be concatenated into the one-shot summary. Compare
only fields whose definitions are invariant across batches.

A **reference sibling** (`ref_sib`) is a genotyped offspring with a
trusted registered family label, used as a reference for its family.

The same-source check covers the marker axis, reference genotypes,
registered parent and reference-sibling records, candidate roster,
population-frequency background, error rate, and check conditions. A
mismatch names the field, individual, or marker that differs and stops
the call. The package does not silently re-check, switch to a different
frequency, or drop the catalog.

Checks built without a candidate catalog can still be reused across
batches. For those checks the older value comparison remains in force.
Rebuild an check in the current package version when a versioned source
record is needed.

## Batch boundaries

`control$cluster_self_only` and `control$single_parent_cluster_check`
are terminal-stage checks that compare all assigned tests with the
available reference-sibling evidence. They require the complete target
cohort in one call. Splitting that cohort into independently finalized
batches can change which tests are available to co-cluster, so the split
result is not a valid substitute for the one-shot result.

The same caution applies when different batches use different reference
records. A frozen check describes the materials that produced it. If
parents, reference siblings, the catalog, the marker axis, or the
frequency background change, rebuild the check instead of reusing the
old one.

## What not to expect

- `n_cores` does not change thresholds, decisions, or the output layout.
- Compiling the scoring stages does not change the decision rules.
- `control = list(store_full_matrices = FALSE)` does not remove
  decisions or diagnostic summaries; it removes temporary X/L
  score-matrix columns.
- A reused check is not a licence to change the reference inputs. Reuse
  is valid only for the same source.
- A small example’s elapsed time is not a production capacity estimate.

## Next steps

- `getting-started.Rmd` covers the complete registered-family workflow.
- `reference-check-and-assignment.Rmd` covers check diagnostics and
  error consistency.
- `candidate-parents-and-sparse-families.Rmd` covers new-cross,
  latent-parent, cluster-self-only, and one-parent cluster evidence.
