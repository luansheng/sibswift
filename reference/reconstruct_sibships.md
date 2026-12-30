# Reconstruct full-sib families and shared-parent groups

Infer anonymous full-sib families and block-inferred,
direction-independent shared-parent groups from same-generation
offspring genotypes without registered parents or reference families.
The R reference likelihood and minimum description length search are
unchanged. The default `"cpp"` backend requires the native reduction,
whole-cohort pair lookup and exact split kernels; a missing symbol or
unsafe build stops the call with toolchain guidance. The explicit `"R"`
backend selects the pure-R reference path.

## Usage

``` r
reconstruct_sibships(
  genotype,
  population_af = NULL,
  pairs = "fs",
  control = list(),
  verbose = TRUE,
  n_cores = 2L,
  error_rate = 0.01
)

# S3 method for class 'sibswift_fs_reconstruction'
print(x, ...)

# S3 method for class 'sibswift_fs_reconstruction'
summary(object, ...)

# S3 method for class 'sibswift_reconstruction_summary'
print(x, ...)
```

## Arguments

- genotype:

  Named numeric base matrix of dosages `0`, `1`, `2`, or `NA`, with
  individuals in rows and markers in columns. Names must be unique and
  nonblank. All-missing rows/columns, NaN and cohorts above a
  user-supplied `control$max_individuals` error; without that optional
  cap, only the R matrix and native integer layout limits apply. Cohorts
  above 1024 are accepted when the capacity preflight fits the requested
  output and any explicit byte budget. The method supports diploid
  biallelic markers; validation does not infer ploidy, clones or mating
  design.

- population_af:

  NULL, or a finite named numeric vector of dosage-allele frequencies
  (the allele counted by dosage `2`) in `[0,1]`, with exactly one value
  per marker and the marker names. Values are aligned by name, not by
  position. This is not the `reference_allele` and not the folded
  minor-allele frequency. NULL estimates mean dosage divided by two from
  offspring. External frequencies are recommended for small related
  cohorts and single families because offspring estimates are confounded
  with the structure being tested. A result with no model-accepted FS
  group and NULL frequencies carries a warning. After QC, subset the
  vector by the retained marker names.

- pairs:

  One of `"fs"` (FS pair rows implied by membership in a model-accepted
  full-sib group), `"fs_hs"` (those FS membership rows plus
  block-inferred HS pair rows), `"all"` (all canonical unordered pairs),
  or `"none"` (NULL). An FS row is a group-membership row, not an
  independent pair-level test; FS takes precedence over HS within an
  accepted FS group. This filters only the returned pair table. It never
  changes inference, membership, family tables, diagnostics or internal
  pair scoring.

- control:

  Named list accepting `exact_max` (integer in 0..9, default 7),
  `split_exact_max` (0 to disable, or an integer in 4..16, default 16),
  `block_eval_budget` (positive integer), `max_individuals` (optional
  positive whole-number user cap; default none), `working_bytes`
  (optional `Inf` or positive whole number of bytes; default `Inf`, no
  fixed budget), `search` (`"unscreened"` or `"screened"`), and
  `backend` (`"cpp"` or `"R"`, default `"cpp"`). `backend = "cpp"`
  requires the native reduction, pair and split kernels. When any symbol
  is unavailable or the compile-time floating-point safety check fails,
  the call stops and names every unavailable component; it does not
  substitute the pure-R reference. `backend = "R"` selects the pure-R
  reference for small inputs, portability and numerical comparison.
  After a native computation error no late duplicate R computation is
  attempted, including for a working-memory refusal or hit-count
  overflow. The component admission is the same for every `pairs` mode;
  even `pairs = "none"` requires the reduction, pair and split kernels
  under `"cpp"`, because the internal pair-scoring contract is
  unchanged. The assumed error rate is used for reconstruction and the
  fitted settings of the confirmation grid. Repeated grid settings are
  evaluated once. Admission cannot see the real input size, so the
  compiled pair and split kernels also enforce an input contract: at
  most 100000 markers, the default dropout rate and floor, and (pair) an
  individual count within the native layout. The assumed `error_rate`
  may take any documented value because the native kernels receive
  precomputed emission tables. A whole-cohort input outside the
  remaining contract is not aborted: that component runs the pure-R
  reference, which can take orders of magnitude longer on large cohorts.
  The call warns once per component and records the reason in
  `params$native_status$components`; this is not a missing-symbol or
  unsafe-build fallback. Use `backend = "R"` to select the pure-R path
  explicitly. `max_individuals` is an optional user ceiling, not
  evidence that the ceiling has been validated; when omitted, only the R
  matrix and native integer layout limits apply. `working_bytes`
  optionally bounds the estimated new working set: genotype copies,
  internal pair matrices, pair indices and relations, Stirling storage,
  diagnostics and worker slices. Its default `Inf` removes the fixed
  development-machine budget but does not reduce the estimate or the
  quadratic memory requirement; supply a finite value for an early
  refusal. `"all"` includes its known full pair output in the pre-core
  check; `"none"` has no public pair output; `"fs"` and `"fs_hs"` defer
  the unknown emitted rows and check the exact output bytes after
  membership is known but before the public table is allocated. A
  pre-core request that exceeds a supplied bound or an R layout limit
  stops before those allocations; a deferred `"fs"`/`"fs_hs"` request
  can therefore reject after inference, with the realized row count and
  estimate reported. `exact_max` bounds full family-partition
  enumeration; it is not a unified bound on every exponential search.
  `split_exact_max` bounds the separate exhaustive binary split of a 4-
  to 16-member family during refinement and confirmation; the default 16
  preserves the previous behaviour, and 0 disables that exhaustive split
  (the separate heuristic hclust alternative remains). The default
  `"unscreened"` retains the ordinary closure candidate set; it does not
  enumerate all pedigrees or guarantee global optimality. `"screened"`
  selects the accepted screened optimization, which uses the same scores
  and confirmation but may evaluate different candidates. It admits a
  block pair with a retained cross-block edge, or when one cheap joint
  proposal decreases the description length: the union as one family,
  all current families kept intact, or one existing family from each
  side merged while the others stay intact. When the global 40,000-edge
  pool cap applies, it also retains up to 12 FS-favored and 8 HS-favored
  eligible edges per individual in addition to the global high-scoring
  edges. The retained subset, including the per-individual additions, is
  returned in the established deterministic `ord2` order; the retained
  set and cap accounting are unchanged. These are coverage starting
  values, not a claim that every true pair is retained; retained and
  added counts and individuals without a retained edge are reported in
  `diagnostics$closure$pool_state`.

- verbose:

  Scalar logical controlling workflow messages.

- n_cores:

  Compute request for native whole-cohort pair scoring and closure
  candidate workers: any positive whole number, with default 2. Pair
  scoring uses up to this many OpenMP threads when supported; non-OpenMP
  builds, the pure-R backend and worker processes use one thread. The
  actual closure worker count is bounded by available candidates and the
  selected parallel backend; with no closure tasks the recorded actual
  count is 1. Other stages remain serial.
  `options(sibswift.parallel_backend = "auto")` (the default) uses fork
  on Unix except macOS and PSOCK on macOS and Windows. Fork is
  unavailable on macOS because Accelerate can crash in a forked child;
  explicitly requesting it there errors before core work. Nested worker
  requests also error. Each call records its own actual maximum.

- error_rate:

  Assumed genotyping-error probability, a scalar in `[0, 1)` with
  default `0.01`. The same rate applies to every marker.

- x, object:

  A `sibswift_fs_reconstruction` object.

- ...:

  Additional arguments, currently unused.

## Value

A `sibswift_fs_reconstruction` object containing:

- schema_version:

  Integer output-structure version (`1L`).

- package_version:

  Package version that produced the result.

- membership:

  Input-order individual_id, fs_group_id, fs_status, reason, hs_group_id
  and hs_status. FS and HS statuses are FS/HS, NOT_ASSERTED or
  UNRESOLVED. FS status is membership in a model-accepted full-sib group
  under the fitted model and description-length criterion; it is not
  pedigree confirmation. HS status is block-inferred shared-parent
  membership, not an independently tested pair-level result. FS group
  IDs are assigned to model-accepted groups; HS group IDs and HS status
  are assigned to participants in accepted multi-family HS blocks. A
  singleton brood can have HS status without being an FS family. The
  historical `reason` token `CONFIRMED_FS` denotes membership in a
  model-accepted group; it does not mean pedigree confirmation. Empty
  `fs_group_id` and `hs_group_id` mean non-membership, not a group.

- fs_groups:

  Model-accepted FS groups: fs_group_id, n_members, block_margin_bits
  and family_margin_bits. Margins are in log2 bits and skipped
  comparisons have NA margins.

- hs_groups:

  Block-inferred shared-parent groups assembled from non-abstained HS
  blocks: hs_group_id and n_members. Group membership does not imply a
  pair-level test for every within-group pair. A lone model-accepted FS
  family does not create an HS group. Unresolved comparisons are never
  promoted to HS.

- family_partition:

  Inferred family assignment units from the model partition:
  individual_id, inferred_family_id, family_sample_size, evidence_status
  and internal_block_id, in membership row order. Each resolved
  partition unit (including singleton families) receives a run-local
  `FAM-000001` identifier shared by its sampled members; internal block
  IDs cover non-abstained blocks including lone-FS blocks whose public
  hs_group_id may be empty. `evidence_status` is one of
  `model_accepted_FS`, `singleton_in_block`, `singleton_unplaced` or
  `unresolved`; it records evidence level rather than redefining family.
  `unresolved` rows have NA family ID, sample size and internal block
  ID. IDs are local to one run and are not pedigree confirmation or
  observed parent identities.

- pairs:

  Canonical-ID-order id1, id2 and relation_status, or NULL. Status is
  FS, HS, NOT_ASSERTED or UNRESOLVED. An FS row means both individuals
  belong to the same model-accepted full-sib group; it is a
  group-membership row, not an independent pair-level test. An HS row
  means the two individuals are assigned to the same accepted HS block
  (for example, different predicted FS groups), not that the pair passed
  an independent pair-level test. FS takes precedence over HS within an
  accepted FS group. NOT_ASSERTED does not mean unrelated, and
  UNRESOLVED does not mean excluded.

- diagnostics:

  Signed certificates, margins, model validity, description lengths,
  screening, search/closure/relocation counts and stop reasons.

- params:

  Frequencies/source, the assumed `error_rate`, sample and marker
  mappings, resolved controls (`exact_max`, `split_exact_max`, `search`,
  `backend`), model, backend, `algorithm_version`, `hs_support_scope`,
  `n_cores_requested`, `n_cores` and `fs_pair_threads`. The first two
  core fields are the closure request and this call's actual maximum,
  respectively; they can differ under serial fallback or when no closure
  work is needed. `fs_pair_threads` is the resolved native pair-scoring
  thread count. `reduction_backend` reports the kernel that actually ran
  (`"cpp_fs_reduction"` or `"R"`); `backend_requested` is the resolved
  control value. `native_status` records the requested and dispatch
  backends, the status reason, the certified reproduction-profile result
  (diagnostic only), the legacy `warning` field (NULL under the
  required-native contract), the compile-time floating-point safety
  flag, each component's eligibility, reason, dispatch (`"R"` when the
  component fell back to R without a native call), the actual call
  counts and the first input-contract `fallback` reason (`NA` when none
  occurred). It does not expose runtime numerical-probe verdicts.
  `capacity` records the requested individuals/markers/output mode,
  effective individual bound (the R integer maximum when no user cap is
  supplied), optional byte budget (`Inf` when absent), initial estimate
  and components, and whether output is known up front, absent or
  deferred. Its `realized` entry records the exact emitted rows, output
  bytes, estimate and phase for the public pair table; for `"fs"` and
  `"fs_hs"` that check occurs after inference and before table
  allocation. `k_max` and `label_bits = log2(k_max)` are the resolved
  description-length label bounds; `k_max = max(1024, n)`, so all
  cohorts up to 1024 keep `k_max = 1024` and `label_bits = 10`.

[`print()`](https://rdrr.io/r/base/print.html) returns the
reconstruction object invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a
`sibswift_reconstruction_summary` object with top-level schema/package
versions, individual and group counts, status counts, group sizes, stage
description lengths, the frequency source and requested/actual worker
counts.
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)
checks the structure, and
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
exports its public tables.

## Details

Assumes HWE founders, Mendelian transmission, independent markers
conditional on parents, the supplied `error_rate` (default 0.01),
dropout 0.001 and a Stirling/label description length with label bound
`k_max = max(1024, n)`. Missing observations are marginalized without
imputation. The inherited finite floor (996 bits) is retained. The
confirmation grid contains the supplied error rate, zero error and 0.01
where distinct, crossed with the supplied dropout rate, zero dropout and
0.01 where distinct. Repeated models are evaluated once, so its size and
upper error bound follow the supplied rate. Model acceptance requires
the selected explanation to beat distinct alternatives by at least one
bit in the default model and remain strictly positive across comparable
grid models. All-impossible models are uninformative. Margins are in
log2 bits and are not posterior probabilities, confidence levels or
error rates.

Native use is selected by symbol availability, a compile-time safe
floating-point build, and the documented input contract. Runtime
numerical probes, `dgemm` comparisons, dynamic-library digests, BLAS
provider names and runtime floating-point state are not admission gates;
their R/C++ numerical comparisons belong to the package tests. The exact
R 4.5.3/svn 89597 + GCC 13.3 + glibc 2.39 profile is the certified
reproduction profile for formal benchmarks and is diagnostic only. An
explicit `OPENBLAS_CORETYPE=Cooperlake` record means the kernel was
selected by the runtime environment; it is not evidence of natural CPU
detection.

HS output is undirected and does not identify a sire, dam or parent
direction. It is block-inferred: the model accepts an HS block, not each
pair. When a block is not abstained and contains more than one inferred
family (a predicted FS group or a singleton brood), every member
receives the same `hs_group_id` and `hs_status = "HS"`, and every pair
from different inferred families of that block is reported as HS. A lone
model-accepted FS family creates no HS group and emits no HS rows.
Because FS and HS labels come from different evidence levels, a pair in
one inferred family that is not accepted as FS can also be reported as
HS through block membership; such a row is not evidence of a shared
parent. More generally, a pair row can rest only on block or
connected-component membership; it can be transitive or otherwise
unsupported at pair level. Pairs within one model-accepted FS group are
never reported as HS.

Supported evidence covers one-to-one mating with no true HS and nested
pedigrees with one repeatedly used parent side. Many-to-many mating is
outside current HS support. These are scope statements, not recall
guarantees. A true FS family can be fragmented into different predicted
FS groups and then reported as HS; singleton individuals or individuals
with an UNKNOWN true family can be overmerged into a shared-parent group
when block evidence is weak or the population structure is not
represented; and one-sided parent reuse can be missed. Complete HS
recovery is not guaranteed. There is no calibrated HS false-positive
rate, and a one-bit block margin is a decision band, not a posterior
probability or an error rate. Review HS output with pedigree records,
marker-sharing summaries and population-structure diagnostics before
treating it as a shared-parent result. `NOT_ASSERTED` and `UNRESOLVED`
are not evidence of unrelatedness. The function does not detect or
validate mating design; `params$hs_support_scope` records this fixed
scope, not an input validation. Group labels are anonymous within one
analysis and are not registered family or parent IDs. A single
individual returns NOT_ASSERTED with reason SINGLE_INDIVIDUAL and typed
empty tables. Complete recovery is not claimed.

Internal pair matrices and the internal pair index have quadratic cost
even with `pairs = "none"`; the requested `pairs` mode changes only the
emitted pair table. `"all"` checks its known full output before core
inference; `"none"` emits no public rows; `"fs"` and `"fs_hs"` check the
exact emitted rows after inference and before allocating the public
table. A check stops when a user-supplied `control$max_individuals` or
finite `control$working_bytes` is exceeded, so a deferred output request
can reject after inference. When both are omitted, the estimate still
enforces R vector length and arithmetic overflow limits, but no fixed
development-machine budget is applied; the quadratic memory requirement
is unchanged. Bounded search does not guarantee a global minimum.
Current evidence is limited to small fixed-seed pedigrees, clean and
stressed settings, and singleton broods. Other allele-frequency regimes
and larger cohorts are not validated.

Obsolete calls fail explicitly: use `reconstruct_sibships()` instead of
`sibswift_reconstruct_fs()`, `pairs = "fs_hs"` instead of `"confirmed"`,
`control$search` instead of `control$closure_policy`, and `n_cores`
instead of `control$closure_workers`. No mating-system declaration is
accepted.

## Examples

``` r
geno <- matrix(c(0L, 0L, 2L, 2L), 2L,
  dimnames = list(c("offspring1", "offspring2"), c("SNP1", "SNP2"))
)
af <- c(SNP1 = 0.5, SNP2 = 0.5)
fs <- reconstruct_sibships(geno, af, pairs = "fs", verbose = FALSE)
fs_hs <- reconstruct_sibships(geno, af, pairs = "fs_hs", verbose = FALSE)
membership_only <- reconstruct_sibships(geno, af, pairs = "none", verbose = FALSE)
fs$membership
#>   individual_id fs_group_id    fs_status            reason hs_group_id
#> 1    offspring1             NOT_ASSERTED NO_SELECTED_BLOCK            
#> 2    offspring2             NOT_ASSERTED NO_SELECTED_BLOCK            
#>      hs_status
#> 1 NOT_ASSERTED
#> 2 NOT_ASSERTED
fs_hs$pairs
#> [1] id1             id2             relation_status
#> <0 rows> (or 0-length row.names)
```
