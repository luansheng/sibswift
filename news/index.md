# Changelog

## Changes in version 1.0.2

### New features

- [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  now returns a `family_partition` table (`individual_id`,
  `inferred_family_id`, `family_sample_size`, `evidence_status`,
  `internal_block_id`) that gives every resolved model-partition family
  unit — including singleton families — its own anonymous `FAM-000001`
  style assignment ID, with evidence levels kept separate from
  `fs_status`. `inferred_family_id` is `NA` for `unresolved` rows.
  [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
  writes `family_partition.csv`,
  [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
  and
  [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)
  cover the new table, and `family_partition` is now a required
  component of reconstruction results (older saved reconstruction
  objects missing this required table are rejected by
  [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)).

- [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
  for offspring-only reconstruction gains `include_singleton_families`
  (default `TRUE`). The default exports all resolved `family_partition`
  units (including singleton families) with anonymous `UNKNOWN`-role
  parent pairs; `include_singleton_families = FALSE` keeps the previous
  model-accepted FS-only expansion. The mode is recorded in the R
  attribute `family_source` (not a CSV column), and pedigree validator
  rules enforce the corresponding invariants.

- [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
  methods for offspring-only reconstruction, candidate parent-pair
  discovery and reference check now reject unsupported extra arguments
  passed through `...` with an explicit error instead of silently
  ignoring arguments meant for another result class.

## Changes in version 1.0.1

### Bug fixes

- Fixed an out-of-bounds error in reference-sibling IBS diagnostics when
  an unchecked family with no typed parents has only zero-weight or
  entirely missing sibling records alongside other scored families.

- Single-parent families whose reference siblings contribute zero
  effective genotypic evidence (zero weight, all-missing genotypes, or
  zero safe reference siblings after reference checking) are now
  consistently classified as `duo_no_ref_sib` (`1P+0O`), held
  non-bindable (`assignment_ready = FALSE`,
  `qualification_tier = "PARENT_OFFSPRING_EVIDENCE"`), and rejected with
  `single_parent_without_offspring_evidence;` across both checked and
  unchecked assignment paths. Conversely, genuine `1P+1O` families
  authorised under `allow_unverified_parents = TRUE` (`PASS_UNVERIFIED`)
  now retain their safe reference sibling during assignment scoring
  instead of dropping to `1P+0O`.

- The macOS package check no longer reports an install warning from an
  unused internal kernel helper that Apple clang 21 flags with
  `-Wunused-function`; the helper had been dead code since the
  identifier decoupling refactor. Builds without OpenMP no longer emit
  an unused-variable warning from the native pair kernel.

- `R CMD build` from a working tree with rendered vignette artifacts no
  longer includes stale `vignettes/*.html` files in the tarball.

### Assignment summaries

- `summary(fit)$reference_audit` reports reference-check convergence and
  separates PASS, readiness at the check and actual scoring by family
  ID. It leaves assignment decisions and exported tables unchanged.

### Documentation

- Clarified single-parent full-sib versus same-side half-sib
  identifiability, `mating_system` (`allow_sire_reuse` /
  `allow_dam_reuse`) semantics, `SINGLE_PARENT_DEGENERATE_EXEMPT`,
  `resolution_gap_log_bf`, `shared_parent_unresolved;`, and `1P+1O`
  co-clustering (`SPC`) in
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
  [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md),
  and the sparse-families vignette.

## Changes in version 1.0.0

sibswift 1.0.0 is the first stable major release of the established
registered- family assignment, candidate parent-pair discovery, and
offspring-only reconstruction workflows.

This release reduces redundant computation and memory use in reference
checks, parent-pair discovery, and sibling reconstruction. Public
interfaces and assignment rules are unchanged. The gains are
workload-dependent: the largest improvements occur with many families,
retained cross candidates, or dense marker panels; they are not a
uniform speedup of every complete workflow.

### Performance

- Reference parent-candidate grids now encode each distinct parent ID
  once per vectorized key operation instead of twice per candidate row.
  Candidate table contents, key ordering, duplicate handling and
  reference-check decisions are unchanged.

- Parent equivalence grouping now uses fixed-size numeric fingerprints,
  exact comparisons within each fingerprint bucket, and union-find
  connected components instead of comparing every family pair. This
  avoids retaining marker-length hexadecimal genotype keys.
  Non-transitive links, `EQ` identifiers, signed zero, and `NA`/`NaN`
  handling are unchanged.

- Reference-sibling leave-one-out scoring now uses array-indexed
  subtraction and hoisted marker invariants. State normalization,
  predictive probabilities, and floating-point accumulation order are
  unchanged.

- Parent-candidate scoring and zero-parent searches now reuse per-parent
  genotype encodings. The native usage-mask kernel reads those encodings
  directly instead of allocating one R index vector per candidate pair;
  per-block scoring keeps its bounded index construction, and the
  explicit pure-R backend retains the scalar reference. Scores and
  candidate order are unchanged.

- Bounded cross-candidate state absorption now uses the native top-k
  kernel with per-test integer family-ID ranks instead of sorting each
  test individual in R or constructing string-ID matrices. Offsets are
  applied only to selected scores, deferred conflicts do not allocate
  all-missing block matrices, and finite row maxima use a native scan.
  Alternative payloads reuse the same slot mapping. Candidate order,
  tie-breaking, missing-value handling and assignment results are
  unchanged; the explicit pure-R backend retains its scalar reference
  implementation.

- Screened cross calibration now evaluates relationship alternatives
  only for tests that actually retain each candidate in the top-k slots,
  rather than scoring the full test cohort for every candidate. Retained
  values, empty slots, candidate order and assignment decisions are
  unchanged.

- CSO/SPC pairwise relationship checks and cluster leave-one-out scores
  now share the existing lazy per-marker static tables within each
  cluster-check stage. Previously, every pair rebuilt the same
  genotype-emission tables. Missing-marker handling, floating-point
  results and assignment decisions are unchanged.

- The lazy sibling static cache now retains only the reused log tables.
  Four construction-time objects are recomputed only on the
  parent-observation or dam paths that still consume them.
  Parent-state-only paths recompute just the prior and emission, not
  unused background or offspring probability objects. A fully populated
  55,000-marker cache uses 33.7% less object memory, with unchanged
  numerical results.

### Bug fixes

- Parent-equivalence fingerprint buckets now add links only for exact
  genotype matches. Parent-ID links are already connected separately, so
  ID-then-genotype chains are preserved even when fingerprints collide.

- Parallel workers now receive the caller’s `options(matprod)` and
  `options(sibswift.candidate_batch)` on every dispatch, including when
  a PSOCK cluster is reused. Previously, PSOCK workers used their own
  defaults, which could produce last-bit differences in reference-check
  results compared with serial execution when the caller selected
  internal matrix products. Backend selection, default settings and
  assignment rules are unchanged.

## Changes in version 0.9.1

### Bug fixes

- The R implementation of binary split scoring in
  [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  no longer uses a BLAS matrix product for its count-weighted log sums.
  It now computes the four products per marker and sums them in a fixed
  order, the same values the native split kernel reads from its lookup
  table. The two implementations now agree bit for bit on one machine
  whatever the BLAS library, its kernel choice, or `options(matprod)`.
  Previously, some OpenBLAS kernels rounded the last columns of a matrix
  product differently, so the R and native split log-likelihoods could
  differ in the last bit.
- The native family model used by
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
  [`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
  and
  [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
  no longer calls the BLAS routine `dgemv` for the offspring genotype
  distribution. The R and native implementations both use three products
  per genotype summed in a fixed order, so the native stage matches the
  R implementation under every `options(matprod)` setting.
- Split log-likelihoods and offspring predictive probabilities can
  differ from 0.9.0 in the last bit. Decisions change only for a split
  or individual exactly at a threshold or tie.

## Changes in version 0.9.0

### Mendelian conflict review

[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
and
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
flag excess conflict by default. Flagged discovery candidates remain
visible as `CANDIDATE` with `review_reason = "CONFLICT_EXCESS"`. They
contribute no clean support and supply no links to the provisional
pedigree export. A flagged registered assignment retains its family. The
marker-specific check uses a trio Poisson tail and a conservative duo
tail bound. A diagnostic trio error estimate can adjust for higher
conflict across a batch. The supplied `error_rate` continues to control
the likelihood model.

Final registered and latent-parent assignments are reviewed against
their actual observed parents, including duo fallbacks for wholly
missing parental calls. CSO/SPC rows without a recorded parent carry
missing final-binding diagnostics rather than a discarded candidate’s
flag. All conflict modes return the four assignment diagnostic columns
in a stable order. Numeric ceilings cover duos, are recorded as
`fixed_ceiling`, and leave tail-only fields missing. Conflict refusals
are distinct from X-scope refusals and preserve existing reason tokens.

Discovery summaries count only clean candidates in `n_candidate` and
report `n_flagged_candidate` separately. Reason exports include
`CONFLICT_EXCESS`, and provisional pedigree output retains source-native
`evidence_status` while omitting parent links for flagged candidates.

| Conflict policy | Discovery argument or assignment control entry |
|----|----|
| Flag for review (default) | `conflict_action = "flag"` |
| Reject flagged results | `conflict_action = "reject"` |
| Skip the additional check | `conflict_action = "off"` |
| Apply a fixed rejection ceiling | Numeric `max_conflict` |

`max_conflict` defaults to `NULL`. To reproduce the exact historical
0.8.0 thresholds, run that release.

Single-parent discovery now requires `population_af` from the relevant
breeding population. With sparse markers, an otherwise plausible parent
can remain uncertain.

### Sibship reconstruction

[`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
accepts a scalar `error_rate` and records the assumed value. The default
remains 0.01. Confirmation evaluates repeated settings once. The native
pair and split kernels accept every documented error rate because they
receive precomputed emission tables. Calculations outside the remaining
native input contract use the corresponding R implementations and report
the reason.

The R implementation and the native kernel now compute pair likelihoods
from the same per-marker genotype-code tables. These tables use only
elementwise arithmetic, so the results no longer depend on the BLAS
library, BLAS thread count, matrix shape, or `options(matprod)`. This
fixes mismatches between the two implementations under multithreaded
OpenBLAS. Pair log-likelihoods can differ from 0.8.0 in the last bits,
so a pair exactly at a decision threshold may be classified differently.

Binary split searches treat description-length differences within a
small floating-point tolerance as ties, retaining the first enumerated
split in both the R and native implementations. This avoids inconsistent
split membership when BLAS rounding differs across platforms.

## Changes in version 0.8.0

### Breaking changes

1.  **Default genotype error rate**: When `error_rate` is omitted, the
    unified genotype interpretation model now uses `0.01` instead of
    `0.001`. This applies to
    [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
    [`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
    [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
    in both pair and single-parent modes,
    [`parentage_log_likelihood()`](https://luansheng.github.io/sibswift/reference/parentage_log_likelihood.md),
    [`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md),
    and
    [`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md),
    plus their internal predictive entry points. An explicit
    `error_rate` is used unchanged, and a `reference_check` object
    continues to supply its frozen rate when
    [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
    omits the argument.
    [`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)
    keeps its `0.001` data-generation default. Callers that need the
    previous default must pass `error_rate = 0.001` explicitly.

2.  **Reconstruction genotype-error default**:
    [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
    now uses `e = 0.01` for its genotype-error emission and keeps
    `delta = 0.001` for dropout. It has no `error_rate` argument. The
    compiled pair and split kernels admit `e = 0.01` at the certified
    `delta = 0.001` and finite floor; other error-grid values continue
    on the documented pure-R path. The seven-cell sensitivity grid keeps
    its `e` upper bound at `0.01`.

### Bug fixes

1.  **Bounded posterior X eligibility**: The bounded posterior pass now
    reapplies the same per-block absolute/relative gate as the full
    decision matrix before accumulating X weights. Previously a
    gated-out near-best X candidate could still enter the bounded
    posterior, so `top1_posterior` differed between the full and bounded
    layouts. The gate is recomputed per block; no complete
    test-by-candidate eligibility matrix is stored.

2.  **Native pair tail-column exactness**: The compiled pair kernel now
    also writes the directed tail columns from a padded right-window
    `tcrossprod`, then writes the tail rows last. Some BLAS kernels (for
    example the OpenBLAS HASWELL/NEHALEM and AVX512 profiles) round a
    tail column and its transposed row differently, so the previous
    row-only compensation left 1-ulp column differences. The pure-R
    reference and the C++ kernel are unchanged; the added work is O(n x
    tail) with tail at most 15, not a full n x n rebuild. Floor-hit
    correction remains row-only and is not applied twice at row/column
    intersections.

### Improvements

1.  **Single-parent discovery**:
    [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
    gains `parent_role = c("pair", "dam", "sire")`. With `"dam"` or
    `"sire"`, every usable candidate of that role is scored as one
    candidate against each test individual, with the other parent
    treated as unsampled and drawn from the population allele
    frequencies; the catalog then needs no candidate of the other role.
    This covers a genotyped dam roster whose sires were never genotyped.
    The same complete scan, `log_n` multiplicity correction and absolute
    evidence checks apply to the leading raw Bayes-factor candidate.
    Relationship alternatives for retained candidates include first- or
    second-degree relatives of the true parent and a full sib of the
    test individual (new reason `offspring_full_sib_like`). The conflict
    check evaluates opposite homozygotes using the error rates and
    marker overlap of each parent-offspring comparison. A catalog with
    only one usable parent requires supplied allele frequencies.
    Candidate IDs are `DAM:<dam_id>` or `SIRE:<sire_id>`, the unsearched
    parent ID is `NA`, and `params$parent_role`, the summary, the
    printed header and `run_summary.csv` record the searched role. With
    the same explicit `error_rate` and other parameters, the default
    `"pair"` search and its results are unchanged. Single-parent
    discovery does not separate full sibs from half sibs that share the
    candidate; use
    [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
    for that.

## Changes in version 0.7.1

The CRAN submission runs a representative subset of tests within CRAN’s
time and process limits. Local and CI runs retain the full suite.

### Documentation

1.  **Workflow-oriented README**: The README now presents the
    registered-family, candidate parent-pair, and offspring-only
    workflows with a shared diagram, a verified performance table linked
    to the benchmark vignette, and a shared-sire quick start that runs
    all three workflows.

2.  **Installation and citation**: The README and Getting Started
    tutorial point to the current GitHub release and the online
    documentation site. No public API or numerical behavior changed.

## Changes in version 0.7.0

### Improvements

1.  **Individual pedigree export**:
    [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
    converts reconstruction, candidate-discovery and reference-check
    results to a common individual-parent table while retaining their
    distinct evidence levels. Reconstruction exports deterministic short
    anonymous FS parents such as `P000001`, with an optional short batch
    prefix; typed parent IDs are never rewritten. Discovery requires
    explicit provisional export; reference checks retain original
    registered relationships without misattributing permuted audits.
    [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
    writes `individual_pedigree.csv`, using `0` for missing parent IDs
    in CSV while the R object continues to use `NA`.

## Changes in version 0.6.0

### Breaking changes

1.  **Backend values**: The numerical `backend` argument, the
    [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
    `control$backend` entry, and the `sibswift.score_backend` and
    `sibswift.candidate_kernel` options now accept only `"cpp"` and
    `"R"`; the default is `"cpp"`. The previous `"auto"` value was
    removed, and passing `"auto"` (for example
    `control = list(backend = "auto")`) now stops with an error. Replace
    it with `"cpp"`, which requires the compiled kernel exactly as
    `"auto"` did. `"R"` remains the pure-R numerical reference.
    `sibswift.parallel_backend` and `sibswift.h3_family_model` keep
    their own `"auto"` values, which select a platform backend or the
    default native stage.

2.  **FS input-contract fallback**: `"cpp"` keeps the former `"auto"`
    behavior for
    [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md).
    The compiled pair and split kernels accept at most 100000 markers,
    the default error grid and floor, and an individual count within the
    native layout. An input outside that contract no longer aborts under
    an explicit `control$backend = "cpp"`: the affected component runs
    the pure-R reference, which can take orders of magnitude longer on
    larger panels, and the call warns once per component. The reason is
    recorded in `params$native_status$components`, whose `dispatch` is
    `"R"` when the component made no native call. Use
    `control = list(backend = "R")` to select the pure-R path
    deliberately.

### Improvements

1.  **FS pair scoring and parallel workers**: Native whole-cohort pair
    scoring removes serializing `volatile` accumulators, computes four
    independent pairs together, and uses optional OpenMP row parallelism
    without changing each pair’s floating-point summation order.
    `n_cores` now also bounds these pair-scoring threads; non-OpenMP
    builds and worker processes use one thread, and
    `params$fs_pair_threads` records the resolved count. The actual
    closure worker count is still bounded by closure tasks and the
    selected backend, and remains 1 when there is no closure work. PSOCK
    workers resolve the same native component selection as the calling
    process instead of depending on a forked native pointer. Coordinate
    prefetch remains on the calling process because its refinement
    payload is larger than the transfer it would save over PSOCK.

2.  **FS refinement reuse**: Greedy family refinement now reuses family
    likelihoods across steps, preserves the original left-fold summation
    order through shared prefixes, scans candidate pairs in vectorized
    blocks, and preallocates its path. Average-linkage candidates share
    one clustering tree and cache repeated groups across cuts. The
    accepted families, candidate order, path, and numerical results are
    unchanged.

3.  **FS stage-1 and relation construction**: Stage 1 retains only the
    best historical membership state, reuses the selected merge
    likelihood, avoids whole-vector copies, and preallocates history and
    screened-edge additions. Full pair indices and relation labels are
    now constructed only for `pairs = "all"`; other output modes derive
    the same HS membership and group tables in linear time, preserving
    group row order and the data-frame serialization of the HS group
    table. Search decisions, evaluation budgets, pair ordering, and
    public results are unchanged.

## Changes in version 0.5.0

### Breaking changes

1.  **Assignment controls**: Decision thresholds, special-evidence
    switches, sparse-family checks, and matrix storage are now supplied
    through the validated `control` list in
    [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).
    The experimental `refinement`, `composite_score()`, and
    `sibswift_prototype_score()` interfaces were removed without
    compatibility aliases.

2.  **Reconstruction interface**:
    [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
    replaces the earlier experimental reconstruction interface. The old
    mating-system declaration, `"confirmed"` pair mode, and
    closure-policy controls were removed before release.

3.  **Public function names**: Fifteen exported functions were renamed
    so that the public API describes the breeding and pedigree task
    rather than repeating the package name. The old names are no longer
    exported and no compatibility aliases are provided. S3 class names
    and result structures are unchanged.

    | Old name | New name |
    |----|----|
    | `sibswift_assign()` | [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md) |
    | `sibswift_check_references()` | [`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md) |
    | `sibswift_detect_mode()` | [`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md) |
    | `sibswift_discover_parent_pairs()` | [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md) |
    | `sibswift_estimate_marker_error()` | [`estimate_marker_error()`](https://luansheng.github.io/sibswift/reference/estimate_marker_error.md) |
    | `sibswift_output_dictionary()` | [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md) |
    | `sibswift_parent_likelihood()` | [`parentage_log_likelihood()`](https://luansheng.github.io/sibswift/reference/parentage_log_likelihood.md) |
    | `sibswift_parent_repair()` | [`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md) |
    | `sibswift_preflight()` | [`assignment_preflight()`](https://luansheng.github.io/sibswift/reference/assignment_preflight.md) |
    | `sibswift_reconstruct_sibs()` | [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md) |
    | `sibswift_ref_sib_trust()` | [`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md) |
    | `sibswift_unknown_likelihood_ratio()` | [`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md) |
    | `simulate_sibswift_data()` | [`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md) |
    | `validate_sibswift_result()` | [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md) |
    | `write_sibswift_results()` | [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md) |

4.  **Native C++ backends are required by default**: `"auto"` now means
    “require the compiled implementation”, not “use R when native is
    unavailable”. Candidate scoring, ordinary score kernels, FS
    reduction/pair/split, and H3 `"auto"` stop with a toolchain-oriented
    error when the required symbol or safe build is missing. Explicit
    `"R"` settings and component options remain the pure-R numerical
    reference. After the three-platform numerical matrix passed, H3 now
    defaults to `"auto"`; its native request never falls back to R. The
    package still loads without the native kernels; only the affected
    core analysis stops.

### New features

1.  **Offspring-only reconstruction**: Added
    [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
    for anonymous full-sib and direction-independent, block-inferred
    shared-parent groups. Results include individual membership, FS and
    HS group tables, diagnostics, and optional FS, FS/HS, all-pair, or
    no pair tables.

2.  **Result access and export**: Assignment and reconstruction results
    have a versioned structure and package-version record. Typed
    [`summary()`](https://rdrr.io/r/base/summary.html) methods,
    [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md),
    UTF-8 CSV export, and
    [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
    support inspection and reporting.

3.  **Strict genotype reading**: `read_genotype(strict = TRUE)`
    preserves identifiers and rejects malformed records instead of
    converting invalid values to missing genotypes. The legacy mode now
    warns before masking invalid dosages; both modes handle UTF-8 and
    legacy Latin-1 identifiers.

4.  **Discovery result contract**: `sibswift_parent_pair_discovery`
    results now have a versioned structure, a typed
    [`summary()`](https://rdrr.io/r/base/summary.html)/[`print()`](https://rdrr.io/r/base/print.html)
    layer,
    [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)
    coverage, CSV export through
    [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md),
    and
    [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
    entries. `CANDIDATE` and `UNCERTAIN` remain discovery statuses, not
    assignments or pedigree confirmation; the discovery calculation and
    candidate ranking are unchanged.

### Improvements

1.  **IBS terminology**: Reference-sibling similarity is exposed as
    [`ref_sib_ibs()`](https://luansheng.github.io/sibswift/reference/ref_sib_ibs.md)
    and stored in `ibs_matrix`. The values are IBS similarity, not
    kinship coefficients; their numerical meaning is unchanged.

2.  **Native backend selection**: Automatic mode requires the compiled
    native implementation and stops with toolchain guidance when the
    symbol or safe build is unavailable. Explicit `"R"` remains the
    pure-R reference. R/C++ numerical parity is exercised in the test
    suite rather than by runtime admission probes. FS reduction, split
    and pair admission no longer requires an x86_64 Linux/glibc
    platform, a Clang rejection, a fixed long-double width,
    `dlsym()`/`dladdr()`, a BLAS provider identity, a runtime `dgemm`
    comparison, or a runtime floating-point state check.

3.  **Reconstruction controls**: `control$split_exact_max` separately
    bounds exhaustive binary splitting during family refinement, while
    `control$exact_max` retains its distinct family-partition limit.

4.  **Candidate kernel dispatch**: The candidate-scoring C++ kernel now
    follows the classic R package pattern. It is called when its native
    symbol is loaded and the package was compiled without relaxed
    floating-point settings; ordinary scoring no longer runs numerical
    probes, reads the shared-library path or metadata, or reads
    floating-point control state. The package no longer writes or reads
    candidate/H3 install records, and installation uses R’s default
    shared-library handling. The single-candidate and batch entries are
    still compared with R’s own
    [`colSums()`](https://rdrr.io/r/base/colSums.html) byte for byte in
    the test suite. Both `"auto"` and `"cpp"` stop when the symbol or
    safe build is unavailable; `"R"` remains the silent pure-R
    reference. `native_status$candidate` reports `requested`,
    `dispatch`, `eligible`, `batch_eligible`, symbol and build-safety
    flags, reason, and run-scoped call counts; querying it neither
    prompts nor changes counts.

5.  **H3 family-model dispatch**: H3 now calls its native entry when the
    symbol is loaded, the build is floating-point safe, and the input
    dimensions are legal. It no longer runs numerical probes, reads
    `matprod` or BLAS state, re-checks floating-point controls during
    construction, or reads an install record. The first stage, reused
    base blocks, the second stage and P13 are compared with the pure R
    reference in the test suite, including different `matprod` values.
    `"auto"`, `"assembly"` and `"full"` all stop with an error when the
    native path is unavailable; `"auto"` no longer falls back to R.
    `native_status$h3` reports `requested`, `dispatch`, `eligible`,
    symbol and build-safety flags, reason, and run-scoped build
    counters. The default is `"auto"` after the three-platform numerical
    matrix passed.

6.  **FS component admission and status**: Reconstruction requires the
    native reduction, pair and split kernels under `"auto"`. All three
    checks are evaluated and a missing or unsafe component stops the
    call with every unavailable component named. Explicit `"R"` selects
    the pure-R reference. `native_status` reports each component’s
    eligibility, reason, dispatch and actual call count without exposing
    runtime numerical-probe verdicts.

7.  **FS parallel workers**: `n_cores` accepts any positive whole
    number; the actual worker count is bounded by closure tasks and the
    selected backend, and remains 1 when there is no closure work. PSOCK
    workers resolve the same native component selection as the calling
    process instead of depending on a forked native pointer. Coordinate
    prefetch remains on the calling process because its refinement
    payload is larger than the transfer it would save over PSOCK.

8.  **Readable summaries and export preflight**: printing an assignment
    summary now shows compact numeric lines instead of raw list
    structures.
    [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
    checks every export table before writing the first CSV, so a later
    invalid table cannot leave an earlier partial export.

9.  **Zero-error diagnostics**: parent-pair discovery warns when
    `error_rate = 0`. Zero-probability observations can produce `-Inf`,
    `Inf` or `NA` gap diagnostics; these are arithmetic boundary values,
    not posterior probabilities. Documentation explains the distinction.

10. **Duplicate-screening limits**: preflight duplicate screening now
    records `DUPLICATE_PANEL_TOO_SHORT` when the panel is smaller than
    `min_duplicate_markers`, and `DUPLICATE_FINGERPRINT_MISSING_PATTERN`
    when missing calls affect the fingerprint. Both are INFO issues; the
    normal candidate table and status are unchanged, but an empty
    `duplicate_candidates` table is not presented as proof of no
    duplicates. The algorithm and threshold are unchanged.

11. **Native error guidance**: assignment and discovery errors now print
    the complete pure-R recipe: `backend = "R"` together with
    `options(sibswift.candidate_kernel = "R", sibswift.score_backend = "R", sibswift.h3_family_model = "r")`,
    so an unavailable native build does not require three separate
    option discoveries. H3 input-contract failures with empty axes or
    unaddressable dimensions now name the supported input and the
    explicit `"r"` option instead of suggesting a toolchain reinstall.
    The three-component FS admission is unchanged, including for
    `pairs = "none"`, and is now stated in the documentation.

12. **H3 ordinary build dispatch**: the H3 native family-model entry now
    also runs for builds that do not carry the reference-check cache.
    The cached and ordinary builds share the same input assembly and
    numerical kernel; the ordinary public predictive path and
    registered-cross scoring path are compared with the pure-R reference
    in the test suite, including optional model fields and both
    `matprod` settings. The H3 default is `"auto"` after completion of
    the three-platform numerical matrix.

13. **Internal organization**: Reference-check, cross-block and
    predictive code were split into focused modules without changing the
    public API or numerical paths. Three obsolete internal `joint_*`
    helpers were removed from the native translation unit.

### Bug fixes

1.  **Single-parent records without offspring evidence**: A scored
    `1P+0O` record now receives the specific
    `single_parent_without_offspring_evidence` rejection reason. A
    strict run without eligible references can instead report
    `no_eligible_reference`; neither case identifies a full-sib family.

2.  **Frequency backgrounds**:
    [`parentage_log_likelihood()`](https://luansheng.github.io/sibswift/reference/parentage_log_likelihood.md)
    no longer uses test individuals to estimate a missing
    population-frequency background. It now requires external
    frequencies when no non-test records are available.

3.  **Native reliability**: Native entry points now translate C++
    exceptions and allocation failures into controlled R errors,
    validate array and index inputs, and handle interrupts without
    attempting a late duplicate R computation. Public results and model
    formulas are unchanged.

4.  **QC empty results**:
    [`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md)
    now stops when every individual would be removed, instead of
    returning a zero-row genotype matrix as a successful result.

5.  **Marker-error inputs**:
    [`estimate_marker_error()`](https://luansheng.github.io/sibswift/reference/estimate_marker_error.md)
    rejects duplicate parent-family rows, duplicate reference-sibling
    IDs, factor ID columns and a supplied `population_af` that
    contradicts observed reference dosages at `0/1` boundaries. These
    records are no longer counted twice or interpreted through factor
    integer codes.

6.  **Scoring and interval boundaries**:
    [`mendelian_conflict()`](https://luansheng.github.io/sibswift/reference/mendelian_conflict.md)
    and
    [`ref_sib_ibs()`](https://luansheng.github.io/sibswift/reference/ref_sib_ibs.md)
    reject missing or duplicate `test_ids`; the Wilson calibration
    interval rejects `confidence >= 1`.

7.  **Windows check compatibility**: FS stage-1 fixture comparisons keep
    every structural, group, evaluation and round field exact, with a
    documented 64-ULP contract for `DL` and `curve_DL` values that can
    differ through platform libm/summation. Native FS reduction and
    split calls use registered string entries rather than raw pointers.
    The README license link now targets the official GPL-3 text.

8.  **macOS check compatibility**: The FS strict-floating-point probe is
    a recursive Make variable, so it expands after R supplies `CXX`; the
    probe result and `FS_FUSED_STRICT_BUILD=1` are applied to all three
    FS objects. Coordinate fixture comparisons keep blocks, moves,
    decisions, stop reason and final `DL` exact, with a documented
    128-ULP contract only for each move’s intermediate `delta`. The
    platform acceptance runner sets `NOT_CRAN=true` and allows only
    documented platform-inapplicable skips.

9.  **macOS parallel workers**: The fork backend is unavailable on macOS
    because a forked R child can crash when Accelerate starts BLAS
    worker threads. `"auto"` now uses PSOCK there, while an explicit
    `"fork"` request stops before starting workers. Serial results,
    PSOCK results and all family decisions are unchanged.

### Performance

1.  **Larger offspring-only analyses**: Reconstruction no longer applies
    a fixed 9,999-individual ceiling or a default 8 GiB working-memory
    budget. `control$max_individuals` is an optional user cap, and
    `control$working_bytes` is an optional byte budget. When both are
    omitted, the capacity estimate still checks R vector lengths and
    arithmetic overflow, but no fixed development-machine budget is
    applied. A finite budget still stops a request before the estimated
    working set exceeds it. Removing the default budget does not reduce
    the estimated memory requirement: internal pair matrices and the
    pair index remain quadratic in the number of individuals.
    Output-size checks occur before large public pair tables are
    allocated, and large temporary matrices are released earlier.

2.  **Screened search**: `control$search = "screened"` provides a
    reduced candidate search using the same scores and confirmation
    rules. The default `"unscreened"` path remains available; neither
    setting guarantees enumeration of every possible pedigree.

3.  **Reduced redundant computation**: Stage 1 reuses unchanged scores
    and maintains active edges efficiently, while coordinate search
    reuses independent calculations only within a fixed candidate state.
    Optional native acceleration and bounded worker requests are also
    available.

### Documentation

1.  **User documentation**: Rewrote the README and aligned `DESCRIPTION`
    with the three current workflows. Tutorials cover data preparation,
    reference checking, candidate-parent discovery, offspring-only
    reconstruction, performance, and result export.

2.  **Interpretation limits**: Documentation now states explicitly that
    FS groups are model-accepted rather than independently confirmed
    pedigrees, and that HS groups and pair rows are block-inferred
    rather than independent pair-level half-sib tests. Input assumptions
    and unresolved states are also explained.

3.  **Boundary and API status**: README, Roxygen and tutorials now
    describe `NA` versus `NaN`, scalar `population_af` behaviour,
    zero-error `-Inf`/`Inf`/ `NA` diagnostics, the QC empty-result
    error, duplicate-ID rejection, the `confidence < 1` interval rule,
    and the current typed-summary API boundary. `tau_unsampled_bf` is
    explicitly marked as an uncalibrated development placeholder.

4.  **Platform matrix**: README and the performance tutorial list only
    actually exercised platforms. Linux x86_64 has focused development
    tests; macOS arm64 and Windows are not marked as passed for this
    candidate.

### License

1.  **GPL-3**: Changed the package license from MIT to GPL-3, matching
    `visPedigree`. The package is licensed under GPL-3.

## Changes in version 0.4.0

### Breaking changes

The concept formerly called a sibling anchor is now a **reference
sibling** (`ref_sib`), a genotyped offspring with a trusted registered
family label used as a reference for its family. This is a clean break:
the old names are removed, and no backward-compatible aliases are
provided.

| Old | New |
|----|----|
| `read_anchors()` | [`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md) |
| `anchor_kinship()` | [`ref_sib_ibs()`](https://luansheng.github.io/sibswift/reference/ref_sib_ibs.md) |
| `sibswift_anchor_trust()` | `sibswift_ref_sib_trust()` |
| argument `anchors` | argument `ref_sibs` |
| `simulate_sibswift_data(n_anchors_per_family = )` | `simulate_sibswift_data(n_ref_sibs_per_family = )` |
| `simulate_sibswift_data(anchor_mislabel_rate = )` | `simulate_sibswift_data(ref_sib_mislabel_rate = )` |
| result element `sim$anchors` | result element `sim$ref_sibs` |
| result element `sim$true_anchor_labels` | result element `sim$true_ref_sib_labels` |
| result element `check$anchors` | result element `check$ref_sibs` |
| `anchor_contamination` | `ref_sib_contamination` |
| `anchor_mislabel_prior` | `ref_sib_mislabel_prior` |
| `tau_anchor_bf` | `tau_ref_sib_bf` |
| `tau_anchor_gap_bf` | `tau_ref_sib_gap_bf` |
| `min_anchor_posterior` | `min_ref_sib_posterior` |
| `min_anchor_peers` | `min_ref_sib_peers` |
| field `anchors` | field `ref_sibs` |
| `scoring_anchors` | `scoring_ref_sibs` |
| `raw_anchors` | `raw_ref_sibs` |
| `checked_anchors` | `checked_ref_sibs` |
| `anchor_log_bf_matrix` | `ref_sib_log_bf_matrix` |
| `anchor_effective_marker_count` | `ref_sib_effective_marker_count` |
| `n_confirmed_anchors` | `n_confirmed_ref_sibs` |
| `n_flagged_anchors` | `n_flagged_ref_sibs` |
| S3 class `sibswift_anchors` | S3 class `sibswift_ref_sibs` |
| mode `trio_anchor` | mode `trio_ref_sib` |
| mode `duo_anchor` | mode `duo_ref_sib` |
| mode `sibling_anchor` | mode `ref_sib_only` |
| mode `trio_no_anchor` | mode `trio_no_ref_sib` |
| mode `duo_no_anchor` | mode `duo_no_ref_sib` |
| display `trio+anchor` | display `trio+ref_sib` |
| display `duo+anchor` | display `duo+ref_sib` |
| display `sibling-anchor` | display `ref_sib-only` |

## Changes in version 0.3.0

### Breaking changes

- The package is renamed from `aapa` to `sibswift`. Exported functions
  use the `sibswift_` prefix (`aapa_assign()` is now
  `sibswift_assign()`), and `simulate_aapa_data()` is now
  `simulate_sibswift_data()`.
- Public result and condition classes use the `sibswift_` prefix, for
  example `sibswift_result`, `sibswift_candidate_parents`, and
  `sibswift_parent_pairs_exceeded`.
- Option names move from `aapa.*` to `sibswift.*`, for example
  `aapa.parallel_backend` is now `sibswift.parallel_backend`.
- The persisted proof-record format tokens and the `AAPA_*` benchmark
  environment variables keep their historical spelling. They are
  evidence interfaces, not package identifiers.
- The reference-check entry point is now `sibswift_check_references()`
  (formerly `aapa_audit_references()`), and its result class is now
  `sibswift_reference_check`. The `reference_audit` argument and result
  field are now `reference_check`.

### New features

- New `sibswift_discover_parent_pairs()` exposes the existing sibswift-X
  candidate-pair kernel when only a genotyped candidate-parent roster
  and test offspring are available. It requires neither registered
  families nor anchors and leaves the zero-registration error and
  default X behavior of `sibswift_assign()` unchanged.
- The new `sibswift_parent_pair_discovery` result reports concrete sire
  and dam IDs, complete-search top-k, pair and relationship evidence,
  Mendelian conflict, descriptive cohort support, and `CANDIDATE` or
  `UNCERTAIN` status. It never creates a registered `family_id` or
  claims independent confirmation.
- Full and bounded layouts use the same candidate generation, scoring,
  blocking, and decision code. The bounded layout retains all
  decision-bearing summaries without the full test-by-candidate
  matrices. The public entry point always performs a complete search and
  has no `screened` mode.
- When `population_af = NULL`, frequencies are estimated only from
  candidate parents, never from test offspring or unrelated genotype
  rows. Small or incompletely observed frequency references produce
  explicit warnings.
- `log(n_examined)` remains a conservative pair-gap correction, not
  calibrated false-proposal control. Clean discovery does not
  independently validate each parent or replace a calibrated final
  parent-pair assignment.

### Improvements

- X proposals in `sibswift_assign()` and zero-registration discovery now
  share a conflict limit calibrated from `error_rate` and the robust
  cohort distribution of best-pair conflict rates.
  `sibswift_discover_parent_pairs()` defaults `max_conflict = NULL`; a
  numeric value overrides the calibration.
- Candidate pairs are compared with the unsampled background,
  one-parent-unsampled alternatives, and IBD-marginalized first- and
  second-degree relative alternatives. A close relative of an off-roster
  true parent is now reported as `UNCERTAIN` / non-clean instead of a
  clean `CANDIDATE` or `new_mating_candidate`.
- Relative and one-parent alternatives are evaluated even when a parent
  has only a few observed calls. Sparse parental coverage no longer
  suppresses the alternatives and cannot produce a clean `CANDIDATE`;
  such pairs stay `UNCERTAIN`. Conflict calibration excludes markers
  that cannot contribute to a test-parent conflict statistic.
- Threshold-constrained selection chooses the best pair that passes the
  absolute evidence, coverage, conflict, and relationship checks. If no
  pair passes, the raw leader is retained for inspection and the result
  stays non-clean.
- On large scans, relative likelihoods are evaluated only for
  candidate-test cells that pass the cheap absolute gates; small
  candidate sets retain complete diagnostics. Registered-family
  decisions and serial defaults are unchanged.
- Remaining limitation: a candidate that is genetically
  indistinguishable from the absent true parent at the observed markers
  (for example, an identical on-roster genotype copy) can still pass as
  `CANDIDATE`; genotype-only inference cannot detect the substitution.
  Verify parent identity and roster uniqueness independently.

## Changes in version 0.2.0 (historical package name: aapa)

This release note covers the stable registered-family workflow. The
development branch keeps the complete history of experimental work; that
history is not repeated here.

### Input and API hardening

- File readers preserve IDs as character strings, including leading
  zeros. Non-integer or out-of-range dosages are converted to `NA` with
  a warning before integer storage; they are never silently truncated.
- [`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md)
  accepts missing parents using `NA` IDs and marker-named all-`NA`
  genotype vectors. Candidate catalogs exclude unavailable parents, and
  default test selection excludes the candidate-parent roster.
- Public genotype entry points apply consistent ID, marker, and dosage
  checks.
- `composite_score()` aligns matrices by individual and family IDs even
  when their dimensions already match.
- Parent-pair keys distinguish reserved characters and missing IDs, and
  use locale-independent ordering so distinct matings cannot merge
  across systems.
- Package tests use ASCII-only fixture IDs.

### Stable release scope

- `aapa_assign()` provides the Static registered-family assignment path.
  The public decision is made from frozen parent and anchor evidence,
  and every test individual receives an explicit `ASSIGNED` or `REJECT`
  result.
- `aapa_audit_references()` audits parent records, anchor labels, and
  family identifiability before assignment. `aapa_preflight()`,
  `aapa_estimate_marker_error()`, and
  [`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md)
  cover input checks, marker-error estimation, and quality control.
- The evidence model covers complete-parent, single-parent,
  sibling-anchor, and parent-only family records. Full-sib assignments
  are compared with paternal-half-sib, maternal-half-sib, and
  unsampled-family alternatives.
- A candidate-parent catalog may be supplied through
  [`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
  and `aapa_assign(candidate_parents = ...)`. Unregistered sire-by-dam
  combinations are reported as new-cross (X) diagnostics; they never
  become registered family labels.
- A zero-parent family with exactly one typed candidate parent can
  produce a latent-parent (L) diagnostic node. The node stays bound to
  the existing zero-parent family and does not create a new registered
  label.
- `cluster_self_only = TRUE` supports zero-parent, single-anchor
  families with cluster-self-only evidence.
  `single_parent_cluster_check = TRUE` supports one-parent, one-anchor
  families whose assigned tests must co-cluster.
- The result object keeps candidate-level evidence in `topk`, assignment
  decisions in `assignment`, and candidate summaries in
  `new_mating_candidates` and `latent_parent_nodes`.

### Migration from the development branch

- Use `refinement = "none"` for all stable analyses. Raw Joint
  refinement is a development-branch feature and is not part of this
  release. Calls with `refinement = "joint"` or a non-`NULL`
  `refinement_control` stop with an error that identifies
  `develop/joint-and-reconstruction`; they never fall back to Static
  assignment silently.
- The offspring-only discovery entry point (`aapa_reconstruct()`) is not
  part of this release. Stable assignment requires registered parents,
  sibling anchors, or both.
- Audits built with a candidate catalog must be reused with that same
  catalog. Passing the audit without `candidate_parents`, or pairing it
  with a different catalog, is refused before scoring.
- Audits built without a candidate catalog can still be reused across
  batches. Audits produced by older package versions keep their previous
  value comparison; rebuild an audit with a candidate catalog in this
  version to obtain the versioned source record.
- `cluster_self_only` and `single_parent_cluster_check` require the
  complete target cohort in one call. They cannot be split across
  independently finalized batches.
- `store_full_matrices = FALSE` is the default. It removes temporary X
  and L columns from the stored score matrices after decisions are made.
  Decisions and the candidate-level summary tables are unchanged; set it
  to `TRUE` only when the full matrix layout is required.
- For deterministic batch comparisons, align rows by `individual_id` and
  reset data-frame row names before calling
  [`identical()`](https://rdrr.io/r/base/identical.html) on decision
  columns that are invariant across batches. X support counts,
  cohort-support flags, candidate summaries, and cluster-based decisions
  are cohort-dependent; do not assume that complete result tables are
  identical after batching.

### Frozen audit reuse

- A frozen audit records its marker axis, reference genotypes,
  registered parent and anchor records, candidate roster, population
  frequencies, error rate, audit conditions, and per-family conclusions.
- Reuse checks compare the supplied materials with that record before
  any scoring. A mismatch stops the call and names the field,
  individual, or marker that differs. The audit is never silently re-run
  or switched to a different frequency.
- An audit built with a candidate catalog refuses reuse without the
  catalog, because dropping it would switch the X competition off.
- Reusing one frozen audit avoids rebuilding unchanged reference
  evidence. It does not make cohort-dependent X support fields or
  cluster-based decisions equivalent across different batch boundaries.

### Known limitations

- Genotypes are hard dosage calls (`0`, `1`, `2`, `NA`); genotype
  likelihoods are not supported.
- Marker evidence is conditionally independent. Linked markers or
  amplicon blocks require explicit block-aware handling.
- Unknown-family rejection depends on the supplied population-frequency
  background and on thresholds calibrated for the target population.
- Two-parent-only records require external trust because no offspring
  independently validates the mating record.
- One-parent-only records cannot identify a specific full-sib mating
  family.
- Families with identical parental pairs may be genetically
  indistinguishable even when their registered labels differ.
- Candidate-parent scans increase the number of comparisons. The
  multiplicity correction and the cohort-support fields must be
  interpreted together.
- Sparse-family labels, new-cross proposals, and latent-parent nodes
  carry weaker evidence than an independently confirmed two-parent
  family.
- The stable release does not include experimental joint refinement or
  offspring-only family discovery.

### Validation status

- The package includes simulation examples, numerical comparisons
  between the pure R and compiled backends, and a regression test suite
  covering input validation, scoring, decision rules, and failure paths.
- Fixed known-truth simulation conditions support the registered-family
  workflow: registered offspring are assigned or conservatively
  rejected, and held-out-family offspring are rejected rather than
  forced into a registered family.
- Field and cross-batch analyses support workflow feasibility and expose
  failure modes, but their comparison labels are not an independent
  biological gold standard.
- Independent blind controlled-mating validation and testing in a second
  species or breeding system are still required before claiming
  universal production accuracy.
