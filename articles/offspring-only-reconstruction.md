# Offspring-Only Sibship Reconstruction

This vignette shows how to use
[`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
when the only available material is a same-generation set of offspring
genotypes. The function infers anonymous full-sib families and
block-inferred, direction-independent shared-parent groups. It does not
assign registered family IDs, identify sires or dams, or reconstruct a
multi-generation pedigree.

The method is intended for diploid, biallelic SNP dosages. Input
validation checks the dosage values and identifiers; it does not infer
ploidy, detect clones, or validate a mating design.

## Inputs

The genotype input is a base R matrix with individuals in rows and
markers in columns:

- values are dosages `0`, `1`, `2`, or `NA`;
- row names are unique individual IDs;
- column names are unique marker IDs;
- a marker’s dosage-allele orientation must be the same for every
  individual.

`NA` means the genotype was not observed. It is not a fourth genotype.
The function marginalizes missing observations; it does not impute or
filter them. All-missing individuals or markers are rejected rather than
silently removed.

There are no parent, reference-sibling, family-label, or test-individual
arguments. Every row of the matrix is analysed. If you have registered
parents or reference siblings, use
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
and
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
instead.

## Genetic model and scope

The likelihood treats the data as:

- diploid, biallelic SNP markers, with dosage `0/1/2` counting copies of
  one allele;
- unrelated founder individuals in Hardy-Weinberg equilibrium;
- Mendelian transmission from the parental pair to each offspring;
- markers conditionally independent given the parental genotypes;
- a genotype error model with `error_rate = 0.01` by default and a
  dropout rate of 0.001, with missing dosages represented explicitly
- confirmation across distinct error and dropout settings, with the
  fitted error rate also used in the grid. Native pair and split scoring
  support 0.001 and 0.01 at the default dropout and floor. Other rates
  use the corresponding R implementations, with the reason recorded in
  `params$native_status`.

These are working assumptions, not tests that the function performs.
Population structure, inbreeding, related founders, and strong linkage
disequilibrium (LD) or amplicon correlation can violate them. In such
data, treat the inferred groups as evidence-supported partitions, not as
a complete pedigree; use external allele frequencies and independent
markers where possible.

Linked markers are not independent evidence. If markers are grouped into
LD or amplicon blocks, pass a named block vector to
[`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md)
so one marker per block is retained; an executable example follows the
simulated data below.

## A self-contained example

The package simulation is used here only to create a small, reproducible
offspring set. The founder rows provide a reference frequency vector for
the example. In a real analysis, the frequencies should come from an
independent population or training set, not from the animals being
grouped.

``` r

library(sibswift)

sim <- simulate_sibship_data(
  n_families = 3,
  n_snps = 500,
  n_offspring_per_family = 6,
  n_ref_sibs_per_family = 0,
  n_unknown = 2,
  n_shared_sire_families = 1,
  seed = 20261120
)
#> ℹ Simulating data: 3 families, 500 SNPs
#> ✔ Simulated 28 individuals x 500 markers

offspring_ids <- grep("_OFF[0-9]+$", rownames(sim$genotype))
founder_ids <- grep("^(SIRE|DAM)", rownames(sim$genotype))

genotype <- sim$genotype[offspring_ids, , drop = FALSE]
population_af <- colMeans(
  sim$genotype[founder_ids, , drop = FALSE],
  na.rm = TRUE
) / 2

dim(genotype)
#> [1]  18 500
length(population_af)
#> [1] 500
```

Two of the three simulated families share a sire, so they form a
shared-parent group; the third family does not. The example is a usage
demonstration, not an accuracy benchmark.

## Allele frequencies

`population_af` is a named vector of **dosage-allele** frequencies
aligned to the marker names. It counts the allele represented by dosage
`2`. It is not the folded minor-allele frequency used by
[`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md):
a dosage-allele frequency can be above 0.5.

When `population_af = NULL`, the function estimates frequencies from the
same offspring. That estimate is confounded with the family structure
being tested, especially for a single family or a small related cohort.
Supply external or training-population frequencies when they are
available.

If quality control removes markers, subset the frequency vector by the
retained marker names before reconstruction:

``` r

qc <- qc_filter(genotype, verbose = FALSE)
af_qc <- population_af[colnames(qc$genotype)]

length(population_af)
#> [1] 500
length(af_qc)
#> [1] 460

qc_result <- reconstruct_sibships(
  qc$genotype,
  af_qc,
  pairs = "fs",
  n_cores = 1L,
  verbose = FALSE
)
nrow(qc_result$fs_groups)
#> [1] 3
```

A linked-marker example with explicit LD/amplicon blocks:

``` r

blocks <- rep(seq_len(ceiling(ncol(genotype) / 5)), each = 5)[seq_len(ncol(genotype))]
names(blocks) <- colnames(genotype)
qc_blocks <- qc_filter(genotype, marker_blocks = blocks, verbose = FALSE)
af_blocks <- population_af[colnames(qc_blocks$genotype)]

length(colnames(qc_blocks$genotype))
#> [1] 100
length(af_blocks)
#> [1] 100
```

Use the actual LD or amplicon map in place of the five-marker example.
The block filter keeps one deterministic high-information marker per
block; it is not a phased block likelihood.

Do not pass the original frequency vector to a reduced marker matrix,
and do not use the folded MAF from
[`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md)
as `population_af`.

## Full-sib pairs

The default returns only confirmed full-sib pairs. The membership table
and the `fs_groups` and `hs_groups` tables are still returned in full.

``` r

fs <- reconstruct_sibships(
  genotype,
  population_af,
  pairs = "fs",
  n_cores = 1L,
  verbose = FALSE
)

fs$membership
#>    individual_id fs_group_id fs_status       reason hs_group_id    hs_status
#> 1    FAM001_OFF1    FSG-0001        FS CONFIRMED_FS    HSG-0001           HS
#> 2    FAM001_OFF2    FSG-0001        FS CONFIRMED_FS    HSG-0001           HS
#> 3    FAM001_OFF3    FSG-0001        FS CONFIRMED_FS    HSG-0001           HS
#> 4    FAM001_OFF4    FSG-0001        FS CONFIRMED_FS    HSG-0001           HS
#> 5    FAM001_OFF5    FSG-0001        FS CONFIRMED_FS    HSG-0001           HS
#> 6    FAM001_OFF6    FSG-0001        FS CONFIRMED_FS    HSG-0001           HS
#> 7    FAM002_OFF1    FSG-0002        FS CONFIRMED_FS    HSG-0001           HS
#> 8    FAM002_OFF2    FSG-0002        FS CONFIRMED_FS    HSG-0001           HS
#> 9    FAM002_OFF3    FSG-0002        FS CONFIRMED_FS    HSG-0001           HS
#> 10   FAM002_OFF4    FSG-0002        FS CONFIRMED_FS    HSG-0001           HS
#> 11   FAM002_OFF5    FSG-0002        FS CONFIRMED_FS    HSG-0001           HS
#> 12   FAM002_OFF6    FSG-0002        FS CONFIRMED_FS    HSG-0001           HS
#> 13   FAM003_OFF1    FSG-0003        FS CONFIRMED_FS             NOT_ASSERTED
#> 14   FAM003_OFF2    FSG-0003        FS CONFIRMED_FS             NOT_ASSERTED
#> 15   FAM003_OFF3    FSG-0003        FS CONFIRMED_FS             NOT_ASSERTED
#> 16   FAM003_OFF4    FSG-0003        FS CONFIRMED_FS             NOT_ASSERTED
#> 17   FAM003_OFF5    FSG-0003        FS CONFIRMED_FS             NOT_ASSERTED
#> 18   FAM003_OFF6    FSG-0003        FS CONFIRMED_FS             NOT_ASSERTED
fs$fs_groups
#>   fs_group_id n_members block_margin_bits family_margin_bits
#> 1    FSG-0001         6          633.2793           120.5837
#> 2    FSG-0002         6          633.2793           137.4317
#> 3    FSG-0003         6          182.7359                 NA
fs$hs_groups
#>   hs_group_id n_members
#> 1    HSG-0001        12
nrow(fs$pairs)
#> [1] 45
table(fs$pairs$relation_status)
#> 
#> FS 
#> 45
```

`n_cores = 1L` is used in this vignette so the document builds serially.
The function default is `n_cores = 2L`; any positive whole-number
request is accepted. The actual number of workers is bounded by the
closure tasks and the selected backend, and is 1 when there are no
closure tasks. With `options(sibswift.parallel_backend = "auto")` (the
default), workers use fork on Unix except macOS and PSOCK on macOS and
Windows; fork is unavailable on macOS because Accelerate can crash in a
forked R child. The request and the actual number of worker processes
are recorded separately in `params$n_cores_requested` and
`params$n_cores`.

## Full-sib and half-sib pairs

`pairs = "fs_hs"` adds block-inferred half-sib pair rows to the
confirmed full-sib pairs. The relation is undirected: it means that the
pair is assigned to a shared-parent hypothesis, not that a particular
parent is the sire or the dam.

``` r

fs_hs <- reconstruct_sibships(
  genotype,
  population_af,
  pairs = "fs_hs",
  n_cores = 1L,
  verbose = FALSE
)

table(fs_hs$pairs$relation_status)
#> 
#> FS HS 
#> 45 36
fs_hs$hs_groups
#>   hs_group_id n_members
#> 1    HSG-0001        12
```

An HS pair row is not an independently confirmed pair-level test.
Confirmation is applied to a whole HS block, which can contain several
inferred families. When the block is not abstained and contains more
than one inferred family (a predicted FS group or a singleton brood),
every member receives the same `hs_group_id` and `hs_status = "HS"`, and
every pair from different inferred families of that block is reported as
`HS`. A lone confirmed FS family creates no HS group and emits no HS
rows. Because FS and HS labels come from different confirmation levels,
a pair in one inferred family that is not confirmed as FS can also be
reported as `HS` through block membership; that row is not evidence of a
shared parent. A row can therefore rest only on block or
connected-component membership, and can be transitive or otherwise
unsupported at pair level. Pairs inside one confirmed FS group are never
reported as `HS`.

`hs_groups` contains anonymous shared-parent groups assembled from
accepted HS blocks; `n_members` counts members of the block-inferred
group, not independently confirmed pairs. A lone confirmed full-sib
family does not create a half-sib group. A singleton brood can belong to
a shared-parent group when its block is accepted, but it is not a
full-sib family by itself.

The supported half-sib evidence covers one-to-one mating, where no true
half-sib pair is expected, and nested pedigrees in which one parent side
is reused. Many-to-many crossing is outside the current half-sib method.
These are scope statements, not recall guarantees. A true full-sib
family can be fragmented into different predicted FS groups and then
reported as HS; singleton individuals or individuals with an UNKNOWN
true family can be overmerged into a shared-parent group when block
evidence is weak or the population structure is not represented; and
one-sided parent reuse can be missed. Complete half-sib recovery is not
guaranteed. There is no calibrated false-positive rate for HS output,
and a one-bit block margin is a decision band, not a probability. Review
HS rows with pedigree records, marker-sharing summaries and
population-structure diagnostics before treating them as shared-parent
results. `NOT_ASSERTED` and `UNRESOLVED` are not evidence of
unrelatedness. The function does not detect or validate the mating
design, and no mating-system declaration is required or accepted.

## Membership-only output

`pairs = "none"` omits only the returned pair table. Inference,
membership, family tables, diagnostics and internal pair scoring are
unchanged.

``` r

membership_only <- reconstruct_sibships(
  genotype,
  population_af,
  pairs = "none",
  n_cores = 1L,
  verbose = FALSE
)

is.null(membership_only$pairs)
#> [1] TRUE
identical(membership_only$membership, fs$membership)
#> [1] TRUE
identical(membership_only$fs_groups, fs$fs_groups)
#> [1] TRUE
identical(membership_only$hs_groups, fs$hs_groups)
#> [1] TRUE
```

The internal pair matrices still have quadratic cost when
`pairs = "none"`; omitting the table saves output, not the scoring work.

## Reading the statuses

| Status | Meaning | What it does not mean |
|----|----|----|
| `FS` | Confirmed full-sib family member in this analysis | A registered family or a known parent pair |
| `HS` | Member of an accepted, block-inferred shared-parent group | An independently confirmed half-sib pair, a known shared parent, or a sire/dam direction |
| `NOT_ASSERTED` | No full-sib or half-sib claim | Unrelated, or not a family member |
| `UNRESOLVED` | Evidence is insufficient or contradictory | Excluded, or proven unrelated |

Group labels such as `FSG-0001` and `HSG-0001` are anonymous inference
labels for one analysis. They are not registered family or parent IDs,
and they can change when the sample set changes. They can be retained
and cross-checked against breeding records to build a local
correspondence table.

`block_margin_bits` and `family_margin_bits` are signed
description-length margins. They are not posterior probabilities,
confidence levels, or error rates. A one-bit margin is a decision band,
not a 50% probability.

## Singleton and unresolved individuals

A single individual cannot form a multi-member, model-accepted public FS
group, though it still receives its own inferred singleton family unit
in `family_partition`. A one-row matrix can make some markers
all-missing, so filter those markers out and subset the frequency vector
in the same way before calling the function. This example returns
`NOT_ASSERTED` with reason `SINGLE_INDIVIDUAL` in `membership`, typed
empty FS and HS group tables, and a one-row `singleton_unplaced`
assignment in `family_partition`:

``` r

singleton <- genotype[1, , drop = FALSE]
singleton_keep <- !is.na(singleton[1, ])
singleton <- singleton[, singleton_keep, drop = FALSE]
singleton_af <- population_af[singleton_keep]

one <- reconstruct_sibships(
  singleton,
  singleton_af,
  pairs = "none",
  n_cores = 1L,
  verbose = FALSE
)

one$membership
#>   individual_id fs_group_id    fs_status            reason hs_group_id
#> 1   FAM001_OFF1             NOT_ASSERTED SINGLE_INDIVIDUAL            
#>      hs_status
#> 1 NOT_ASSERTED
one$fs_groups
#> [1] fs_group_id        n_members          block_margin_bits  family_margin_bits
#> <0 rows> (or 0-length row.names)
one$hs_groups
#> [1] hs_group_id n_members  
#> <0 rows> (or 0-length row.names)
one$family_partition
#>   individual_id inferred_family_id family_sample_size    evidence_status
#> 1   FAM001_OFF1         FAM-000001                  1 singleton_unplaced
#>   internal_block_id
#> 1              <NA>
```

Unresolved individuals arise when the evidence is weak or contradictory,
for example when the selected explanation does not remain stable across
the error grid. They are not a negative result about relatedness.
Inspect `diagnostics` for the certificate reasons, and consider adding
independent markers, supplying external frequencies, or checking data
quality before rerunning. The function does not force a weak individual
into the least-bad family.

## Backend selection

`control$backend` chooses the reconstruction kernels. `"cpp"` (the
default) requires the native reduction, pair and split components, with
their symbols loaded and the compile-time floating-point safety check
passed. R/C++ numerical parity is exercised in the package tests rather
than by runtime admission probes. If any component is unavailable, the
call stops and names every unavailable component; it does not substitute
the pure-R reference. The component admission is the same for every
`pairs` mode; even `pairs = "none"` requires the reduction, pair and
split kernels under `"cpp"`. `"R"` selects the pure-R reference for
small inputs, portability and numerical comparison. A native computation
error is reported without a late duplicate R computation.

The compiled pair and split kernels also have an input contract that
admission cannot check: at most 100000 markers, the default error grid
and floor, and an individual count within the native pair layout. A
whole-cohort input outside it does not abort. The affected component
runs the pure-R reference, which can take orders of magnitude longer on
panels beyond 100000 markers. The call warns once per component and
records the reason in `params$native_status$components`, where that
component’s `dispatch` is `"R"`. Use `control = list(backend = "R")` to
choose the pure-R path deliberately.

The exact R 4.5.3/svn 89597 + GCC 13.3 + glibc 2.39 profile is the
certified reproduction profile for formal benchmarks and is diagnostic
only. An explicit `OPENBLAS_CORETYPE=Cooperlake` setting records a
runtime kernel choice; it is not evidence that the CPU was detected as
Cooperlake. Inspect `params$reduction_backend`,
`params$backend_requested` and `params$native_status` for the realized
route, component eligibility, actual call counts, warning, and
certified-profile result. Runtime probes, BLAS provider names, library
digests, `dlsym()`/`dladdr()` and glibc versions are not ordinary
admission gates.

## Search and workers

`control$search = "unscreened"` is the default. It keeps the ordinary
closure candidate set; it does not enumerate every possible pedigree or
guarantee a global optimum. `control$search = "screened"` selects the
accepted screened optimization. It uses the same scores and confirmation
rules but may evaluate a different candidate set, so it is not an alias
for the unscreened search. It also uses a cheap split/merge proposal
when no cross-block edge is retained and, at the global 40,000-edge pool
cap, keeps bounded per-individual FS/HS-favored edges beside the global
high-scoring edges. The capped retained subset, including these
additions, is returned in the established deterministic `ord2` order;
the retained set and cap accounting are unchanged. These are explicit
fast-mode coverage choices; `diagnostics$closure$pool_state` records the
pre-cap, retained, added and uncovered counts.

`n_cores` controls native whole-cohort pair scoring as well as closure
candidates. Pair scoring uses up to this many OpenMP threads when
supported; non-OpenMP builds, the pure-R backend and worker processes
use one thread. `params$fs_pair_threads` records the resolved
pair-scoring count. Other stages remain serial.
`options(sibswift.parallel_backend = "auto")` (the default) uses fork on
Unix except macOS and PSOCK on macOS and Windows. An explicit fork
request on macOS errors before core work because Accelerate can crash in
a forked R child. A nested worker request also errors before core work.
Any positive whole-number request is accepted; the actual closure worker
count is capped by available candidates and the backend, and is 1 when
there are no closure tasks. Coordinate prefetch remains on the calling
process because its per-candidate refinement payload is larger than the
transfer it would save on PSOCK; this is a conservative transport
choice, not an admission restriction.

## Inferred family assignment table

`membership` assigns a non-empty `fs_group_id` only when a full-sib
relationship is model-accepted (`fs_status == "FS"`). The additional
`family_partition` table presents the model’s inferred mating-unit
partition directly, including singleton families, and keeps that
assignment separate from the evidence level. It has one row per
individual in `membership` order and five columns:

- `individual_id`: individual ID, matching `membership`.
- `inferred_family_id`: run-local anonymous family unit ID (`FAM-000001`
  style). Members of one resolved unit share the ID; different units
  never share it. Only `unresolved` rows have `NA`.
- `family_sample_size`: number of sampled individuals in that unit (`1`
  for a singleton family). This is a sample count, not total family
  progeny size.
- `evidence_status`: one of `model_accepted_FS` (model-accepted FS
  group), `singleton_in_block` (singleton unit inside an accepted
  internal block), `singleton_unplaced` (singleton unit not assigned to
  a non-abstained block), or `unresolved` (no family unit assigned).
  `unresolved` rows never split a multi-member unresolved candidate into
  singleton units.
- `internal_block_id`: run-local internal block ID (`BLK-000001` style)
  covering non-abstained blocks, including lone-FS blocks and blocks
  whose public `hs_group_id` is empty in `membership` (for example, a
  block whose only non-unresolved member is a single block singleton).
  Unplaced singletons and `unresolved` rows have `NA`.

An internal block in the model’s nested structure represents a group
sharing one latent parent, with each family unit in that block having
its own other parent. That shared parent has no sire or dam direction.
Assigning a singleton its own `inferred_family_id` states its position
in the inferred partition; it does not confirm the parent pair’s
identity or prove that the individual is unrelated to every other block.
`inferred_family_id` and `internal_block_id` are local to one run:
compare runs by `individual_id`, not by family or block IDs.

``` r

fp <- fs$family_partition
head(fp)
#>   individual_id inferred_family_id family_sample_size   evidence_status
#> 1   FAM001_OFF1         FAM-000001                  6 model_accepted_FS
#> 2   FAM001_OFF2         FAM-000001                  6 model_accepted_FS
#> 3   FAM001_OFF3         FAM-000001                  6 model_accepted_FS
#> 4   FAM001_OFF4         FAM-000001                  6 model_accepted_FS
#> 5   FAM001_OFF5         FAM-000001                  6 model_accepted_FS
#> 6   FAM001_OFF6         FAM-000001                  6 model_accepted_FS
#>   internal_block_id
#> 1        BLK-000001
#> 2        BLK-000001
#> 3        BLK-000001
#> 4        BLK-000001
#> 5        BLK-000001
#> 6        BLK-000001
table(fp$evidence_status, useNA = "ifany")
#> 
#> model_accepted_FS 
#>                18
```

## Result validation and export

Reconstruction results carry top-level `schema_version = 1L` and
`package_version`.
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)
checks membership, group tables, `family_partition`, pair ordering and
status columns before the result leaves the fitting call; a
reconstruction object from an earlier package version that lacks
`family_partition` is rejected as missing a required component.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a typed
`sibswift_reconstruction_summary`, and
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
writes `membership.csv`, `full_sib_groups.csv`,
`shared_parent_groups.csv`, `family_partition.csv`, `pairs.csv` (when
pairs are present) and `run_summary.csv` to UTF-8 CSV with overwrite
protection and empty-table headers.

`as_pedigree(fit)` has two explicit modes for offspring-only
reconstruction. By default (`include_singleton_families = TRUE`) it
converts every resolved `family_partition` unit (including singleton
families) into two short deterministic anonymous parent slots such as
`P000001` and `P000002` per `inferred_family_id`, leaving `unresolved`
rows without parents. With `include_singleton_families = FALSE` it
exports only model-accepted FS groups and leaves singleton and
`NOT_ASSERTED` rows without invented parents. The R attribute
`family_source` records which mode produced the object
(`"family_partition"` or `"fs_status"`); it is an attribute, not a
column of `individual_pedigree.csv`, and CSV readers can distinguish
modes from `evidence_status` values (`model_accepted_FS`/… versus
`FS`/…).

IDs use a six-digit sequence and never exceed 15 characters. When
combining separate analyses, give each batch a different short `prefix`,
such as `"A"` or `"B"`; this optional argument is not needed for a
single analysis. In both modes `fs_status`, `hs_status` and
`source_hs_group_id` retain original membership status, and HS blocks
are not expanded into shared parents. Anonymous parent roles are
`UNKNOWN`, and distinct anonymous parent pairs do not prove that the
families came from unrelated founders. These role-neutral slots must not
be passed directly to software that infers sex from Sire and Dam
columns. See
[`vignette("pedigree-export", package = "sibswift")`](https://luansheng.github.io/sibswift/articles/pedigree-export.md)
for the common contract and missing-parent encoding.

## Computational limits and batching

The function has no fixed cohort cap beyond R’s matrix and native
integer layout. `control$max_individuals` is an optional user ceiling;
when it is omitted, the capacity preflight still checks R vector lengths
and arithmetic overflow. `control$working_bytes` is an optional byte
budget; its default `Inf` applies no fixed development-machine budget,
while a finite value still stops a request before the estimated working
set exceeds it. Removing the default budget does not reduce the
estimated memory requirement: internal pair matrices and the pair index
remain quadratic in the number of individuals, and a request can still
fail when the allocation exceeds available memory.

Cohorts up to 1024 keep the original description-length label bound
`k_max = 1024` and `label_bits = 10`; larger cohorts use `k_max = n` and
`label_bits = log2(n)`. The preflight estimates genotype copies,
internal pair matrices, the pair index and relations, Stirling storage,
diagnostics and worker slices before allocation. `pairs = "all"`
includes its known full output in that pre-core check; `pairs = "none"`
has no public output; `pairs = "fs"` and `pairs = "fs_hs"` defer the
unknown emitted rows and check the exact output bytes after inference
but before the public table is allocated. A deferred request can
therefore stop after inference. Each rejection reports the request,
effective bound, budget and estimate; when no finite budget is set, the
budget entry says that no fixed byte budget applies.

Internal pair matrices and the internal pair index grow quadratically
with the number of individuals, so `pairs = "none"` saves output but not
the internal pair scoring. The `"all"` mode emits one row per unordered
pair; at 10,000 individuals that is 49,995,000 rows, and a finite output
budget can reject a request that the internal matrices would fit. The
10,000 example is a representable size, not a validated performance or
capacity result.

Do not split a cohort into batches and merge the inferred group labels
across batches. Each call estimates allele frequencies and relationships
within its own input, and labels such as `FSG-0001` are local to that
analysis. A joint analysis of all individuals is not equivalent to
pooling batch results, and the package does not provide a cross-batch
group-merge function.

## What this analysis does not provide

- Registered family IDs, observed parent identities or a confirmed
  pedigree.
  [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
  supplies anonymous parent slots (inferred partition units by default,
  or model-accepted FS groups with
  `include_singleton_families = FALSE`).
- Sire or dam identities, or a parent direction for a shared-parent
  group.
- An expanded shared-parent pedigree from HS blocks; HS remains
  source-group evidence in the individual pedigree table.
- An independently confirmed half-sib pair: HS rows are inferred from
  accepted blocks and can be transitive or unsupported at pair level.
- A complete half-sib network for many-to-many crossing, or a guarantee
  that one-sided parent reuse is fully recovered.
- A calibrated posterior probability or false-positive rate for a group
  or a pair.
- A guarantee that every true family is recovered; weak families may
  remain unresolved, and a fragmented true full-sib family can be
  reported as HS.

The evidence boundary for the method is described in the function help
and in the package README. The targeted evidence comes from small
fixed-seed pedigrees; it is not a universal accuracy claim for other
populations, marker densities, or mating designs.
