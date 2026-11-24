# sibswift <img src="man/figures/logo.png" align="right" height="138" alt="sibswift logo" />

**Sibship reconstruction and parentage assignment from SNP data**

[![R-CMD-check](https://github.com/luansheng/sibswift/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/luansheng/sibswift/actions/workflows/R-CMD-check.yaml)
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](LICENSE.md)

`sibswift` is an R package for assigning genotyped individuals to registered
families, discovering candidate parent pairs, and reconstructing full-sib and
shared-parent groups from offspring SNP dosages. It is designed for breeding,
conservation-genetics, and quantitative-genetics workflows.

The package returns an explicit non-assignment (`REJECT`) when the evidence is
insufficient. A rejection is not evidence that an individual is unrelated.

## Installation

The current version is the development version `0.4.0.9000`. Install it from
GitHub, or replace the repository address with `"."` in a source checkout:

```r
# install.packages("pak")  # once
pak::pak("luansheng/sibswift")
```

A source installation requires R >= 4.1, a C++ compiler, GNU make, and
BLAS/LAPACK. Optional native acceleration is platform-dependent; pure R
reference implementations remain available.

```r
library(sibswift)
```

## Choose a workflow

| Available data and analysis goal | Function |
|---|---|
| Registered families are available; assign test individuals to them | `sibswift_assign()` |
| Possible sires and dams are genotyped but their crosses are not registered; rank candidate sire-by-dam pairs | `sibswift_discover_parent_pairs()` |
| The goal is anonymous full-sib and shared-parent groups from same-generation offspring, not parent identification | `sibswift_reconstruct_sibs()` |

Use `sibswift_check_references()` to inspect registered evidence before
assignment. `validate_sibswift_result()`, `write_sibswift_results()`, and
`sibswift_output_dictionary()` support result checking, export, and field
interpretation.

## Input data

### Genotypes and registered records

`genotype` must be a base R matrix with individuals in rows and markers in
columns. Row names and column names must be unique IDs. Called dosages are
`0`, `1`, `2`, or `NA`, with the same allele orientation for parents,
reference siblings, test individuals, and external reference data.

Read real data with:

```r
genotype <- read_genotype("genotypes.csv", strict = TRUE)
parents <- read_parents("parents.csv", genotype)
ref_sibs <- read_ref_sibs("reference-siblings.csv", genotype)
```

The parent table contains `family_id`, `sire_id`, and `dam_id`; an unavailable
parent has a missing ID. The reference-sibling table contains `individual_id`
and `family_id`, with an optional `weight`.

A **reference sibling** is a genotyped offspring with a trusted registered
family label, independent of the current assignment. Its label may come from
a controlled mating record, physical separation, or previous validation.
Declare `test_ids` explicitly, excluding parents, reference siblings, and any
other individuals used to construct the reference model.

### Allele frequencies

`population_af` is the frequency of the allele counted by dosage `2`, not a
folded minor-allele frequency. Use a named vector aligned to the retained
marker IDs after QC, preferably from an independent, representative reference
population.

If `population_af = NULL`, assignment uses non-test records, parent-pair
discovery uses candidate parents only, and offspring-only reconstruction uses
the offspring being grouped. The last option can be misleading for a single
family or a small, related group.

## Quick start: registered-family assignment

```r
library(sibswift)

sim <- simulate_sibswift_data(
  n_families = 4,
  n_snps = 300,
  n_offspring_per_family = 5,
  n_ref_sibs_per_family = 3,
  n_unknown = 4,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)

test_ids <- c(
  grep("_OFF", rownames(sim$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)

fit <- sibswift_assign(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  test_ids = test_ids
)

fit
fit$assignment[, c(
  "individual_id", "assigned_family", "status", "reject_reason",
  "top1_log_bf", "family_gap_log_score", "relation_gap_log_bf",
  "effective_marker_count"
)]
```

The default strict reference policy checks the registered evidence before
assignment. For repeated test batches with unchanged reference inputs, run
`sibswift_check_references()` once and pass its result as `reference_check`.
The Getting Started tutorial also demonstrates marker-error estimation, result
summaries, and CSV export.

## Candidate-parent discovery

Use this workflow to rank possible crosses from a genotyped roster of possible
parents, not to identify parents from an unrestricted population. The role
table needs an individual ID column (`sample_id`, `individual_id`, or `id`)
and a `role` column containing `SIRE` or `DAM`. This template assumes that
`genotype`, `offspring_ids`, and `population_af` have already been prepared:

```r
catalog <- read_candidate_parents("candidate_roles.csv", genotype)

pairs <- sibswift_discover_parent_pairs(
  genotype = genotype,
  candidate_parents = catalog,
  test_ids = offspring_ids,
  population_af = population_af
)

pairs$discovery
```

Include every genotyped, role-compatible parent that could have produced the
test offspring, not only parents already in registered families. An incomplete
roster can produce a misleading leading pair. `CANDIDATE` means that a pair
passed the current checks; `UNCERTAIN` means that it did not pass all of them.
Neither outcome is pedigree registration or independent confirmation, and
`UNCERTAIN` does not prove that the true parent is absent. See the Parent-Pair
Discovery tutorial for a complete runnable example.

## Offspring-only sibship reconstruction

This workflow analyses same-generation offspring and returns anonymous groups,
not parent identities or a multi-generation pedigree. It supports diploid,
biallelic SNP dosages; it does not infer ploidy, clones, or mating design.

```r
result <- sibswift_reconstruct_sibs(
  genotype = genotype,
  population_af = population_af,
  pairs = "fs",
  verbose = FALSE
)

result$membership
result$fs_groups
result$hs_groups
```

FS groups are inferred under the fitted model, not independently confirmed
pedigree families. Group labels are local to one analysis and are not
registered family IDs. Empty group IDs mean non-membership. `NOT_ASSERTED`
does not mean unrelated, and `UNRESOLVED` does not mean excluded.

HS is an undirected shared-parent inference for a whole block, not an
independent test of every reported pair. It does not identify the shared sire
or dam; some pair rows may be transitive or weakly supported, and a fragmented
full-sib family can appear as HS. The current HS method does not cover
many-to-many crossing and may miss one-sided parent reuse. Review HS output
with pedigree and mating records before use. There is no calibrated HS
false-positive rate.

The `pairs` argument filters only the returned pair table, not the inference:
`"fs"` returns rows implied by accepted FS groups, `"fs_hs"` adds
block-inferred HS rows, `"all"` returns every canonical pair, and `"none"`
returns no pair table. FS and HS group tables are always returned.

## Supported assignment evidence

| Available evidence | Interpretation |
|---|---|
| Two parents and reference siblings | Parental transmission plus offspring reference evidence |
| One parent and reference siblings | Known-parent transmission; the other parent is unobserved |
| Reference siblings without a typed parent | Offspring reference evidence is available without a typed parent |
| Two parents, no reference sibling (`2P+0O`) | Externally trusted mating record; not independently checked by offspring |
| One parent, no reference sibling (`1P+0O`) | Can be scored but cannot identify a specific full-sib mating family |

A `2P+0O` record is not automatically assignment-ready under the default strict
check. Set `allow_unverified_parents = TRUE` in `sibswift_check_references()`
only for externally validated records. A scored `1P+0O` record receives `REJECT` with
`single_parent_without_offspring_evidence`; a strict run without an eligible
reference can instead report `no_eligible_reference`. Supply the missing parent
or at least one reference sibling to make such a family eligible.

## Reading assignment results

| Field | Meaning |
|---|---|
| `assigned_family` | Selected registered family or computational candidate label; `REJECT` if none is accepted |
| `status` | `ASSIGNED` or `REJECT` |
| `reject_reason` | One or more failed evidence checks; not proof of unrelatedness |
| `top1_log_bf` | Leading-family support relative to the unsampled-family background |
| `family_gap_log_score` | Separation from the best genetically distinct family |
| `relation_gap_log_bf` | FS support over the strongest applicable related or unsampled alternative |
| `effective_marker_count` | Informative markers for the selected comparison |
| `conflict` | Mendelian conflict proportion, not a genotyping error rate |

Computational candidate labels are not registered family records. Evidence
scores and margins are not probabilities, confidence intervals, or error rates.
See `sibswift_output_dictionary()` for field-specific units and missing-value
meanings.

## Practical guidance

- Use `backend = "auto"` for ordinary analyses. Assignment and discovery take a
  top-level `backend`; reconstruction uses `control$backend`. Automatic mode
  uses an R path when a native path is unavailable; an explicit `"cpp"` request
  stops instead. See the performance tutorial for backend and storage details.
- Start with `n_cores = 1L` and increase only after checking memory and nested
  parallelism. Assignment and discovery accept positive worker requests;
  reconstruction accepts `1L`, `2L`, or `4L` and parallelizes closure candidates
  only. More workers do not guarantee a linear speedup.
- Default thresholds are not universally calibrated across populations,
  species, marker sets, or mating designs. Evaluate them with independent data
  representative of the intended breeding programme before routine use.
- Report known-family coverage, correctness among assigned individuals, and
  unknown-family false-assignment separately.

## Limitations

Population structure, inbreeding, related founders, and linked or otherwise
correlated markers can cause incorrect assignment or family splitting and
merging. Use representative allele frequencies and compare inferred groups
with independent breeding records where possible.

Large candidate-parent searches may require substantial time and memory.
Current validation does not establish universal thresholds, cross-species
generality, or production-calibrated accuracy.

## Documentation

- [Getting Started](https://luansheng.github.io/sibswift/articles/getting-started.html):
  inputs, assignment, and result interpretation.
- [Reference Check and Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html):
  parent/reference checking and evidence modes.
- [Candidate Parents and Sparse Families](https://luansheng.github.io/sibswift/articles/candidate-parents-and-sparse-families.html):
  candidate-parent sets and sparse-reference configurations.
- [Parent-Pair Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html):
  candidate pairs, top-k, and validation boundaries.
- [Offspring-Only Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html):
  offspring-only inputs, FS/HS groups, pair tables, and status interpretation.
- [Performance and Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html):
  backends, parallel execution, memory, and frozen-reference reuse.
- [Function reference](https://luansheng.github.io/sibswift/reference/index.html):
  all public functions and their arguments.

Use `help(package = "sibswift")` and `sibswift_output_dictionary()` for the
public API and output definitions. Development changes are recorded in
[NEWS](https://luansheng.github.io/sibswift/news/index.html).

## License

[GPL-3](LICENSE.md)
