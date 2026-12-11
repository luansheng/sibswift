# sibswift

**Fast sibship reconstruction and parentage assignment from SNP data**

[![License:
GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.r-project.org/Licenses/GPL-3)
[![Version](https://img.shields.io/badge/version-1.0.0-blue.svg)](https://github.com/luansheng/sibswift/releases/tag/v1.0.0)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24823960.svg)](https://doi.org/10.5281/zenodo.24823960)
[![Docs](https://img.shields.io/badge/docs-online-brightgreen.svg)](https://luansheng.github.io/sibswift/)

## Overview

**sibswift** is a high-performance R package for sibship reconstruction
and parentage inference from SNP data, developed for breeding programs,
quantitative genetics, population genetics, and conservation genetics.

It supports three complementary workflows: assigning individuals to
registered families, discovering candidate parent pairs, and
reconstructing sibships without parental genotypes.

As genetic studies move from microsatellite markers and small SNP panels
to genome-wide SNP arrays and sequencing-derived datasets, pedigree
inference faces increasing computational demands. sibswift addresses
these challenges by combining statistical genetic models with optimized
C++ kernels and efficient search algorithms.

## Key features

- **High-performance computation.** Optimized C++ kernels and efficient
  search algorithms for large cohorts and dense SNP datasets.
- **Flexible pedigree inference.** Supports registered families,
  candidate parents, and offspring-only datasets within a unified
  framework.
- **Reference-sibling-assisted assignment.** Uses genotyped reference
  siblings to support family assignment when parental genotypes are
  incomplete or unavailable.
- **Evidence-based decisions.** Integrates Mendelian compatibility,
  likelihood-based evidence, and competing relationship hypotheses to
  support reliable inference and explicit non-assignment.
- **Integrated R workflow.** Provides genotype quality control,
  reference validation, marker-error estimation, result diagnostics, and
  pedigree export.

## Three core workflows

![Three sibswift workflows: assignment to registered families, candidate
parent-pair discovery, and offspring-only sibship
reconstruction](reference/figures/sibswift-workflows.svg)

| Workflow | Use when | Function |
|----|----|----|
| Assignment to registered families | Registered families are available; assign test individuals to them. | [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md) |
| Candidate parent-pair discovery | A genotyped candidate-parent roster is available; rank candidate sire-by-dam pairs. | [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md) |
| Offspring-only sibship reconstruction | Only same-generation offspring are genotyped; infer anonymous full-sib and shared-parent groups. | [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md) |

### Assignment to registered families

[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
uses checked parent records and reference siblings to assign test
individuals to registered families. Supported evidence includes two
parents plus reference siblings, one parent plus reference siblings,
reference siblings without a typed parent, and externally trusted
two-parent records. Use
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
to inspect the registered evidence before assignment.

See [Reference Check and
Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html)
for the evidence modes and result fields.

### Candidate parent-pair discovery

[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
ranks sire-by-dam pairs from a genotyped candidate-parent roster when
crosses are not registered. `CANDIDATE` indicates that the pair passed
the current checks; `UNCERTAIN` indicates that it did not pass all of
them.

See [Parent-Pair
Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html)
for candidate sets, top-k selection, and validation boundaries.

### Offspring-only sibship reconstruction

[`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
infers anonymous full-sib families and block-inferred shared-parent
groups from same-generation offspring without parental genotypes. It
does not identify the shared parent.

See [Offspring-Only
Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html)
for inputs, pair tables, and group interpretation.

## Performance

sibswift is designed for computationally efficient pedigree inference in
large SNP-genotyped cohorts.

Selected results from internal development and validation benchmarks are
summarized below.

| Workflow | Individuals | SNPs | Package version | Assumed error | Runtime |
|----|---:|---:|----|---:|---:|
| Family assignment, G07 | 2,015 | 1,140 | 0.8.0.9000 | 1% | 111.2 s |
| Sibship reconstruction, SCALE-001 | 9,999 | 1,000 | 0.8.0.9000 | 1% | 208.6 s |
| Sibship reconstruction | 3,000 | 1,000 | Before 0.8.0 | 0.1% | 40.8 s |
| Sibship reconstruction | 5,000 | 200 | Before 0.8.0 | 0.1% | 36.8 s |
| Sibship reconstruction, SCALE-001 | 9,999 | 2,000 | 0.8.0.9000 | 1% | 344.1 s |

The G07 run included the reference check and assigned 1,806 of 1,810
test individuals to their registered families. Both current SCALE-001
runs recovered all 300 full-sib families and all 161,667 true full-sib
pairs, with no false-positive or false-negative full-sib calls.

The runs used different hardware and software configurations. For
details, see [Performance and
Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html)
and the [assignment benchmark
source](https://github.com/luansheng/sibswift/blob/main/vignettes/performance-and-reuse.Rmd#a-larger-measured-example).

## Installation

Install sibswift 1.0.0 from the GitHub release, or use the unqualified
GitHub reference for the latest source version.

``` r

# install.packages("pak")  # once
pak::pak("luansheng/sibswift@v1.0.0")
# pak::pak("luansheng/sibswift")  # latest source version
```

A source installation requires R \>= 4.1, a C++ compiler, GNU make, and
BLAS/LAPACK. The optimized C++ backend is used by default. Pure-R
reference implementations are also available for numerical verification.

## Quick start

The example simulates four families with ten offspring per family, three
reference siblings per family, one shared-sire pair of families, and
four unknown-family offspring. The simulation uses a 0.001 generation
error rate, so the assignment and discovery calls pass that rate
explicitly. When `error_rate` is omitted, the genotype interpretation
model defaults to 0.01.

``` r

library(sibswift)

sim <- simulate_sibship_data(
  n_families = 4,
  n_snps = 1000,
  n_offspring_per_family = 10,
  n_ref_sibs_per_family = 3,
  n_shared_sire_families = 1,
  n_unknown = 4,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)

offspring_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
test_ids <- c(
  offspring_ids,
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)

# In real data, use an independent, representative reference population.
founder_ids <- grep("^(SIRE|DAM)", rownames(sim$genotype))
population_af <- colMeans(
  sim$genotype[founder_ids, , drop = FALSE],
  na.rm = TRUE
) / 2
```

### 1. Assign individuals to registered families

``` r

fit <- assign_families(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  test_ids = test_ids,
  error_rate = 0.001
)

table(fit$assignment$status)
```

In this example, 40 individuals are assigned and 4 receive `REJECT`.

### 2. Discover candidate parent pairs

``` r

# In real data, this is your genotyped candidate-parent roster.
roles <- unique(data.frame(
  sample_id = c(sim$true_parents$sire_id, sim$true_parents$dam_id),
  role = rep(c("SIRE", "DAM"), each = nrow(sim$true_parents))
))
catalog_file <- tempfile(fileext = ".csv")
write.csv(roles, catalog_file, row.names = FALSE)
catalog <- read_candidate_parents(catalog_file, sim$genotype)

pairs <- discover_parent_pairs(
  genotype = sim$genotype,
  candidate_parents = catalog,
  test_ids = test_ids,
  population_af = population_af,
  error_rate = 0.001
)

table(pairs$discovery$discovery_status)
```

Here 40 pairs are `CANDIDATE` and 4 are `UNCERTAIN`.

### 3. Reconstruct sibships without parents

``` r

offspring_genotype <- sim$genotype[offspring_ids, , drop = FALSE]
fit_sib <- reconstruct_sibships(
  genotype = offspring_genotype,
  population_af = population_af,
  pairs = "fs_hs"
)

fit_sib$fs_groups
fit_sib$hs_groups

pedigree <- as_pedigree(fit_sib)
head(pedigree)
```

The reconstruction returns four full-sib groups and one shared-parent
group containing 20 offspring.
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
represents inferred full-sib families using anonymous parent IDs and
retains shared-parent group information.

## Input and output

### Input

- `genotype`: a base R matrix with individuals in rows, markers in
  columns, and unique IDs. Dosages are `0`, `1`, `2`, or `NA`, with the
  same allele orientation for all roles.
- `parents`: `family_id`, `sire_id`, and `dam_id`; a missing parent ID
  means the parent is unavailable. `ref_sibs`: `individual_id`,
  `family_id`, and an optional `weight`.
- `test_ids`: declare explicitly, excluding parents, reference siblings,
  and other reference-model individuals.
- `population_af`: frequency of the allele counted by dosage `2`,
  preferably a named vector from an independent, representative
  reference population. Offspring-only reconstruction requires a full
  named vector.
- `NA` is missing; `NaN` is rejected.

Use
[`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md),
[`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md),
[`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md),
and
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
to read standard files.

### Output

| Object or function | Purpose |
|----|----|
| `fit$assignment` | Assigned family, `status` (`ASSIGNED` or `REJECT`), `reject_reason`, and evidence scores. |
| `pairs$discovery` | Ranked candidate pairs with `CANDIDATE` or `UNCERTAIN` status. |
| `fit_sib$fs_groups`, `fit_sib$hs_groups` | Full-sib groups and block-inferred shared-parent groups. |
| [`summary()`](https://rdrr.io/r/base/summary.html) | Typed summary objects for assignment, discovery, and reconstruction results. |
| [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md) | Convert supported results to a common individual-parent table. |
| [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md) | Check result structure. |
| [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md) | Export validated result tables to CSV. |
| [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md) | Field definitions and missing-value meanings. |

`CANDIDATE` and `UNCERTAIN` are computational outcomes, not pedigree
registration. `REJECT` is a non-assignment, not a call of unrelatedness;
evidence scores and margins are not probabilities.

## Applications

- Pedigree reconstruction in communal rearing and family-based breeding
  programs
- Family identification and parentage analysis with incomplete parental
  information
- Sibship reconstruction in populations without pedigree records
- Pedigree verification and preparation for genetic evaluation
- Family structure analysis in population and conservation genetics

## Practical considerations

Representative allele frequencies, appropriate genotype quality control,
and management of marker linkage disequilibrium are important for
reliable inference.

The offspring-only workflow reconstructs anonymous full-sib families and
infers shared-parent groups under supported mating designs.
Shared-parent groups are inferred at the block level without identifying
the shared parent.

Computational requirements depend on cohort size, marker density, and
search complexity. See the
[documentation](https://luansheng.github.io/sibswift/) for model
assumptions, evidence thresholds, result interpretation, and performance
guidance.

## Documentation

- [Getting
  Started](https://luansheng.github.io/sibswift/articles/getting-started.html):
  inputs, assignment, and result interpretation.
- [Reference Check and
  Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html):
  parent and reference checking, evidence modes.
- [Candidate Parents and Sparse
  Families](https://luansheng.github.io/sibswift/articles/candidate-parents-and-sparse-families.html):
  candidate-parent sets and sparse-reference configurations.
- [Parent-Pair
  Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html):
  candidate pairs, top-k selection, and validation boundaries.
- [Offspring-Only
  Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html):
  offspring-only inputs, FS/HS groups, and pair tables.
- [Performance and
  Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html):
  runtime, memory, backends, and frozen-reference reuse.
- [Pedigree
  Export](https://luansheng.github.io/sibswift/articles/pedigree-export.html):
  converting supported results to pedigree tables.
- [Function
  reference](https://luansheng.github.io/sibswift/reference/index.html):
  all public functions and arguments.
- [NEWS](https://luansheng.github.io/sibswift/news/index.html): release
  notes.

Use
[`help(package = "sibswift")`](https://luansheng.github.io/sibswift/reference)
and
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
for the public API and output definitions.

## Citation

If you use sibswift in published work, cite the package:

Luan, S. (2026). *sibswift: Fast sibship reconstruction and parentage
assignment from SNP data* (R package version 1.0.0).
<https://github.com/luansheng/sibswift>

Archived releases are preserved on Zenodo under the concept DOI
<https://doi.org/10.5281/zenodo.24823960>, which resolves to the latest
version. See `CITATION.cff` for the version-specific DOI.
`citation("sibswift")` returns the citation for the installed version.

## Support and License

Report bugs and request features at
<https://github.com/luansheng/sibswift/issues>.

sibswift is released under the
[GPL-3](https://www.r-project.org/Licenses/GPL-3) license.
