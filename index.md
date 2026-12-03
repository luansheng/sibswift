# sibswift

**Fast sibship reconstruction and parentage assignment from SNP data**

[![License:
GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.r-project.org/Licenses/GPL-3)
[![Version](https://img.shields.io/badge/version-0.7.0-blue.svg)](https://github.com/luansheng/sibswift)
[![Documentation](https://img.shields.io/badge/docs-pkgdown-blue.svg)](https://luansheng.github.io/sibswift/)

[Documentation](https://luansheng.github.io/sibswift/) · [Getting
Started](https://luansheng.github.io/sibswift/articles/getting-started.html)
· [Function
Reference](https://luansheng.github.io/sibswift/reference/index.html)

## Overview

**sibswift** is an R package for fast, SNP-based pedigree inference,
designed for modern breeding programs, quantitative genetics, population
genetics, and conservation genetics.

It provides three complementary workflows for assigning individuals to
registered families, identifying candidate parent pairs, and
reconstructing sibships when parental genotypes are unavailable.

By combining statistical genetic models with optimized C++ computation,
sibswift enables efficient pedigree inference from large genotype
datasets, including SNP panels, genotyping arrays, and
sequencing-derived SNPs.

[![Three sibswift workflows: registered-family assignment,
candidate-parent-pair discovery, and parent-free sibship
reconstruction](reference/figures/sibswift-workflows.svg)](https://luansheng.github.io/sibswift/man/figures/sibswift-workflows.svg)

*Three workflows, one framework for SNP-based pedigree inference.*
Family assignment uses registered family identities; parent-pair
discovery ranks candidate crosses without registering them;
offspring-only reconstruction returns anonymous full-sib families and
block-inferred, undirected shared-parent groups. Shared-parent blocks do
not identify a sire or dam or independently confirm every half-sib pair.

## Key features

- **High-performance computation.** Optimized C++ kernels and efficient
  search strategies for large cohorts and dense SNP datasets.
- **Flexible use of family information.** Supports family assignment
  with complete, partial, or unavailable parental genotypes by
  incorporating genotyped reference siblings.
- **Parent-pair discovery.** Identifies and ranks candidate sire–dam
  pairs without requiring predefined mating records.
- **Parent-free sibship reconstruction.** Reconstructs full-sib families
  and infers shared-parent groups directly from offspring genotypes.
- **Evidence-based inference.** Integrates Mendelian compatibility,
  likelihood-based evidence, and competing relationship hypotheses,
  retaining unresolved outcomes when appropriate.
- **Integrated R workflow.** Provides genotype quality control,
  reference validation, marker-error estimation, result diagnostics, and
  pedigree export for downstream genetic analyses.

## Three core workflows

| Workflow | Available information | Main function |
|----|----|----|
| Family assignment | Registered families with parental genotypes and/or reference siblings | [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md) |
| Parent-pair discovery | Genotyped candidate sires and dams, without predefined crosses | [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md) |
| Sibship reconstruction | Offspring genotypes, without parental genotypes or registered families | [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md) |

### 1. Family assignment

Assign individuals to registered full-sib families using parental
genotypes and/or reference siblings.

A reference sibling is a genotyped individual with a trusted family
identity. Reference siblings provide additional genetic evidence for
family assignment, particularly when one or both parental genotypes are
unavailable.

Supported reference configurations include:

- Both parents and reference siblings
- One parent and reference siblings
- Reference siblings without parental genotypes
- Externally validated two-parent records

Reference records can be checked using
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
before assignment, allowing potential pedigree errors and inconsistent
family records to be identified.

[Reference Check and
Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html)

### 2. Parent-pair discovery

Identify candidate parental combinations from genotyped candidate sires,
dams, and offspring without requiring known mating records.

The workflow evaluates candidate crosses, ranks competing parental
combinations, and reports the genetic evidence supporting each
candidate.

[Parent-Pair
Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html)

### 3. Sibship reconstruction

Reconstruct family relationships directly from offspring SNP genotypes
when parental genotypes and family records are unavailable.

The workflow identifies anonymous full-sib families and infers
block-level, undirected shared-parent groups under supported mating
designs. It returns family membership and supporting evidence; pedigree
export provides an anonymous full-sib core pedigree and retains
shared-parent groups as source information.

[Offspring-Only
Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html)

## Performance

Modern breeding programs increasingly generate SNP datasets containing
thousands of individuals and thousands to tens of thousands of markers.
sibswift is designed to address the computational challenges of pedigree
inference at this scale.

Selected documented benchmark results are shown below. The
family-assignment runtime includes reference checking; the
reconstruction results use screened search, with different threading
configurations across development benchmarks.

| Workflow               | Individuals |  SNPs |  Runtime |
|------------------------|------------:|------:|---------:|
| Family assignment      |       2,015 | 1,140 |  102.1 s |
| Sibship reconstruction |       3,000 | 1,000 |   40.8 s |
| Sibship reconstruction |       5,000 |   200 |   36.8 s |
| Sibship reconstruction |       9,999 | 1,000 |  7.8 min |
| Sibship reconstruction |       9,999 | 2,000 | 13.5 min |

In the benchmark involving 9,999 individuals from 300 full-sib families,
all 300 families and all 161,667 true full-sib pairs were recovered,
with no false-positive or false-negative full-sib calls.

These benchmarks were conducted under different computational
configurations during software development and validation. Detailed
settings, memory usage, and reproducibility information are available in
the [Performance and
Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html)
tutorial.

The compiled C++ backend is used by default. Pure-R reference
implementations are also provided for numerical verification.

## Installation

Install the current version from GitHub:

``` r

# install.packages("pak")
pak::pak("luansheng/sibswift")
```

Requirements:

- R \>= 4.1
- A C++ compiler and GNU make
- BLAS and LAPACK

## Quick start

### Generate example data

``` r

library(sibswift)

sim <- simulate_sibship_data(
  n_families = 4,
  n_snps = 1000,
  n_offspring_per_family = 5,
  n_ref_sibs_per_family = 3,
  n_unknown = 4,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)

offspring_ids <- grep(
  "_OFF", rownames(sim$genotype), value = TRUE
)

test_ids <- c(
  offspring_ids,
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)
```

### Assign individuals to registered families

``` r

fit <- assign_families(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  test_ids = test_ids
)

head(fit$assignment)
table(fit$assignment$status)
```

### Discover candidate parent pairs

``` r

roles <- data.frame(
  sample_id = c(
    sim$true_parents$sire_id,
    sim$true_parents$dam_id
  ),
  role = rep(
    c("SIRE", "DAM"),
    each = nrow(sim$true_parents)
  )
)

catalog_file <- tempfile(fileext = ".csv")
write.csv(roles, catalog_file, row.names = FALSE)

catalog <- read_candidate_parents(
  catalog_file, sim$genotype
)

fit_discovery <- discover_parent_pairs(
  genotype = sim$genotype,
  candidate_parents = catalog,
  test_ids = test_ids
)

head(fit_discovery$discovery)
```

### Reconstruct sibships without parents

``` r

genotype <- sim$genotype[offspring_ids, , drop = FALSE]

founder_ids <- grep(
  "^(SIRE|DAM)", rownames(sim$genotype)
)

population_af <- colMeans(
  sim$genotype[founder_ids, , drop = FALSE],
  na.rm = TRUE
) / 2

fit_sib <- reconstruct_sibships(
  genotype = genotype,
  population_af = population_af,
  pairs = "fs_hs"
)

fit_sib$fs_groups
fit_sib$hs_groups
head(fit_sib$membership)
```

### Export pedigree information

``` r

pedigree <- as_pedigree(fit_sib)

head(pedigree)
```

For real datasets, population allele frequencies should preferably be
estimated from an independent, representative reference population.

See [Getting
Started](https://luansheng.github.io/sibswift/articles/getting-started.html)
and the workflow-specific tutorials for complete examples.

## Input and output

sibswift uses a genotype matrix with individuals in rows and biallelic
SNPs in columns. Genotypes are encoded as `0`, `1`, `2`, or `NA`, with
consistent allele orientation across individuals.

Depending on the workflow, additional inputs may include registered
parent records, reference-sibling records, candidate-parent information,
and population allele frequencies.

Results are returned as structured R objects containing family
assignments, candidate parent pairs, inferred sibship groups, and
supporting genetic evidence.

Utilities are provided for:

| Function | Purpose |
|----|----|
| [`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md) | Read genotype data |
| [`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md) | Genotype quality control |
| [`estimate_marker_error()`](https://luansheng.github.io/sibswift/reference/estimate_marker_error.md) | Estimate genotyping error |
| [`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md) | Check registered family information |
| [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md) | Validate analysis results |
| [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md) | Export result tables |
| [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md) | Export supported individual-parent relationships |
| [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md) | Interpret output fields |

## Applications

sibswift is intended for a range of genetic research and breeding
applications:

- Pedigree reconstruction in communal rearing systems
- Family identification when parental genotypes are incomplete or
  unavailable
- Parentage analysis in mixed-family populations
- Full-sib family reconstruction in populations without pedigree records
- Pedigree verification and quality control in breeding programs
- Pedigree preparation for genetic parameter estimation and genetic
  evaluation
- Family structure analysis in population and conservation genetics

## Practical considerations

For reliable inference, use representative allele frequencies,
appropriate genotype quality control, and markers with limited
redundancy due to linkage disequilibrium.

The current offspring-only workflow infers full-sib families and
undirected shared-parent groups. Shared-parent groups are inferred at
the block level rather than through independent confirmation of every
half-sib pair, and do not identify the shared parent. The supported
scope covers one-to-one mating and nested pedigrees with reuse on one
parent side; many-to-many crossing is outside the current shared-parent
method.
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
exports anonymous parent slots for full-sib families and retains
shared-parent groups as source fields, without expanding them into
shared parents.

Unresolved outcomes are retained explicitly, allowing users to
distinguish supported relationships from those requiring additional
evidence.

See the [documentation](https://luansheng.github.io/sibswift/) for model
assumptions, evidence thresholds, computational requirements, and result
interpretation.

## Documentation

| Topic | Tutorial |
|----|----|
| Introduction and basic usage | [Getting Started](https://luansheng.github.io/sibswift/articles/getting-started.html) |
| Pedigree checking and family assignment | [Reference Check and Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html) |
| Incomplete family records | [Candidate Parents and Sparse Families](https://luansheng.github.io/sibswift/articles/candidate-parents-and-sparse-families.html) |
| Discovery of parental combinations | [Parent-Pair Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html) |
| Family reconstruction without parents | [Offspring-Only Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html) |
| Runtime, memory, and parallel computing | [Performance and Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html) |
| Pedigree conversion and export | [Pedigree Export](https://luansheng.github.io/sibswift/articles/pedigree-export.html) |

Additional resources: [Function
Reference](https://luansheng.github.io/sibswift/reference/index.html) ·
[Release Notes](https://luansheng.github.io/sibswift/news/index.html)

## Citation

If you use sibswift in your research, please cite the software:

Luan, S. (2026). *sibswift: Fast sibship reconstruction and parentage
assignment from SNP data*. R package version 0.7.0.
<https://github.com/luansheng/sibswift>

Citation metadata is available in
[CITATION.cff](https://github.com/luansheng/sibswift/blob/main/CITATION.cff).

## Support

For questions, bug reports, or feature requests, please use [GitHub
Issues](https://github.com/luansheng/sibswift/issues).

## License

sibswift is open-source software released under the [GNU General Public
License
v3.0](https://github.com/luansheng/sibswift/blob/main/LICENSE.md).
