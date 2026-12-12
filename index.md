# sibswift

**Fast sibship reconstruction and parentage assignment from SNP data**

[![R-CMD-check](https://github.com/luansheng/sibswift/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/luansheng/sibswift/actions/workflows/R-CMD-check.yaml)
[![Version](https://img.shields.io/badge/version-1.0.0-blue.svg)](https://github.com/luansheng/sibswift/releases/tag/v1.0.0)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24823960.svg)](https://doi.org/10.5281/zenodo.24823960)
[![Documentation](https://img.shields.io/badge/docs-online-brightgreen.svg)](https://luansheng.github.io/sibswift/)
[![License:
GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.r-project.org/Licenses/GPL-3)

## Overview

**sibswift** is an R package for sibship reconstruction and parentage
inference from SNP genotypes. It is designed for breeding programs,
quantitative and population genetics, and conservation genetics.

Version 1.0.0 provides three stable core workflows: assignment to
registered families, candidate parent-pair discovery, and offspring-only
sibship reconstruction. The package combines likelihood-based evidence
with explicit non-assignment when the available evidence is
insufficient.

## Features

- **Registered-family assignment:** use parent records and genotyped
  reference siblings, including when some parental genotypes are
  unavailable.
- **Candidate parent-pair discovery:** rank sire-by-dam pairs from a
  genotyped candidate-parent roster when matings are not registered.
- **Offspring-only reconstruction:** infer anonymous full-sib families
  and shared-parent groups without parental genotypes.
- **Interpretable evidence:** compare relationship alternatives, review
  Mendelian conflicts, and retain explicit uncertainty and rejection
  states.
- **Complete R workflow:** read and validate genotypes, perform quality
  control, inspect results, and export pedigree and result tables.

A **reference sibling** is a genotyped offspring with a trusted
registered family label, used as reference evidence for that family.

## Installation

Install the stable 1.0.0 release from GitHub:

``` r

# install.packages("pak")  # once
pak::pak("luansheng/sibswift@v1.0.0")
```

To install the latest source version instead, use
`pak::pak("luansheng/sibswift")`.

A source installation requires R \>= 4.1, a C++ compiler, GNU make, and
BLAS/LAPACK. Compiled numerical kernels are used by default; pure-R
reference implementations are also available. The package is not
currently on CRAN.

## Core workflows

![Three sibswift workflows: assignment to registered families, candidate
parent-pair discovery, and offspring-only sibship
reconstruction](reference/figures/sibswift-workflows.svg)

| Workflow | When to use it | Main function |
|----|----|----|
| Registered-family assignment | Registered families are available and test individuals need family labels. | [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md) |
| Candidate parent-pair discovery | A genotyped candidate-parent roster is available but matings are not registered. | [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md) |
| Offspring-only reconstruction | Only same-generation offspring are genotyped and no registered families are available. | [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md) |

For registered-family assignment, use
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
to inspect the reference evidence before assignment. Candidate discovery
returns `CANDIDATE` or `UNCERTAIN`; a candidate pair is not an
independently confirmed pedigree. Offspring-only reconstruction infers
shared-parent groups without identifying the shared parent.

## Quick start

This example assigns simulated offspring to registered families.
Individuals from unregistered families can receive an explicit `REJECT`
rather than being forced into a registered family.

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

test_ids <- c(
  grep("_OFF", rownames(sim$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)

fit <- assign_families(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  test_ids = test_ids,
  error_rate = 0.001
)

summary(fit)
table(fit$assignment$status)
```

For real analyses, check and freeze the reference evidence with
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
before assignment. See [Getting
Started](https://luansheng.github.io/sibswift/articles/getting-started.html)
for the complete workflow and the other workflow guides for
candidate-pair discovery and offspring-only reconstruction.

## Performance

sibswift uses compiled C++ kernels for computationally intensive
calculations and reuses genotype and model data to reduce redundant work
and memory use. Optional parallel execution and bounded candidate
layouts are available for larger analyses.

Runtime and memory requirements depend on the numbers of individuals,
SNP markers, candidate families or parents, and the selected search
settings. See [Performance and
Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html)
for measured examples, configuration guidance, and performance
limitations.

## Input and output

The main input is a base R genotype matrix with individuals in rows and
markers in columns. Row and column names must be unique; dosages are
`0`, `1`, `2`, or `NA`, with consistent allele orientation. Population
allele frequencies refer to the allele counted by dosage `2` and should
come from an independent, representative reference population.

Use
[`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md),
[`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md),
[`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md),
and
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
for standard file inputs. The Getting Started guide explains test IDs,
reference records, allele frequencies, and quality control.

Results can be inspected with
[`summary()`](https://rdrr.io/r/base/summary.html), checked with
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md),
converted with
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md),
and exported with
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md).
Use
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
for field definitions.

A `REJECT` result means non-assignment, not proof of unrelatedness.
Shared- parent groups are inferred at the block level rather than
confirmed as independent pairwise half-sib tests.

## Documentation

- [Getting
  Started](https://luansheng.github.io/sibswift/articles/getting-started.html)
- [Reference Check and
  Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html)
- [Parent-Pair
  Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html)
- [Offspring-Only
  Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html)
- [Pedigree
  Export](https://luansheng.github.io/sibswift/articles/pedigree-export.html)
- [Performance and
  Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html)
- [Function
  Reference](https://luansheng.github.io/sibswift/reference/index.html)
- [Release Notes](https://luansheng.github.io/sibswift/news/index.html)

## Citation

If you use sibswift in published work, please cite the software:

> Luan, S. (2026). *sibswift: Fast sibship reconstruction and parentage
> assignment from SNP data* (R package version 1.0.0).
> <https://doi.org/10.5281/zenodo.25108927>

Use the version-specific DOI above for this release, or the [concept
DOI](https://doi.org/10.5281/zenodo.24823960) for the latest archived
version. In R, run `citation("sibswift")` for the installed-version
citation.

## Support and license

Please report bugs or request features through [GitHub
Issues](https://github.com/luansheng/sibswift/issues).

sibswift is released under the
[GPL-3](https://www.r-project.org/Licenses/GPL-3) license.
