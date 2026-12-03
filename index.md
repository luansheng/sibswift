# sibswift

**Fast sibship reconstruction and parentage assignment from SNP data**

[![License:
GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.r-project.org/Licenses/GPL-3)

`sibswift` is an R package for fast sibship reconstruction and parentage
assignment from SNP dosages. It assigns genotyped individuals to
registered families, discovers candidate parent pairs, and reconstructs
anonymous full-sib and shared-parent groups. It is designed for
breeding, conservation-genetics, and quantitative-genetics workflows,
and returns an explicit non-assignment (`REJECT`) when the evidence is
insufficient. A rejection is not evidence that an individual is
unrelated.

## Why sibswift

Breeding genotyping has moved from microsatellite panels and early
low-density SNP sets (tens to a few hundred markers) to 1K/10K
low-density panels, 50K/150K arrays, and sequencing-derived marker sets,
often in cohorts of hundreds to thousands of individuals. At this scale,
parentage and sibship reconstruction is dominated by pairwise
compatibility/likelihood scoring, candidate-pair enumeration, and the
search over family partitions, not by genotype input/output.

Many established parentage tools were designed around earlier marker
densities and candidate-set sizes. `sibswift` targets the denser, larger
regime with compiled C++ kernels for the core scoring, reduction, pair
and split steps, a search design that avoids unnecessary pairwise work,
and an explicit evidence framework that returns a non-assignment when
the data do not support a call. Pure-R reference paths remain available
for numerical comparison. See the [Performance and
Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html)
tutorial for runtime, memory, and reuse guidance.

## Installation

The current version is `0.7.0`. Install from GitHub:

``` r

# install.packages("pak")  # once
pak::pak("luansheng/sibswift")
```

A source install requires R \>= 4.1, a C++ compiler, GNU make, and
BLAS/LAPACK. Core analyses require compiled native kernels by default;
`backend = "R"` selects the pure-R reference.

## Minimal example

``` r

library(sibswift)

sim <- simulate_sibship_data(
  n_families = 4, n_snps = 1000,
  n_offspring_per_family = 5, n_ref_sibs_per_family = 3,
  n_unknown = 4, missing_rate = 0.01, error_rate = 0.001, seed = 42
)
test_ids <- c(
  grep("_OFF", rownames(sim$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)
fit <- assign_families(
  genotype = sim$genotype, parents = sim$parents,
  ref_sibs = sim$ref_sibs, test_ids = test_ids
)
head(fit$assignment[, c("individual_id", "assigned_family", "status", "reject_reason")], 8)
table(fit$assignment$status)
```

The default strict reference policy checks registered evidence before
assignment. The full result carries evidence scores; see
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md).
The [Getting
Started](https://luansheng.github.io/sibswift/articles/getting-started.html)
tutorial covers inputs, marker-error estimation, result interpretation,
and CSV export.

## Choose a workflow

| Data and goal | Function |
|----|----|
| Registered families; assign test individuals | [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md) |
| Genotyped candidate sires/dams; rank crosses | [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md) |
| Offspring only; anonymous full-sib/shared-parent groups | [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md) |

[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
inspects registered evidence before assignment.
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md),
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md),
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md),
and
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
support validation, export, pedigree conversion, and field
interpretation.

## Input essentials

- `genotype`: base R matrix, individuals in rows, markers in columns,
  unique IDs, dosages `0`/`1`/`2` or `NA`, same allele orientation for
  all roles.
  [`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md),
  [`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md),
  and
  [`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md)
  read the standard files.
- `parents`: `family_id`, `sire_id`, `dam_id`; a missing parent ID means
  unavailable. `ref_sibs`: `individual_id`, `family_id` (optional
  `weight`). Declare `test_ids` explicitly, excluding parents, reference
  siblings, and other reference-model individuals.
- `population_af`: frequency of the allele counted by dosage `2`,
  preferably a named vector from an independent reference population. An
  unnamed length-one value is broadcast; a named scalar must name every
  marker. Offspring-only reconstruction requires a full named vector.
  With `population_af = NULL`, assignment uses non-test records,
  discovery uses candidate parents, and reconstruction uses the
  offspring being grouped; the last can be misleading for a single
  family or small related group.
- `NA` is missing; `NaN` is rejected. `error_rate = 0` is an error-free
  model, not a missing-value code; zero error can produce infinite or
  `NA` boundary diagnostics. Use positive rates or
  [`estimate_marker_error()`](https://luansheng.github.io/sibswift/reference/estimate_marker_error.md)
  when finite diagnostics are required.

## Results and evidence

`fit$assignment` reports `assigned_family`, `status` (`ASSIGNED` or
`REJECT`), `reject_reason`, and evidence scores. Computational candidate
labels are not registered family records; scores and gaps are not
probabilities. Use [`summary()`](https://rdrr.io/r/base/summary.html),
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md),
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md),
and
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md);
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
converts reconstruction, discovery, and reference-check results to a
common individual-parent table with explicit evidence levels.

Discovery `CANDIDATE` means the pair passed the current checks;
`UNCERTAIN` means it did not pass all of them. Neither is pedigree
registration or independent confirmation, and `UNCERTAIN` does not prove
the true parent is absent. Supported assignment evidence includes two
parents plus reference siblings, one parent plus reference siblings,
reference siblings without a typed parent, and externally trusted
`2P+0O` records; see [Reference Check and
Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html)
and [Parent-Pair
Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html)
for the evidence modes and result fields.

## Practical guidance

- Use `backend = "cpp"` (default) for ordinary analyses; `"R"` is the
  pure-R reference. See [Performance and
  Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html)
  for backends, threads, memory, and frozen-reference reuse.
- Start with `n_cores = 1L`; increase only after checking memory and
  nested parallelism. More workers do not guarantee linear speedup.
- Default thresholds are not universally calibrated across populations,
  species, marker sets, or mating designs. Evaluate them on independent
  data before routine use, and report known-family coverage, correctness
  among assigned individuals, and unknown-family false-assignment
  separately.

## Limitations

Population structure, inbreeding, related founders, and linked or
correlated markers can cause incorrect assignment or family splitting
and merging; use representative allele frequencies and independent
breeding records where possible. Large candidate-parent searches may
require substantial time and memory, and current validation does not
establish universal thresholds, cross-species generality, or
production-calibrated accuracy. Parent-pair discovery is not parent
identification from an unrestricted population. Offspring-only half-sib
inference is block-inferred, does not identify the shared parent, and
has no calibrated false-positive rate; see the [Offspring-Only
Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html)
tutorial. Duplicate screening is a candidate search, not an all-pairs
proof. Treat `REJECT`, `UNCERTAIN`, and `NOT_ASSERTED` as
non-assignments, not as proof of unrelatedness.

## Verification status

The release-candidate source package completed the checks below;
subsequent changes are validated separately.

| Platform | Verified result |
|----|----|
| Linux x86_64, GCC 13.3.0 | Full `R CMD check`: **Status: OK**. |
| macOS arm64, Apple Clang 17 | Full `R CMD check --no-manual`: **Status: OK**. |
| Windows x86_64, Rtools GCC 14.3.0 | Win-builder installation, tests, examples, vignettes and manuals passed; two incoming-metadata NOTEs. |

## Documentation

- [Getting
  Started](https://luansheng.github.io/sibswift/articles/getting-started.html)
- [Reference Check and
  Assignment](https://luansheng.github.io/sibswift/articles/reference-check-and-assignment.html)
- [Candidate Parents and Sparse
  Families](https://luansheng.github.io/sibswift/articles/candidate-parents-and-sparse-families.html)
- [Parent-Pair
  Discovery](https://luansheng.github.io/sibswift/articles/parent-pair-discovery.html)
- [Offspring-Only
  Reconstruction](https://luansheng.github.io/sibswift/articles/offspring-only-reconstruction.html)
- [Performance and
  Reuse](https://luansheng.github.io/sibswift/articles/performance-and-reuse.html)
- [Pedigree
  Export](https://luansheng.github.io/sibswift/articles/pedigree-export.html)
- [Function
  reference](https://luansheng.github.io/sibswift/reference/index.html)
- [NEWS](https://luansheng.github.io/sibswift/news/index.html)

Use
[`help(package = "sibswift")`](https://luansheng.github.io/sibswift/reference)
and
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
for the public API and output definitions.

## License

[GPL-3](https://www.r-project.org/Licenses/GPL-3). See `CITATION.cff`
for citation metadata. The package is not on CRAN; install from GitHub
or a source tarball.
