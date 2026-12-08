# Parent-Pair Discovery Without Registered Families

``` r

suppressPackageStartupMessages(library(sibswift))
```

## What this function answers

A **reference sibling** (`ref_sib`) is a genotyped offspring with a
trusted registered family label, used as a reference for its family.

[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
starts from genotypes alone. It does not need a registered parent table,
a reference-sibling family table, or a preassigned `family_id`. Given a
set of offspring and a catalog of typed candidate parents, it asks:

> Which sire-by-dam pairs are supported by the offspring genotypes, and
> how strong is the evidence for each pair?

The answer is a **discovery** result. It is not a formal family
assignment, it does not create a registered cross, and it does not
replace independent parentage validation.

The function is for the case where the breeding programme has genotyped
candidate parents but has not registered the crosses that produced the
test offspring. It reuses the same candidate generation, pair scoring,
conflict checks, and top-k machinery that
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
uses for unregistered crosses. It does not invent a second scoring
model.

When only one parental sex is genotyped, `parent_role = "dam"` or
`parent_role = "sire"` asks the single-parent version of the same
question: which genotyped dam (or sire) is supported as the offspring’s
parent. See *Single-parent discovery* below.

## Inputs

The genotype matrix has one row per sample and one column per marker.
Genotypes are coded `0`, `1`, `2`, or `NA`. Row names must identify the
samples. The candidate-parent catalog comes from
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
and carries:

- `parent_id`;
- `role`, either `SIRE` or `DAM`;
- a genotype matrix aligned to `parent_id`.

Every candidate parent must have a genotype row. The catalog must
contain all role-compatible parents that could have produced the test
offspring. A catalog built only from already registered parents is not a
candidate catalog.

``` r

sim <- simulate_sibship_data(
  n_families = 3,
  n_snps = 300,
  n_offspring_per_family = 4,
  n_ref_sibs_per_family = 3,
  n_unknown = 0,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 20261106
)
#> ℹ Simulating data: 3 families, 300 SNPs
#> ✔ Simulated 27 individuals x 300 markers

test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)

roles <- data.frame(
  sample_id = c(sim$true_parents$sire_id, sim$true_parents$dam_id),
  role = rep(c("SIRE", "DAM"), each = nrow(sim$true_parents))
)
catalog_file <- tempfile(fileext = ".csv")
write.csv(roles, catalog_file, row.names = FALSE)
catalog <- read_candidate_parents(catalog_file, sim$genotype)
#> ℹ Reading candidate parents file: /tmp/RtmpNZWqep/file20ac3c63a1be.csv
#> ✔ Read 6 candidate parents
catalog
#>   parent_id role
#> 1   SIRE001 SIRE
#> 2   SIRE002 SIRE
#> 3   SIRE003 SIRE
#> 4    DAM001  DAM
#> 5    DAM002  DAM
#> 6    DAM003  DAM
```

The example uses simulated data, but the call is the same for real data.
No registered `parents` table and no `ref_sibs` table are passed.

## The call

``` r

fit <- discover_parent_pairs(
  genotype = sim$genotype,
  candidate_parents = catalog,
  test_ids = test_ids,
  population_af = NULL,
  error_rate = 0.001,
  top_k = 5L,
  tau_known_bf = log(100),
  tau_gap_bf = log(10),
  tau_relation_bf = log(10),
  min_effective_markers = 20L,
  backend = "cpp",
  n_cores = 1L,
  store_full_matrices = FALSE,
  cross_multiplicity_correction = "log_n"
)
#> Warning: Population allele frequencies were estimated from a small candidate-parent
#> reference.
#> ℹ Only 6 usable parents contributed.
#> ℹ Candidate parents are not a validated population reference; supply
#>   `population_af` if available.
```

This call uses the exported public interface and runs against the
installed package.

The arguments fall into four groups.

**Data and search scope.** `genotype`, `candidate_parents`, and
`test_ids` define the offspring and the candidate roster. If
`test_ids = NULL`, the function uses the genotype rows that are not
candidate parents. Supplying `test_ids` is safer when the matrix also
contains reference siblings, quality-control samples, or other rows that
should not be treated as offspring.

**Frequency reference.** `population_af` supplies allele frequencies
used by the likelihood. If it is `NULL`, the function estimates
frequencies from the candidate parents only, not from the test
offspring. This matters: including the test offspring in the frequency
estimate would let their own genotypes shape the reference and would
make the evidence look stronger than it is.

The candidate-parent reference is only representative if the roster is a
fair sample of the breeding population. A small, selected, or highly
structured roster can give poor frequency estimates. In that case, pass
externally estimated frequencies with names matching the marker columns:

``` r

population_af <- setNames(rep(0.5, ncol(sim$genotype)), colnames(sim$genotype))
fit <- discover_parent_pairs(
  genotype = sim$genotype,
  candidate_parents = catalog,
  test_ids = test_ids,
  population_af = population_af
)
```

Use the breeding population’s frequencies, not frequencies estimated
from the same test individuals. The assumption is about the reference
population, not about the algorithm.

**Evidence thresholds.** `error_rate` is the assumed genotyping error
rate. `tau_known_bf` is the evidence required for a candidate pair
against the UNKNOWN background, not against a known alternative.
`tau_gap_bf` is the required gap between the best and next-best pair.
`tau_relation_bf` is the required separation from the strongest
relationship alternative; that alternative now includes the
unsampled-population background, one-parent-unsampled hypotheses, and
IBD-marginalized first- and second-degree relative hypotheses.
`min_effective_markers` sets the minimum marker support. The default
`conflict_action = "flag"` records excess incompatibility in the leading
trio or duo. For trios, the upper-tail calculation uses the sum of
expected conflict probabilities across jointly typed markers and a 0.001
threshold. The diagnostic error estimate can increase when the median
ratio of observed to expected conflict exceeds one in at least 20
qualifying trios. The likelihood continues to use the supplied
`error_rate`. Use `conflict_action = "reject"` for strict filtering with
the same tail test. A numeric `max_conflict` selects a fixed rejection
ceiling. Its default `NULL` leaves the decision to `conflict_action`.

`error_rate = 0` requests an error-free likelihood model, not a missing
value. An observed genotype that is impossible under every candidate
then has probability zero. Its log likelihood or Bayes factor can be
`-Inf`; a gap can be `-Inf` or `Inf`, while `-Inf - (-Inf)` is `NA`.
These are arithmetic boundary diagnostics, not posterior probabilities
or evidence that the candidate search failed. The function warns when
any supplied rate is zero. Use a positive rate, or marker-specific
estimates from
[`estimate_marker_error()`](https://luansheng.github.io/sibswift/reference/estimate_marker_error.md),
when finite diagnostic gaps are required.

**Computation and storage.** `backend` chooses the R or compiled scoring
route; `"cpp"` (the default) requires the compiled route and stops with
toolchain guidance if it is unavailable. `"R"` selects the pure-R
reference. `n_cores` controls parallel scoring and defaults to one.
`store_full_matrices = FALSE` keeps the decisions, candidate table, and
top-k tables but does not retain the full per-test candidate matrices.
`store_full_matrices = TRUE` retains them for diagnostics. The memory
difference depends on roster size, marker count, and block sizing; use
the performance script to measure peak process memory rather than
assuming the full layout is always larger.

`cross_multiplicity_correction = "log_n"` subtracts `log(n_examined)`
from the pair gap, where `n_examined` is the number of candidate pairs
considered. `cross_block_bytes` changes the width of the candidate block
and therefore peak memory; it does not remove candidates from the
search.

## Reading the result

The result is an `sibswift_parent_pair_discovery` object with these
components:

- `discovery`: one row per test individual;
- `topk`: a named list with one ranked candidate table per test
  individual;
- `candidates`: the candidate-pair table;
- `background_loglik`: per-test unsampled-population log likelihoods;
- effective-marker counts, always in `discovery` and `topk`, with the
  complete matrix retained only when full matrices are requested;
- `params`: the call parameters and effective backend and storage
  settings;
- optional full matrices when `store_full_matrices = TRUE`.

The discovery table is the primary summary:

``` r

wanted <- c(
  "individual_id", "discovery_status", "clean_new_mating_candidate",
  "sire_id", "dam_id", "candidate_id",
  "cross_vs_unknown_log_bf", "pair_gap_log_bf",
  "pair_gap_corrected_log_bf", "relation_gap_log_bf",
  "conflict_rate", "conflict_tail_p", "review_reason", "effective_marker_count",
  "n_candidate_support", "cohort_supported"
)
available <- intersect(wanted, names(fit$discovery))
fit$discovery[, available, drop = FALSE]
#>    individual_id discovery_status clean_new_mating_candidate sire_id dam_id
#> 1    FAM001_OFF1        CANDIDATE                       TRUE SIRE001 DAM001
#> 2    FAM001_OFF2        CANDIDATE                       TRUE SIRE001 DAM001
#> 3    FAM001_OFF3        CANDIDATE                       TRUE SIRE001 DAM001
#> 4    FAM001_OFF4        CANDIDATE                       TRUE SIRE001 DAM001
#> 5    FAM002_OFF1        CANDIDATE                       TRUE SIRE002 DAM002
#> 6    FAM002_OFF2        CANDIDATE                       TRUE SIRE002 DAM002
#> 7    FAM002_OFF3        CANDIDATE                       TRUE SIRE002 DAM002
#> 8    FAM002_OFF4        CANDIDATE                       TRUE SIRE002 DAM002
#> 9    FAM003_OFF1        CANDIDATE                       TRUE SIRE003 DAM003
#> 10   FAM003_OFF2        CANDIDATE                       TRUE SIRE003 DAM003
#> 11   FAM003_OFF3        CANDIDATE                       TRUE SIRE003 DAM003
#> 12   FAM003_OFF4        CANDIDATE                       TRUE SIRE003 DAM003
#>              candidate_id cross_vs_unknown_log_bf pair_gap_log_bf
#> 1  VIRTUAL:SIRE001xDAM001                78.97062        244.2761
#> 2  VIRTUAL:SIRE001xDAM001                82.43181        246.3328
#> 3  VIRTUAL:SIRE001xDAM001                82.62405        238.0231
#> 4  VIRTUAL:SIRE001xDAM001                88.92700        223.1421
#> 5  VIRTUAL:SIRE002xDAM002                78.12058        254.0517
#> 6  VIRTUAL:SIRE002xDAM002                93.98666        302.1241
#> 7  VIRTUAL:SIRE002xDAM002                88.61999        286.6805
#> 8  VIRTUAL:SIRE002xDAM002                85.74481        270.0687
#> 9  VIRTUAL:SIRE003xDAM003                80.71109        268.0733
#> 10 VIRTUAL:SIRE003xDAM003                80.24096        238.5063
#> 11 VIRTUAL:SIRE003xDAM003                78.48761        254.2894
#> 12 VIRTUAL:SIRE003xDAM003                91.51103        262.1296
#>    pair_gap_corrected_log_bf relation_gap_log_bf conflict_rate conflict_tail_p
#> 1                   242.0789            17.22708   0.003460208      0.34527017
#> 2                   244.1355            20.88224   0.000000000      1.00000000
#> 3                   235.8258            20.18885   0.000000000      1.00000000
#> 4                   220.9448            19.58273   0.000000000      1.00000000
#> 5                   251.8545            16.81871   0.003424658      0.34834030
#> 6                   299.9269            21.97733   0.000000000      1.00000000
#> 7                   284.4832            21.06402   0.000000000      1.00000000
#> 8                   267.8714            18.00987   0.000000000      1.00000000
#> 9                   265.8760            16.34894   0.006756757      0.07082658
#> 10                  236.3091            18.62505   0.000000000      1.00000000
#> 11                  252.0922            18.92333   0.000000000      1.00000000
#> 12                  259.9324            22.25658   0.000000000      1.00000000
#>    review_reason effective_marker_count n_candidate_support cohort_supported
#> 1           <NA>                    274                   4             TRUE
#> 2           <NA>                    273                   4             TRUE
#> 3           <NA>                    272                   4             TRUE
#> 4           <NA>                    275                   4             TRUE
#> 5           <NA>                    273                   4             TRUE
#> 6           <NA>                    274                   4             TRUE
#> 7           <NA>                    274                   4             TRUE
#> 8           <NA>                    273                   4             TRUE
#> 9           <NA>                    274                   4             TRUE
#> 10          <NA>                    272                   4             TRUE
#> 11          <NA>                    275                   4             TRUE
#> 12          <NA>                    273                   4             TRUE
```

The columns shown above are part of the public return contract.
`names(fit$discovery)` lists the complete set for the installed build.

### `CANDIDATE` versus `UNCERTAIN`

`discovery_status = "CANDIDATE"` means the pair passes the configured
evidence checks. It is an unverified computational candidate, **not** a
registered family and **not** pedigree confirmation from independent
data.

`discovery_status = "UNCERTAIN"` means one or more evidence checks
failed: the evidence may be insufficient, the offspring may conflict
with the leading pair when a conflict ceiling is active, or the leading
pair may be too close to the relationship alternative. It does not mean
the function observed that the true parent is absent. An uncertain row
is a reason to inspect the top-k table and the failed checks, not a
reason to force the nearest pair into the pedigree.

A `CANDIDATE` can carry `review_reason = "CONFLICT_EXCESS"` with
`clean_new_mating_candidate = FALSE`. Inspect `conflict_expected`,
`conflict_tail_p`, the observed `conflict_rate`, and the pedigree
records. Only clean candidates contribute to same-pair support or supply
links to the provisional pedigree export.

Sample QC can help interpret the conflict flag.
[`assignment_preflight()`](https://luansheng.github.io/sibswift/reference/assignment_preflight.md)
reports missing calls and heterozygosity by sample and can screen for
duplicate genotypes. In particular, a mixed sample whose genotype calls
shift toward heterozygotes can escape the Mendelian conflict check.

### Top-k and the pair gaps

`topk[[id]]` keeps the best `top_k` candidate pairs for one offspring.
The first row is the top-1 pair; the remaining rows show how close the
alternatives are. Use the top-k table when:

- the top-1 pair is uncertain;
- a related or duplicate candidate is present;
- the true parent may be off the roster and the best on-roster pair is a
  partial match;
- one offspring has too little information to separate pairs.

Top-k recall is a diagnostic of whether the true pair is present in the
retained set. It is not an assignment accuracy estimate, and a larger
`top_k` does not make the evidence stronger.

The pair gap is the log Bayes factor between the best pair and the
next-best pair. When only one candidate pair is available, the gap is
`Inf` because there is no second competitor; this is not infinite
certainty. `pair_gap_corrected_log_bf` applies the search-size
correction when `cross_multiplicity_correction = "log_n"`. The relation
gap compares the best pair with the strongest relationship alternative:
the unsampled-population background, a one-parent-unsampled hypothesis,
or an IBD-marginalized first- or second-degree relative hypothesis. The
conflict rate and effective marker count summarize the informative
marker support and the conflicting subset; they do not establish that
the markers are statistically independent.

`n_candidate_support` counts offspring that support the same candidate
pair. `cohort_supported` is a cohort-level check, not independent
replication. Several offspring from one cross are not several
independent proofs: they share the same parents and much of the same
genotype. Support counts are descriptive only; they do not affect pair
ranking and do not turn a discovery into a confirmed registration.

### `candidate_id` is computational only

`candidate_id` identifies a sire-by-dam candidate inside the result. It
is not an existing `family_id`, it is not a registered cross, and it is
not independent confirmation. Do not paste it into a pedigree or a
family table as if it were a registered family label. If the programme
decides to register the cross, add the parents to the registered tables
and rerun the formal check and assignment workflow.

## What `log(n_examined)` does and does not do

Searching many candidate pairs increases the chance that one pair looks
good by chance. `cross_multiplicity_correction = "log_n"` subtracts
`log(n_examined)` from the pair gap as a conservative search-size
correction. It is a penalty for the number of pairs examined; it is not
a calibrated false-positive rate, not a posterior probability, and not a
guarantee that the remaining evidence meets a stated error target.

The correction assumes that the number of examined pairs is the relevant
multiplicity. It does not account for population structure, repeated use
of the same parents, marker linkage, or the choice of thresholds. With a
large roster, the corrected gap can still be large enough to look
convincing while the calibration remains unknown. Treat the result as a
ranked discovery, then validate it independently.

## Related candidates, duplicates, and off-roster parents

A related candidate can score nearly as well as the true parent. A
duplicate genotype can produce a zero pair gap. The function keeps such
candidates in the top-k table and refuses to mark a zero-gap duplicate
as clean; it does not silently choose one of two indistinguishable
parents.

If the true parent is absent from the catalog, the best on-roster pair
may still receive support from the offspring’s other parent. The
function compares that pair with one-parent-unsampled and
IBD-marginalized relative alternatives. A close relative can be left
`UNCERTAIN` if a relationship alternative is too competitive. A pair
that clears the evidence checks can still be flagged for excess
conflicts, for example if the candidate is a near-duplicate of the
missing parent. Sparse parental coverage does not bypass the
relationship check: when one parent has only a few observed calls, the
alternatives are still evaluated and normally remain close to the pair,
so the relationship check fails. This is still not a proof of absence:
if an on-roster candidate is genetically indistinguishable from the
missing parent at the observed markers (for example, an identical
genotype copy), genotype-only inference cannot detect the substitution,
and the pair may still pass as `CANDIDATE`. Verify parent identity and
roster uniqueness with external records. `UNCERTAIN` means the evidence
checks failed, not that the function knows the true parent is absent.
Add the missing parent to the catalog and rerun the discovery, and
validate any proposed pair independently before drawing a conclusion.

## Single-parent discovery

Some programmes genotype only one parental sex. A hatchery may genotype
a few hundred candidate dams while the sires are unrecorded or untyped,
and the offspring of one dam may be full sibs or maternal half sibs.
There is then no sire-by-dam pair to search. `parent_role = "dam"` (or
`"sire"` for the mirror case) runs the same engine with single parents
as the candidates:

- every usable dam in the catalog is one candidate, scored against every
  test offspring;
- the candidate hypothesis is “this dam is the offspring’s dam and the
  sire’s gamete is drawn from `population_af`”; the background is “both
  gametes are drawn from `population_af`”;
- the catalog needs no candidate of the other role. A message reports
  how many rows of the other role were excluded from the search.

Both layouts scan the complete roster. In a single-parent search, the
leading parent and the separation from the next parent follow the raw
log Bayes-factor ranking. When the leader fails an evidence check, the
result retains it as `UNCERTAIN`. The `topk` tables report the
relationship alternatives and conflict rate for every retained
candidate.

The example builds a dam-only roster from the same simulation, as if the
sires had never been genotyped:

``` r

dam_file <- tempfile(fileext = ".csv")
dam_roles <- roles[roles$role == "DAM", , drop = FALSE]
write.csv(dam_roles, dam_file, row.names = FALSE)
dam_catalog <- read_candidate_parents(dam_file, sim$genotype)
#> ℹ Reading candidate parents file: /tmp/RtmpNZWqep/file20ac344b78d1.csv
#> ✔ Read 3 candidate parents

reference_ids <- c(sim$true_parents$sire_id, sim$true_parents$dam_id)
reference_genotype <- sim$genotype[reference_ids, , drop = FALSE]
reference_af <- colMeans(reference_genotype, na.rm = TRUE) / 2

fit_dam <- discover_parent_pairs(
  genotype = sim$genotype,
  candidate_parents = dam_catalog,
  test_ids = test_ids,
  population_af = reference_af,
  error_rate = 0.001,
  parent_role = "dam"
)
```

The unsampled sire’s gamete is drawn from `population_af`. Single-parent
discovery requires these frequencies to be supplied from the relevant
breeding population. In the toy example, the six simulated parents stand
in for that frequency reference.

``` r

dam_columns <- c(
  "individual_id", "discovery_status", "candidate_id", "sire_id",
  "cross_vs_unknown_log_bf", "pair_gap_corrected_log_bf",
  "relation_gap_log_bf", "top_alternative_relationship", "conflict_rate"
)
dam_columns <- intersect(dam_columns, names(fit_dam$discovery))
fit_dam$discovery[, dam_columns, drop = FALSE]
#>    individual_id discovery_status candidate_id sire_id cross_vs_unknown_log_bf
#> 1    FAM001_OFF1        CANDIDATE   DAM:DAM001    <NA>                26.13530
#> 2    FAM001_OFF2        CANDIDATE   DAM:DAM001    <NA>                27.75504
#> 3    FAM001_OFF3        CANDIDATE   DAM:DAM001    <NA>                25.79478
#> 4    FAM001_OFF4        CANDIDATE   DAM:DAM001    <NA>                38.89088
#> 5    FAM002_OFF1        CANDIDATE   DAM:DAM002    <NA>                25.18651
#> 6    FAM002_OFF2        CANDIDATE   DAM:DAM002    <NA>                33.22103
#> 7    FAM002_OFF3        CANDIDATE   DAM:DAM002    <NA>                21.50171
#> 8    FAM002_OFF4        CANDIDATE   DAM:DAM002    <NA>                21.94065
#> 9    FAM003_OFF1        CANDIDATE   DAM:DAM003    <NA>                31.48587
#> 10   FAM003_OFF2        CANDIDATE   DAM:DAM003    <NA>                25.20050
#> 11   FAM003_OFF3        CANDIDATE   DAM:DAM003    <NA>                27.71615
#> 12   FAM003_OFF4        CANDIDATE   DAM:DAM003    <NA>                30.14909
#>    pair_gap_corrected_log_bf relation_gap_log_bf top_alternative_relationship
#> 1                   140.3517            6.361419           DAM_RELATIVE_PO_FS
#> 2                   128.1791            9.440569           DAM_RELATIVE_PO_FS
#> 3                   145.5571            8.193087           DAM_RELATIVE_PO_FS
#> 4                   160.8652            9.607616    DAM_FULL_SIB_OF_OFFSPRING
#> 5                   183.2178            7.881805           DAM_RELATIVE_PO_FS
#> 6                   167.2133            3.185504    DAM_FULL_SIB_OF_OFFSPRING
#> 7                   173.6613            6.072572           DAM_RELATIVE_PO_FS
#> 8                   176.9895            6.173999           DAM_RELATIVE_PO_FS
#> 9                   170.1318            3.926411    DAM_FULL_SIB_OF_OFFSPRING
#> 10                  134.3529            7.565681    DAM_FULL_SIB_OF_OFFSPRING
#> 11                  140.8109            9.277406           DAM_RELATIVE_PO_FS
#> 12                  150.1572           10.121268           DAM_RELATIVE_PO_FS
#>    conflict_rate
#> 1    0.003389831
#> 2    0.000000000
#> 3    0.000000000
#> 4    0.000000000
#> 5    0.000000000
#> 6    0.000000000
#> 7    0.000000000
#> 8    0.000000000
#> 9    0.003355705
#> 10   0.000000000
#> 11   0.000000000
#> 12   0.000000000
```

### Reading a single-parent result

The object class, tables, and columns are the same as in the pair
search:

- `candidate_id` is `DAM:<dam_id>` (or `SIRE:<sire_id>`), and the
  unsearched side’s `sire_id` (or `dam_id`) is `NA`;
- the pair-named columns keep their names. `pair_gap_log_bf` is the gap
  between the best and the next-best dam, `n_examined` counts the usable
  dams, and the `log_n` correction subtracts `log(n_examined)`. The
  unsearched role’s pool count, here `n_pool_sire`, is `0`;
- `params$parent_role` records the role, and `params$model` is
  `"single_parent_discovery_x_v1"`.

The simulation knows each offspring’s dam, so the example can check the
leading dam against the truth:

``` r

true_family <- sim$true_labels[fit_dam$discovery$individual_id]
true_dam <- sim$true_parents$dam_id[
  match(true_family, sim$true_parents$family_id)
]
table(
  leading_dam_is_true_dam = fit_dam$discovery$dam_id == true_dam,
  status = fit_dam$discovery$discovery_status
)
#>                        status
#> leading_dam_is_true_dam CANDIDATE
#>                    TRUE        12
str(fit_dam$params[c(
  "model", "parent_role", "n_examined", "n_pool_sire", "n_pool_dam",
  "conflict_calibration"
)])
#> List of 6
#>  $ model               : chr "single_parent_discovery_x_v1"
#>  $ parent_role         : chr "dam"
#>  $ n_examined          : int 3
#>  $ n_pool_sire         : int 0
#>  $ n_pool_dam          : int 3
#>  $ conflict_calibration:List of 6
#>   ..$ method               : chr "marker_error_tail"
#>   ..$ error_rate_estimated : num [1:300] 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 ...
#>   ..$ error_scale          : num 1
#>   ..$ n_calibration        : int 0
#>   ..$ trio_tail_probability: num 0.001
#>   ..$ duo_tail_probability : num 0.01
```

A three-dam simulation with unrelated dams is an easy case. It shows the
call and the output layout, not the accuracy on a real roster.

### Relationship alternatives and the conflict check

With the other parent unsampled, the leading dam competes with the
unsampled-population background and with three relative alternatives,
each defined by the identity-by-descent (IBD) probabilities
`(k0, k1, k2)` that the candidate shares with the offspring:

- `DAM_RELATIVE_PO_FS`, `(1/2, 1/2, 0)`: for example a full sister or
  the mother of the true dam;
- `DAM_RELATIVE_SECOND_DEGREE`, `(3/4, 1/4, 0)`: for example a half
  sister of the true dam;
- `DAM_FULL_SIB_OF_OFFSPRING`, `(1/4, 1/2, 1/4)`: a retained full sib of
  the test offspring.

The relation gap is the leading dam’s log likelihood minus the strongest
of the background and these alternatives. A proposal requires a positive
gap that reaches `tau_relation_bf`. When it does not and a relative
alternative leads, `reject_reason` carries `relative_parent_like`; when
the full-sib alternative leads, it carries `offspring_full_sib_like`.
The column names say how the alternative was computed; they are not a
pedigree conclusion. On a dam roster, `(1/2, 1/2, 0)` can also come from
the sire’s side, for example a sister of the sire. Genotypes of one
offspring also cannot tell a dam from the dam’s daughter; generation
order and duplicate samples must be excluded with external records.

The conflict rate is the parent-offspring opposite-homozygote rate (dam
`0` with offspring `2`, or the reverse) over the markers typed in both.
Marker error rates give conflict-probability bounds of
`1 - (1 - error_rate)^2`. The default check uses a binomial tail for
equal bounds and a conservative upper bound for heterogeneous markers.
With independent markers, an upper tail below 0.01 is flagged for
review.

### Limits of single-parent discovery

- One parent carries less parentage evidence than a pair. With the same
  markers, a correct dam is more often `UNCERTAIN`, and the full-sib
  alternative costs recall when markers are few or the error rate is
  high. Add markers. Aim for at least 500 informative markers.
  Single-parent discovery requires `population_af` from the relevant
  breeding population.
- The search names a dam. It does not infer the sire and does not
  separate full sibs from maternal half sibs among the offspring of one
  dam; `n_candidate_support` counts offspring that share the dam, not
  full-sib families. Use
  [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  for the sibship structure.
- The result is still a discovery, not an assignment. `DAM:<dam_id>` is
  not a family label, and the `log(n_examined)` correction is not a
  calibrated false-proposal rate.

## No screened performance claim

This interface has no screened layout. Every sire-by-dam candidate in
the catalog is scored; with `parent_role = "dam"` or `"sire"`, every
usable candidate of that role is scored. `cross_block_bytes` changes how
many candidates are processed in one memory block; it does not reduce
the candidate set and does not turn the search into a screened search.
Performance statements therefore apply to the full candidate search
only.

For timing and memory evidence, use the scripts under
`benchmarks/parent_pair_discovery/`. They record roster sizes, candidate
counts, test and marker counts, cores, backend, layout, wall time, peak
memory, and a full-versus-bounded equality check. They do not claim
production accuracy. The single-parent stress script under
`benchmarks/single_parent_discovery/` records false proposals against
related rosters, the recall cost of the relative alternatives, and the
same timing and memory fields.

## From discovery to a registered family

The discovery result is one step, not the end of the workflow:

1.  Inspect the discovery table and the top-k table for each offspring.
2.  Check whether the candidate parents are complete for the population
    and whether the frequency reference is representative.
3.  Validate the proposed pair with independent evidence: breeding
    records, known crosses, pedigree records, or a separate parentage
    assignment.
4.  If the cross is accepted, register the parents in the formal tables
    and rerun the check and assignment workflow. Do not edit a discovery
    result into a registered family label.

Independent calibration is still required before the discovery output
can be used as a production assignment rule. The thresholds in this
vignette are defaults for exploration, not a validated operating point
for a breeding programme.

## Reproducibility

The example uses a fixed seed and simulated data. The behavior probe
under `benchmarks/parent_pair_discovery/` uses a fixed seed and a small
poultry-style layout with shared parents, an exact duplicate, true
unregistered pairs, and an off-roster parent. The performance script
uses a fixed seed and records the scenario fingerprint. The
single-parent stress script under `benchmarks/single_parent_discovery/`
uses a fixed seed and a dam roster with related and off-roster dams.
None of these scripts is a production accuracy study.

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] sibswift_0.9.0.9000
#> 
#> loaded via a namespace (and not attached):
#>  [1] cli_3.6.6           knitr_1.52          rlang_1.3.0        
#>  [4] xfun_0.63           otel_0.3.0          textshaping_1.1.0  
#>  [7] jsonlite_2.0.0      data.table_1.18.6.1 backports_1.5.1    
#> [10] htmltools_0.5.9     ragg_1.5.2          sass_0.5.0         
#> [13] rmarkdown_2.32      evaluate_1.0.5      jquerylib_0.1.4    
#> [16] fastmap_1.2.0       yaml_2.3.12         lifecycle_1.0.5    
#> [19] compiler_4.6.2      fs_2.1.0            systemfonts_1.3.5  
#> [22] digest_0.6.39       R6_2.6.1            parallel_4.6.2     
#> [25] bslib_0.12.0        checkmate_2.3.4     tools_4.6.2        
#> [28] pkgdown_2.2.1       cachem_1.1.0        desc_1.4.3
```
