# Candidate Parents and Sparse Families

``` r

suppressPackageStartupMessages(library(sibswift))
```

## What a candidate roster adds

A registered family table describes the families the breeding programme
has already labelled. It does not necessarily contain every genotyped
parent that could have produced the test offspring. A **candidate-parent
catalog** lists all typed, role-compatible parents, including parents
that are not registered in a current family.

`assign_families(candidate_parents = ...)` uses that catalog in two
ways:

- an unregistered sire-by-dam combination is a **new-cross candidate**
  (X);
- a zero-parent family with exactly one typed candidate parent can
  produce a **latent-parent candidate** (L).

Neither route creates a new registered family label, and neither route
turns a candidate into a formal registered assignment. X candidates are
reported as rejections with candidate diagnostics. L candidates stay
bound to the existing zero-parent family.

The catalog must be complete for the comparison and must use the correct
role for each parent. A catalog built from only the registered parent
columns is not a candidate catalog.

## Create a candidate roster

The simulation below contains four registered families. The analysis
will remove `FAM004` from the registered tables, making its true parents
available only through the candidate catalog.

``` r

sim <- simulate_sibship_data(
  n_families = 4,
  n_snps = 300,
  n_offspring_per_family = 4,
  n_ref_sibs_per_family = 3,
  n_unknown = 2,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 99
)
#> ℹ Simulating data: 4 families, 300 SNPs
#> ✔ Simulated 38 individuals x 300 markers

test_ids <- c(
  grep("_OFF", rownames(sim$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)
```

The roster file has one row per candidate parent.
[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
accepts `sample_id` (or `individual_id`, `id`, or `parent_id`) together
with a `role` column containing `SIRE` or `DAM`.

``` r

roles <- data.frame(
  sample_id = c(sim$true_parents$sire_id, sim$true_parents$dam_id),
  role = rep(c("SIRE", "DAM"), each = nrow(sim$true_parents))
)

catalog_file <- tempfile(fileext = ".csv")
write.csv(roles, catalog_file, row.names = FALSE)

catalog <- read_candidate_parents(catalog_file, sim$genotype)
#> ℹ Reading candidate parents file: /tmp/RtmpluotTV/file236321f0c532.csv
#> ✔ Read 8 candidate parents
catalog
#>   parent_id role
#> 1   SIRE001 SIRE
#> 2   SIRE002 SIRE
#> 3   SIRE003 SIRE
#> 4   SIRE004 SIRE
#> 5    DAM001  DAM
#> 6    DAM002  DAM
#> 7    DAM003  DAM
#> 8    DAM004  DAM
```

[`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
returns the roster with a genotype matrix aligned to the genotype rows.
Every candidate must have a genotype row and a role compatible with the
requested comparison.

## X: an unregistered cross

A **reference sibling** (`ref_sib`) is a genotyped offspring with a
trusted registered family label, used as a reference for its family.

Remove `FAM004` from the registered parent and reference-sibling tables.
Its offspring are still in the test cohort, so their genotypes now look
like offspring of an unregistered cross.

``` r

parents_reg <- sim$parents[sim$parents$family_id != "FAM004", ]
ref_sibs_reg <- sim$ref_sibs[sim$ref_sibs$family_id != "FAM004", ]

error_fit_x <- estimate_marker_error(
  genotype = sim$genotype,
  parents = parents_reg,
  ref_sibs = ref_sibs_reg
)

check_x <- check_reference_records(
  genotype = sim$genotype,
  parents = parents_reg,
  ref_sibs = ref_sibs_reg,
  candidate_parents = catalog,
  error_rate = error_fit_x$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...

check_x$families[, c(
  "family_id",
  "reference_composition",
  "status",
  "assignment_ready"
)]
#>   family_id reference_composition status assignment_ready
#> 1    FAM001                 2P+3O   PASS             TRUE
#> 2    FAM002                 2P+3O   PASS             TRUE
#> 3    FAM003                 2P+3O   PASS             TRUE
```

The check sees three registered families. The fourth family is absent
from the registered table, but its true parents remain in the candidate
catalog.

``` r

fit_x <- assign_families(genotype = sim$genotype, parents = parents_reg, ref_sibs = ref_sibs_reg,
         test_ids = test_ids, candidate_parents = catalog, reference_check = check_x,
         error_rate = error_fit_x$marker_error, backend = "cpp", control = list(
           min_effective_markers = 20L, cluster_self_only = FALSE,
           single_parent_cluster_check = FALSE))
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 12 assigned, 6 not assigned (REJECT)

subset(
  fit_x$assignment,
  grepl("FAM004", individual_id),
  select = c(
    "individual_id",
    "assigned_family",
    "status",
    "reject_reason",
    "assigned_node_type",
    "cross_sire_id",
    "cross_dam_id",
    "cross_vs_unknown_log_bf",
    "pair_gap_corrected_log_bf",
    "n_candidate_support"
  )
)
#>    individual_id assigned_family status         reject_reason
#> 13   FAM004_OFF1          REJECT REJECT new_mating_candidate;
#> 14   FAM004_OFF2          REJECT REJECT new_mating_candidate;
#> 15   FAM004_OFF3          REJECT REJECT new_mating_candidate;
#> 16   FAM004_OFF4          REJECT REJECT new_mating_candidate;
#>      assigned_node_type cross_sire_id cross_dam_id cross_vs_unknown_log_bf
#> 13 new_mating_candidate       SIRE004       DAM004                127.5938
#> 14 new_mating_candidate       SIRE004       DAM004                133.7725
#> 15 new_mating_candidate       SIRE004       DAM004                142.9770
#> 16 new_mating_candidate       SIRE004       DAM004                133.4992
#>    pair_gap_corrected_log_bf n_candidate_support
#> 13                  213.7319                   4
#> 14                  265.8333                   4
#> 15                  264.4494                   4
#> 16                  219.5166                   4
```

The four `FAM004` offspring are not assigned to a registered family.
They are rejected with `assigned_node_type = "new_mating_candidate"` and
the proposed sire and dam. The pair receives support from all four
offspring, which is reported in `n_candidate_support`.

The candidate summary separates a single attractive individual from a
pair supported by several offspring:

``` r

subset(
  fit_x$new_mating_candidates$candidates,
  n_candidate_support > 0,
  select = c(
    "proposed_family_id",
    "sire_id",
    "dam_id",
    "n_candidate_support",
    "cohort_supported",
    "supporting_individual_ids"
  )
)
#>        proposed_family_id sire_id dam_id n_candidate_support cohort_supported
#> 13 VIRTUAL:SIRE004xDAM004 SIRE004 DAM004                   4             TRUE
#>    supporting_individual_ids
#> 13              FAM004_O....

fit_x$new_mating_candidates$n_examined
#> [1] 13
fit_x$new_mating_candidates$multiplicity_correction
#> [1] "log_n"
```

`cohort_supported` is a cohort-level check, not a replacement for the
registered-family decision. `n_examined` counts the candidate pairs that
were compared, and `multiplicity_correction = "log_n"` penalises the
pair gap for that search. A large roster therefore raises the evidence
required before a new-cross proposal is treated as a serious diagnostic.

An X candidate is never `ASSIGNED`. If the breeding programme decides to
register the cross, add it to the parent table and rebuild the check; do
not convert the diagnostic into a family label by editing the result.

## L: a latent parent bound to a zero-parent family

A different case arises when a registered family has no typed parents,
but one of its true parents is present in the candidate catalog. The
check can create a latent-parent record, but the record remains bound to
the existing zero-parent family.

``` r

parents_l <- sim$parents
parents_l[
  parents_l$family_id == "FAM004",
  c("sire_id", "dam_id")
] <- NA

roles_l <- data.frame(
  sample_id = c(
    sim$true_parents$sire_id,
    sim$true_parents$dam_id[1:3]
  ),
  role = c(
    rep("SIRE", nrow(sim$true_parents)),
    rep("DAM", 3)
  )
)

catalog_file_l <- tempfile(fileext = ".csv")
write.csv(roles_l, catalog_file_l, row.names = FALSE)
catalog_l <- read_candidate_parents(catalog_file_l, sim$genotype)
#> ℹ Reading candidate parents file: /tmp/RtmpluotTV/file236365e9d1ef.csv
#> ✔ Read 7 candidate parents

error_fit_l <- estimate_marker_error(
  genotype = sim$genotype,
  parents = parents_l,
  ref_sibs = sim$ref_sibs
)

check_l <- check_reference_records(
  genotype = sim$genotype,
  parents = parents_l,
  ref_sibs = sim$ref_sibs,
  candidate_parents = catalog_l,
  error_rate = error_fit_l$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...

check_l$families[, c(
  "family_id",
  "reference_composition",
  "status",
  "assignment_ready"
)]
#>   family_id reference_composition status assignment_ready
#> 1    FAM001                 2P+3O   PASS             TRUE
#> 2    FAM002                 2P+3O   PASS             TRUE
#> 3    FAM003                 2P+3O   PASS             TRUE
#> 4    FAM004                 0P+3O   PASS             TRUE
```

`FAM004` is now `0P+3O`. Only `SIRE004` is available for that family’s
latent parent slot; `DAM004` is deliberately absent from this roster.

``` r

fit_l <- assign_families(genotype = sim$genotype, parents = parents_l, ref_sibs = sim$
           ref_sibs, test_ids = test_ids, candidate_parents = catalog_l,
         reference_check = check_l, error_rate = error_fit_l$marker_error, backend = "cpp",
         control = list(min_effective_markers = 20L, cluster_self_only = FALSE,
           single_parent_cluster_check = FALSE))
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 16 assigned, 2 not assigned (REJECT)

subset(
  fit_l$assignment,
  grepl("FAM004", individual_id),
  select = c(
    "individual_id",
    "assigned_family",
    "status",
    "assigned_node_type",
    "relation_gate_scope",
    "shared_parent_annotation",
    "top1_log_bf",
    "family_gap_log_score"
  )
)
#>    individual_id assigned_family   status assigned_node_type
#> 13   FAM004_OFF1          FAM004 ASSIGNED      latent_parent
#> 14   FAM004_OFF2          FAM004 ASSIGNED      latent_parent
#> 15   FAM004_OFF3          FAM004 ASSIGNED      latent_parent
#> 16   FAM004_OFF4          FAM004 ASSIGNED      latent_parent
#>                relation_gate_scope
#> 13 SINGLE_PARENT_DEGENERATE_EXEMPT
#> 14 SINGLE_PARENT_DEGENERATE_EXEMPT
#> 15 SINGLE_PARENT_DEGENERATE_EXEMPT
#> 16 SINGLE_PARENT_DEGENERATE_EXEMPT
#>                                                                                 shared_parent_annotation
#> 13 latent_parent:sire=SIRE004(best_vs_second_corrected=91.012);provisional_level=PROVISIONAL_PARENT_PAIR
#> 14 latent_parent:sire=SIRE004(best_vs_second_corrected=91.012);provisional_level=PROVISIONAL_PARENT_PAIR
#> 15 latent_parent:sire=SIRE004(best_vs_second_corrected=91.012);provisional_level=PROVISIONAL_PARENT_PAIR
#> 16 latent_parent:sire=SIRE004(best_vs_second_corrected=91.012);provisional_level=PROVISIONAL_PARENT_PAIR
#>    top1_log_bf family_gap_log_score
#> 13    74.39418             184.5237
#> 14    75.80537             223.5981
#> 15    93.99592             249.5198
#> 16    66.88443             174.4591

fit_l$latent_parent_nodes
#>         node_id family_id known_role known_parent_id corrected_log_bf
#> 1 LATENT:FAM004    FAM004       sire         SIRE004         91.01166
#>   conflict_rate n_examined n_ref_sibs
#> 1             0         20          3
```

The assignment stays on `FAM004`; the record is not a new family. The
`latent_parent` record holds the known parent, its corrected log Bayes
factor, the conflict rate, and the number of reference siblings.
`relation_gate_scope` is `SINGLE_PARENT_DEGENERATE_EXEMPT` under both
reuse settings. The primary contrast omits the family’s own same-side
half-sib alternative. The three reference siblings may help distinguish
the two hypotheses at markers also observed in the test individual.
Declaring `mating_system = list(allow_sire_reuse = TRUE)` (or
`allow_dam_reuse = TRUE` on the dam side) activates
`resolution_gap_log_bf` whenever that parent could also have mated with
an unrecorded partner in the cohort.

The `shared_parent_annotation` field marks the evidence level. A
`PROVISIONAL_PARENT_PAIR` identifies a candidate pair for an existing
zero-parent family. Confirm the pair independently before using it as a
two-parent record. When `allow_sire_reuse` or `allow_dam_reuse` is
enabled and `resolution_gap_log_bf` cannot separate a single-parent
family from another mate of that parent, the individual stays `REJECT`
with `shared_parent_unresolved;` among the rejection reasons. This
outcome alone cannot confirm parentage.

To check which registered families actually entered scoring, inspect
`summary(fit_l)$reference_audit`. Compare `n_ready` with `n_scored` and
inspect `families` for individual records. A provisional family can be
scored before it is confirmed. If no families were scored, check
`converged` before interpreting the individual results.

## CSO: one reference sibling, zero parents

A zero-parent family with a single reference sibling cannot identify a
full-sib family through the parent model.
`control = list(cluster_self_only = TRUE)` enables a separate route: the
assigned tests must co-cluster with the single reference sibling, and
the result is explicitly labelled as cluster-self-only evidence.

``` r

sim_cso <- simulate_sibship_data(
  n_families = 4,
  n_snps = 300,
  n_offspring_per_family = 5,
  n_ref_sibs_per_family = 3,
  n_unknown = 3,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)
#> ℹ Simulating data: 4 families, 300 SNPs
#> ✔ Simulated 43 individuals x 300 markers

parents_cso <- sim_cso$parents
parents_cso[
  parents_cso$family_id == "FAM001",
  c("sire_id", "dam_id")
] <- NA

ref_sibs_cso <- rbind(
  sim_cso$ref_sibs[sim_cso$ref_sibs$family_id != "FAM001", ],
  sim_cso$ref_sibs[sim_cso$ref_sibs$family_id == "FAM001", ][1, ]
)

test_ids_cso <- c(
  grep("_OFF", rownames(sim_cso$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim_cso$genotype), value = TRUE)
)

error_fit_cso <- estimate_marker_error(
  genotype = sim_cso$genotype,
  parents = parents_cso,
  ref_sibs = ref_sibs_cso
)

check_cso <- check_reference_records(
  genotype = sim_cso$genotype,
  parents = parents_cso,
  ref_sibs = ref_sibs_cso,
  error_rate = error_fit_cso$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...

check_cso$families[, c(
  "family_id",
  "reference_composition",
  "status",
  "assignment_ready"
)]
#>   family_id reference_composition                   status assignment_ready
#> 1    FAM001                 0P+1O INSUFFICIENT_INFORMATION            FALSE
#> 2    FAM002                 2P+3O                     PASS             TRUE
#> 3    FAM003                 2P+3O                     PASS             TRUE
#> 4    FAM004                 2P+3O                     PASS             TRUE
```

`FAM001` is `0P+1O` and is not assignment-ready in the ordinary check.
The cluster-self-only route is requested explicitly:

``` r

fit_cso <- assign_families(genotype = sim_cso$genotype, parents = parents_cso, ref_sibs = ref_sibs_cso,
           test_ids = test_ids_cso, reference_check = check_cso, error_rate = error_fit_cso$
             marker_error, backend = "cpp", control = list(min_effective_markers = 20L,
             cluster_self_only = TRUE, single_parent_cluster_check = FALSE))
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ℹ CLUSTER_SELF_ONLY tier: 5 test(s) assigned to 1 single-reference-sibling family(ies) (label evidence not genetically verified).
#> ✔ Assignment finished: 20 assigned, 3 not assigned (REJECT)

subset(
  fit_cso$assignment,
  grepl("FAM001", individual_id),
  select = c(
    "individual_id",
    "assigned_family",
    "status",
    "assigned_node_type",
    "label_evidence_scope",
    "no_indirect_parentage_evidence",
    "relation_gap_log_bf"
  )
)
#>   individual_id assigned_family   status assigned_node_type
#> 1   FAM001_OFF1          FAM001 ASSIGNED   registered_cross
#> 2   FAM001_OFF2          FAM001 ASSIGNED   registered_cross
#> 3   FAM001_OFF3          FAM001 ASSIGNED   registered_cross
#> 4   FAM001_OFF4          FAM001 ASSIGNED   registered_cross
#> 5   FAM001_OFF5          FAM001 ASSIGNED   registered_cross
#>   label_evidence_scope no_indirect_parentage_evidence relation_gap_log_bf
#> 1    CLUSTER_SELF_ONLY                           TRUE           -362.6998
#> 2    CLUSTER_SELF_ONLY                           TRUE           -384.3810
#> 3    CLUSTER_SELF_ONLY                           TRUE           -429.9862
#> 4    CLUSTER_SELF_ONLY                           TRUE           -326.7086
#> 5    CLUSTER_SELF_ONLY                           TRUE           -375.6899

table(fit_cso$assignment$label_evidence_scope, useNA = "ifany")
#> 
#>       CLUSTER_SELF_ONLY WITHIN_REFERENCE_BUNDLE                    <NA> 
#>                       5                      15                       3
```

The five `FAM001` offspring carry
`label_evidence_scope = "CLUSTER_SELF_ONLY"` and
`no_indirect_parentage_evidence = TRUE`. The result says the label is
supported by the reference-sibling cluster, not by an independently
confirmed parent pair. It should not be reported as equivalent to a
`2P+3O` family.

## 1P+1O: require co-clustering

A one-parent, one-reference-sibling family (`1P+1O`) has zero sibling
peers under leave-one-out reference checking, so a sole reference
sibling cannot self-verify against mislabelling, and under default
closed-mating settings one reference sibling offers limited
per-individual protection against same-side half-sibs.
`control = list(single_parent_cluster_check = TRUE)` allows the
assignment to proceed only when the assigned tests co-cluster with the
reference sibling. The check is applied at the terminal stage, so the
result still carries an explicit single-parent scope. Any single-parent
family with zero effective reference siblings (`1P+0O`, including
all-missing, zero-weight, or check-excluded reference siblings) never
binds a family label and is rejected with
`single_parent_without_offspring_evidence;`.

``` r

parents_1p1o <- sim_cso$parents
parents_1p1o[parents_1p1o$family_id == "FAM001", "dam_id"] <- NA

ref_sibs_1p1o <- ref_sibs_cso

error_fit_1p1o <- estimate_marker_error(
  genotype = sim_cso$genotype,
  parents = parents_1p1o,
  ref_sibs = ref_sibs_1p1o
)

check_1p1o <- check_reference_records(
  genotype = sim_cso$genotype,
  parents = parents_1p1o,
  ref_sibs = ref_sibs_1p1o,
  error_rate = error_fit_1p1o$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...

check_1p1o$families[, c(
  "family_id",
  "reference_composition",
  "status",
  "assignment_ready"
)]
#>   family_id reference_composition                   status assignment_ready
#> 1    FAM001                 1P+1O INSUFFICIENT_INFORMATION            FALSE
#> 2    FAM002                 2P+3O                     PASS             TRUE
#> 3    FAM003                 2P+3O                     PASS             TRUE
#> 4    FAM004                 2P+3O                     PASS             TRUE
```

``` r

fit_1p1o <- assign_families(genotype = sim_cso$genotype, parents = parents_1p1o, ref_sibs = ref_sibs_1p1o,
            test_ids = test_ids_cso, reference_check = check_1p1o, error_rate = error_fit_1p1o$
              marker_error, backend = "cpp", control = list(min_effective_markers = 20L,
              cluster_self_only = FALSE, single_parent_cluster_check = TRUE,
              cluster_min_tests = 3L))
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 20 assigned, 3 not assigned (REJECT)

subset(
  fit_1p1o$assignment,
  grepl("FAM001", individual_id),
  select = c(
    "individual_id",
    "assigned_family",
    "status",
    "reject_reason",
    "assigned_node_type",
    "relation_gate_scope"
  )
)
#>   individual_id assigned_family   status reject_reason assigned_node_type
#> 1   FAM001_OFF1          FAM001 ASSIGNED                 registered_cross
#> 2   FAM001_OFF2          FAM001 ASSIGNED                 registered_cross
#> 3   FAM001_OFF3          FAM001 ASSIGNED                 registered_cross
#> 4   FAM001_OFF4          FAM001 ASSIGNED                 registered_cross
#> 5   FAM001_OFF5          FAM001 ASSIGNED                 registered_cross
#>               relation_gate_scope
#> 1 SINGLE_PARENT_DEGENERATE_EXEMPT
#> 2 SINGLE_PARENT_DEGENERATE_EXEMPT
#> 3 SINGLE_PARENT_DEGENERATE_EXEMPT
#> 4 SINGLE_PARENT_DEGENERATE_EXEMPT
#> 5 SINGLE_PARENT_DEGENERATE_EXEMPT
```

The five offspring co-cluster with the single reference sibling in this
simulation, so they remain assigned. If the assigned tests did not
co-cluster, the terminal check would demote them instead of treating the
family as a confirmed two-parent record.

The cluster check needs the complete target cohort in one call.
Splitting the cohort into independently finalized batches can change
which tests are available to co-cluster. Use one call for
`control$cluster_self_only` and `control$single_parent_cluster_check`
analyses.

## Large rosters and memory

A candidate roster grows as the number of candidate sires times the
number of candidate dams. The model reports `n_examined`, applies the
multiplicity correction, and keeps the support fields so that a single
individual’s proposal can be distinguished from a cohort-supported
proposal.

Three practical rules follow:

- Treat `n_candidate_support` and `cohort_supported` as diagnostics, not
  as family labels. A new cross becomes a registered family only through
  the breeding programme’s registration process.
- Evaluate check limits and X-scan workload separately.
  `max_parent_pairs` limits parent comparisons within each family check;
  it does not cap or subsample the subsequent X scan. New inputs that
  exceed the check grid precheck are stopped before expensive
  computation.
- Keep `control = list(store_full_matrices = FALSE)` unless the full
  matrix layout is needed. The default keeps decision-relevant summaries
  in `topk`, `assignment`, `new_mating_candidates`, and
  `latent_parent_nodes` while removing temporary X and L matrix columns
  after the decisions are made.

The next tutorial shows the matrix dimensions and the frozen-check reuse
rules for candidate catalogs.

## What these routes are not

- An X candidate is not an assignment and never creates a `family_id`.
- An L record is not a new family; it is a provisional parent pair bound
  to an existing zero-parent family.
- Cluster-self-only evidence is not equivalent to an independently
  confirmed two-parent family.
- A `1P+1O` cluster check is not a substitute for a complete parent
  pair.
- A candidate roster is not a licence to search an unlimited set of
  parents; the multiplicity correction and the check limits still apply.

## Next steps

- `performance-and-reuse.Rmd` shows backend parity, parallel execution,
  memory layout, and the same-source rules for reusing a frozen check
  with a candidate catalog.
