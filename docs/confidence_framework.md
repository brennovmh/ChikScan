# Genotype confidence and phylogenetic interpretation

## Genotype prediction and C1 status

The Edlib algorithm and reference panel are unchanged. It chooses the closest
reference by identity, then comparable bases, then accession. The raw nearest
reference result remains in the historical `genotype` column and is duplicated
explicitly as `predicted_genotype`. `best_reference`, `identity`,
`compared_bases`, `comparable_fraction`, `second_genotype`,
`second_genotype_identity`, and `identity_margin` preserve the underlying
comparison.

C1 is an abstention/status layer. It is met only when all four tests pass
simultaneously, using unrounded in-memory values:

| Criterion | Definition |
| --- | --- |
| Comparable bases | `compared_bases >= 1000` |
| Comparable fraction | comparable aligned A/C/G/T columns / A/C/G/T bases in the best reference, `>= 0.10` |
| Identity | matches / comparable aligned A/C/G/T columns, `>= 0.95` |
| Intergenotype identity margin | best identity minus the best identity from a distinct genotype, `>= 0.01` |

The margin requires a second distinct genotype. Missing, non-finite, nonnumeric,
out-of-range, or unavailable values fail safely and cannot yield an accepted
call. An ambiguous or absent raw genotype is `no_assignment`; an unambiguous
raw prediction that fails one or more metrics is `insufficient_evidence`.

`reportable_genotype` equals `predicted_genotype` only for
`confidence_status=criteria_met`. Otherwise it is `Unassigned`. The original
prediction and its metrics remain in the output. The component pass columns
are `comparable_bases_pass`, `comparable_fraction_pass`, `identity_pass`, and
`identity_margin_pass`; `confidence_failed_criteria` lists every failed
component. `confidence_criteria_version` is `C1-v1`.

`confidence_reason` distinguishes no comparable bases from a tie across
genotypes and other missing raw predictions. These are non-informative
genotyping outcomes, not statements that the workflow task failed. A Nextflow
task/process failure remains an operational failure in Nextflow execution
reports and may produce no per-sample genotype CSV; it is not converted into a
biological `no_assignment` row.

C1 is not a calibrated probability, a confirmed lineage, or a universal
guarantee of correctness. `confidence_status` describes evidence under these
fixed criteria; it does not change the reference search or alignment.
`status` retains its historical meaning for the raw comparison.

## Phylogenetic completeness guidance

Absolute ACGT completeness is `number of A/C/G/T consensus bases / full
consensus sequence length`. Ambiguous bases and gaps remain in the denominator.
It is distinct from read depth, breadth at a depth threshold, comparable
fraction, and relative retained bases in a masking experiment.

Two screens are shown as task-specific exploratory guidance:

- `phylogeny_screen_50_backbone`: at least 50% absolute ACGT completeness for exploratory insertion into a high-completeness backbone.
- `phylogeny_screen_70_broad_group`: at least 70% absolute ACGT completeness for exploratory broad-genotype grouping with multiple incomplete genomes.

Neither screen filters a tree, guarantees correct placement, monophyly, or
topological stability. Fine intragenotypic suitability is marked
`not_assessed_automatically`; no 95% production cutoff is implemented.
Interpretation also depends on shared informative sites, support, alignment,
taxon composition, and the biological question.

## Experimental evidence and limits

The C1 development experiment used 202 labeled genomes and 60,802 simulated
conditions; 55,714 conditions met C1. There were 60,801 concordant conditions
and one discordant condition. These data informed the thresholds and are not
independent validation.

Stage H evaluated 1,899 GenBank records (1,873 exact-sequence-unique records):
1,898/1,899 baseline predictions agreed with documentary labels, and
1,872/1,873 unique sequences agreed. In 120,400 baseline/masking conditions,
109,591 met C1; 109,320 accepted conditions agreed and 271 were discordant.
All 271 accepted discordances derived from OQ148658.1, whose submitter label
`Asian` remains unchanged in the primary analysis. A later local computational
investigation found affinity with ECSA references, but independent documentary
confirmation was unavailable. Stage H also reported 10,764 concordant rejected
conditions, 39 discordant rejected conditions, and six conditions without an
assignment. Conditions derived from one genome are dependent and are not
independent biological observations.

The public cohort labels were predominantly Tier B submitter annotations; one
record was Tier A. Neither tier composition nor local non-overlap establishes
an independent gold standard. Independence was assessed against locally
available prior datasets and is incomplete for some source sets.

The Stage H.2 phylogenetic extension executed 392 trees: P1 46, P2 336, and P3
10. P1 preserved broad genotype monophyly in 45/45 masked trees above the
70% screen, while median normalized RF distance was 0.3158, showing that broad
grouping did not imply full-topology stability. P2 preserved broad genotype
monophyly in 324/324 masked query trees above 50%; median normalized RF was
0.0357 and the nearest tip matched the baseline in 297/324 conditions. These
results support only task-specific exploratory screens in the tested
backbones. For P3, none of nine masked conditions reached the strict 95%
absolute screen: integer retention produced 94.9963%. The near-threshold P3
results are descriptive and do not support a production intragenotypic cutoff.

These screens are not universal completeness thresholds. The phylogenetic
extension was specified after the genotype evaluation. Limited West African
representation, study dependence, uncertain biological independence, and
conditional branch support constrain generalization.

## Compatibility

Existing readers can continue to read `genotype`; its raw nearest-reference
semantics are unchanged. Consumers that communicate a reportable genotype
should read `reportable_genotype` and `confidence_status`. Legacy reports with
no C1 fields are labeled `not_assessed`; their raw `genotype` is not silently
promoted to a C1-qualified result. Phylogeny sequence inclusion and tree
construction are unchanged; metadata now separates reportable genotype from
nearest-reference proximity and adds descriptive completeness screens.
