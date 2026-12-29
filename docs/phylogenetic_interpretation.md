# Phylogenetic interpretation

ChikScan's routine batch tree is an UPGMA tree from masked pairwise consensus distances. It is useful as a descriptive batch view. It has no inferred dates, evolutionary model or bootstrap support, and it cannot establish transmission, geographic origin, lineage or vaccine origin. Reference `source` labels describe reference records; a sample's proximity to a vaccine-labelled reference is not evidence that it came from a vaccine.

Absolute ACGT completeness is the number of A/C/G/T consensus bases divided by full consensus length. It differs from breadth at a depth threshold, Edlib comparable fraction and retention of originally determined bases in masking experiments.

Two non-filtering annotations are exposed:

| Screen | Purpose | Evidence limit |
| --- | --- | --- |
| ≥50% absolute completeness | Exploratory insertion of one incomplete query into a high-completeness backbone | Broad group placement was stable in the evaluated design; nearest-tip identity was not always stable. |
| ≥70% absolute completeness | Exploratory broad-genotype grouping with multiple incomplete taxa | Major groups were retained in the evaluated taxon sets; full topology still changed. |

These screens are purpose-specific research guidance, not universal cutoffs or probabilities. They do not remove sequences from the routine tree. In the frozen systematic study, P1 had 45 masked 60-taxon trees above the 70% screen, and all retained broad genotype monophyly; median full-tree normalized RF was 0.316. P2 had 324 masked one-query trees above the 50% screen, all retaining broad grouping, but only 297/324 retained the nearest tip. Both results depend on the selected taxa and masking patterns.

A proposed 95% screen for fine within-genotype placement was **not validated**. All nine planned P3 masked trees fell just below 95% absolute completeness after integer rounding (94.9963%), so none met the literal screen. Their topology summaries remain descriptive. Even highly complete genomes may have weakly supported within-genotype branches.

The frozen reports also contain a 240-tree ten-taxon analysis and an 80-tree 22-taxon sensitivity panel. Their related source genomes, scarce West African representation and weak branches limit generalization. Review alignment, local coverage, informative sites, alternative reference sets and branch support before a fine-scale claim. The routine ChikScan tree and these separately inferred IQ-TREE sensitivity trees must not be presented as equivalent.
