# Workflow architecture

ChikScan is a Nextflow DSL2 workflow. `main.nf` validates required parameters and invokes `workflows/chikscan.nf`; process definitions live in `modules/local/`. The `nextflow.config` process labels specify local resource requests and profiles select Docker, Conda, Singularity or Apptainer.

```text
samplesheet → validation → merge lanes by sample
            → FastQC/fastp/MultiQC
            → reference-panel validation and k-mer reference selection
            → BWA-MEM alignment → BAM statistics and per-base depth
            → GFF-based coverage → variants and masked consensus
            → Edlib nearest-reference prediction → C1 reportability
            → batch summaries and UPGMA distance tree
            → HTML/PDF batch reports
```

The workflow accepts paired-end reads or a single read file per row. Multiple rows for one sample are grouped before downstream processing. Skipping modules is supported through explicit `--skip_*` flags; downstream prerequisites still matter.

The selected mapping reference is used for alignment, coordinate-based coverage and consensus. The separate genotype panel supplies nearest-reference Edlib comparisons. The batch phylogeny combines sample consensuses with its reference dataset, computes a distance matrix and writes an UPGMA Newick tree. It is not a time-scaled or bootstrap-supported outbreak phylogeny. The tree's descriptive completeness annotations do not control inclusion; mean depth and `--min_phylogeny_depth` do.

Per-sample CSVs and batch HTML/PDF reports are rendered from process outputs. The PDF paginates complete sample and coverage highlight tables; the HTML and CSVs carry fuller scientific detail. See [Output specification](output.md), [Genotyping method](genotyping_method.md) and [Phylogenetic interpretation](phylogenetic_interpretation.md).

The bundled GFF drives gene/domain coverage; positions are not hard-coded globally. The four bundled reference assets are listed in [Reference panels](reference_panel.md). Different panels or annotations change interpretation and need independent review.
