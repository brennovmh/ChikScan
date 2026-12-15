<p align="center">
  <img width="260" alt="ChikScan" src="assets/report/chikscan_logo.png" />
</p>

<p align="center">
  <a href="https://www.nextflow.io/"><img alt="Nextflow" src="https://img.shields.io/badge/Nextflow-DSL2-23aa62"></a>
  <img alt="Container support" src="https://img.shields.io/badge/profiles-docker%20%7C%20conda%20%7C%20singularity%20%7C%20apptainer-blue">
  <img alt="License" src="https://img.shields.io/badge/license-MIT-lightgrey">
</p>

# ChikScan

**ChikScan** is a Nextflow DSL2 pipeline for chikungunya virus (CHIKV)
sequencing analysis. It takes raw FASTQ reads and produces quality-control
reports, alignments, coverage summaries, consensus sequences, variant tables,
nearest-reference genotype comparisons, phylogeny files, and batch HTML/PDF
reports.

The pipeline is built for reproducible CHIKV genomic surveillance workflows,
with sensible bundled reference assets and explicit options for curated local
reference panels.

## Pipeline Summary

ChikScan currently performs:

- samplesheet validation and optional lane merging
- raw and post-trim read QC with FastQC
- read trimming/filtering with fastp
- batch QC aggregation with MultiQC
- CHIKV reference-panel validation
- per-sample best-reference selection by read k-mer matching
- BWA-MEM alignment and SAMtools BAM statistics
- per-base depth, genome breadth, and GFF-derived gene/domain coverage
- masked consensus FASTA generation
- nucleotide variant tables and CDS-overlapping amino-acid mutation tables
- nearest-reference genotype and aligned identity, with lineage and source labels kept as reference metadata
- batch consensus distance matrix and UPGMA Newick tree
- batch HTML/PDF reports with coverage, genotyping, alerts, and phylogeny

![ChikScan metro map](docs/chikscan_metro.svg)

## Quick Start

Run ChikScan directly from GitHub with Docker:

```bash
nextflow run brennovmh/ChikScan \
  -r main \
  -profile docker \
  --input samplesheet.csv \
  --outdir results
```

Run the bundled lightweight test dataset:

```bash
nextflow run brennovmh/ChikScan -r main -profile docker,test
```

Print the built-in help message:

```bash
nextflow run brennovmh/ChikScan -r main --help
```

## Requirements

- Nextflow `>=24.04.0`
- One supported software environment:
  - Docker
  - Conda
  - Singularity
  - Apptainer

## Input

ChikScan expects a CSV samplesheet with the following columns:

```csv
sample,fastq_1,fastq_2
sample_1,/path/sample_1_R1.fastq.gz,/path/sample_1_R2.fastq.gz
sample_2,/path/sample_2_R1.fastq.gz,/path/sample_2_R2.fastq.gz
```

For single-end data, leave `fastq_2` empty:

```csv
sample,fastq_1,fastq_2
sample_1,/path/sample_1.fastq.gz,
```

For multiple sequencing lanes, add one row per lane with the same `sample`
name. ChikScan merges lanes before downstream analysis.

## Reference Assets

ChikScan ships with default CHIKV reference files:

- `assets/reference/NC_004162.2.fasta`
- `assets/reference/NC_004162.2.gff`
- `assets/reference/chikv_genotype_references.fasta`
- `assets/reference/chikv_phylogeny_dataset.fasta`

Override references when using a curated local panel:

```bash
nextflow run brennovmh/ChikScan \
  -r main \
  -profile docker \
  --input samplesheet.csv \
  --outdir results \
  --reference_fasta references/chikv_panel.fasta \
  --reference_gff references/chikv_panel.gff \
  --genotype_references references/chikv_genotype_panel.fasta \
  --phylogeny_references references/chikv_phylogeny_panel.fasta
```

Genotype reference headers may include machine-readable metadata:

```text
accession|genotype=ECSA|lineage=IOL|source=wild|country=Brazil|year=2024
```

See [Reference Panel](docs/reference_panel.md) for panel contents and
interpretation notes.

## Outputs

The main output directory is organized by batch-level reports, pipeline
metadata, reference-panel outputs, and per-sample result folders:

```text
results/
├── batch_qc/
│   └── multiqc/
├── batch_reports/
│   └── phylogeny/
├── pipeline_info/
├── reference_panel/
└── <sample_id>/
    ├── assembly/
    ├── bam/
    ├── coverage/
    ├── fastq/
    ├── genotyping/
    ├── qc/
    ├── reference_selection/
    ├── summary/
    └── variant_calling/
```

See [Output Documentation](docs/output.md) for the full output structure.

## Parameters

### Required

| Parameter | Description |
| --- | --- |
| `--input` | CSV samplesheet with `sample`, `fastq_1`, and `fastq_2` columns. |
| `--outdir` | Output directory. |

### Reference Options

| Parameter | Default | Description |
| --- | --- | --- |
| `--reference_fasta` | `assets/reference/NC_004162.2.fasta` | FASTA reference panel used by downstream CHIKV modules. |
| `--reference_gff` | `assets/reference/NC_004162.2.gff` | GFF annotation used for gene/domain coverage and amino-acid mutation annotation. |
| `--genotype_references` | `assets/reference/chikv_genotype_references.fasta` | Curated FASTA used for nearest-reference genotype assignment. |
| `--phylogeny_references` | `assets/reference/chikv_phylogeny_dataset.fasta` | Reference dataset used for batch phylogeny. |

### Workflow Options

| Parameter | Default | Description |
| --- | --- | --- |
| `--skip_fastqc` | `false` | Skip FastQC before and after trimming. |
| `--skip_fastp` | `false` | Skip fastp trimming/filtering. |
| `--skip_multiqc` | `false` | Skip MultiQC aggregation. |
| `--skip_reference_prep` | `false` | Skip reference panel validation. |
| `--skip_alignment` | `false` | Skip BWA-MEM alignment and BAM processing. |
| `--skip_coverage` | `false` | Skip per-base depth and coverage summary. |
| `--skip_consensus` | `false` | Skip variant calling and consensus FASTA generation. |
| `--skip_genotyping` | `false` | Skip nearest-reference genotype comparison. |
| `--skip_phylogeny` | `false` | Skip batch distance-tree generation. |
| `--skip_report` | `false` | Skip final batch HTML/PDF report generation. |
| `--min_consensus_depth` | `10` | Minimum depth required to keep a consensus base unmasked. |
| `--min_phylogeny_depth` | `10` | Minimum mean depth of coverage required to include a sample in phylogeny. |

## Profiles

| Profile | Use case |
| --- | --- |
| `docker` | Recommended local/containerized execution. |
| `conda` | Conda-based execution. |
| `singularity` | Singularity execution on HPC systems. |
| `apptainer` | Apptainer execution on HPC systems. |
| `test` | Uses the bundled samplesheet and test FASTQ files. |

Profiles can be combined:

```bash
nextflow run brennovmh/ChikScan -r main -profile docker,test
```

For local development from a cloned checkout, replace `brennovmh/ChikScan -r main`
with `.`.

## Documentation

- [Architecture](docs/architecture.md)
- [Output Documentation](docs/output.md)
- [Reference Panel](docs/reference_panel.md)
- [Genotyping Method and Benchmark](docs/genotyping_method.md)
- [Development Notes](docs/development.md)
- [Changelog](CHANGELOG.md)
- [Citations](CITATIONS.md)

## Citation

Please cite ChikScan and the underlying tools used in your analysis. Tool-level
citations are tracked in [CITATIONS.md](CITATIONS.md) and will be expanded as
modules and software versions are finalized.

## Disclaimer

The pipeline logo is initially generated through ChatGPT's new 4o Image
Generation function using the pipeline introduction as the prompt.
