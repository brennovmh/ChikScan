<p align="center">
  <img src="assets/report/chikscan_logo.png" alt="ChikScan logo" width="180" height="180">
</p>

<p align="center">
  <a href="https://www.nextflow.io/docs/latest/dsl2.html"><img alt="Nextflow DSL2" src="https://img.shields.io/badge/Nextflow-DSL2-236E6E"></a>
  <a href="CHANGELOG.md"><img alt="Version 0.2.1" src="https://img.shields.io/badge/version-0.2.1-355C7D"></a>
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-4B5563"></a>
  <a href="https://doi.org/10.5281/zenodo.25766625"><img alt="Zenodo DOI" src="https://zenodo.org/badge/DOI/10.5281/zenodo.25766625.svg"></a>
  <a href="https://www.docker.com/"><img alt="Docker profile available" src="https://img.shields.io/badge/profile-Docker-2F6FA8"></a>
</p>

# ChikScan

**Chikungunya virus sequencing analysis and genomic surveillance with Nextflow DSL2.** ChikScan v0.2.1 takes single-end or paired-end FASTQ reads through quality control, reference-guided consensus and variant analysis, nearest-reference genotype comparison, a descriptive batch distance tree, and HTML/PDF reporting. Raw genotype predictions remain visible alongside a separate operational evidence screen.

> ChikScan is research software. Interpret genomic results alongside sequence quality, reference choice, and epidemiological evidence; it is not a diagnostic test.

## Pipeline overview

[![ChikScan workflow metro map](docs/chikscan_metro.svg)](docs/chikscan_metro.svg)

[Vector SVG](docs/chikscan_metro.svg) · [Publication PDF](docs/chikscan_metro.pdf) · [Python figure source](docs/chikscan_metro.py) · [Detailed dependency graph](docs/chikscan_metro.mmd).

The continuous metro map follows the visual convention used by [nf-core workflow schematics](https://nf-co.re/metro_map_gallery), with ChikScan-specific routes and stations for read preparation, reference-guided mapping, reconstruction, genome analysis and batch reporting. The routes summarize data dependencies rather than execution order; independent branches can run concurrently. Genotype reference validation precedes Edlib comparison. C1 assesses evidence sufficiency without changing the raw prediction; mean depth, not C1 or completeness guidance, governs inclusion in the descriptive batch UPGMA tree. The figure can also be exported at 600 dpi with `python docs/chikscan_metro.py` (Matplotlib). See [Architecture](docs/architecture.md) for details.

## Key features

- Validates samplesheets and reference assets; merges FASTQ lanes by sample before analysis.
- Runs FastQC before and after fastp, with MultiQC aggregation when enabled.
- Selects a mapping reference by read k-mer matching, then uses BWA-MEM, SAMtools, and bcftools for alignment, depth, variants, and masked consensus.
- Produces per-base and GFF-based gene/domain coverage, nucleotide variant tables, and amino-acid annotations when a compatible GFF is supplied.
- Compares consensus sequences with a fixed genotype panel using Edlib; retains raw predictions and applies the four-condition C1 evidence screen separately.
- Builds a batch UPGMA consensus-distance tree and publishes per-sample outputs plus batch HTML/PDF reports.

## Quick Start

```bash
git clone https://github.com/brennovmh/ChikScan.git
cd ChikScan
nextflow run . -profile docker --input samplesheet.csv --outdir results
```

For a version-pinned remote run after publication of the v0.2.1 tag:

```bash
nextflow run brennovmh/ChikScan -r v0.2.1 -profile docker \
  --input samplesheet.csv --outdir results
```

Check the installation with `nextflow run . -profile docker,test`. The bundled fixture is a workflow smoke test, not a scientific benchmark. Run `nextflow run . --help` for command-line options.

## Requirements

| Component | Requirement |
| --- | --- |
| Workflow engine | Nextflow ≥24.04.0 and a Java runtime supported by that Nextflow version |
| Execution environment | Docker for the commands above; Conda, Singularity, and Apptainer profiles are also defined |
| Local process limits | Up to 2 CPUs, 4 GB RAM, and 4 hours per task; concurrency and retained `work/` files increase whole-run needs |
| Storage | Space for input FASTQs, published results, and Nextflow work files |

## Input samplesheet

Provide a CSV with `sample,fastq_1,fastq_2`. Use one row per lane; rows sharing a sample ID are merged before downstream analysis. Paths must be visible to the execution environment.

```csv
sample,fastq_1,fastq_2
sample_PE,/data/sample_PE_R1.fastq.gz,/data/sample_PE_R2.fastq.gz
sample_SE,/data/sample_SE.fastq.gz,
```

A populated `fastq_2` means paired-end input; a blank field means single-end input. See [Architecture](docs/architecture.md) and [Troubleshooting](docs/troubleshooting.md) for lane and path handling.

## Reference panels

The bundled mapping FASTA/GFF, seven-record genotype panel, and broad phylogeny dataset are described in [Reference panels](docs/reference_panel.md) and [Sequence provenance](docs/data_provenance.md). Default paths are defined in [nextflow.config](nextflow.config). Supply alternatives with `--reference_fasta`, `--reference_gff`, `--genotype_references`, and `--phylogeny_references` after checking headers and annotation compatibility:

```bash
nextflow run . -profile docker \
  --input samplesheet.csv --outdir results \
  --reference_fasta references/chikv_panel.fasta \
  --reference_gff references/chikv_panel.gff \
  --genotype_references references/genotype_panel.fasta \
  --phylogeny_references references/phylogeny_panel.fasta
```

Changing a panel changes nearest-reference interpretation; this example does not validate a new panel. `--input` and `--outdir` are required outside the test profile. See [nextflow_schema.json](nextflow_schema.json) for all parameters, including `--skip_*`, `--min_consensus_depth` (default 10), and `--min_phylogeny_depth` (default 10 mean depth).

## Outputs

| Location under `results/` | Contents |
| --- | --- |
| `<sample_id>/` | Trimmed reads, FastQC/fastp, selected reference, BAM and statistics, depth and gene coverage, consensus, VCF and variant tables, genotype CSV, sample summary |
| `batch_qc/` | MultiQC report and data |
| `batch_reports/` | Batch summary, distance tree, phylogeny files, HTML and PDF reports |
| `reference_panel/` | Validated reference and genotype panel outputs |
| `pipeline_info/` | Execution trace, timeline, DAG, report, and software versions |

The HTML report contains detailed tables and visualization; the PDF is a compact paginated summary with complete sample and E1/E2 coverage highlight rows. See the [Output specification](docs/output.md) for exact paths, fields, and conditional outputs.

## Genotype interpretation and C1

Edlib chooses the nearest reference by identity, then comparable bases, then accession. The historic `genotype` field and `predicted_genotype` are the **raw** nearest-reference prediction. `reportable_genotype` equals that prediction only when **all four C1 conditions pass simultaneously**; otherwise it is `Unassigned`.

| C1 condition | Threshold |
| --- | ---: |
| Comparable A/C/G/T aligned bases | ≥1,000 |
| Comparable fraction of canonical bases in the best reference | ≥0.10 |
| Identity over comparable aligned bases | ≥0.95 |
| Identity margin over the best reference of another genotype | ≥0.01 |

`confidence_status` is `criteria_met` when C1 passes, `insufficient_evidence` for an unambiguous prediction that fails one or more conditions, and `no_assignment` for an absent or ambiguous raw prediction. Component metrics and failed criteria remain in the CSV. **C1 is an operational evidence-sufficiency filter, not a calibrated probability or a universal guarantee of correctness.** It does not change Edlib or the reference search. See [Genotype assignment](docs/genotyping_method.md) and [Confidence framework](docs/confidence_framework.md).

## Phylogenetic interpretation

The routine tree is an **UPGMA tree of masked pairwise consensus distances**, with the configured reference dataset and sample consensuses whose mean depth meets `--min_phylogeny_depth`. It is a descriptive batch view, with no inferred dates, evolutionary model, or bootstrap support. It cannot establish transmission, geographic origin, lineage, or vaccine origin.

Absolute ACGT completeness means A/C/G/T consensus bases divided by full consensus length. The reported **50%** screen guides exploratory insertion of one query into a high-completeness backbone; **70%** guides exploratory broad-genotype grouping when multiple genomes are incomplete. These screens do not filter the tree and are separate from C1 genotype criteria. The proposed **95%** screen for fine within-genotype placement **was not validated** and is not an operational cutoff. See [Phylogenetic interpretation](docs/phylogenetic_interpretation.md).

## Validation and limitations

Version 0.2.1 is a documentation and release-metadata update to v0.2.0. The validated analysis components and reference assets are unchanged; the scientific evaluations have not been rerun for this patch release.

[Validation and benchmarking](docs/validation.md) separates BioSamples, sequencing units, unique genomes, dependent synthetic masking conditions, and trees. The main limits are predominantly submitter-provided Tier B genotype labels, scarce West African genomes, incomplete cohort independence and analytic blinding, and a documented public-label discrepancy for OQ148658.1. Completeness guidance depends on the tested taxon sets and masking patterns. Review the underlying evidence before claiming lineage, origin, transmission, phenotype, or fine-scale tree placement.

## Documentation

| Topic | Documents |
| --- | --- |
| Workflow and outputs | [Architecture](docs/architecture.md) · [Output specification](docs/output.md) · [Troubleshooting](docs/troubleshooting.md) |
| Methods and evidence | [Genotype method](docs/genotyping_method.md) · [Confidence framework](docs/confidence_framework.md) · [Phylogenetic interpretation](docs/phylogenetic_interpretation.md) · [Validation](docs/validation.md) |
| Data and development | [Reference panels](docs/reference_panel.md) · [Sequence provenance](docs/data_provenance.md) · [Reproducibility](docs/reproducibility.md) · [Development](docs/development.md) · [Changelog](CHANGELOG.md) |

## Citation and license

Cite the archived software version used in your analysis and the relevant underlying tools listed in [CITATIONS.md](CITATIONS.md). ChikScan v0.2.1 is archived at Zenodo ([version DOI: 10.5281/zenodo.25766626](https://doi.org/10.5281/zenodo.25766626)). The [concept DOI: 10.5281/zenodo.25766625](https://doi.org/10.5281/zenodo.25766625) identifies the project across releases. Machine-readable citation metadata is available in [CITATION.cff](CITATION.cff).

ChikScan is distributed under the [MIT license](LICENSE). Source data and third-party tools retain their own terms; see [Reference panels](docs/reference_panel.md). For contributions, open an issue describing the problem and its scientific scope, then submit a focused pull request with tests or a reproducible example. Changes to reference panels, C1, or interpretation criteria require separately documented scientific validation.
