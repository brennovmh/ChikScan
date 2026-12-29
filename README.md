# ChikScan

ChikScan is a Nextflow DSL2 workflow for chikungunya virus (CHIKV) sequencing analysis and genomic surveillance. From FASTQ reads it generates quality-control outputs, reference-guided consensus sequences, coverage and variant tables, nearest-reference genotype predictions, a batch distance tree, and HTML/PDF reports. It retains raw predictions alongside an operational evidence screen so that incomplete genomes remain visible without being presented as fully supported genotype calls.

## What the workflow does

The pipeline validates a samplesheet and CHIKV reference panel; merges multiple lanes for a sample; runs FastQC, fastp and MultiQC; selects a reference by read k-mer matching; aligns reads with BWA-MEM; computes depth and GFF-based coverage; calls variants and constructs a masked consensus; compares consensuses with a fixed genotype panel using Edlib; builds a batch consensus-distance UPGMA tree; and renders per-sample and batch outputs. Nextflow processes and containers/Conda environments are described in [Architecture](docs/architecture.md).

ChikScan is research software for surveillance analysis. Its genotype, phylogeny and variant outputs require review in the context of sequence quality, reference choice and epidemiological evidence. It is not a diagnostic test.

## Requirements and installation

- Nextflow ≥24.04.0 and its supported Java runtime.
- Docker for the documented container workflow. Conda, Singularity and Apptainer profiles are also defined.
- Local process labels request up to 2 CPUs, 4 GB memory and 4 hours per task. Concurrent jobs, input size and retained Nextflow work files increase total resource use; these process limits are not measured whole-run requirements.
- Sufficient storage for FASTQs, published results and the Nextflow `work/` directory.

Clone the repository for a local, inspectable run:

```bash
git clone https://github.com/brennovmh/ChikScan.git
cd ChikScan
nextflow run . -profile docker --input samplesheet.csv --outdir results
```

After the v0.2.0 tag is published, a version-pinned remote run is:

```bash
nextflow run brennovmh/ChikScan -r v0.2.0 -profile docker \
  --input samplesheet.csv --outdir results
```

The small bundled fixture can check installation with `nextflow run . -profile docker,test`. It is a workflow smoke test, not a scientific benchmark. Use `nextflow run . --help` for built-in options.

## Samplesheet and sequencing modes

Provide a CSV with `sample,fastq_1,fastq_2`. Use one row per lane; rows with the same sample ID are merged before analysis. Paths must resolve in the execution environment.

```csv
sample,fastq_1,fastq_2
sample_PE,/data/sample_PE_R1.fastq.gz,/data/sample_PE_R2.fastq.gz
sample_SE,/data/sample_SE.fastq.gz,
```

A populated `fastq_2` denotes paired-end input; a blank field denotes single-end input. See [Architecture](docs/architecture.md) for lane handling and [Troubleshooting](docs/troubleshooting.md) for path and container checks.

## Inputs and parameters

`--input` and `--outdir` are required outside the test profile. The bundled defaults are `assets/reference/NC_004162.2.fasta`, `NC_004162.2.gff`, `chikv_genotype_references.fasta` and `chikv_phylogeny_dataset.fasta`. Custom references can be supplied with `--reference_fasta`, `--reference_gff`, `--genotype_references` and `--phylogeny_references`; inspect their headers and annotation compatibility before use.

The workflow exposes `--skip_fastqc`, `--skip_fastp`, `--skip_multiqc`, `--skip_reference_prep`, `--skip_alignment`, `--skip_coverage`, `--skip_consensus`, `--skip_genotyping`, `--skip_phylogeny` and `--skip_report`. `--min_consensus_depth` defaults to 10; `--min_phylogeny_depth` defaults to 10 mean depth. The complete parameter schema is [nextflow_schema.json](nextflow_schema.json).

A local run with an explicit reference panel:

```bash
nextflow run . -profile docker \
  --input samplesheet.csv --outdir results \
  --reference_fasta references/chikv_panel.fasta \
  --reference_gff references/chikv_panel.gff \
  --genotype_references references/genotype_panel.fasta \
  --phylogeny_references references/phylogeny_panel.fasta
```

Do not treat this example as validation of a new panel. Panel composition changes the nearest-reference interpretation.

## Results and interpretation

`results/` contains `batch_qc/`, `batch_reports/`, `pipeline_info/`, `reference_panel/` and one directory per sample with assembly, BAM, coverage, genotyping, QC, reference selection, summary and variant outputs. [Output specification](docs/output.md) lists paths and fields. The HTML report carries detailed tables; the PDF is a compact paginated summary with complete sample and E1/E2 coverage highlight rows and repeated table headers.

The historical `genotype` field and `predicted_genotype` are the raw Edlib nearest-reference prediction. `reportable_genotype` contains a genotype only when all four **C1** evidence conditions pass simultaneously: ≥1,000 comparable A/C/G/T bases, comparable fraction ≥0.10, identity ≥0.95 and a ≥0.01 identity margin over the best reference of another genotype. Otherwise it is `Unassigned`, while the raw prediction and component metrics remain available. C1 assesses operational evidence sufficiency. It is neither a calibrated probability nor a universal guarantee of correctness. See [Genotype assignment](docs/genotyping_method.md) and [Confidence framework](docs/confidence_framework.md).

The 50% absolute ACGT-completeness screen is exploratory guidance for placing one query into a high-completeness phylogenetic backbone; 70% is exploratory guidance for broad genotype grouping when multiple sequences are incomplete. Neither filters the tree or guarantees stable topology. A 95% screen for fine within-genotype placement was **not validated**. See [Phylogenetic interpretation](docs/phylogenetic_interpretation.md).

## Evidence and limitations

[Validation and benchmarking](docs/validation.md) distinguishes BioSamples, sequencing units, unique sequences, synthetic masking conditions and trees. Main limits include predominantly submitter-provided Tier B genotype labels, few West African genomes, incomplete cohort independence and analytic blinding, and a documented public-label discrepancy for OQ148658.1. Completeness screens are purpose-specific research guidance. Consult the frozen evidence before interpreting a result as a lineage, origin, transmission event or phenotype.

## Documentation, citation and contribution

- [Architecture](docs/architecture.md) · [Output specification](docs/output.md) · [Reference panels](docs/reference_panel.md) · [Sequence provenance](docs/data_provenance.md)
- [Genotype method](docs/genotyping_method.md) · [Confidence framework](docs/confidence_framework.md) · [Phylogenetic interpretation](docs/phylogenetic_interpretation.md)
- [Validation](docs/validation.md) · [Reproducibility](docs/reproducibility.md) · [Troubleshooting](docs/troubleshooting.md) · [Development](docs/development.md)
- [Changelog](CHANGELOG.md) · [Software citation](CITATION.cff) · [Tool references](CITATIONS.md)

The code is distributed under the existing [MIT license](LICENSE). Source data and third-party tools retain their own terms; see [Reference panels](docs/reference_panel.md). For contributions, open an issue describing the problem and its scientific scope, then submit a focused pull request with tests or a reproducible example. Changes to reference panels, C1 or interpretation criteria require separately documented scientific validation.

If using ChikScan, cite the archived software version when available and the relevant underlying tools in [CITATIONS.md](CITATIONS.md). A DOI has not been assigned at this preparation stage.
