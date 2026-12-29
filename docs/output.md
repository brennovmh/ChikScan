# ChikScan Output

## Current Output Structure

```text
<OUTDIR>/
├── batch_qc/
│   └── multiqc/
├── pipeline_info/
├── reference_panel/
├── batch_reports/
│   └── phylogeny/
└── <sample_id>/
    ├── assembly/
    ├── fastq/
    │   └── trimmed/
    ├── bam/
    ├── coverage/
    ├── genotyping/
    ├── reference_selection/
    ├── summary/
    ├── variant_calling/
    ├── log/
    │   └── fastp/
    └── qc/
        ├── fastp/
        └── fastqc/
            ├── post_trim/
            └── pre_trim/
```

## Current Files

### FastQC

- `<sample_id>/qc/fastqc/pre_trim/*_fastqc.html`
- `<sample_id>/qc/fastqc/pre_trim/*_fastqc.zip`
- `<sample_id>/qc/fastqc/post_trim/*_fastqc.html`
- `<sample_id>/qc/fastqc/post_trim/*_fastqc.zip`

### fastp

- `<sample_id>/fastq/trimmed/*.fastp.fastq.gz`
- `<sample_id>/qc/fastp/*.fastp.html`
- `<sample_id>/qc/fastp/*.fastp.json`
- `<sample_id>/log/fastp/*.fastp.log`

### Alignment

- `<sample_id>/bam/*.sorted.bam`
- `<sample_id>/bam/*.sorted.bam.bai`
- `<sample_id>/bam/*.flagstat.txt`
- `<sample_id>/bam/*.idxstats.txt`

### Coverage

- `<sample_id>/coverage/*.depth.tsv`
- `<sample_id>/coverage/*.coverage_summary.csv`
- `<sample_id>/coverage/*.gene_coverage.csv`

### Summary

- `<sample_id>/summary/*.summary.csv`
- `batch_reports/sample_summary.csv`
- `batch_reports/chikscan_report.html`
- `batch_reports/chikscan_report.pdf`
- `batch_reports/chikscan_phylogeny.svg`

The HTML report includes the ChikScan logo, sample source-unknown counts,
automated interpretation notes, alert tables, genotyping status/metadata tables,
genome coverage bars, gene/domain coverage heatmaps at >=10x with explicit
E2 and E1 columns when annotated, and a colored phylogeny. The PDF is a compact
executive report with batch counts, interpretation notes, sample-level
genotype/coverage, and E1/E2 coverage highlights. Sample and coverage tables
continue across PDF pages with repeated column headers and without row limits;
missing numeric values display as N/A. Lineage fields are omitted
from rendered reports, and exhaustive CSV fields,
Newick strings, and full metadata tables remain in the HTML/CSV outputs.

### Genotyping

- `<sample_id>/genotyping/*.genotype.csv`

The genotyping CSV retains its original columns and adds mismatches, internal
gaps, comparable fraction of canonical reference bases, and the identity margin
to the best reference of a different genotype. It also adds explicit predicted
and reportable genotype fields and C1 status/component fields. Edlib aligns internal indels;
terminal gaps do not enter the gap count. Identity uses only aligned columns
with A/C/G/T in both sequences. `ambiguous_bases` counts noncanonical bases in
both input sequences; these bases are excluded from identity. Identity and
distance exclude gaps, which are reported separately. `lineage` is
`unassigned` and `source` is `unknown` for samples. The closest reference's
annotations appear in `nearest_reference_lineage` and
`nearest_reference_source`. `status=nearest_reference_only` describes a
proximity result, not a validated lineage assignment. A tie across distinct
genotypes yields `status=ambiguous` and `identity_margin=0`. The historical
`genotype` field remains the raw nearest-reference prediction;
`predicted_genotype` names it explicitly. `reportable_genotype` is populated
only when all four C1 criteria pass, otherwise it is `Unassigned`.
`confidence_status` distinguishes `criteria_met`, `insufficient_evidence`,
and `no_assignment`. Component pass fields and `confidence_failed_criteria`
preserve the reason. C1 is not a calibrated probability. The bundled
seven-reference panel is unchanged.

### Reference Selection

- `<sample_id>/reference_selection/*.reference_selection.csv`

The reference selection CSV reports k-mer scores for every candidate reference
record and marks the selected record with `selected=true`. The selected FASTA
record is used for alignment and consensus generation.

### Phylogeny

- `batch_reports/phylogeny/chikscan.alignment.fasta`
- `batch_reports/phylogeny/chikscan.distance_matrix.csv`
- `batch_reports/phylogeny/chikscan.phylogeny_metadata.csv`
- `batch_reports/phylogeny/chikscan.tree.nwk`

The phylogeny metadata CSV reports each tree label, whether the record is a
reference or sample, reportable genotype, raw predicted genotype, confidence
status, nearest-reference genotype, absolute ACGT completeness, and two
task-specific exploratory screens. Tree labels include the inferred source, for
example `sample_1__source-wild` or `sample_1__source-vaccine`.
Sample consensus sequences with mean depth below `--min_phylogeny_depth` are
excluded from the tree so low-coverage assemblies do not affect batch
phylogeny.
In the HTML report, batch samples included in the tree are highlighted with a
teal row, while vaccine-source references are marked with an orange outlined
marker so proximity to vaccine references can be inspected visually.
The default phylogeny uses the bundled broad CHIKV phylogeny dataset plus input
sample consensuses that pass `--min_phylogeny_depth`. The 50% backbone-insertion
and 70% broad-group screens are descriptive only and never remove a sample from
a tree. Fine intragenotypic adequacy is not automatically assessed. Absolute
completeness is ACGT/full consensus length, not read depth, breadth at a depth
threshold, comparable fraction, or relative base retention.

### Consensus and Variants

- `<sample_id>/assembly/*.consensus.fasta`
- `<sample_id>/assembly/*.low_coverage.bed`
- `<sample_id>/variant_calling/*.variants.vcf.gz`
- `<sample_id>/variant_calling/*.variants.vcf.gz.csi`
- `<sample_id>/variant_calling/*.variants.csv`
- `<sample_id>/variant_calling/*.aa_mutations.csv`

### MultiQC

- `batch_qc/multiqc/multiqc_report.html`
- `batch_qc/multiqc/multiqc_report_data/`

### Pipeline Information

- `pipeline_info/execution_report.html`
- `pipeline_info/execution_timeline.html`
- `pipeline_info/execution_trace.txt`
- `pipeline_info/pipeline_dag.html`
- `pipeline_info/software_versions.yml`

### Reference Panel

- `reference_panel/reference.fasta`
- `reference_panel/reference.gff`
- `reference_panel/reference_panel.csv`
- `reference_panel/genotype_references.fasta`
- `reference_panel/genotype_reference_panel.csv`

## Planned Output Additions

- richer report plots
- publication-grade tree rendering
