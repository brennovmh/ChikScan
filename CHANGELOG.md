# Changelog

## 0.2.1

- Redesigned the README and continuous workflow metro map; added a reproducible Python figure source and vector PDF export.
- Synchronized the software version, citation metadata and invocation examples.
- No changes to scientific algorithms, Nextflow analysis modules, reference panels, bundled test inputs or C1/phylogeny interpretation criteria. Frozen validation results remain unchanged and were not regenerated for this documentation patch.

## 0.2.0

- Documented per-record GenBank/RefSeq sequence correspondence, observed
  recrops and data-rights limitations; replaced unverifiable example FASTQs
  with deterministic, nonclinical reference-derived reads.
- Added the confirmed software author order and affiliations to CITATION.cff.
- Paginated PDF sample and E1/E2 coverage tables without dropping rows;
  repeated column headers and retained all report alerts across pages.
- Added the frozen C1 genotype evidence-status layer while preserving the
  Edlib prediction and legacy `genotype` field; added explicit reportable
  genotype, component pass/fail, and status fields.
- Updated batch reports and phylogeny metadata to distinguish reportable calls
  from raw predictions and nearest-reference proximity.
- Added absolute ACGT completeness and non-filtering 50%/70% task-specific
  exploratory phylogeny screens; fine intragenotypic adequacy remains
  unassessed automatically.
- Added regression and boundary tests for C1 and completeness screens.
- Replaced fixed-offset genotype identity estimation with Edlib pairwise
  alignment while preserving the previous method as a benchmark baseline.
- Added comparable-base, mismatch, gap, ambiguity, and between-genotype
  margin metrics; separated nearest-reference metadata from sample lineage
  and source interpretation.
- Pinned a public BioContainers Edlib image and the Conda environment.
- Added unit tests, a 205-genome PRJNA294670 comparison with prior MAFFT
  results, and a reproducible benchmark script.

## 0.1.0-dev

- Initial Nextflow DSL2 scaffold.
- Added samplesheet validation.
- Added lane merging.
- Added FastQC, fastp, and MultiQC modules.
- Added initial README and output documentation.
- Added per-sample summary CSV generation.
- Added nucleotide variant CSV table generation from VCF output.
- Added amino-acid mutation CSV generation for CDS-overlapping variants.
- Added batch-level sample summary CSV aggregation.
- Added nearest-reference CHIKV genotype/lineage CSV output.
- Added batch consensus distance matrix and UPGMA Newick tree output.
- Added batch HTML/PDF report generation.
- Added GitHub Actions smoke test documentation and workflow.
- Added wild/vaccine source labels for genotyping and phylogeny outputs.
- Added curated CHIKV genotype reference FASTA and per-sample reference selection.
- Added batch report source summaries, alerts, gene coverage plots, and exported phylogeny SVG.
