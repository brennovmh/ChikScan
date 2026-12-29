# Troubleshooting

- **Samplesheet rejected:** confirm the exact `sample,fastq_1,fastq_2` header, one read file for single-end or two for paired-end, and paths visible inside the execution environment. Check that rows sharing a sample ID represent its lanes.
- **Container runtime or permission error:** use one configured profile, confirm the runtime works outside Nextflow, and ensure `--outdir` and the Nextflow work directory are writable. The Docker profile runs with the invoking user's numeric UID/GID.
- **Reference validation fails:** inspect FASTA identifiers, GFF sequence IDs and genotype-panel header metadata. A custom panel needs separate provenance and validation; do not silently substitute one.
- **No genotype or `Unassigned` reportable call:** inspect the raw `predicted_genotype`, `confidence_status` and four C1 components in the per-sample genotype CSV. Low comparable bases, fraction, identity or margin can prevent reportability. A raw nearest reference is still visible.
- **Unexpected phylogenetic placement:** check absolute ACGT completeness, mapping depth, masked regions and reference membership. The routine UPGMA tree has no branch support; 50%/70% screens are descriptive, and 95% is not validated for fine placement.
- **Report differs from CSV:** use the CSV as the full audit record. The PDF is a compact summary; HTML provides more detail. Confirm that the renderer is from v0.2.0 or later for complete pagination.

For reproducible bug reports, include the ChikScan revision, Nextflow version, profile, redacted command, relevant trace/log excerpt and a minimal non-sensitive input. Do not attach clinical FASTQs, BAMs or identifiable metadata to public issues.
