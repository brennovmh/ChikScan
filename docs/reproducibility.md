# Reproducibility

Record the ChikScan tag and commit, Nextflow version, profile, complete command, samplesheet checksum, reference-asset checksums, container image identifiers or Conda environment, and output manifest. The current release manifest version is `0.2.1`; use `-r v0.2.1` after the tag is published. The validated v0.2.0 release remains independently pinned by its original tag and commit; use that tag when reproducing the original release. The v0.2.1 patch changes only documentation and release metadata. The Docker genotyper image is digest-pinned in its module. Other process images use explicit tags; preserve the resolved image identifiers for an exact rerun.

For a public fixture smoke check from a local checkout:

```bash
nextflow run . -profile docker,test
```

For a local Python regression check, use Python 3.11 with the project validation environment and run `python -m pytest -q -p no:cacheprovider tests`. This test does not replace a scientific workflow run. The frozen I.1 integrated candidate/baseline runs and I.2 report-only tests are documented in the separate local validation archive. They were not rerun for documentation preparation.

Keep inputs and derived outputs distinct. A BioSample can produce PE and SE-all conditions, and masking conditions inherit their source genome. The public reproducibility package should contain scripts, accession lists, protocols, aggregate tables and hashes after rights review. Do not place clinical reads, BAMs, VCFs, identifiable metadata or GISAID sequences in a public repository without specific authorization. See [Validation](validation.md) for denominators and [Reference panels](reference_panel.md) for bundled assets.
