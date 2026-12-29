# Genotyping alignment method

## Change and interpretation

`bin/assign_chikv_genotype_baseline.py` preserves the prior k-mer anchor and
fixed-offset implementation. The active script uses Edlib 1.3.9.post1 global
pairwise edit alignment for each consensus/reference pair. Its alignment path
supports internal insertions and deletions. Terminal gaps are ignored for the
reported gap count. The panel of seven references is unchanged.

Identity is matches / comparable aligned columns, where both bases are A, C,
G, or T. `mismatches` counts differences among those columns. `gaps` counts
internal gap columns separately; neither gaps nor ambiguous bases enter the
identity denominator. `ambiguous_bases` counts noncanonical bases across the
two input sequences, including masked Ns. `comparable_fraction` divides
comparable columns by the number of A/C/G/T bases in the reference. These
numbers must be read together: a short high identity segment in an otherwise
masked genome is not strong evidence of genotype. Edlib's minimum edit path
can also be nonunique around repeats and long masked tracts; the CIGAR and
gap count may vary in such regions even when the comparable identity is stable.

References are ranked by identity, then comparable bases, then accession. The
margin is the best identity minus the identity of the best reference carrying
a *different* genotype. It is blank when no second genotype is available.
Equal identity across genotypes gives an ambiguous result. No identity,
completeness, or margin threshold changes the raw reference-selection
algorithm. A separate C1 status layer evaluates four frozen evidence criteria
documented in [`confidence_framework.md`](confidence_framework.md).
`genotype` retains the raw nearest-reference inference and
`predicted_genotype` names it explicitly. Only `reportable_genotype` is
eligible for reporting after C1; it is `Unassigned` when the prediction is
absent or evidence is insufficient. `lineage=unassigned` and `source=unknown`
remain intentional: reference annotations cannot validate sample lineage or
vaccine/wild origin.

The HTML/PDF report distinguishes predicted and reportable genotypes and shows
the C1 component results. Sample source unknown is expected and does not itself
raise a genotyping alert. Phylogeny retains its separate tree algorithm;
metadata distinguish C1 reportability from nearest-reference proximity.
Absolute-completeness screens are descriptive and do not filter a tree.

## Reproduction

The Docker profile pulls the pinned public
[BioContainers python-edlib image](https://bioconda.github.io/recipes/python-edlib/README.html)
automatically:

```bash
nextflow run . -profile docker,test
```

Alternatively, use Nextflow's Conda profile. The module environment pins
Python 3.12.12, pip 25.3, and Edlib 1.3.9.post1. The public Docker image is
pinned by its manifest digest and includes Python 3.12.12 and Edlib 1.3.9.post1.

```bash
python3 -m pip install edlib==1.3.9.post1
python3 tests/test_genotype_alignment.py
python3 tests/test_biological_regression.py
python3 bin/benchmark_chikv_genotype.py \
  --consensuses /path/to/PRJNA294670/reference/published_genomes.fasta \
  --references assets/reference/chikv_genotype_references.fasta \
  --mafft /path/to/genotype_benchmark/mafft_comparison/method_comparison.csv \
  --output /tmp/chikscan_genotype_benchmark.csv
```

The MAFFT CSV accepts either `sample_id,best_reference,genotype,identity` or
the columns in the previous `method_comparison.csv`. Identity defaults to a
fraction between 0 and 1; use `--mafft-identity-scale percent` for percentage
values. The optional known genotype CSV needs `sample_id,genotype`; the
previous MAFFT comparison already has `expected_genotype`. Output includes
per-sample runtimes, genotype agreement, identities and differences in
percentage points, selected references, margins, and coverage metrics. A
summary JSON is written beside the CSV.

## PRJNA294670 benchmark

The benchmark used the 205 public genomes and the previous per-sample MAFFT
comparison from the local validation dataset. Results are saved as
[`prjna294670_edlib.csv`](benchmarks/prjna294670_edlib.csv) and
[`prjna294670_edlib.summary.json`](benchmarks/prjna294670_edlib.summary.json).

| Measure | Baseline | Edlib | MAFFT, best reference | MAFFT, baseline reference |
| --- | ---: | ---: | ---: | ---: |
| Mean identity | 98.929% | 99.836% | 99.881% | 99.861% |
| Minimum identity | 71.641% | 97.631% | 97.597% | 97.597% |

Edlib agreed with MAFFT on genotype for 205/205 genomes and with known
genotypes for 202/202; three records had `Unknown` expected genotype and were
excluded from that denominator. Edlib and MAFFT selected the same reference
for 201/205 genomes. The four reference differences all remained within the
Asian genotype. The mean Edlib minus MAFFT best-reference identity was
-0.045 percentage points; the largest absolute difference was -0.538 points.
The baseline and Edlib genotype calls agreed for 205/205 genomes, while their
selected references agreed for 169/205. Assignment time across all 205
genomes was 13.77 seconds for the baseline and 18.94 seconds for Edlib on this
machine, excluding file I/O. No change was made to target the four reference
differences.

Input SHA-256 hashes:

| Input | SHA-256 |
| --- | --- |
| `published_genomes.fasta` | `3fd84137566f443e00424dd82d44d6c1e0c287b98f323c6667e178fea23fdbf0` |
| `method_comparison.csv` | `ee0a29b7cb0d7e26afd8d003c187b3eb64fce3295a9f8e51bf5b317f26108e1f` |
| `chikv_genotype_references.fasta` | `589cd38524ccff1e497e45bd9479155f56968ea07bf3537753dec76370c25981` |

The original inputs remain outside this repository and were not edited. Edlib
uses a minimum edit alignment, while MAFFT uses a different alignment model;
their identities and reference rankings need not be identical. These results
support the new method on this panel but do not establish a confidence cutoff
or validate lineage or sample origin.
