"""Metrics regression tests for samtools 1.10/1.20 and low-depth BED."""

import importlib.util
import csv
import subprocess
from pathlib import Path

import pytest


SPEC = importlib.util.spec_from_file_location(
    "summarize_sample", Path(__file__).resolve().parents[1] / "bin" / "summarize_sample.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def write(tmp_path, name, contents):
    path = tmp_path / name
    path.write_text(contents)
    return str(path)


def test_flagstat_samtools_120_paired_supplementary_and_unmapped(tmp_path):
    path = write(tmp_path, "paired.txt", """110 + 0 in total (QC-passed reads + QC-failed reads)
100 + 0 primary
2 + 0 secondary
8 + 0 supplementary
3 + 0 duplicates
1 + 0 primary duplicates
90 + 0 mapped (81.82% : N/A)
80 + 0 primary mapped (80.00% : N/A)
100 + 0 paired in sequencing
70 + 0 properly paired (70.00% : N/A)
""")
    row = MODULE.parse_flagstat(path)
    assert row["reads_primary"] == 100
    assert row["reads_total"] == 110
    assert row["reads_primary_mapped"] == 80
    assert row["reads_secondary"] == 2
    assert row["reads_supplementary"] == 8
    assert row["alignment_records_unmapped"] == 20
    assert row["reads_properly_paired_pct"] == "70.00"


def test_flagstat_samtools_110_single_end_derived_primary(tmp_path):
    path = write(tmp_path, "single.txt", """11 + 0 in total (QC-passed reads + QC-failed reads)
1 + 0 secondary
2 + 0 supplementary
0 + 0 duplicates
7 + 0 mapped (63.64% : N/A)
0 + 0 paired in sequencing
0 + 0 properly paired (N/A : N/A)
""")
    row = MODULE.parse_flagstat(path)
    assert row["reads_primary"] == 8
    assert row["reads_primary_mapped"] == 4
    assert row["primary_count_source"] == "derived"
    assert row["reads_properly_paired_pct"] == ""


def test_flagstat_combines_qc_pass_and_fail(tmp_path):
    path = write(tmp_path, "qc.txt", """9 + 1 in total (QC-passed reads + QC-failed reads)
8 + 1 primary
1 + 0 secondary
0 + 0 supplementary
5 + 1 mapped (55.56% : 100.00%)
""")
    row = MODULE.parse_flagstat(path)
    assert row["reads_total"] == 10
    assert row["reads_primary"] == 9
    assert row["reads_mapped_pct"] == "60.00"


def test_idxstats_counts_unmapped_on_named_reference(tmp_path):
    path = write(tmp_path, "idx.txt", "chr1\t10\t5\t2\n*\t0\t0\t3\n")
    row = MODULE.parse_idxstats(path)
    assert row["idxstats_mapped_reads"] == 5
    assert row["idxstats_unmapped_reads"] == 5


def test_low_coverage_merges_adjacent_and_overlapping_intervals(tmp_path):
    path = write(tmp_path, "low.bed", "chr1\t5\t6\nchr1\t6\t7\nchr1\t6\t8\nchr1\t12\t13\nchr2\t5\t6\n")
    row = MODULE.parse_low_coverage_bed(path)
    assert row == {"low_coverage_intervals": 3, "low_coverage_bases": 5, "low_coverage_bed_rows": 5}


def test_low_coverage_rejects_negative_interval(tmp_path):
    path = write(tmp_path, "bad.bed", "chr1\t8\t7\n")
    with pytest.raises(ValueError):
        MODULE.parse_low_coverage_bed(path)


def test_summary_cli_and_aggregate_preserve_existing_columns(tmp_path):
    flag = write(tmp_path, "flag.txt", """4 + 0 in total (QC-passed reads + QC-failed reads)
3 + 0 primary
0 + 0 secondary
1 + 0 supplementary
0 + 0 primary duplicates
3 + 0 mapped (75.00% : N/A)
2 + 0 primary mapped (66.67% : N/A)
0 + 0 paired in sequencing
0 + 0 properly paired (N/A : N/A)
""")
    idx = write(tmp_path, "idx.txt", "chr1\t4\t3\t0\n*\t0\t0\t1\n")
    cov = write(tmp_path, "cov.csv", "total_bases,covered_bases_1x,covered_bases_10x,mean_depth,breadth_1x,breadth_10x\n4,2,1,3.0,0.5,0.25\n")
    gene = write(tmp_path, "gene.csv", "feature_name,feature_type,breadth_1x,breadth_10x\nE1,gene,0.5,0.25\n")
    consensus = write(tmp_path, "consensus.fa", ">sample\nANNC\n")
    bed = write(tmp_path, "low.bed", "chr1\t1\t2\nchr1\t2\t3\n")
    vcf = write(tmp_path, "variants.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\nchr1\t1\n")
    output = tmp_path / "summary.csv"
    script = Path(__file__).resolve().parents[1] / "bin" / "summarize_sample.py"
    subprocess.run(["python3", str(script), "--sample-id", "sample", "--flagstat", flag,
                    "--idxstats", idx, "--coverage-summary", cov, "--gene-coverage", gene,
                    "--consensus", consensus, "--low-coverage-bed", bed,
                    "--variants-vcf", vcf, "--output", str(output)], check=True)
    with output.open(newline="") as handle:
        row = next(csv.DictReader(handle))
    assert row["reads_primary"] == "3"
    assert row["alignment_records_total"] == "4"
    assert row["reads_primary_mapped"] == "2"
    assert row["reads_properly_paired_pct"] == ""
    assert row["low_coverage_intervals"] == "1"
    assert row["low_coverage_bed_rows"] == "2"
    assert row["genome_breadth_10x"] == "0.25"
    aggregate = tmp_path / "aggregate.csv"
    subprocess.run(["python3", str(script.parent / "aggregate_sample_summaries.py"),
                    "--summary", str(output), "--output", str(aggregate)], check=True)
    with aggregate.open(newline="") as handle:
        aggregated = next(csv.DictReader(handle))
    assert aggregated == row
