#!/usr/bin/env python3

import csv
import subprocess
import sys
import tempfile
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]


def run(command, expect_success=True):
    result = subprocess.run(
        command,
        cwd=REPO,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if expect_success and result.returncode != 0:
        raise AssertionError(
            f"Command failed: {' '.join(command)}\nSTDOUT={result.stdout}\nSTDERR={result.stderr}"
        )
    if not expect_success and result.returncode == 0:
        raise AssertionError(f"Command unexpectedly succeeded: {' '.join(command)}")
    return result


def read_one_csv(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise AssertionError(f"{path}: expected one row, observed {len(rows)}")
    return rows[0]


def write(path, content):
    path.write_text(content)
    return path


def test_wild_and_vaccine_assignment(tmp_path):
    refs = write(
        tmp_path / "refs.fasta",
        ">wild_ref|genotype=ECSA|lineage=wild_test|source=wild\n"
        "ACGTACGTACGT\n"
        ">vaccine_ref|genotype=Asian|lineage=vaccine_test|source=vaccine\n"
        "TTTTACGTACGT\n",
    )
    wild_consensus = write(tmp_path / "wild.fasta", ">wild_sample\nACGTACGTACGT\n")
    vaccine_consensus = write(tmp_path / "vaccine.fasta", ">vaccine_sample\nTTTTACGTACGT\n")

    run([
        "python3",
        "bin/validate_genotype_references.py",
        "--fasta",
        str(refs),
        "--output",
        str(tmp_path / "validated.csv"),
    ])

    run([
        "python3",
        "bin/assign_chikv_genotype.py",
        "--sample-id",
        "wild_sample",
        "--consensus",
        str(wild_consensus),
        "--references",
        str(refs),
        "--output",
        str(tmp_path / "wild.csv"),
    ])
    wild = read_one_csv(tmp_path / "wild.csv")
    assert wild["source"] == "unknown"
    assert wild["nearest_reference_source"] == "wild"
    assert wild["best_reference"] == "wild_ref"

    run([
        "python3",
        "bin/assign_chikv_genotype.py",
        "--sample-id",
        "vaccine_sample",
        "--consensus",
        str(vaccine_consensus),
        "--references",
        str(refs),
        "--output",
        str(tmp_path / "vaccine.csv"),
    ])
    vaccine = read_one_csv(tmp_path / "vaccine.csv")
    assert vaccine["source"] == "unknown"
    assert vaccine["nearest_reference_source"] == "vaccine"
    assert vaccine["best_reference"] == "vaccine_ref"


def test_vaccine_reference_proximity_does_not_make_sample_vaccine(tmp_path):
    refs = write(
        tmp_path / "refs.fasta",
        ">vaccine_ref|genotype=ECSA|lineage=vaccine_test|source=vaccine\n"
        "ACGTACGTACGT\n",
    )
    consensus = write(tmp_path / "field_sample.fasta", ">field_sample\nACGTACGTTCGT\n")
    run([
        "python3",
        "bin/assign_chikv_genotype.py",
        "--sample-id",
        "field_sample",
        "--consensus",
        str(consensus),
        "--references",
        str(refs),
        "--output",
        str(tmp_path / "field_sample.csv"),
    ])
    row = read_one_csv(tmp_path / "field_sample.csv")
    assert row["best_reference"] == "vaccine_ref"
    assert row["source"] == "unknown"
    assert "sample origin cannot be inferred" in row["note"]


def test_invalid_headers_fail(tmp_path):
    invalid_source = write(
        tmp_path / "invalid_source.fasta",
        ">bad|genotype=ECSA|lineage=x|source=laboratory\nACGT\n",
    )
    missing_source = write(
        tmp_path / "missing_source.fasta",
        ">bad|genotype=ECSA|lineage=x\nACGT\n",
    )

    run(
        [
            "python3",
            "bin/validate_genotype_references.py",
            "--fasta",
            str(invalid_source),
            "--output",
            str(tmp_path / "invalid.csv"),
        ],
        expect_success=False,
    )
    run(
        [
            "python3",
            "bin/validate_genotype_references.py",
            "--fasta",
            str(missing_source),
            "--output",
            str(tmp_path / "missing.csv"),
        ],
        expect_success=False,
    )


def test_no_comparable_bases(tmp_path):
    refs = write(
        tmp_path / "refs.fasta",
        ">wild_ref|genotype=ECSA|lineage=wild_test|source=wild\nACGTACGT\n",
    )
    consensus = write(tmp_path / "ambiguous.fasta", ">ambiguous\nNNNNNNNN\n")
    run([
        "python3",
        "bin/assign_chikv_genotype.py",
        "--sample-id",
        "ambiguous",
        "--consensus",
        str(consensus),
        "--references",
        str(refs),
        "--output",
        str(tmp_path / "ambiguous.csv"),
    ])
    row = read_one_csv(tmp_path / "ambiguous.csv")
    assert row["status"] == "failed"
    assert row["source"] == "unknown"
    assert row["compared_bases"] == "0"


def test_dataset_style_headers_assign_genotype(tmp_path):
    refs = write(
        tmp_path / "refs.fasta",
        ">KP164569|Homo_sapiens|Brazil_Feira_de_Santana-BA|28-Aug-2014\n"
        "ACGTACGTACGT\n"
        ">KY575569|Homo_sapiens|USA|2014\n"
        "TTTTACGTACGT\n",
    )
    consensus = write(tmp_path / "sample.fasta", ">sample\nACGTACGTACGT\n")
    run([
        "python3",
        "bin/validate_genotype_references.py",
        "--fasta",
        str(refs),
        "--output",
        str(tmp_path / "validated.csv"),
    ])
    run([
        "python3",
        "bin/assign_chikv_genotype.py",
        "--sample-id",
        "sample",
        "--consensus",
        str(consensus),
        "--references",
        str(refs),
        "--output",
        str(tmp_path / "sample.csv"),
    ])
    row = read_one_csv(tmp_path / "sample.csv")
    assert row["genotype"] == "ECSA"
    assert row["lineage"] == "unassigned"
    assert row["nearest_reference_lineage"] == "KP164569"
    assert row["source"] == "unknown"


def test_lr2006_opy1_reference_is_vaccine_labeled(tmp_path):
    validated = tmp_path / "validated.csv"
    run([
        "python3",
        "bin/validate_genotype_references.py",
        "--fasta",
        "assets/reference/chikv_genotype_references.fasta",
        "--output",
        str(validated),
    ])
    with open(validated, newline="") as handle:
        rows = {row["reference_id"]: row for row in csv.DictReader(handle)}
    assert rows["DQ443544.2"]["source"] == "vaccine"

    bare_reference = write(tmp_path / "bare_reference.fasta", ">DQ443544.2\nACGTACGTACGT\n")
    run([
        "python3",
        "bin/build_chikv_phylogeny.py",
        "--reference",
        str(bare_reference),
        "--alignment",
        str(tmp_path / "alignment.fasta"),
        "--distances",
        str(tmp_path / "distances.csv"),
        "--metadata",
        str(tmp_path / "metadata.csv"),
        "--tree",
        str(tmp_path / "tree.nwk"),
    ])
    with open(tmp_path / "metadata.csv", newline="") as handle:
        phylogeny_rows = list(csv.DictReader(handle))
    assert phylogeny_rows[0]["genotype"] == "ECSA"
    assert phylogeny_rows[0]["lineage"] == "IOL_LR2006_OPY1"
    assert phylogeny_rows[0]["source"] == "vaccine"
    assert phylogeny_rows[0]["tree_label"] == "DQ443544.2__source-vaccine"


def test_phylogeny_does_not_mark_divergent_sample_as_vaccine(tmp_path):
    refs = write(
        tmp_path / "refs.fasta",
        ">vaccine_ref|genotype=ECSA|lineage=vaccine_test|source=vaccine\n"
        "ACGTACGTACGT\n",
    )
    consensus = write(tmp_path / "field_sample.fasta", ">field_sample\nACGTACGTTCGT\n")
    run([
        "python3",
        "bin/build_chikv_phylogeny.py",
        "--consensus",
        str(consensus),
        "--reference",
        str(refs),
        "--alignment",
        str(tmp_path / "alignment.fasta"),
        "--distances",
        str(tmp_path / "distances.csv"),
        "--metadata",
        str(tmp_path / "metadata.csv"),
        "--tree",
        str(tmp_path / "tree.nwk"),
    ])
    with open(tmp_path / "metadata.csv", newline="") as handle:
        rows = {row["record_id"]: row for row in csv.DictReader(handle)}
    assert rows["vaccine_ref"]["source"] == "vaccine"
    assert rows["field_sample"]["nearest_reference"] == "vaccine_ref"
    assert rows["field_sample"]["source"] == "wild"
    assert rows["field_sample"]["tree_label"] == "field_sample__source-wild"


def test_default_phylogeny_dataset_contains_vaccine_reference_and_input_sample(tmp_path):
    consensus = write(tmp_path / "input_sample.fasta", ">input_sample\nATGGATTCTGTG\n")
    run([
        "python3",
        "bin/build_chikv_phylogeny.py",
        "--consensus",
        str(consensus),
        "--reference",
        "assets/reference/chikv_phylogeny_dataset.fasta",
        "--alignment",
        str(tmp_path / "alignment.fasta"),
        "--distances",
        str(tmp_path / "distances.csv"),
        "--metadata",
        str(tmp_path / "metadata.csv"),
        "--tree",
        str(tmp_path / "tree.nwk"),
    ])
    with open(tmp_path / "metadata.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    by_record = {row["record_id"]: row for row in rows}
    assert by_record["DQ443544.2"]["role"] == "reference"
    assert by_record["DQ443544.2"]["source"] == "vaccine"
    assert by_record["input_sample"]["role"] == "sample"
    assert len([row for row in rows if row["role"] == "reference"]) > 60


def test_report_hides_lineage_column(tmp_path):
    sample_summary = write(
        tmp_path / "summary.csv",
        "sample_id,genome_breadth_1x,genome_breadth_10x,genome_mean_depth,consensus_n_fraction\n"
        "sample,0.95,0.90,100,0.01\n",
    )
    genotype = write(
        tmp_path / "genotype.csv",
        "sample_id,best_reference,genotype,lineage,source,identity,distance,compared_bases,ambiguous_bases,status,note\n"
        "sample,KP164569,ECSA,KP164569,wild,0.99,0.01,100,0,assigned,\n",
    )
    metadata = write(
        tmp_path / "metadata.csv",
        "tree_label,record_id,role,genotype,lineage,source,nearest_reference,nearest_distance,compared_bases\n"
        "sample__source-wild,sample,sample,ECSA,KP164569,wild,KP164569,0.01,100\n",
    )
    tree = write(tmp_path / "tree.nwk", "sample__source-wild:0.000000;\n")
    html = tmp_path / "report.html"
    pdf = tmp_path / "report.pdf"
    run([
        "python3",
        "bin/render_chikscan_report.py",
        "--sample-summary",
        str(sample_summary),
        "--genotypes",
        str(genotype),
        "--tree",
        str(tree),
        "--phylogeny-metadata",
        str(metadata),
        "--html",
        str(html),
        "--pdf",
        str(pdf),
    ])
    content = html.read_text()
    assert "<th>lineage</th>" not in content
    assert "| wild | ECSA | KP164569" not in content


def test_html_phylogeny_highlights_samples_and_vaccine_references(tmp_path):
    sample_summary = write(
        tmp_path / "summary.csv",
        "sample_id,genome_breadth_1x,genome_breadth_10x,genome_mean_depth,consensus_n_fraction\n"
        "run_sample,0.95,0.90,100,0.01\n"
        "filtered_sample,0.50,0.40,5,0.20\n",
    )
    genotype = write(
        tmp_path / "genotype.csv",
        "sample_id,best_reference,genotype,lineage,source,identity,distance,compared_bases,ambiguous_bases,status,note\n"
        "run_sample,DQ443544.2,ECSA,IOL_LR2006_OPY1,vaccine,0.99,0.01,100,0,assigned,\n"
        "filtered_sample,DQ443544.2,ECSA,IOL_LR2006_OPY1,vaccine,0.80,0.20,100,0,assigned,\n",
    )
    metadata = write(
        tmp_path / "metadata.csv",
        "tree_label,record_id,role,genotype,lineage,source,nearest_reference,nearest_distance,compared_bases\n"
        "DQ443544.2__source-vaccine,DQ443544.2,reference,ECSA,IOL_LR2006_OPY1,vaccine,DQ443544.2,0.000000,12\n"
        "run_sample__source-wild,run_sample,sample,ECSA,IOL_LR2006_OPY1,wild,DQ443544.2,0.010000,12\n",
    )
    tree = write(
        tmp_path / "tree.nwk",
        "(DQ443544.2__source-vaccine:0.000000,run_sample__source-wild:0.010000):0.000000;\n",
    )
    html = tmp_path / "report.html"
    pdf = tmp_path / "report.pdf"
    run([
        "python3",
        "bin/render_chikscan_report.py",
        "--sample-summary",
        str(sample_summary),
        "--genotypes",
        str(genotype),
        "--tree",
        str(tree),
        "--phylogeny-metadata",
        str(metadata),
        "--html",
        str(html),
        "--pdf",
        str(pdf),
    ])
    content = html.read_text()
    assert "run_sample</text>" in content
    assert "run_sample__source-vaccine</text>" not in content
    assert "run_sample__source-wild</text>" not in content
    assert "analysis sample" in content
    assert "VACCINE" in content
    assert "nearest=DQ443544.2 d=0.010000 | nearest vaccine reference" in content
    assert "filtered_sample" in content
    assert "--min_phylogeny_depth" in content


def test_pdf_keeps_long_sample_ids(tmp_path):
    long_sample = "SAMPLE_WITH_A_VERY_LONG_IDENTIFIER_RUN_20260622_BATCH_ABC123456789"
    sample_summary = write(
        tmp_path / "summary.csv",
        "sample_id,genome_breadth_1x,genome_breadth_10x,genome_mean_depth,consensus_n_fraction\n"
        f"{long_sample},0.95,0.90,100,0.01\n",
    )
    genotype = write(
        tmp_path / "genotype.csv",
        "sample_id,best_reference,genotype,lineage,source,identity,distance,compared_bases,ambiguous_bases,status,note\n"
        f"{long_sample},KP164569,ECSA,KP164569,wild,0.99,0.01,100,0,assigned,\n",
    )
    gene_rows = write(
        tmp_path / "gene.csv",
        "sample_id,seqid,feature_type,feature_id,feature_name,product,start,end,breadth_1x,breadth_10x,mean_depth,min_depth\n"
        f"{long_sample},NC_004162.2,gene,E1,E1,E1,1,100,1.0,0.9,100,80\n",
    )
    html = tmp_path / "report.html"
    pdf = tmp_path / "report.pdf"
    run([
        "python3",
        "bin/render_chikscan_report.py",
        "--sample-summary",
        str(sample_summary),
        "--genotypes",
        str(genotype),
        "--gene-coverage",
        str(gene_rows),
        "--html",
        str(html),
        "--pdf",
        str(pdf),
    ])
    content = pdf.read_bytes().decode("latin-1")
    assert long_sample in content
    assert long_sample[:31] + "..." not in content


def test_reference_selection_can_allow_no_match(tmp_path):
    refs = write(tmp_path / "refs.fasta", ">ref\nACGTACGTACGTACGTACGTACGTACGTACGT\n")
    reads = write(
        tmp_path / "reads.fastq",
        "@read1\nTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    )
    selected = tmp_path / "selected.fasta"

    run(
        [
            "python3",
            "bin/select_reference.py",
            "--sample-id",
            "no_match",
            "--reads",
            str(reads),
            "--references",
            str(refs),
            "--selected-fasta",
            str(selected),
            "--output",
            str(tmp_path / "strict.csv"),
            "--kmer-size",
            "15",
        ],
        expect_success=False,
    )
    run([
        "python3",
        "bin/select_reference.py",
        "--sample-id",
        "no_match",
        "--reads",
        str(reads),
        "--references",
        str(refs),
        "--selected-fasta",
        str(selected),
        "--output",
        str(tmp_path / "allowed.csv"),
        "--kmer-size",
        "15",
        "--allow-no-match",
    ])
    row = read_one_csv(tmp_path / "allowed.csv")
    assert row["selected"] == "false"
    assert row["score"] == "0"
    assert selected.exists()


def main():
    with tempfile.TemporaryDirectory() as directory:
        tmp_path = Path(directory)
        test_wild_and_vaccine_assignment(tmp_path)
        test_invalid_headers_fail(tmp_path)
        test_no_comparable_bases(tmp_path)
        test_dataset_style_headers_assign_genotype(tmp_path)
        test_report_hides_lineage_column(tmp_path)
        test_reference_selection_can_allow_no_match(tmp_path)
    print("Biological regression tests passed")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
