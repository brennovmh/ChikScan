#!/usr/bin/env python3

import csv
import re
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
    assert row["confidence_status"] == "no_assignment"
    assert row["reportable_genotype"] == "Unassigned"


def test_confidence_end_to_end_representative_genotypes_and_incomplete_consensus(tmp_path):
    base = list("ACGT" * 300)
    asian = base.copy()
    west = base.copy()
    for index in range(0, len(base), 10):
        asian[index] = {"A": "C", "C": "G", "G": "T", "T": "A"}[asian[index]]
    for index in range(1, len(base), 10):
        west[index] = {"A": "G", "C": "T", "G": "A", "T": "C"}[west[index]]
    references = write(
        tmp_path / "references.fasta",
        ">ecsa_ref|genotype=ECSA|lineage=test|source=wild\n" + "".join(base) + "\n"
        + ">asian_ref|genotype=Asian|lineage=test|source=wild\n" + "".join(asian) + "\n"
        + ">wa_ref|genotype=West_African|lineage=test|source=wild\n" + "".join(west) + "\n",
    )
    cases = {
        "ecsa_high": "".join(base),
        "asian_high": "".join(asian),
        "west_african_high": "".join(west),
        "incomplete_but_c1_passes": "".join(base[:1100]) + "N" * 100,
        "low_information": "".join(base[:107]) + "N" * (1200 - 107),
        "no_assignment": "N" * 1200,
    }
    for sample, sequence in cases.items():
        consensus = write(tmp_path / f"{sample}.fa", f">{sample}\n{sequence}\n")
        out = tmp_path / f"{sample}.csv"
        run(["python3", "bin/assign_chikv_genotype.py", "--sample-id", sample,
             "--consensus", str(consensus), "--references", str(references), "--output", str(out)])
        row = read_one_csv(out)
        if sample in {"ecsa_high", "asian_high", "west_african_high", "incomplete_but_c1_passes"}:
            assert row["confidence_status"] == "criteria_met"
            assert row["reportable_genotype"] == row["predicted_genotype"]
        elif sample == "low_information":
            assert row["confidence_status"] == "insufficient_evidence"
            assert row["predicted_genotype"] != "unassigned"
            assert row["reportable_genotype"] == "Unassigned"
        else:
            assert row["confidence_status"] == "no_assignment"
            assert row["reportable_genotype"] == "Unassigned"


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
    assert row["predicted_genotype"] == "ECSA"
    assert row["confidence_status"] == "insufficient_evidence"
    assert row["reportable_genotype"] == "Unassigned"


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
    assert by_record["input_sample"]["genotype"] == "Unassigned"
    assert by_record["input_sample"]["phylogeny_screen_50_backbone"] in {"meets_exploratory_screen", "below_exploratory_screen"}
    assert by_record["input_sample"]["fine_intragenotypic_assessment"] == "not_assessed_automatically"
    assert len([row for row in rows if row["role"] == "reference"]) > 60


def test_phylogeny_keeps_low_completeness_sample_in_tree(tmp_path):
    consensus = write(tmp_path / "low.fasta", ">low_sample\n" + "A" * 20 + "N" * 80 + "\n")
    reference = write(tmp_path / "ref.fasta", ">ref|genotype=ECSA|source=wild\n" + "A" * 100 + "\n")
    run([
        "python3", "bin/build_chikv_phylogeny.py", "--consensus", str(consensus),
        "--reference", str(reference), "--alignment", str(tmp_path / "a.fa"),
        "--distances", str(tmp_path / "d.csv"), "--metadata", str(tmp_path / "m.csv"),
        "--tree", str(tmp_path / "t.nwk"),
    ])
    with open(tmp_path / "m.csv", newline="") as handle:
        rows = {row["record_id"]: row for row in csv.DictReader(handle)}
    assert rows["low_sample"]["genotype"] == "Unassigned"
    assert rows["low_sample"]["phylogeny_screen_50_backbone"] == "below_exploratory_screen"
    assert "low_sample" in (tmp_path / "t.nwk").read_text()


def test_phylogeny_uses_reportable_genotype_metadata_without_filtering_sample(tmp_path):
    sequence = "ACGT" * 300
    consensus = write(tmp_path / "sample.fasta", f">sample\n{sequence}\n")
    reference = write(tmp_path / "ref.fasta", f">ref|genotype=ECSA|source=wild\n{sequence}\n")
    genotype = write(tmp_path / "genotype.csv",
        "sample_id,genotype,predicted_genotype,reportable_genotype,confidence_status\n"
        "sample,ECSA,ECSA,Unassigned,insufficient_evidence\n")
    run([
        "python3", "bin/build_chikv_phylogeny.py", "--consensus", str(consensus),
        "--reference", str(reference), "--genotype-results", str(genotype),
        "--alignment", str(tmp_path / "a.fa"), "--distances", str(tmp_path / "d.csv"),
        "--metadata", str(tmp_path / "m.csv"), "--tree", str(tmp_path / "t.nwk"),
    ])
    with open(tmp_path / "m.csv", newline="") as handle:
        rows = {row["record_id"]: row for row in csv.DictReader(handle)}
    assert rows["sample"]["genotype"] == "Unassigned"
    assert rows["sample"]["predicted_genotype"] == "ECSA"
    assert rows["sample"]["confidence_status"] == "insufficient_evidence"
    assert "sample" in (tmp_path / "t.nwk").read_text()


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
    assert "Not assessed (legacy result)" in content


def test_report_distinguishes_rejected_raw_prediction_from_reportable_genotype(tmp_path):
    sample_summary = write(tmp_path / "summary.csv", "sample_id,absolute_acgt_completeness,phylogeny_screen_50_backbone,phylogeny_screen_70_broad_group\ns,0.8,meets_exploratory_screen,meets_exploratory_screen\n")
    genotype = write(tmp_path / "genotype.csv", "sample_id,genotype,predicted_genotype,reportable_genotype,confidence_status,confidence_criteria_version,comparable_bases_pass,comparable_fraction_pass,identity_pass,identity_margin_pass,confidence_failed_criteria,identity,compared_bases,comparable_fraction,identity_margin,best_reference,status\ns,ECSA,ECSA,Unassigned,insufficient_evidence,C1-v1,false,false,true,false,comparable_bases|comparable_fraction|identity_margin,1.0,107,0.008893,0.009346,EF452493.1,nearest_reference_only\n")
    html = tmp_path / "report.html"
    pdf = tmp_path / "report.pdf"
    run(["python3", "bin/render_chikscan_report.py", "--sample-summary", str(sample_summary), "--genotypes", str(genotype), "--html", str(html), "--pdf", str(pdf)])
    content = html.read_text()
    assert "ECSA" in content and "Unassigned" in content
    assert "insufficient_evidence" in content
    assert "C1 is an evidence-screening rule" in content
    assert ">0.8<" in content or "0.8" in content
    assert pdf.stat().st_size > 500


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
    visible_text = "".join(re.findall(r"Td \((.*?)\) Tj ET", content))
    assert long_sample in visible_text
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
