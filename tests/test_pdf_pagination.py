"""PDF table completeness and pagination, using report-only synthetic inputs."""
import importlib.util
import re
import subprocess
from collections import Counter
from pathlib import Path

import pytest


REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("report_renderer", REPO / "bin/render_chikscan_report.py")
report = importlib.util.module_from_spec(spec)
spec.loader.exec_module(report)
FEATURES = ("E2", "E1", "CHIKVgp1", "CHIKVgp2")


def inputs(n, features=FEATURES):
    samples, genotypes, genes = [], [], []
    for index in range(n):
        sid = f"S{index:05d}"
        samples.append({"sample_id": sid, "genome_breadth_1x": "0.95",
                        "genome_breadth_10x": "0.90", "genome_mean_depth": str(2000 + index)})
        genotypes.append({"sample_id": sid, "source": "synthetic",
                          "reportable_genotype": "ECSA", "confidence_status": "criteria_met"})
        for offset, feature in enumerate(features):
            genes.append({"sample_id": sid, "feature_name": feature,
                          "breadth_10x": "0.8", "mean_depth": str(1000 + 4 * index + offset),
                          "min_depth": str(100 + offset)})
    return samples, genotypes, genes


def render(tmp_path, name, samples, genotypes, genes):
    pdf = tmp_path / f"{name}.pdf"
    report.write_pdf(pdf, samples, genotypes, genes, [], [], "SYNTHETIC")
    text = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"], text=True)
    return pdf, text


def table_lines(text):
    sample_section, coverage_section = text.split("E1/E2 Coverage At >=10x", 1)
    sample_section = sample_section.split("Sample Results", 1)[1]
    coverage_section = coverage_section.split("Notes", 1)[0]
    sample_lines = [line for line in sample_section.splitlines() if re.match(r"^S\d{5}\s", line)]
    coverage_lines = [line for line in coverage_section.splitlines() if re.match(r"^S\d{5}\s", line)]
    return sample_lines, coverage_lines


@pytest.mark.parametrize("n", [1, 7, 31, 63, 203])
def test_all_pdf_table_rows_survive_pagination(tmp_path, n):
    samples, genotypes, genes = inputs(n)
    _, text = render(tmp_path, f"batch_{n}", samples, genotypes, genes)
    summary, coverage = table_lines(text)
    assert len(summary) == n
    assert len(coverage) == 4 * n
    assert Counter(line.split()[0] for line in summary) == Counter({f"S{i:05d}": 1 for i in range(n)})
    assert Counter(line.split()[0] for line in coverage) == Counter({f"S{i:05d}": 4 for i in range(n)})
    for index in range(n):
        sid = f"S{index:05d}"
        assert f"{2000 + index}x" in next(line for line in summary if line.startswith(sid + " "))
        actual = [line for line in coverage if line.startswith(sid + " ")]
        assert sorted(int(re.search(r"(\d+)x", line).group(1)) for line in actual) == [1000 + 4 * index + j for j in range(4)]
    assert text.count("Reportable / C1") == 1 + text.count("Sample Results (continued)")
    assert text.count("10x breadth") == 1 + text.count("E1/E2 Coverage At >=10x (continued)")
    for page in text.split("\f"):
        if re.search(r"^S\d{5}\s", page, re.MULTILINE):
            if "Sample Results" in page and "E1/E2 Coverage" not in page:
                assert "Reportable / C1" in page
            if "E1/E2 Coverage" in page:
                assert "10x breadth" in page


def test_exact_page_boundaries(tmp_path):
    def continued_samples(n):
        samples, genotypes, _ = inputs(n)
        return "Sample Results (continued)" in render(tmp_path, f"samples_{n}", samples, genotypes, [])[1]

    def continued_coverage(n):
        _, _, genes = inputs(n, ("E1",))
        return "E1/E2 Coverage At >=10x (continued)" in render(tmp_path, f"coverage_{n}", [], [], genes)[1]

    for check, upper in ((continued_samples, 100), (continued_coverage, 100)):
        low, high = 1, upper
        assert not check(low) and check(high)
        while high - low > 1:
            midpoint = (low + high) // 2
            if check(midpoint):
                high = midpoint
            else:
                low = midpoint
        assert not check(high - 2)
        assert not check(high - 1)
        assert check(high)
        assert check(high + 1)


def test_long_ids_missing_values_and_empty_tables(tmp_path):
    long_id = "SAMPLE_" + "VERY_LONG_IDENTIFIER_" * 7
    samples = [{"sample_id": long_id, "genome_breadth_1x": "", "genome_breadth_10x": "",
                "genome_mean_depth": ""}]
    genotypes = [{"sample_id": long_id, "source": "", "reportable_genotype": "",
                  "confidence_status": ""}]
    genes = [{"sample_id": long_id, "feature_name": "E1", "breadth_10x": "",
              "mean_depth": "", "min_depth": ""}]
    pdf, text = render(tmp_path, "long_missing", samples, genotypes, genes)
    strings = "".join(re.findall(r"Td \((.*?)\) Tj ET", pdf.read_bytes().decode("latin-1")))
    assert strings.count(long_id) == 2
    assert "N/A" in text and "nan" not in text.lower()
    assert "Reportable / C1" in text and "10x breadth" in text
    _, empty = render(tmp_path, "empty", [], [], [])
    assert "No gene/domain coverage rows were available" in empty
    assert "Sample Results" in empty


def test_alerts_continue_without_omission(tmp_path):
    alerts = [{"sample_id": f"S{i:05d}", "type": "coverage", "severity": "medium",
               "message": f"alert_{i:05d}"} for i in range(63)]
    pdf = tmp_path / "alerts.pdf"
    report.write_pdf(pdf, [], [], [], alerts, [], "SYNTHETIC")
    text = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"], text=True)
    assert "Alerts (continued)" in text
    assert "additional alert(s) omitted" not in text
    assert all(text.count(f"alert_{i:05d}") == 1 for i in range(63))
