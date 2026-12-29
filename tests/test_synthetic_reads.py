"""The public example FASTQs are reproducible, paired and reference-derived."""

import gzip
import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GENERATOR = ROOT / "assets/testdata/generate_synthetic_reads.py"
REFERENCE = ROOT / "assets/reference/NC_004162.2.fasta"
FIXTURES = ROOT / "assets/testdata"


def test_synthetic_example_reads(tmp_path):
    spec = importlib.util.spec_from_file_location("generate_synthetic_reads", GENERATOR)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.write_reads(REFERENCE, tmp_path)
    expected = module.make_reads(REFERENCE)
    assert len(expected) == 2
    assert all(len(read) == 100 for read in expected)
    for mate, sequence in enumerate(expected, 1):
        name = f"sample_1_R{mate}.fastq.gz"
        assert (tmp_path / name).read_bytes() == (FIXTURES / name).read_bytes()
        lines = gzip.open(tmp_path / name, "rt").read().splitlines()
        assert lines == [f"@sample_1/{mate}", sequence, "+", "I" * 100]
