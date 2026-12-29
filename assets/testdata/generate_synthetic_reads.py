"""Rebuild the two nonclinical example reads from the bundled mapping reference.

These are deterministic in-silico 100-nt reads, not observations from a sample.
The script does not run ChikScan or modify any reference sequence.
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

READ_LENGTH = 100
FRAGMENT_START_0 = 1000
FRAGMENT_LENGTH = 160
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reference_sequence(reference: Path) -> str:
    lines = reference.read_text().splitlines()
    assert lines[0].startswith(">NC_004162.2")
    seq = "".join(line.strip().upper() for line in lines[1:])
    assert set(seq) <= set("ACGTN")
    return seq


def make_reads(reference: Path) -> tuple[str, str]:
    sequence = reference_sequence(reference)
    fragment = sequence[FRAGMENT_START_0:FRAGMENT_START_0 + FRAGMENT_LENGTH]
    assert len(fragment) == FRAGMENT_LENGTH and "N" not in fragment
    return fragment[:READ_LENGTH], fragment[-READ_LENGTH:].translate(COMPLEMENT)[::-1]


def write_reads(reference: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for mate, sequence in enumerate(make_reads(reference), 1):
        payload = (f"@sample_1/{mate}\n{sequence}\n+\n{'I' * READ_LENGTH}\n").encode("ascii")
        destination = output_dir / f"sample_1_R{mate}.fastq.gz"
        with destination.open("wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
                compressed.write(payload)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path,
                        default=Path(__file__).resolve().parents[1] / "reference" / "NC_004162.2.fasta")
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    write_reads(args.reference, args.output_dir)
