#!/usr/bin/env python3
"""Compare the frozen positional baseline, Edlib, and optional MAFFT results.

MAFFT CSV columns: sample_id, best_reference, genotype, identity, or the
existing method_comparison.csv columns mafft_reference, mafft_genotype,
mafft_identity, and expected_genotype. Identity may be a fraction (0..1) or
percentage (0..100); use --mafft-identity-scale.
"""

import argparse
import csv
import json
import statistics
import time
from pathlib import Path

import assign_chikv_genotype as aligned
import assign_chikv_genotype_baseline as baseline


def read_mafft(path, scale):
    if not path:
        return {}
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    standard = {"sample_id", "best_reference", "genotype", "identity"}
    previous = {"sample_id", "mafft_reference", "mafft_genotype", "mafft_identity"}
    if rows and not (standard.issubset(rows[0]) or previous.issubset(rows[0])):
        raise ValueError("MAFFT CSV requires standard columns or the existing method_comparison.csv columns")
    result = {}
    for row in rows:
        reference = row.get("best_reference") or row.get("mafft_reference", "")
        genotype = row.get("genotype") or row.get("mafft_genotype", "")
        value = float(row.get("identity") or row["mafft_identity"])
        identity = value / 100 if scale == "percent" else value
        if not 0 <= identity <= 1:
            raise ValueError(f"Invalid MAFFT identity for {row['sample_id']}: {value}")
        same_ref = row.get("mafft_same_ref_identity", "")
        result[row["sample_id"]] = {
            **row,
            "best_reference": reference,
            "genotype": genotype,
            "identity": identity,
            "same_baseline_reference_identity": (float(same_ref) / (100 if scale == "percent" else 1)) if same_ref else None,
        }
    return result


def timed_assign(module, sample_id, sequence, references):
    start = time.perf_counter()
    result = module.assign(sample_id, sequence, references)
    return result, time.perf_counter() - start


def load_consensuses(path):
    path = Path(path)
    if path.is_file():
        return [(aligned.header_id(header), sequence) for header, sequence in aligned.parse_fasta(path)]
    fasta_paths = sorted(item for item in path.iterdir() if item.suffix.lower() in {".fa", ".fasta", ".fna"})
    if not fasta_paths:
        raise ValueError("No FASTA files found")
    result = []
    for item in fasta_paths:
        records = aligned.parse_fasta(item)
        if len(records) != 1:
            raise ValueError(f"{item}: expected exactly one record")
        result.append((item.stem, records[0][1]))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--consensuses", required=True, help="Multi-record FASTA or directory of one-record FASTAs")
    parser.add_argument("--references", required=True, help="Unmodified seven-reference FASTA")
    parser.add_argument("--mafft", help="Previously saved MAFFT result CSV")
    parser.add_argument("--mafft-identity-scale", choices=("fraction", "percent"), default="fraction")
    parser.add_argument("--known-genotypes", help="Optional CSV: sample_id,genotype")
    parser.add_argument("--output", required=True, help="Per-sample benchmark CSV")
    args = parser.parse_args()

    references = aligned.parse_fasta(args.references)
    mafft = read_mafft(args.mafft, args.mafft_identity_scale)
    known = {
        sample_id: row["expected_genotype"]
        for sample_id, row in mafft.items()
        if row.get("expected_genotype", "").lower() not in {"", "unknown", "unclassified"}
    }
    if args.known_genotypes:
        with open(args.known_genotypes, newline="") as handle:
            known = {row["sample_id"]: row["genotype"] for row in csv.DictReader(handle)}
    consensuses = load_consensuses(args.consensuses)
    rows = []
    for sample_id, sequence in consensuses:
        old, old_seconds = timed_assign(baseline, sample_id, sequence, references)
        new, new_seconds = timed_assign(aligned, sample_id, sequence, references)
        previous = mafft.get(sample_id, {})
        old_identity = float(old["identity"]) if old["identity"] else None
        new_identity = float(new["identity"]) if new["identity"] else None
        mafft_identity = previous.get("identity")
        mafft_same_ref = previous.get("same_baseline_reference_identity")
        rows.append({
            "sample_id": sample_id,
            "known_genotype": known.get(sample_id, ""),
            "baseline_seconds": f"{old_seconds:.6f}",
            "edlib_seconds": f"{new_seconds:.6f}",
            "baseline_genotype": old["genotype"],
            "edlib_genotype": new["genotype"],
            "mafft_genotype": previous.get("genotype", ""),
            "baseline_reference": old["best_reference"],
            "edlib_reference": new["best_reference"],
            "mafft_reference": previous.get("best_reference", ""),
            "baseline_identity": old["identity"],
            "edlib_identity": new["identity"],
            "mafft_identity": f"{mafft_identity:.6f}" if mafft_identity is not None else "",
            "mafft_same_baseline_reference_identity": f"{mafft_same_ref:.6f}" if mafft_same_ref is not None else "",
            "edlib_minus_baseline_pp": f"{100 * (new_identity - old_identity):.6f}" if old_identity is not None and new_identity is not None else "",
            "edlib_minus_mafft_pp": f"{100 * (new_identity - mafft_identity):.6f}" if mafft_identity is not None and new_identity is not None else "",
            "baseline_minus_mafft_same_reference_pp": f"{100 * (old_identity - mafft_same_ref):.6f}" if old_identity is not None and mafft_same_ref is not None else "",
            "baseline_edlib_genotype_agree": old["genotype"] == new["genotype"],
            "edlib_mafft_genotype_agree": new["genotype"] == previous["genotype"] if previous else "",
            "edlib_known_genotype_agree": new["genotype"] == known[sample_id] if sample_id in known else "",
            "baseline_edlib_reference_agree": old["best_reference"] == new["best_reference"],
            "edlib_mafft_reference_agree": new["best_reference"] == previous["best_reference"] if previous else "",
            "identity_margin": new["identity_margin"],
            "second_genotype": new["second_genotype"],
            "comparable_fraction": new["comparable_fraction"],
            "compared_bases": new["compared_bases"],
            "mismatches": new["mismatches"],
            "gaps": new["gaps"],
            "ambiguous_bases": new["ambiguous_bases"],
        })
    output = Path(args.output)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "samples": len(rows),
        "baseline_edlib_genotype_agreement": sum(row["baseline_edlib_genotype_agree"] for row in rows),
        "baseline_edlib_reference_agreement": sum(row["baseline_edlib_reference_agree"] for row in rows),
        "mafft_comparisons": sum(bool(row["mafft_genotype"]) for row in rows),
        "edlib_mafft_genotype_agreement": sum(row["edlib_mafft_genotype_agree"] is True for row in rows),
        "edlib_mafft_reference_agreement": sum(row["edlib_mafft_reference_agree"] is True for row in rows),
        "known_genotype_comparisons": sum(bool(row["known_genotype"]) for row in rows),
        "edlib_known_genotype_agreement": sum(row["edlib_known_genotype_agree"] is True for row in rows),
        "total_baseline_seconds": sum(float(row["baseline_seconds"]) for row in rows),
        "total_edlib_seconds": sum(float(row["edlib_seconds"]) for row in rows),
    }
    for method in ("baseline", "edlib", "mafft", "mafft_same_baseline_reference"):
        values = [float(row[f"{method}_identity"]) for row in rows if row[f"{method}_identity"]]
        if values:
            summary[f"{method}_mean_identity_percent"] = 100 * statistics.mean(values)
            summary[f"{method}_minimum_identity_percent"] = 100 * min(values)
    for comparison in ("edlib_minus_baseline_pp", "edlib_minus_mafft_pp", "baseline_minus_mafft_same_reference_pp"):
        values = [float(row[comparison]) for row in rows if row[comparison]]
        if values:
            summary[f"{comparison}_mean"] = statistics.mean(values)
            summary[f"{comparison}_largest_absolute"] = max(values, key=abs)
    output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
