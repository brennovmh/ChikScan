#!/usr/bin/env python3

import argparse
import csv
import gzip
import re
import sys

from confidence_rules import phylogenetic_screens


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_single_csv_row(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    if len(rows) != 1:
        raise ValueError(f"{path} must contain exactly one data row")
    return rows[0]


def parse_flagstat(path):
    # Match the complete flagstat label. Substring matching confuses "primary"
    # with "primary duplicates" in samtools 1.20.
    labels = {}
    pattern = re.compile(r"^(\d+) \+ (\d+) (.+?)(?: \([^)]*\))?$")
    with open(path) as handle:
        for number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            match = pattern.fullmatch(line)
            if not match:
                raise ValueError(f"{path}:{number}: invalid flagstat line: {line}")
            passed, failed, label = match.groups()
            if label not in {"in total", "primary", "secondary", "supplementary", "mapped", "primary mapped", "paired in sequencing", "properly paired"}:
                continue
            if label in labels:
                raise ValueError(f"{path}:{number}: duplicate flagstat label: {label}")
            labels[label] = int(passed) + int(failed)
    for required in ("in total", "secondary", "supplementary", "mapped"):
        if required not in labels:
            raise ValueError(f"{path}: missing flagstat label: {required}")
    total = labels["in total"]
    secondary = labels["secondary"]
    supplementary = labels["supplementary"]
    mapped = labels["mapped"]
    primary = labels.get("primary", total - secondary - supplementary)
    primary_mapped = labels.get("primary mapped", mapped - secondary - supplementary)
    if min(primary, primary_mapped) < 0 or primary_mapped > primary or primary + secondary + supplementary != total:
        raise ValueError(f"{path}: inconsistent flagstat primary/secondary/supplementary counts")
    paired = labels.get("paired in sequencing", 0)
    proper = labels.get("properly paired", 0)
    if proper > paired:
        raise ValueError(f"{path}: properly paired exceeds paired in sequencing")
    metrics = {
        "reads_total": total,
        "alignment_records_total": total,
        "reads_primary": primary,
        "reads_mapped": mapped,
        "reads_mapped_pct": f"{100 * mapped / total:.2f}" if total else "",
        "reads_properly_paired": proper,
        "reads_properly_paired_pct": f"{100 * proper / paired:.2f}" if paired else "",
        "reads_primary_mapped": primary_mapped,
        "reads_primary_mapped_pct": f"{100 * primary_mapped / primary:.2f}" if primary else "",
        "reads_secondary": secondary,
        "reads_supplementary": supplementary,
        "reads_paired_in_sequencing": paired,
        "alignment_records_unmapped": total - mapped,
        "primary_count_source": "flagstat" if "primary" in labels else "derived",
    }
    return metrics


def parse_idxstats(path):
    reference_count = 0
    reference_bases = 0
    mapped_reference_reads = 0
    unmapped_reads = 0

    with open(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                raise ValueError(f"{path}:{line_number}: idxstats row has fewer than 4 columns")
            name, length, mapped, unmapped = fields[:4]
            try:
                length = int(length)
                mapped = int(mapped)
                unmapped = int(unmapped)
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: idxstats numeric fields are invalid") from error

            if name == "*":
                unmapped_reads += unmapped
                continue
            reference_count += 1
            reference_bases += length
            mapped_reference_reads += mapped
            unmapped_reads += unmapped

    return {
        "reference_count": reference_count,
        "reference_bases": reference_bases,
        "idxstats_mapped_reads": mapped_reference_reads,
        "idxstats_unmapped_reads": unmapped_reads,
    }


def parse_gene_coverage(path):
    rows = []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            rows.append(row)

    if not rows:
        return {
            "features_reported": 0,
            "min_feature_breadth_1x": "",
            "min_feature_breadth_10x": "",
            "lowest_coverage_feature": "",
            "lowest_coverage_feature_type": "",
            "lowest_coverage_feature_breadth_1x": "",
        }

    def as_float(row, key):
        value = row.get(key, "")
        return float(value) if value != "" else 0.0

    lowest = min(rows, key=lambda row: as_float(row, "breadth_1x"))
    return {
        "features_reported": len(rows),
        "min_feature_breadth_1x": f"{min(as_float(row, 'breadth_1x') for row in rows):.6f}",
        "min_feature_breadth_10x": f"{min(as_float(row, 'breadth_10x') for row in rows):.6f}",
        "lowest_coverage_feature": lowest.get("feature_name", ""),
        "lowest_coverage_feature_type": lowest.get("feature_type", ""),
        "lowest_coverage_feature_breadth_1x": f"{as_float(lowest, 'breadth_1x'):.6f}",
    }


def parse_consensus(path):
    bases = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            bases.append(line.strip().upper())

    sequence = "".join(bases)
    length = len(sequence)
    n_count = sequence.count("N")
    acgt_count = sum(sequence.count(base) for base in "ACGT")
    gc_count = sequence.count("G") + sequence.count("C")

    phylogeny = phylogenetic_screens(sequence)
    return {
        "consensus_length": length,
        "consensus_n_bases": n_count,
        "consensus_n_fraction": f"{n_count / length:.6f}" if length else "",
        "consensus_gc_fraction": f"{gc_count / acgt_count:.6f}" if acgt_count else "",
        **phylogeny,
    }


def parse_low_coverage_bed(path):
    rows = 0
    by_chromosome = {}
    with open(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{line_number}: BED row has fewer than 3 columns")
            start = int(fields[1])
            end = int(fields[2])
            if start < 0 or end < start:
                raise ValueError(f"{path}:{line_number}: invalid BED interval")
            rows += 1
            if end > start:
                by_chromosome.setdefault(fields[0], []).append((start, end))
    intervals = bases = 0
    for chromosome_intervals in by_chromosome.values():
        current_end = -1
        for start, end in sorted(chromosome_intervals):
            if start > current_end:
                intervals += 1
                bases += end - start
                current_end = end
            elif end > current_end:
                bases += end - current_end
                current_end = end
    return {
        "low_coverage_intervals": intervals,
        "low_coverage_bases": bases,
        "low_coverage_bed_rows": rows,
    }


def count_vcf_records(path):
    count = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            if line.strip():
                count += 1
    return count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--flagstat", required=True)
    parser.add_argument("--idxstats", required=True)
    parser.add_argument("--coverage-summary", required=True)
    parser.add_argument("--gene-coverage", required=True)
    parser.add_argument("--consensus", required=True)
    parser.add_argument("--low-coverage-bed", required=True)
    parser.add_argument("--variants-vcf", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    row = {"sample_id": args.sample_id}
    row.update(parse_flagstat(args.flagstat))
    row.update(parse_idxstats(args.idxstats))

    coverage = read_single_csv_row(args.coverage_summary)
    for key in (
        "total_bases",
        "covered_bases_1x",
        "covered_bases_10x",
        "mean_depth",
        "breadth_1x",
        "breadth_10x",
    ):
        row[f"genome_{key}"] = coverage.get(key, "")

    row.update(parse_gene_coverage(args.gene_coverage))
    row.update(parse_consensus(args.consensus))
    row.update(parse_low_coverage_bed(args.low_coverage_bed))
    row["variant_records"] = count_vcf_records(args.variants_vcf)

    fieldnames = [
        "sample_id",
        "reads_total",
        "reads_primary",
        "reads_mapped",
        "reads_mapped_pct",
        "reads_properly_paired",
        "reads_properly_paired_pct",
        "reference_count",
        "reference_bases",
        "idxstats_mapped_reads",
        "idxstats_unmapped_reads",
        "genome_total_bases",
        "genome_covered_bases_1x",
        "genome_covered_bases_10x",
        "genome_mean_depth",
        "genome_breadth_1x",
        "genome_breadth_10x",
        "features_reported",
        "min_feature_breadth_1x",
        "min_feature_breadth_10x",
        "lowest_coverage_feature",
        "lowest_coverage_feature_type",
        "lowest_coverage_feature_breadth_1x",
        "consensus_length",
        "consensus_n_bases",
        "consensus_n_fraction",
        "consensus_gc_fraction",
        "consensus_acgt_bases",
        "absolute_acgt_completeness",
        "phylogeny_screen_50_backbone",
        "phylogeny_screen_70_broad_group",
        "fine_intragenotypic_assessment",
        "low_coverage_intervals",
        "low_coverage_bases",
        "variant_records",
        "reads_primary_mapped",
        "reads_primary_mapped_pct",
        "reads_secondary",
        "reads_supplementary",
        "reads_paired_in_sequencing",
        "alignment_records_unmapped",
        "primary_count_source",
        "low_coverage_bed_rows",
        "alignment_records_total",
    ]

    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
