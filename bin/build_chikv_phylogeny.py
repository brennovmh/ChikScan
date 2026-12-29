#!/usr/bin/env python3

import argparse
import csv
import re
import sys

from confidence_rules import phylogenetic_screens


SOURCE_ALIASES = {
    "wild": "wild",
    "wild-type": "wild",
    "wild_type": "wild",
    "wildtype": "wild",
    "field": "wild",
    "clinical": "wild",
    "vaccine": "vaccine",
    "vaccinal": "vaccine",
    "vaccine-strain": "vaccine",
    "vaccine_strain": "vaccine",
    "live-attenuated": "vaccine",
    "live_attenuated": "vaccine",
}


KNOWN_REFERENCE_LABELS = {
    "NC_004162.2": ("ECSA", "S27-African-prototype", "wild"),
    "AF369024": ("ECSA", "S27-African-prototype", "wild"),
    "DQ443544.2": ("ECSA", "IOL_LR2006_OPY1", "vaccine"),
}

ANCHOR_SIZE = 21
ANCHOR_STRIDE = 50
MIN_OVERLAP_FRACTION = 0.7
KMER_INDEX_CACHE = {}
MAX_VACCINE_LIKE_DISTANCE = 0.005

DATASET_GENOTYPES = {
    accession: genotype
    for genotype, accessions in {
        "Asian": [
            "EU703759",
            "FJ807897",
            "FN295484",
            "HE806461",
            "HM045787",
            "HM045788",
            "HM045789",
            "HM045790",
            "HM045791",
            "HM045796",
            "HM045797",
            "HM045800",
            "HM045803",
            "HM045808",
            "HM045810",
            "HM045813",
            "HM045814",
            "KF318729",
            "KP164567",
            "KP164571",
            "KP164572",
            "KT327167",
            "KY435480",
            "KY435484",
            "KY575569",
        ],
        "ECSA": [
            "HM045784",
            "HM045792",
            "HM045805",
            "HM045806",
            "HM045809",
            "HM045812",
            "HM045821",
            "HM045822",
            "HM045823",
            "KP164569",
            "KU940225",
            "KX228391",
            "KY055011",
            "KY124329",
            "KY704939",
            "KY704954",
            "MG649979",
            "MG649980",
            "MG649982",
            "EU372006",
            "FN295485",
            "FN295487",
            "FR717336",
            "GQ428213",
            "GU189061",
            "GU908223",
            "JF274082",
            "KC862329",
            "KJ796845",
            "KJ796851",
            "KJ796852",
        ],
        "West_African": [
            "HM045785",
            "HM045786",
            "HM045798",
            "HM045807",
            "HM045815",
            "HM045816",
            "HM045817",
            "HM045818",
            "HM045819",
            "HM045820",
        ],
    }.items()
    for accession in accessions
}


def parse_fasta(path):
    records = []
    current = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    records.append((current, "".join(chunks).upper()))
                current = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if current is not None:
        records.append((current, "".join(chunks).upper()))
    return records


def header_id(header):
    return header.split()[0].split("|")[0]


def normalize_source(value):
    if not value:
        return "unknown"
    normalized = value.strip().lower().replace(" ", "_")
    return SOURCE_ALIASES.get(normalized, "unknown")


def sample_source_from_nearest(reference_source, distance):
    if reference_source == "vaccine" and distance > MAX_VACCINE_LIKE_DISTANCE:
        return "wild"
    return reference_source


def header_metadata(header):
    metadata = {}
    for item in header.replace(";", "|").split("|")[1:]:
        if "=" in item:
            key, value = item.split("=", 1)
            metadata[key.strip().lower()] = value.strip()
    accession = header_id(header)
    if accession in KNOWN_REFERENCE_LABELS:
        genotype, lineage, source = KNOWN_REFERENCE_LABELS[accession]
        metadata.setdefault("genotype", genotype)
        metadata.setdefault("lineage", lineage)
        metadata.setdefault("source", source)
    if accession in DATASET_GENOTYPES:
        metadata.setdefault("genotype", DATASET_GENOTYPES[accession])
        metadata.setdefault("lineage", accession)
        metadata.setdefault("source", "wild")
    metadata.setdefault("genotype", "unclassified")
    metadata.setdefault("lineage", "unclassified")
    metadata["source"] = normalize_source(metadata.get("source", "unknown"))
    return metadata


def safe_tree_label(name, source):
    label = f"{name}__source-{source}"
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", label)


def distance(left, right):
    compared = 0
    mismatches = 0
    for left_base, right_base in zip(left, right):
        if left_base not in "ACGT" or right_base not in "ACGT":
            continue
        compared += 1
        if left_base != right_base:
            mismatches += 1
    if compared == 0:
        return 1.0, compared
    return mismatches / compared, compared


def aligned_distance(left, right):
    best = None
    for offset in candidate_offsets(left.upper(), right.upper()):
        metrics = distance_at_offset(left.upper(), right.upper(), offset)
        if metrics is None:
            continue
        if best is None or (metrics["distance"], -metrics["compared_bases"]) < (
            best["distance"],
            -best["compared_bases"],
        ):
            best = metrics
    if best is None:
        return {"distance": 1.0, "compared_bases": 0, "offset": 0}
    return best


def candidate_offsets(left, right):
    offsets = [0]
    if len(left) < ANCHOR_SIZE or len(right) < ANCHOR_SIZE:
        return offsets

    left_positions = kmer_index(left)

    counts = {}
    for index in range(0, len(right) - ANCHOR_SIZE + 1, ANCHOR_STRIDE):
        kmer = right[index:index + ANCHOR_SIZE]
        if set(kmer) <= set("ACGT"):
            for left_index in left_positions.get(kmer, [])[:5]:
                offset = left_index - index
                counts[offset] = counts.get(offset, 0) + 1

    for offset, count in sorted(counts.items(), key=lambda item: (-item[1], abs(item[0])))[:8]:
        if offset not in offsets:
            offsets.append(offset)
    return offsets


def kmer_index(sequence):
    cached = KMER_INDEX_CACHE.get(sequence)
    if cached is not None:
        return cached

    positions = {}
    for index in range(0, len(sequence) - ANCHOR_SIZE + 1):
        kmer = sequence[index:index + ANCHOR_SIZE]
        if set(kmer) <= set("ACGT"):
            positions.setdefault(kmer, []).append(index)
    KMER_INDEX_CACHE[sequence] = positions
    return positions


def distance_at_offset(left, right, offset):
    right_start = max(0, -offset)
    right_end = min(len(right), len(left) - offset)
    if right_end <= right_start:
        return None

    overlap = right_end - right_start
    if overlap < min(len(left), len(right)) * MIN_OVERLAP_FRACTION:
        return None

    compared = 0
    mismatches = 0
    for right_index in range(right_start, right_end):
        left_base = left[right_index + offset]
        right_base = right[right_index]
        if left_base not in "ACGT" or right_base not in "ACGT":
            continue
        compared += 1
        if left_base != right_base:
            mismatches += 1
    if compared == 0:
        return None
    return {
        "distance": mismatches / compared,
        "compared_bases": compared,
        "offset": offset,
    }


def nearest_reference(sequence, references):
    best = None
    for reference in references:
        metrics = aligned_distance(sequence, reference["sequence"])
        candidate = {
            "nearest_reference": reference["id"],
            "nearest_distance": metrics["distance"],
            "compared_bases": metrics["compared_bases"],
            "genotype": reference["genotype"],
            "lineage": reference["lineage"],
            "source": sample_source_from_nearest(reference["source"], metrics["distance"]),
            "_nearest_sequence": reference["sequence"],
            "_offset": metrics["offset"],
        }
        if best is None or candidate["nearest_distance"] < best["nearest_distance"]:
            best = candidate
    if best is None:
        return {
            "nearest_reference": "",
            "nearest_distance": "",
            "compared_bases": 0,
            "genotype": "unclassified",
            "lineage": "unclassified",
            "source": "unknown",
        }
    best["nearest_distance"] = f"{best['nearest_distance']:.6f}"
    return best


def project_to_reference(query, reference, offset):
    if not reference:
        return query
    bases = []
    for index in range(len(reference)):
        query_index = index + offset
        if 0 <= query_index < len(query):
            bases.append(query[query_index])
        else:
            bases.append("N")
    return "".join(bases)


def write_alignment(records, output):
    with open(output, "w") as handle:
        for record in records:
            handle.write(f">{record['tree_label']}\n")
            sequence = record["sequence"]
            for index in range(0, len(sequence), 80):
                handle.write(sequence[index:index + 80] + "\n")


def distance_key(left, right):
    return tuple(sorted([left, right]))


def pairwise_distances(records):
    distances = {}
    for index, left in enumerate(records):
        for right in records[index:]:
            if left["tree_label"] == right["tree_label"]:
                value = 0.0
            else:
                value = aligned_distance(left["sequence"], right["sequence"])["distance"]
            distances[distance_key(left["tree_label"], right["tree_label"])] = value
    return distances


def write_distance_matrix(records, output, distances):
    names = [record["tree_label"] for record in records]
    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", *names])
        for left in records:
            row = [left["tree_label"]]
            for right in records:
                row.append(f"{distances[distance_key(left['tree_label'], right['tree_label'])]:.6f}")
            writer.writerow(row)


def write_metadata(records, output):
    fieldnames = [
        "tree_label",
        "record_id",
        "role",
        "genotype",
        "reportable_genotype",
        "predicted_genotype",
        "confidence_status",
        "nearest_reference_genotype",
        "nearest_reference_lineage",
        "lineage",
        "source",
        "nearest_reference",
        "nearest_distance",
        "compared_bases",
        "consensus_acgt_bases",
        "absolute_acgt_completeness",
        "phylogeny_screen_50_backbone",
        "phylogeny_screen_70_broad_group",
        "fine_intragenotypic_assessment",
    ]
    with open(output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for record in records:
            writer.writerow({field: record.get(field, "") for field in fieldnames})


def upgma(records, distances):
    if len(records) == 1:
        return f"{records[0]['tree_label']}:0.000000;"

    clusters = {
        record["tree_label"]: {
            "members": [record["tree_label"]],
            "height": 0.0,
            "newick": record["tree_label"],
        }
        for record in records
    }
    sequences = {record["tree_label"]: record["sequence"] for record in records}

    def cluster_distance(left, right):
        values = []
        for left_member in clusters[left]["members"]:
            for right_member in clusters[right]["members"]:
                values.append(distances[distance_key(left_member, right_member)])
        return sum(values) / len(values)

    counter = 0
    while len(clusters) > 1:
        names = sorted(clusters)
        best = None
        for index, left in enumerate(names):
            for right in names[index + 1:]:
                current = cluster_distance(left, right)
                if best is None or current < best[0]:
                    best = (current, left, right)
        current_distance, left, right = best
        new_height = current_distance / 2
        left_branch = max(new_height - clusters[left]["height"], 0)
        right_branch = max(new_height - clusters[right]["height"], 0)
        counter += 1
        new_name = f"node{counter}"
        clusters[new_name] = {
            "members": clusters[left]["members"] + clusters[right]["members"],
            "height": new_height,
            "newick": (
                f"({clusters[left]['newick']}:{left_branch:.6f},"
                f"{clusters[right]['newick']}:{right_branch:.6f})"
            ),
        }
        del clusters[left]
        del clusters[right]

    return next(iter(clusters.values()))["newick"] + ";"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--consensus", nargs="*", default=[])
    parser.add_argument("--reference")
    parser.add_argument("--genotype-results", nargs="*", default=[], help="Per-sample C1-enriched genotype CSVs")
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--distances", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--tree", required=True)
    args = parser.parse_args()

    records = []
    references = []
    confidence_by_sample = {}
    for result_path in args.genotype_results:
        with open(result_path, newline="") as handle:
            for row in csv.DictReader(handle):
                sample_id = row.get("sample_id", "")
                if sample_id in confidence_by_sample:
                    raise ValueError(f"duplicate genotype result for sample {sample_id}")
                confidence_by_sample[sample_id] = row
    if args.reference:
        for header, sequence in parse_fasta(args.reference):
            metadata = header_metadata(header)
            record_id = header_id(header)
            reference = {
                "record_id": record_id,
                "id": record_id,
                "role": "reference",
                "genotype": metadata["genotype"],
                "predicted_genotype": metadata["genotype"],
                "confidence_status": "reference_panel_annotation",
                "nearest_reference_genotype": metadata["genotype"],
                "nearest_reference_lineage": metadata["lineage"],
                "reportable_genotype": metadata["genotype"],
                "lineage": metadata["lineage"],
                "source": metadata["source"],
                "nearest_reference": record_id,
                "nearest_distance": "0.000000",
                "compared_bases": len(sequence),
                "sequence": sequence,
            }
            references.append(reference)
            records.append(reference)
    for path in args.consensus:
        for header, sequence in parse_fasta(path):
            record_id = header_id(header)
            inferred = nearest_reference(sequence, references)
            nearest_sequence = inferred.pop("_nearest_sequence", "")
            offset = inferred.pop("_offset", 0)
            confidence = confidence_by_sample.get(record_id)
            if confidence is None:
                reportable_genotype = "Unassigned"
                predicted_genotype = "not_run"
                confidence_status = "not_assessed"
            else:
                reportable_genotype = confidence.get("reportable_genotype") or "Unassigned"
                predicted_genotype = confidence.get("predicted_genotype") or confidence.get("genotype", "")
                confidence_status = confidence.get("confidence_status") or "not_assessed"
            screens = phylogenetic_screens(sequence)
            records.append(
                {
                    "record_id": record_id,
                    "role": "sample",
                    "sequence": project_to_reference(sequence, nearest_sequence, offset),
                    **inferred,
                    "nearest_reference_genotype": inferred.get("genotype", "unclassified"),
                    "nearest_reference_lineage": inferred.get("lineage", "unclassified"),
                    "genotype": reportable_genotype,
                    "lineage": "unassigned",
                    "reportable_genotype": reportable_genotype,
                    "predicted_genotype": predicted_genotype,
                    "confidence_status": confidence_status,
                    **screens,
                }
            )

    deduplicated = []
    seen = set()
    for record in records:
        base_label = safe_tree_label(record["record_id"], record["source"])
        unique_name = base_label
        suffix = 1
        while unique_name in seen:
            suffix += 1
            unique_name = f"{base_label}_{suffix}"
        seen.add(unique_name)
        record["tree_label"] = unique_name
        deduplicated.append(record)

    if not deduplicated:
        raise ValueError("No FASTA records were provided")

    distances = pairwise_distances(deduplicated)
    write_alignment(deduplicated, args.alignment)
    write_distance_matrix(deduplicated, args.distances, distances)
    write_metadata(deduplicated, args.metadata)
    with open(args.tree, "w") as handle:
        handle.write(upgma(deduplicated, distances) + "\n")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
