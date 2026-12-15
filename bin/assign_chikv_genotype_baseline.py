#!/usr/bin/env python3

import argparse
import csv
import sys


FIELDNAMES = [
    "sample_id",
    "best_reference",
    "genotype",
    "lineage",
    "source",
    "identity",
    "distance",
    "compared_bases",
    "ambiguous_bases",
    "status",
    "note",
]


KNOWN_REFERENCE_LABELS = {
    "NC_004162.2": ("ECSA", "S27-African-prototype", "wild"),
    "AF369024": ("ECSA", "S27-African-prototype", "wild"),
    "DQ443544.2": ("ECSA", "IOL_LR2006_OPY1", "vaccine"),
}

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

ANCHOR_SIZE = 21
ANCHOR_STRIDE = 50
MIN_OVERLAP_FRACTION = 0.7
KMER_INDEX_CACHE = {}
MAX_VACCINE_LIKE_DISTANCE = 0.005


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
    if not records:
        raise ValueError(f"{path}: no FASTA records found")
    return records


def header_id(header):
    return header.split()[0].split("|")[0]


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


def normalize_source(value):
    if not value:
        return "unknown"
    normalized = value.strip().lower().replace(" ", "_")
    return SOURCE_ALIASES.get(normalized, "unknown")


def sample_source_from_nearest(reference_source, distance):
    if reference_source == "vaccine" and distance > MAX_VACCINE_LIKE_DISTANCE:
        return "wild"
    return reference_source


def compare_sequences(query, reference):
    best = None
    for offset in candidate_offsets(query.upper(), reference.upper()):
        metrics = compare_at_offset(query.upper(), reference.upper(), offset)
        if metrics is None:
            continue
        if best is None or (
            metrics["distance"],
            -metrics["compared_bases"],
        ) < (
            best["distance"],
            -best["compared_bases"],
        ):
            best = metrics
    return best


def candidate_offsets(query, reference):
    offsets = [0]
    if len(query) < ANCHOR_SIZE or len(reference) < ANCHOR_SIZE:
        return offsets

    query_positions = kmer_index(query)

    counts = {}
    for index in range(0, len(reference) - ANCHOR_SIZE + 1, ANCHOR_STRIDE):
        kmer = reference[index:index + ANCHOR_SIZE]
        if set(kmer) <= set("ACGT"):
            for query_index in query_positions.get(kmer, [])[:5]:
                offset = query_index - index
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


def compare_at_offset(query, reference, offset):
    reference_start = max(0, -offset)
    reference_end = min(len(reference), len(query) - offset)
    if reference_end <= reference_start:
        return None

    overlap = reference_end - reference_start
    if overlap < min(len(query), len(reference)) * MIN_OVERLAP_FRACTION:
        return None

    compared = 0
    mismatches = 0
    ambiguous = max(len(query), len(reference)) - overlap
    for reference_index in range(reference_start, reference_end):
        query_base = query[reference_index + offset]
        reference_base = reference[reference_index]
        if query_base in "N-" or reference_base in "N-":
            ambiguous += 1
            continue
        if query_base not in "ACGT" or reference_base not in "ACGT":
            ambiguous += 1
            continue
        compared += 1
        if query_base != reference_base:
            mismatches += 1
    if compared == 0:
        return None
    distance = mismatches / compared
    return {
        "identity": 1 - distance,
        "distance": distance,
        "compared_bases": compared,
        "ambiguous_bases": ambiguous,
        "offset": offset,
    }


def assign(sample_id, consensus, references):
    best = None
    for ref_header, ref_sequence in references:
        metrics = compare_sequences(consensus, ref_sequence)
        if metrics is None:
            continue
        candidate = {
            "reference_header": ref_header,
            "reference_id": header_id(ref_header),
            **header_metadata(ref_header),
            **metrics,
        }
        if best is None or candidate["distance"] < best["distance"]:
            best = candidate

    if best is None:
        return {
            "sample_id": sample_id,
            "best_reference": "",
            "genotype": "unassigned",
            "lineage": "unassigned",
            "source": "unknown",
            "identity": "",
            "distance": "",
            "compared_bases": 0,
            "ambiguous_bases": len(consensus),
            "status": "failed",
            "note": "No comparable A/C/G/T bases against genotype references",
        }

    genotype = best.get("genotype", "unclassified")
    lineage = best.get("lineage", "unclassified")
    reference_source = best.get("source", "unknown")
    source = sample_source_from_nearest(reference_source, best["distance"])
    status = "assigned" if genotype != "unclassified" else "nearest_reference_only"
    note = ""
    if len(references) == 1:
        note = "Only one genotype reference was available; assignment is nearest-reference only"
    if reference_source == "vaccine" and source != "vaccine":
        note = "; ".join(
            item
            for item in [
                note,
                (
                    "Nearest reference is vaccine-labeled, but distance exceeds "
                    f"vaccine-like threshold ({MAX_VACCINE_LIKE_DISTANCE:.3f}); "
                    "sample source reported as wild"
                ),
            ]
            if item
        )
    if source == "unknown":
        note = "; ".join(
            item for item in [note, "Nearest reference has no wild/vaccine source label"] if item
        )

    return {
        "sample_id": sample_id,
        "best_reference": best["reference_id"],
        "genotype": genotype,
        "lineage": lineage,
        "source": source,
        "identity": f"{best['identity']:.6f}",
        "distance": f"{best['distance']:.6f}",
        "compared_bases": best["compared_bases"],
        "ambiguous_bases": best["ambiguous_bases"],
        "status": status,
        "note": note,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--consensus", required=True)
    parser.add_argument("--references", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    consensus_records = parse_fasta(args.consensus)
    if len(consensus_records) != 1:
        raise ValueError(f"{args.consensus}: expected exactly one consensus record")

    references = parse_fasta(args.references)
    result = assign(args.sample_id, consensus_records[0][1], references)

    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerow(result)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
