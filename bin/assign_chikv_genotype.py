#!/usr/bin/env python3

import argparse
import csv
import re
import sys

import edlib

from confidence_rules import c1_status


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
    "mismatches",
    "gaps",
    "comparable_fraction",
    "identity_margin",
    "second_genotype",
    "second_genotype_identity",
    "nearest_reference_lineage",
    "nearest_reference_source",
    "lineage_status",
    "predicted_genotype",
    "reportable_genotype",
    "confidence_status",
    "confidence_criteria_version",
    "comparable_bases_pass",
    "comparable_fraction_pass",
    "identity_pass",
    "identity_margin_pass",
    "confidence_failed_criteria",
    "confidence_reason",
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

BASES = frozenset("ACGT")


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


def compare_sequences(query, reference):
    """Align full sequences; score only homologous canonical-base columns.

    Edlib optimizes edit distance, not identity after masking. A long N tract
    can therefore admit multiple equally optimal paths. We expose comparable
    fraction and do not interpret a high identity from sparse data as validated.
    """
    query, reference = query.upper(), reference.upper()
    if not query or not reference or not (set(query) & BASES):
        return None
    result = edlib.align(query, reference, mode="NW", task="path")
    cigar = result["cigar"]
    if not cigar:
        return None
    columns = []
    qi = ri = 0
    for length, operation in re.findall(r"(\d+)([=XID])", cigar):
        for _ in range(int(length)):
            qbase = query[qi] if operation != "D" else "-"
            rbase = reference[ri] if operation != "I" else "-"
            columns.append((qbase, rbase))
            qi += operation != "D"
            ri += operation != "I"
    if qi != len(query) or ri != len(reference):
        raise ValueError("Edlib returned an invalid alignment path")
    paired = [i for i, (q, r) in enumerate(columns) if q != "-" and r != "-"]
    if not paired:
        return None
    first, last = paired[0], paired[-1]
    compared = mismatches = gaps = 0
    for qbase, rbase in columns[first:last + 1]:
        if qbase == "-" or rbase == "-":
            gaps += 1
        elif qbase in BASES and rbase in BASES:
            compared += 1
            mismatches += qbase != rbase
    if not compared:
        return None
    ambiguous = sum(q not in BASES and q != "-" for q, _ in columns)
    ambiguous += sum(r not in BASES and r != "-" for _, r in columns)
    distance = mismatches / compared
    reference_bases = sum(base in BASES for base in reference)
    return {
        "identity": 1 - distance,
        "distance": distance,
        "compared_bases": compared,
        "ambiguous_bases": ambiguous,
        "mismatches": mismatches,
        "gaps": gaps,
        "comparable_fraction": compared / reference_bases if reference_bases else 0,
    }


def assign(sample_id, consensus, references):
    candidates = []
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
        candidates.append(candidate)

    if not candidates:
        result = dict.fromkeys(FIELDNAMES, "") | {
            "sample_id": sample_id,
            "genotype": "unassigned",
            "lineage": "unassigned",
            "source": "unknown",
            "compared_bases": 0,
            "ambiguous_bases": sum(base not in BASES for base in consensus.upper()),
            "mismatches": 0,
            "gaps": 0,
            "comparable_fraction": "0.000000",
            "status": "failed",
            "note": "No comparable A/C/G/T bases against genotype references",
        }
        result.update(c1_status("unassigned", 0, 0, None, None, raw_status="failed"))
        return result

    candidates.sort(key=lambda c: (-c["identity"], -c["compared_bases"], c["reference_id"]))
    best = candidates[0]
    genotype = best["genotype"]
    other = next((c for c in candidates if c["genotype"] != genotype), None)
    margin = best["identity"] - other["identity"] if other else None
    tied = other is not None and margin == 0
    notes = ["Genotype is inferred from nearest reference; lineage and sample source are unvalidated"]
    if not other:
        notes.append("No second distinct genotype available for margin")
    if tied:
        notes.append("Identity tie between distinct genotypes")
    if best["source"] == "vaccine":
        notes.append("Nearest reference is vaccine-labeled; sample origin cannot be inferred from proximity")

    result = {
        "sample_id": sample_id,
        "best_reference": best["reference_id"],
        "genotype": "ambiguous" if tied else genotype,
        "lineage": "unassigned",
        "source": "unknown",
        "identity": f"{best['identity']:.6f}",
        "distance": f"{best['distance']:.6f}",
        "compared_bases": best["compared_bases"],
        "ambiguous_bases": best["ambiguous_bases"],
        "status": "ambiguous" if tied else "nearest_reference_only",
        "note": "; ".join(notes),
        "mismatches": best["mismatches"],
        "gaps": best["gaps"],
        "comparable_fraction": f"{best['comparable_fraction']:.6f}",
        "identity_margin": f"{margin:.6f}" if margin is not None else "",
        "second_genotype": other["genotype"] if other else "",
        "second_genotype_identity": f"{other['identity']:.6f}" if other else "",
        "nearest_reference_lineage": best["lineage"],
        "nearest_reference_source": best["source"],
        "lineage_status": "nearest_reference_only",
    }
    # Apply C1 to full-precision metrics before formatting the legacy CSV fields.
    result.update(c1_status(
        result["genotype"],
        best["compared_bases"],
        best["comparable_fraction"],
        best["identity"],
        margin,
        raw_status=result["status"],
    ))
    return result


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
