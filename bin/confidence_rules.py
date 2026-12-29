#!/usr/bin/env python3
"""Interpret an unchanged nearest-reference result using frozen C1 rules.

This module is deliberately a status layer. It does not align sequences or
select references. Numeric values are evaluated before display rounding.
"""

import math


CONFIDENCE_CRITERIA_VERSION = "C1-v1"
UNASSIGNED = "Unassigned"

C1_THRESHOLDS = {
    "comparable_bases": 1000,
    "comparable_fraction": 0.10,
    "identity": 0.95,
    "identity_margin": 0.01,
}

PASS_FIELDS = {
    "comparable_bases": "comparable_bases_pass",
    "comparable_fraction": "comparable_fraction_pass",
    "identity": "identity_pass",
    "identity_margin": "identity_margin_pass",
}

NO_PREDICTION_VALUES = {"", "ambiguous", "unassigned", "unclassified", "none", "nan"}


def _finite_number(value):
    if value is None or isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return number if math.isfinite(number) else None


def _base_count(value):
    number = _finite_number(value)
    if number is None or number < 0 or not number.is_integer():
        return None
    return int(number)


def _bounded_fraction(value):
    number = _finite_number(value)
    if number is None or not 0.0 <= number <= 1.0:
        return None
    return number


def c1_status(predicted_genotype, comparable_bases, comparable_fraction, identity, identity_margin, raw_status=None):
    """Return auditable C1 fields, rejecting missing or invalid metrics safely."""
    raw_prediction = "" if predicted_genotype is None else str(predicted_genotype).strip()
    has_prediction = raw_prediction.lower() not in NO_PREDICTION_VALUES

    bases = _base_count(comparable_bases)
    fraction = _bounded_fraction(comparable_fraction)
    best_identity = _bounded_fraction(identity)
    margin = _bounded_fraction(identity_margin)

    checks = {
        "comparable_bases": bases is not None and bases >= C1_THRESHOLDS["comparable_bases"],
        "comparable_fraction": fraction is not None and fraction >= C1_THRESHOLDS["comparable_fraction"],
        "identity": best_identity is not None and best_identity >= C1_THRESHOLDS["identity"],
        "identity_margin": margin is not None and margin >= C1_THRESHOLDS["identity_margin"],
    }
    failed = [name for name, passed in checks.items() if not passed]

    if not has_prediction:
        status = "no_assignment"
        reportable = UNASSIGNED
        if str(raw_status or "").lower() == "failed" and bases == 0:
            reason = "no_comparable_bases"
        elif raw_prediction.lower() == "ambiguous":
            reason = "tie_between_distinct_genotypes"
        else:
            reason = "no_unambiguous_raw_prediction"
        failed = ["raw_prediction", *failed]
    elif all(checks.values()):
        status = "criteria_met"
        reportable = raw_prediction
        reason = "all_c1_criteria_met"
    else:
        status = "insufficient_evidence"
        reportable = UNASSIGNED
        invalid = []
        if bases is None:
            invalid.append("comparable_bases_invalid_or_missing")
        if fraction is None:
            invalid.append("comparable_fraction_invalid_or_missing")
        if best_identity is None:
            invalid.append("identity_invalid_or_missing")
        if margin is None:
            invalid.append("identity_margin_invalid_or_missing")
        reason = "criteria_failed" if not invalid else ";".join(invalid)

    return {
        "predicted_genotype": raw_prediction,
        "reportable_genotype": reportable,
        "confidence_status": status,
        "confidence_criteria_version": CONFIDENCE_CRITERIA_VERSION,
        "comparable_bases_pass": str(checks["comparable_bases"]).lower(),
        "comparable_fraction_pass": str(checks["comparable_fraction"]).lower(),
        "identity_pass": str(checks["identity"]).lower(),
        "identity_margin_pass": str(checks["identity_margin"]).lower(),
        "confidence_failed_criteria": "|".join(failed),
        "confidence_reason": reason,
    }


def absolute_acgt_completeness(sequence):
    """ACGT bases / full consensus length; ambiguity and gaps remain in denominator."""
    seq = "".join(str(sequence or "").split()).upper()
    if not seq:
        return None
    acgt = sum(seq.count(base) for base in "ACGT")
    return acgt / len(seq)


def phylogenetic_screens(sequence):
    """Descriptive, task-specific screens; never a tree inclusion filter."""
    completeness = absolute_acgt_completeness(sequence)
    if completeness is None:
        screen_50 = screen_70 = "not_assessed"
        displayed = ""
    else:
        screen_50 = "meets_exploratory_screen" if completeness >= 0.50 else "below_exploratory_screen"
        screen_70 = "meets_exploratory_screen" if completeness >= 0.70 else "below_exploratory_screen"
        displayed = f"{completeness:.9f}"
    seq = "".join(str(sequence or "").split()).upper()
    return {
        "consensus_acgt_bases": sum(seq.count(base) for base in "ACGT"),
        "absolute_acgt_completeness": displayed,
        "phylogeny_screen_50_backbone": screen_50,
        "phylogeny_screen_70_broad_group": screen_70,
        "fine_intragenotypic_assessment": "not_assessed_automatically",
    }
