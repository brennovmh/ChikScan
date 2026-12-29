import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from confidence_rules import c1_status, phylogenetic_screens


def evaluate(**overrides):
    values = {
        "predicted_genotype": "ECSA",
        "comparable_bases": 1000,
        "comparable_fraction": 0.10,
        "identity": 0.95,
        "identity_margin": 0.01,
    }
    values.update(overrides)
    return c1_status(**values)


def test_all_c1_criteria_pass_at_exact_boundaries():
    result = evaluate()
    assert result["confidence_status"] == "criteria_met"
    assert result["reportable_genotype"] == "ECSA"
    assert result["confidence_failed_criteria"] == ""
    assert all(result[field] == "true" for field in (
        "comparable_bases_pass", "comparable_fraction_pass", "identity_pass", "identity_margin_pass"
    ))


def test_values_immediately_above_thresholds_pass_without_rounding():
    result = evaluate(
        comparable_bases=1001,
        comparable_fraction=0.100000000001,
        identity=0.950000000001,
        identity_margin=0.010000000001,
    )
    assert result["confidence_status"] == "criteria_met"


@pytest.mark.parametrize("field,value,pass_field,failed", [
    ("comparable_bases", 999, "comparable_bases_pass", "comparable_bases"),
    ("comparable_fraction", 0.099999999999, "comparable_fraction_pass", "comparable_fraction"),
    ("identity", 0.949999999999, "identity_pass", "identity"),
    ("identity_margin", 0.009999999999, "identity_margin_pass", "identity_margin"),
])
def test_each_c1_component_can_fail_independently(field, value, pass_field, failed):
    result = evaluate(**{field: value})
    assert result["confidence_status"] == "insufficient_evidence"
    assert result["reportable_genotype"] == "Unassigned"
    assert result[pass_field] == "false"
    assert failed in result["confidence_failed_criteria"]


def test_multiple_failures_are_preserved():
    result = evaluate(comparable_bases=12, identity=0.5, identity_margin=0.0)
    assert result["confidence_failed_criteria"].split("|") == [
        "comparable_bases", "identity", "identity_margin"
    ]


@pytest.mark.parametrize("field,value", [
    ("comparable_bases", None), ("comparable_bases", "NaN"), ("comparable_bases", 999.5),
    ("comparable_fraction", "inf"), ("comparable_fraction", 1.01),
    ("identity", float("nan")), ("identity", -0.01),
    ("identity_margin", ""), ("identity_margin", None), ("identity_margin", float("inf")),
])
def test_invalid_and_missing_values_never_pass(field, value):
    result = evaluate(**{field: value})
    assert result["confidence_status"] == "insufficient_evidence"
    assert result["reportable_genotype"] == "Unassigned"
    assert result[{
        "comparable_bases": "comparable_bases_pass",
        "comparable_fraction": "comparable_fraction_pass",
        "identity": "identity_pass",
        "identity_margin": "identity_margin_pass",
    }[field]] == "false"


@pytest.mark.parametrize("prediction", [None, "", "ambiguous", "unassigned", "unclassified"])
def test_missing_or_ambiguous_prediction_is_no_assignment(prediction):
    result = evaluate(predicted_genotype=prediction)
    assert result["confidence_status"] == "no_assignment"
    assert result["predicted_genotype"] == ("" if prediction is None else prediction)
    assert result["reportable_genotype"] == "Unassigned"
    assert "raw_prediction" in result["confidence_failed_criteria"]


def test_no_comparable_sequence_and_genotype_tie_have_distinct_reasons():
    no_sequence = c1_status("unassigned", 0, 0, None, None, raw_status="failed")
    tie = c1_status("ambiguous", 1200, 1.0, 0.95, 0.0, raw_status="ambiguous")
    assert no_sequence["confidence_status"] == tie["confidence_status"] == "no_assignment"
    assert no_sequence["confidence_reason"] == "no_comparable_bases"
    assert tie["confidence_reason"] == "tie_between_distinct_genotypes"


def test_raw_prediction_is_preserved_when_c1_rejects():
    result = evaluate(comparable_bases=107, identity=0.99)
    assert result["predicted_genotype"] == "ECSA"
    assert result["reportable_genotype"] == "Unassigned"
    assert result["confidence_status"] == "insufficient_evidence"


def test_phylogenetic_screens_use_absolute_full_length_completeness():
    assert phylogenetic_screens("A" * 50 + "N" * 50)["phylogeny_screen_50_backbone"] == "meets_exploratory_screen"
    assert phylogenetic_screens("A" * 49 + "N" * 51)["phylogeny_screen_50_backbone"] == "below_exploratory_screen"
    assert phylogenetic_screens("A" * 51 + "N" * 49)["phylogeny_screen_50_backbone"] == "meets_exploratory_screen"
    assert phylogenetic_screens("A" * 70 + "N" * 30)["phylogeny_screen_70_broad_group"] == "meets_exploratory_screen"
    assert phylogenetic_screens("A" * 71 + "N" * 29)["phylogeny_screen_70_broad_group"] == "meets_exploratory_screen"
    assert phylogenetic_screens("A" * 69 + "N" * 31)["phylogeny_screen_70_broad_group"] == "below_exploratory_screen"
    missing = phylogenetic_screens("")
    assert missing["phylogeny_screen_50_backbone"] == "not_assessed"
    assert missing["phylogeny_screen_70_broad_group"] == "not_assessed"
    assert missing["fine_intragenotypic_assessment"] == "not_assessed_automatically"
