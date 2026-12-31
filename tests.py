"""Unit tests for PharmaGenix India engine.py."""

from __future__ import annotations

import math

import pytest

from engine import NOT_COVERED, PharmaGenixEngine, normalize_diplotype


@pytest.fixture
def engine() -> PharmaGenixEngine:
    return PharmaGenixEngine()


def test_normalize_diplotype_order() -> None:
    """*3/*2 and *2/*3 must normalize to the exact same canonical diplotype."""
    assert normalize_diplotype("*3", "*2") == "*2/*3"
    assert normalize_diplotype("*2", "*3") == "*2/*3"
    assert normalize_diplotype("*17", "*1") == "*1/*17"
    assert normalize_diplotype("Negative", "*15:02") == "*15:02/Negative"


def test_cyp2c19_poor_metabolizer_order_invariant(engine: PharmaGenixEngine) -> None:
    """CYP2C19 *3/*2 and *2/*3 both map to Poor Metabolizer and Avoid for Clopidogrel."""
    res_a = engine.evaluate_patient("CYP2C19", "*3", "*2", "Clopidogrel")
    res_b = engine.evaluate_patient("CYP2C19", "*2", "*3", "Clopidogrel")

    assert res_a["phenotype_result"]["diplotype"] == "*2/*3"
    assert res_a["phenotype_result"]["phenotype"] == "Poor Metabolizer"
    assert res_b["phenotype_result"]["phenotype"] == "Poor Metabolizer"
    assert res_a["recommendation_result"]["color"] == "red"
    assert "Prasugrel" in res_a["recommendation_result"]["alternatives"]


def test_cyp2c19_normal_metabolizer_clopidogrel(engine: PharmaGenixEngine) -> None:
    """CYP2C19 *1/*1 maps to Normal Metabolizer and green standard dose."""
    res = engine.evaluate_patient("CYP2C19", "*1", "*1", "Clopidogrel")
    assert res["phenotype_result"]["found"] is True
    assert res["phenotype_result"]["phenotype"] == "Normal Metabolizer"
    assert res["recommendation_result"]["color"] == "green"


def test_hla_b_positive_carrier_carbamazepine(engine: PharmaGenixEngine) -> None:
    """HLA-B *15:02 carrier (either allele order) maps to Positive and Avoid."""
    res_1 = engine.evaluate_patient("HLA-B", "*15:02", "Negative", "Carbamazepine")
    res_2 = engine.evaluate_patient("HLA-B", "Negative", "*15:02", "Carbamazepine")

    assert res_1["phenotype_result"]["phenotype"] == "Positive"
    assert res_2["phenotype_result"]["phenotype"] == "Positive"
    assert res_1["recommendation_result"]["color"] == "red"
    assert "Levetiracetam" in res_1["recommendation_result"]["alternatives"]


def test_hla_b_negative_carbamazepine(engine: PharmaGenixEngine) -> None:
    """HLA-B Negative/Negative maps to Negative and standard dose."""
    res = engine.evaluate_patient("HLA-B", "Negative", "Negative", "Carbamazepine")
    assert res["phenotype_result"]["phenotype"] == "Negative"
    assert res["recommendation_result"]["color"] == "green"


def test_missing_data_returns_not_covered(engine: PharmaGenixEngine) -> None:
    """Unknown genes, diplotypes, or drugs must return NOT_COVERED instead of guessing."""
    pheno_missing = engine.get_phenotype("CYP2D6", "*4", "*4")
    assert pheno_missing["found"] is False
    assert pheno_missing["phenotype"] == NOT_COVERED

    rec_missing = engine.get_recommendation("CYP2C19", "UnknownDrug", "Poor Metabolizer")
    assert rec_missing["found"] is False
    assert rec_missing["recommendation"] == NOT_COVERED

    pop_missing = engine.population_risk("CYP2C19", "NonExistentPopulation")
    assert pop_missing["found"] is False


def test_check_interactions_flags_inhibitors(engine: PharmaGenixEngine) -> None:
    """Known enzyme inhibitors from interactions.csv must be flagged."""
    res = engine.check_interactions(["Omeprazole", "Fluoxetine", "Paracetamol"], target_gene="CYP2C19")
    assert res["has_interactions"] is True
    flagged_names = {item["inhibitor_drug"] for item in res["interactions"]}
    assert flagged_names == {"Omeprazole", "Fluoxetine"}
    omeprazole_entry = next(i for i in res["interactions"] if i["inhibitor_drug"] == "Omeprazole")
    assert omeprazole_entry["affects_selected_gene"] is True


def test_population_risk_hardy_weinberg_math(engine: PharmaGenixEngine) -> None:
    """Verify Hardy-Weinberg calculation for HLA-B in Indian (South Asian) sample data."""
    # Sample frequencies: p(*15:02) = 0.025, q(Negative) = 0.975
    # Expected Positive = p^2 + 2pq = 0.000625 + 0.04875 = 0.049375 -> 4.94%
    res = engine.population_risk("HLA-B", "Indian (South Asian)", drug="Carbamazepine")
    assert res["found"] is True
    assert math.isclose(res["phenotype_distribution"]["Positive"], 4.94, abs_tol=0.02)
    assert math.isclose(res["risky_percentage"], 4.94, abs_tol=0.02)
    assert "not a patient diagnosis" in res["disclaimer"].lower()


def test_all_engine_functions_include_reason_string(engine: PharmaGenixEngine) -> None:
    """Every core engine function must return a non-empty 'reason' explanation."""
    p = engine.get_phenotype("CYP2C19", "*1", "*2")
    r = engine.get_recommendation("CYP2C19", "Clopidogrel", p["phenotype"])
    i = engine.check_interactions(["Omeprazole"])
    pop = engine.population_risk("CYP2C19", "Indian (South Asian)", drug="Clopidogrel")

    for result in (p, r, i, pop):
        assert isinstance(result.get("reason"), str) and len(result["reason"]) > 10
