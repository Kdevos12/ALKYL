"""Every relation must agree with itself: solving then checking must close.

This is the kernel checking its own algebra. A closed form that disagrees with
its residual would otherwise let the kernel certify a wrong number, which is
the one failure the whole project exists to prevent.
"""

import pytest

from alkyl import check_payload
from alkyl.relations import RELATIONS, relation_names

# One known-good set per relation, one symbol short so the kernel closes it.
SEEDS = {
    "gibbs": {"dH": "-45 kJ/mol", "dS": "-41.9 J/(mol*K)", "T": "298.15 K"},
    "equilibrium": {"K": "1e6", "T": "298.15 K"},
    "vant_hoff": {"K1": "1", "T1": "298.15 K", "T2": "310 K", "dH": "50 kJ/mol"},
    "nernst": {"E0": "1.10", "n": "2", "Q": "0.01", "T": "298.15 K"},
    "arrhenius": {"A": "1e13 s^-1", "Ea": "95 kJ/mol", "T": "310 K"},
    "eyring": {"dG_act": "80 kJ/mol", "T": "298.15 K"},
    "half_life_first_order": {"k": "1e-3 s^-1"},
    "residence_time": {"koff": "0.01 s^-1"},
    "kd_from_rates": {"koff": "0.01 s^-1", "kon": "1e5 M^-1*s^-1"},
    "cheng_prusoff": {"IC50": "50 nM", "S": "10 uM", "Km": "5 uM"},
    "henderson_hasselbalch": {"pKa": "4.76", "base": "0.1 M", "acid": "0.1 M"},
    "pic50": {"IC50": "45 nM"},
    "beer_lambert": {"eps": "15000 M^-1*cm^-1", "l": "1 cm", "c": "1e-5 M"},
    "dilution": {"c1": "1 M", "V1": "5 mL", "c2": "0.05 M"},
    "ideal_gas": {"P": "1 atm", "n": "1 mol", "T": "273.15 K"},
    "molarity": {"n": "0.5 mol", "V": "2 L"},
    "moles_from_mass": {"m": "18.015 g", "M": "18.015 g/mol"},
    "vibrational_dof": {"N": "3"},
    "ligand_efficiency": {"pIC50": "7.35", "HAC": "15"},
    "lipophilic_efficiency": {"pIC50": "7.35", "logP": "3.2"},
}


def test_every_relation_has_a_seed():
    """A new relation must arrive with a test case."""
    missing = set(relation_names()) - set(SEEDS) - {"hess"}
    assert not missing, f"relations without a test seed: {sorted(missing)}"


@pytest.mark.parametrize("name", sorted(SEEDS))
def test_solving_then_checking_closes(name):
    rel = RELATIONS[name]
    seed = SEEDS[name]
    missing = [s for s in rel.symbols
               if s not in seed and s not in rel.defaults]
    assert len(missing) == 1, f"{name}: seed should leave exactly one symbol out"
    target = missing[0]

    solved = check_payload("relation", {"relation": name, **seed})
    assert solved.status == "verified", solved.detail
    assert solved.data.get("derived") is True
    assert solved.data["symbol"] == target

    value, unit = solved.data["value"], solved.data["unit"]
    full = {**seed, target: f"{value!r} {unit}".replace("'", "")}
    again = check_payload("relation", {"relation": name, **full})
    assert again.status == "verified", (
        f"{name}: the closed form and the residual disagree - {again.detail}"
    )
    assert abs(again.residual or 0.0) <= (again.tolerance or 0.0)


@pytest.mark.parametrize("name", sorted(SEEDS))
def test_every_solvable_symbol_agrees(name):
    """Drop each symbol in turn; each closed form must reproduce the original."""
    rel = RELATIONS[name]
    seed = SEEDS[name]
    first = check_payload("relation", {"relation": name, **seed})
    complete = {**seed,
                first.data["symbol"]: f"{first.data['value']} {first.data['unit']}"}
    for symbol in rel.solutions:
        if symbol not in complete:
            continue
        reduced = {k: v for k, v in complete.items() if k != symbol}
        verdict = check_payload("relation", {"relation": name, **reduced})
        if verdict.status == "unchecked" or not verdict.data.get("derived"):
            continue  # a default filled the gap, so there was nothing to solve
        assert verdict.status == "verified", f"{name}/{symbol}: {verdict.detail}"
        back = check_payload("relation", {
            "relation": name, **reduced,
            symbol: f"{verdict.data['value']} {verdict.data['unit']}"})
        assert back.status == "verified", f"{name}/{symbol}: {back.detail}"


# Values anyone can check by hand, independently of the kernel.
@pytest.mark.parametrize("name, payload, symbol, expected, rel_tol", [
    ("ideal_gas", {"P": "1 atm", "n": "1 mol", "T": "273.15 K"}, "V", 22.414, 1e-3),
    ("half_life_first_order", {"k": "1e-3 s^-1"}, "t_half", 693.147, 1e-5),
    ("kd_from_rates", {"koff": "0.01 s^-1", "kon": "1e5 M^-1*s^-1"}, "KD", 1e-7, 1e-9),
    ("pic50", {"IC50": "45 nM"}, "pIC50", 7.3468, 1e-4),
    ("beer_lambert", {"eps": "15000 M^-1*cm^-1", "l": "1 cm", "c": "1e-5 M"},
     "A", 0.15, 1e-9),
    ("ligand_efficiency", {"pIC50": "7.35", "HAC": "15"}, "LE", 0.6713, 1e-3),
    ("cheng_prusoff", {"IC50": "50 nM", "S": "10 uM", "Km": "5 uM"},
     "Ki", 16.667e-9, 1e-4),
    ("equilibrium", {"K": "1e6", "T": "298.15 K"}, "dG", -34.2481, 1e-4),
    ("gibbs", {"dH": "-45 kJ/mol", "dS": "-41.9 J/(mol*K)", "T": "298.15 K"},
     "dG", -32.5075, 1e-4),
])
def test_hand_checked_values(name, payload, symbol, expected, rel_tol):
    verdict = check_payload("relation", {"relation": name, **payload})
    assert verdict.status == "verified", verdict.detail
    assert verdict.data["symbol"] == symbol
    unit = verdict.data["unit"]
    got = verdict.data["value"]
    if unit in ("M", "mol/L"):
        pass  # already in the base unit
    assert got == pytest.approx(expected, rel=rel_tol)


def test_hess_cycle():
    verdict = check_payload("relation", {
        "relation": "hess", "overall": "-890 kJ/mol",
        "steps": ["-394 kJ/mol", "-572 kJ/mol", "76 kJ/mol"]})
    assert verdict.status == "verified", verdict.detail


def test_hess_cycle_that_does_not_close():
    verdict = check_payload("relation", {
        "relation": "hess", "overall": "-890 kJ/mol",
        "steps": ["-394 kJ/mol", "-572 kJ/mol"]})
    assert verdict.status == "refuted"


def test_wrong_dimension_is_refuted_not_converted():
    verdict = check_payload("relation", {
        "relation": "gibbs", "dG": "-32 kJ/mol", "dH": "-45 kJ/mol",
        "dS": "-41.9 kJ/mol"})
    assert verdict.status == "refuted"
    assert "entropy_molar" in verdict.detail


def test_inconsistent_values_are_refuted():
    verdict = check_payload("relation", {
        "relation": "gibbs", "dG": "-20 kJ/mol", "dH": "-45 kJ/mol",
        "dS": "-41.9 J/(mol*K)", "T": "298.15 K"})
    assert verdict.status == "refuted"
    assert verdict.residual and abs(verdict.residual) > (verdict.tolerance or 0)


def test_out_of_domain_is_refuted():
    assert check_payload("relation",
                         {"relation": "equilibrium", "K": "-5",
                          "T": "298.15 K"}).status == "refuted"


def test_two_missing_symbols_is_undecided():
    verdict = check_payload("relation", {"relation": "gibbs", "dG": "-32 kJ/mol"})
    assert verdict.status == "unchecked"
    assert "missing" in verdict.data


def test_unknown_symbol_is_reported():
    verdict = check_payload("relation", {"relation": "gibbs", "dH": "-45 kJ/mol",
                                         "dS": "-41.9 J/(mol*K)",
                                         "enthalpie": "-45 kJ/mol"})
    assert verdict.status == "refuted"
