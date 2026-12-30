"""Each checker decides what it claims to decide, and refuses the rest."""

import pytest

from alkyl import check_payload
from alkyl.checks import KIND_DOC, available_kinds
from alkyl.checks.balance import balance_coefficients, parse_reaction


def test_every_kind_is_documented():
    assert all(KIND_DOC.get(k) for k in available_kinds())


def test_unknown_kind_is_undecided_not_an_error():
    from alkyl.claims import Claim
    from alkyl.checks import check
    verdict = check(Claim(kind="telepathy", payload={}))
    assert verdict.status == "unchecked"


# ── balance ────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("reaction", [
    "CH4 + 2 O2 -> CO2 + 2 H2O",
    "C6H12O6 -> 2 C2H5OH + 2 CO2",
    "2 H2 + O2 => 2 H2O",
    "N2 + 3 H2 = 2 NH3",
    "C7H6O3 + C4H6O3 -> C9H8O4 + C2H4O2",
])
def test_balanced_reactions(reaction):
    assert check_payload("reaction_balance",
                         {"reaction": reaction}).status == "verified"


@pytest.mark.parametrize("reaction", [
    "CH4 + O2 -> CO2 + H2O",
    "Fe + O2 -> Fe2O3",
    "C6H12O6 -> C2H5OH + CO2",
])
def test_unbalanced_reactions_are_refuted(reaction):
    verdict = check_payload("reaction_balance", {"reaction": reaction})
    assert verdict.status == "refuted"
    assert verdict.data["atom_differences"]


def test_refutation_offers_the_fix():
    verdict = check_payload("reaction_balance", {"reaction": "CH4 + O2 -> CO2 + H2O"})
    assert verdict.data["balanced_coefficients"]["reactants"] == {"CH4": 1, "O2": 2}


def test_charge_imbalance_is_caught():
    verdict = check_payload("reaction_balance", {"reaction": "Fe2+ -> Fe3+"})
    assert verdict.status == "refuted"
    assert verdict.data["charge_difference"] == 1


def test_balanced_ionic_reaction():
    assert check_payload(
        "reaction_balance",
        {"reaction": "Ag+ + Cl- -> AgCl"}).status == "verified"


@pytest.mark.parametrize("reactants, products, expected", [
    (["C3H8", "O2"], ["CO2", "H2O"], {"C3H8": 1, "O2": 5}),
    (["Fe", "O2"], ["Fe2O3"], {"Fe": 4, "O2": 3}),
    (["H2", "O2"], ["H2O"], {"H2": 2, "O2": 1}),
])
def test_solver_finds_exact_coefficients(reactants, products, expected):
    result = balance_coefficients(reactants, products)
    assert result["reactants"] == expected


def test_solver_returns_nothing_rather_than_a_guess():
    assert balance_coefficients(["H2"], ["O2"]) is None


def test_reaction_without_an_arrow_is_undecided():
    assert check_payload("reaction_balance",
                         {"reaction": "CH4 + O2"}).status == "unchecked"


# ── structure and identity ─────────────────────────────────────────────────
@pytest.mark.rdkit
def test_valid_smiles():
    verdict = check_payload("structure", {"smiles": "CC(=O)Oc1ccccc1C(=O)O"})
    assert verdict.status == "verified"
    assert verdict.data["formula"] == "C9H8O4"
    assert verdict.data["inchikey"].startswith("BSYNRYMUTXBXSQ")


@pytest.mark.rdkit
def test_impossible_valence_is_refuted():
    assert check_payload("structure",
                         {"smiles": "C(C)(C)(C)(C)C"}).status == "refuted"


@pytest.mark.rdkit
def test_formula_mismatch_is_refuted():
    verdict = check_payload("structure", {"smiles": "CCO",
                                          "expected_formula": "C2H6O2"})
    assert verdict.status == "refuted"


def test_formula_structure_without_rdkit_path():
    verdict = check_payload("structure", {"formula": "Ca3(PO4)2"})
    assert verdict.status == "verified"
    assert verdict.data["hill"] == "Ca3O8P2"


@pytest.mark.rdkit
def test_identity_by_inchikey():
    assert check_payload("identity", {"a": "CCO", "b": "OCC"}).status == "verified"
    assert check_payload("identity", {"a": "CCO", "b": "COC"}).status == "refuted"


def test_identity_by_formula_cannot_confirm():
    """Isomers share a formula, so a match must not be reported as verified."""
    verdict = check_payload("identity", {"a": "C2H6O", "b": "C2H6O"})
    assert verdict.status == "unchecked"
    assert "isomer" in verdict.detail


def test_identity_by_formula_can_refute():
    assert check_payload("identity",
                         {"a": "C2H6O", "b": "C3H8O"}).status == "refuted"


# ── masses ─────────────────────────────────────────────────────────────────
def test_mass_matches():
    assert check_payload("formula_mass",
                         {"formula": "C9H8O4", "mass": "180.16 g/mol"}
                         ).status == "verified"


def test_mass_mismatch_is_refuted():
    assert check_payload("formula_mass",
                         {"formula": "C9H8O4", "mass": "190.0 g/mol"}
                         ).status == "refuted"


def test_mass_derivation():
    verdict = check_payload("formula_mass", {"formula": "H2O"})
    assert verdict.data["derived"] is True
    assert verdict.data["mass"] == pytest.approx(18.015, abs=1e-3)


def test_exact_mass_of_an_adduct():
    verdict = check_payload("exact_mass_ion",
                            {"formula": "C9H8O4", "adduct": "[M+H]+"})
    assert verdict.data["mz"] == pytest.approx(181.0495, abs=2e-3)


def test_mz_outside_tolerance_is_refuted():
    verdict = check_payload("exact_mass_ion",
                            {"formula": "C9H8O4", "adduct": "[M+H]+",
                             "mz": 181.2, "tolerance_ppm": 10})
    assert verdict.status == "refuted"
    assert verdict.residual > 10


def test_unknown_adduct_is_undecided():
    assert check_payload("exact_mass_ion",
                         {"formula": "C9H8O4", "adduct": "[M+Xe]+"}
                         ).status == "unchecked"


# ── bounds ─────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("prop, value, status", [
    ("yield", "95 %", "verified"),
    ("yield", "112 %", "refuted"),
    ("yield", "-3 %", "refuted"),
    ("qed", "0.73", "verified"),
    ("qed", "1.4", "refuted"),
    ("temperature", "77 K", "verified"),
    ("kd", "45 nM", "verified"),
    ("ic50", "-5 nM", "refuted"),
])
def test_bounds(prop, value, status):
    assert check_payload("bounds", {"property": prop, "value": value}
                         ).status == status


def test_unknown_property_has_no_opinion():
    assert check_payload("bounds", {"property": "elegance", "value": "3"}
                         ).status == "unchecked"


# ── stoichiometry ──────────────────────────────────────────────────────────
ASPIRIN = "C7H6O3 + C4H6O3 -> C9H8O4 + C2H4O2"


def test_yield_within_theory():
    verdict = check_payload("stoichiometry_yield", {
        "reaction": ASPIRIN,
        "amounts": {"C7H6O3": "2.0 g", "C4H6O3": "5.0 g"},
        "product": "C9H8O4", "obtained": "2.1 g"})
    assert verdict.status == "verified"
    assert verdict.data["limiting_reagent"] == "C7H6O3"
    assert verdict.data["yield_percent"] == pytest.approx(80.5, abs=0.5)


def test_yield_above_theory_is_refuted():
    verdict = check_payload("stoichiometry_yield", {
        "reaction": ASPIRIN, "amounts": {"C7H6O3": "2.0 g"},
        "product": "C9H8O4", "obtained": "3.5 g"})
    assert verdict.status == "refuted"
    assert "exceeds" in verdict.detail


def test_theoretical_yield_is_derived():
    verdict = check_payload("stoichiometry_yield", {
        "reaction": ASPIRIN, "amounts": {"C7H6O3": "2.0 g"},
        "product": "C9H8O4"})
    assert verdict.data["derived"] is True
    assert verdict.data["theoretical_mass_g"] == pytest.approx(2.608, abs=0.01)


def test_amount_with_the_wrong_dimension_is_refuted():
    verdict = check_payload("stoichiometry_yield", {
        "reaction": ASPIRIN, "amounts": {"C7H6O3": "2.0 mL"},
        "product": "C9H8O4"})
    assert verdict.status == "refuted"


# ── citations ──────────────────────────────────────────────────────────────
@pytest.mark.parametrize("identifier, status", [
    ("10.1021/jacs.1c00001", "verified"),
    ("https://doi.org/10.1038/nature12373", "verified"),
    ("50-78-2", "verified"),          # aspirin, valid check digit
    ("50-78-3", "refuted"),           # same shape, wrong check digit
    ("CHEMBL25", "verified"),
    ("P00533", "verified"),
    ("2403.01234", "verified"),
    ("not-an-identifier", "refuted"),
])
def test_citation_formats(identifier, status):
    assert check_payload("citation_format", {"identifier": identifier}
                         ).status == status


def test_citation_check_does_not_claim_existence():
    verdict = check_payload("citation_format",
                            {"identifier": "10.1021/jacs.1c00001"})
    assert verdict.data["existence_checked"] is False
    assert "not checked" in verdict.detail


# ── provenance ─────────────────────────────────────────────────────────────
def test_asserted_support_is_never_traceable():
    verdict = check_payload("relation",
                            {"relation": "pic50", "IC50": "45 nM"},
                            support={"tier": "asserted"})
    assert verdict.support_traceable is False


def test_computed_support_needs_a_tool_name():
    bare = check_payload("relation", {"relation": "pic50", "IC50": "45 nM"},
                         support={"tier": "computed"})
    named = check_payload("relation", {"relation": "pic50", "IC50": "45 nM"},
                          support={"tier": "computed", "tool": "rdkit"})
    assert bare.support_traceable is False
    assert named.support_traceable is True


def test_self_evident_checks_do_not_need_provenance():
    verdict = check_payload("reaction_balance",
                            {"reaction": "2 H2 + O2 -> 2 H2O"},
                            support={"tier": "asserted"})
    assert verdict.support_traceable is True
