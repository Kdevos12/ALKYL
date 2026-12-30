"""Formula parsing, including the notations chemists actually write."""

import pytest

from alkyl.formula import FormulaError, parse_formula


@pytest.mark.parametrize("text, hill, charge, atoms", [
    ("H2O", "H2O", 0, 3),
    ("C9H8O4", "C9H8O4", 0, 21),
    ("Ca3(PO4)2", "Ca3O8P2", 0, 13),
    ("CuSO4.5H2O", "CuH10O9S", 0, 21),
    ("K4[Fe(CN)6]", "C6FeK4N6", 0, 17),
    ("NH4+", "H4N+", 1, 5),
    ("SO4 2-", "O4S2-", -2, 5),
    ("PO4 3-", "O4P3-", -3, 5),
    ("Fe3+", "Fe3+", 3, 1),
    ("Ca++", "Ca2+", 2, 1),
    ("MnO4-", "MnO4-", -1, 5),
    ("[Fe(CN)6]3-", "C6FeN63-", -3, 13),
    ("2 H2O", "H4O2", 0, 6),
])
def test_parsing(text, hill, charge, atoms):
    f = parse_formula(text)
    assert f.hill == hill
    assert f.charge == charge
    assert f.n_atoms == atoms


def test_known_masses():
    assert parse_formula("H2O").mass() == pytest.approx(18.015, abs=1e-3)
    assert parse_formula("C9H8O4").mass() == pytest.approx(180.16, abs=5e-2)
    assert parse_formula("C9H8O4").exact_mass() == pytest.approx(180.0423, abs=1e-3)
    assert parse_formula("C6H12O6").mass() == pytest.approx(180.16, abs=5e-2)


def test_arithmetic():
    water = parse_formula("H2O")
    assert (water + water).hill == "H4O2"
    assert (water * 3).hill == "H6O3"
    assert parse_formula("C2H6O") == parse_formula("CH3CH2OH")


def test_empty_and_malformed():
    with pytest.raises(FormulaError):
        parse_formula("")
    with pytest.raises(FormulaError):
        parse_formula("Ca3(PO4")


def test_unknown_element_is_reported_not_invented():
    f = parse_formula("XyH2")
    assert "Xy" in f.unknown_elements
    assert f.mass() is None
