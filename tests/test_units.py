"""The unit layer must convert exactly and refuse what it does not know."""

import math

import pytest

from alkyl.units import (Quantity, UnitError, convert, dimension_of,
                         parse_quantity, R)


@pytest.mark.parametrize("spec, si", [
    ("1 kJ/mol", 1000.0),
    ("1 kcal/mol", 4184.0),
    ("1 cal/mol", 4.184),
    ("1 hartree", 2625499.6394799),
    ("1 eV", 96485.33212 * 1.0),
    ("298.15 K", 298.15),
    ("25 degC", 298.15),
    ("77 degF", 298.15),
    ("1 uM", 1e-6),
    ("1 nM", 1e-9),
    ("1 mol/L", 1.0),
    ("1 min", 60.0),
    ("1 atm", 101325.0),
    ("1 A", 1e-10),
])
def test_known_conversions(spec, si):
    assert parse_quantity(spec).si == pytest.approx(si, rel=1e-9)


@pytest.mark.parametrize("written", [
    "kcal mol-1", "kcal/mol", "kcal·mol⁻¹", "KCAL/MOL", "kcalmol-1",
])
def test_spellings_fold_onto_one_unit(written):
    assert parse_quantity(f"1 {written}").canonical_unit == "kcal/mol"


def test_energy_and_molar_energy_are_different_dimensions():
    assert dimension_of("kJ") != dimension_of("kJ/mol")
    with pytest.raises(UnitError):
        convert(1.0, "kJ/mol", "kJ")


def test_entropy_is_not_an_energy():
    with pytest.raises(UnitError):
        convert(1.0, "J/(mol*K)", "kJ/mol")


def test_unknown_unit_raises_rather_than_guessing():
    with pytest.raises(UnitError, match="unknown unit"):
        parse_quantity("3 smoots")


def test_bare_number_needs_a_default_unit():
    with pytest.raises(UnitError, match="no unit"):
        parse_quantity(3.0)
    assert parse_quantity(3.0, default_unit="kJ/mol").si == 3000.0


def test_quantity_round_trip():
    q = Quantity(2.5, "kcal/mol").to("kJ/mol")
    assert q.value == pytest.approx(10.46, rel=1e-6)
    assert q.to("kcal/mol").value == pytest.approx(2.5, rel=1e-9)


@pytest.mark.parametrize("spec", [
    ["2.5", "kJ/mol"], {"value": 2.5, "unit": "kJ/mol"}, "2.5 kJ/mol",
    {"value": 2.5, "units": "kJ/mol"},
])
def test_every_input_shape_parses(spec):
    assert parse_quantity(spec).si == pytest.approx(2500.0)


def test_gas_constant_matches_codata():
    assert R == pytest.approx(8.314462618, abs=1e-9)


def test_negative_and_scientific_notation():
    assert parse_quantity("-1.2e-3 M").si == pytest.approx(-1.2e-3)
    assert parse_quantity("1E6 s^-1").si == pytest.approx(1e6)
