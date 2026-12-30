"""The embedded element table is reference data, so it is checked, not trusted."""

import pytest

from alkyl.elements import ELEMENTS, atomic_weight, monoisotopic_mass


@pytest.mark.rdkit
def test_embedded_weights_match_rdkit():
    """Cross-check every embedded element against RDKit's periodic table.

    Standard atomic weights are revised between IUPAC reports, and for
    elements with a wide natural variation (S, Ge, Li, ...) the accepted value
    is an interval. RDKit ships an older set, so agreement is required only to
    0.03 u: enough to catch a typo, a transposed digit or a wrong element, not
    enough to force two legitimate revisions to agree. Isotope masses are
    physical constants and are held to 1e-3 u.
    """
    from rdkit.Chem import GetPeriodicTable

    pt = GetPeriodicTable()
    mismatches = []
    for symbol, (z, weight, iso) in ELEMENTS.items():
        if symbol in ("D", "T"):  # hydrogen isotopes, not RDKit symbols
            continue
        if pt.GetAtomicNumber(symbol) != z:
            mismatches.append(f"{symbol}: Z {z} vs {pt.GetAtomicNumber(symbol)}")
        rd_weight = pt.GetAtomicWeight(symbol)
        if abs(rd_weight - weight) > max(0.03, 2e-4 * rd_weight):
            mismatches.append(f"{symbol}: weight {weight} vs {rd_weight}")
        rd_iso = pt.GetMostCommonIsotopeMass(symbol)
        if abs(rd_iso - iso) > 1e-3:
            mismatches.append(f"{symbol}: isotope {iso} vs {rd_iso}")
    assert not mismatches, "embedded table disagrees with RDKit: " + \
        "; ".join(mismatches)


def test_unknown_element_returns_none():
    assert atomic_weight("Xx") is None
    assert monoisotopic_mass("Xx") is None


def test_carbon_12_is_exact():
    assert monoisotopic_mass("C") == pytest.approx(12.0, abs=1e-9)
