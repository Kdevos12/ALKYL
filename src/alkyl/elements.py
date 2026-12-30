"""Element data for the ALKYL kernel.

Two sources, in this order of trust:

1. RDKit's periodic table, when RDKit is importable. It is the authoritative
   source and is used verbatim.
2. The embedded table below, derived from the IUPAC 2021 standard atomic
   weights and the NIST atomic mass evaluation for the principal isotope.

An element outside the embedded table, with no RDKit present, yields no number
at all. The kernel reports `unchecked` instead of inventing a mass, and the
test suite cross-checks the embedded values against RDKit whenever it is
available (tests/test_elements.py).
"""

from __future__ import annotations

from typing import Dict, Optional, Tuple

__all__ = ["ELEMENTS", "atomic_weight", "monoisotopic_mass", "is_element",
           "element_source", "VALENCE_HINTS"]

# symbol -> (Z, standard atomic weight g/mol, principal-isotope mass u)
ELEMENTS: Dict[str, Tuple[int, float, float]] = {
    "H":  (1,   1.008,    1.0078250319),
    "D":  (1,   2.014,    2.0141017780),
    "T":  (1,   3.016,    3.0160492779),
    "He": (2,   4.0026,   4.0026032497),
    "Li": (3,   6.94,     7.0160034),
    "Be": (4,   9.0122,   9.0121831),
    "B":  (5,  10.81,    11.0093055),
    "C":  (6,  12.011,   12.0),
    "N":  (7,  14.007,   14.0030740052),
    "O":  (8,  15.999,   15.9949146221),
    "F":  (9,  18.998,   18.99840320),
    "Ne": (10, 20.180,   19.9924401754),
    "Na": (11, 22.990,   22.98976928),
    "Mg": (12, 24.305,   23.985041699),
    "Al": (13, 26.982,   26.98153853),
    "Si": (14, 28.085,   27.9769265327),
    "P":  (15, 30.974,   30.97376151),
    "S":  (16, 32.06,    31.97207069),
    "Cl": (17, 35.45,    34.96885271),
    "Ar": (18, 39.95,    39.96238312),
    "K":  (19, 39.098,   38.9637069),
    "Ca": (20, 40.078,   39.962590863),
    "Sc": (21, 44.956,   44.9559083),
    "Ti": (22, 47.867,   47.9479463),
    "V":  (23, 50.942,   50.9439595),
    "Cr": (24, 51.996,   51.9405075),
    "Mn": (25, 54.938,   54.9380451),
    "Fe": (26, 55.845,   55.9349375),
    "Co": (27, 58.933,   58.9331950),
    "Ni": (28, 58.693,   57.9353429),
    "Cu": (29, 63.546,   62.9295975),
    "Zn": (30, 65.38,    63.9291422),
    "Ga": (31, 69.723,   68.9255736),
    "Ge": (32, 72.630,   73.9211778),
    "As": (33, 74.922,   74.9215965),
    "Se": (34, 78.971,   79.9165218),
    "Br": (35, 79.904,   78.9183376),
    "Kr": (36, 83.798,   83.911507),
    "Rb": (37, 85.468,   84.911789738),
    "Sr": (38, 87.62,    87.9056121),
    "Y":  (39, 88.906,   88.9058483),
    "Zr": (40, 91.224,   89.9047044),
    "Nb": (41, 92.906,   92.9063781),
    "Mo": (42, 95.95,    97.9054082),
    "Ru": (44, 101.07,  101.9043493),
    "Rh": (45, 102.906, 102.905504),
    "Pd": (46, 106.42,  105.903486),
    "Ag": (47, 107.868, 106.905097),
    "Cd": (48, 112.414, 113.9033585),
    "In": (49, 114.818, 114.903878),
    "Sn": (50, 118.710, 119.902194),
    "Sb": (51, 121.760, 120.9038157),
    "Te": (52, 127.60,  129.9062244),
    "I":  (53, 126.904, 126.904473),
    "Xe": (54, 131.293, 131.9041535),
    "Cs": (55, 132.905, 132.905451933),
    "Ba": (56, 137.327, 137.9052472),
    "La": (57, 138.905, 138.9063533),
    "Ce": (58, 140.116, 139.9054387),
    "Pt": (78, 195.084, 194.9647911),
    "Au": (79, 196.967, 196.9665687),
    "Hg": (80, 200.592, 201.970643),
    "Tl": (81, 204.38,  204.9744275),
    "Pb": (82, 207.2,   207.9766521),
    "Bi": (83, 208.980, 208.9803987),
    "W":  (74, 183.84,  183.9509312),
    "Th": (90, 232.038, 232.0380553),
    "U":  (92, 238.029, 238.0507882),
}

# Common neutral valences, used only to flag an implausible skeleton. These are
# hints for a warning, never a proof of correctness.
VALENCE_HINTS: Dict[str, Tuple[int, ...]] = {
    "H": (1,), "B": (3,), "C": (4,), "N": (3, 5), "O": (2,), "F": (1,),
    "Si": (4,), "P": (3, 5), "S": (2, 4, 6), "Cl": (1, 3, 5, 7),
    "Br": (1, 3, 5, 7), "I": (1, 3, 5, 7), "Se": (2, 4, 6),
}

try:  # pragma: no cover - depends on the environment
    from rdkit.Chem import GetPeriodicTable as _rdkit_pt  # type: ignore

    _PT = _rdkit_pt()
except Exception:  # pragma: no cover
    _PT = None


def element_source(symbol: str) -> Optional[str]:
    """Where a value for this element would come from: 'rdkit', 'table', None."""
    if _PT is not None:
        try:
            _PT.GetAtomicNumber(symbol)
            return "rdkit"
        except Exception:
            pass
    return "table" if symbol in ELEMENTS else None


def is_element(symbol: str) -> bool:
    return element_source(symbol) is not None


def atomic_weight(symbol: str) -> Optional[float]:
    """Standard atomic weight in g/mol, or None if unknown here."""
    src = element_source(symbol)
    if src == "rdkit":
        try:
            return float(_PT.GetAtomicWeight(symbol))
        except Exception:  # pragma: no cover
            pass
    if symbol in ELEMENTS:
        return ELEMENTS[symbol][1]
    return None


def monoisotopic_mass(symbol: str) -> Optional[float]:
    """Mass of the principal isotope in u, or None if unknown here."""
    if symbol in ELEMENTS:
        return ELEMENTS[symbol][2]
    if _PT is not None:
        try:
            return float(_PT.GetMostCommonIsotopeMass(symbol))
        except Exception:  # pragma: no cover
            pass
    return None
