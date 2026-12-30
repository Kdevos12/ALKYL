"""Unit handling for the ALKYL kernel.

Design rules (they are the point of this module):

* A quantity without a unit is not a quantity. Callers must pass a unit string.
* An unrecognised unit is an error, never a guess. Silent coercion is how
  wrong numbers get laundered into "verified" results.
* Conversions use exact or CODATA-2018 factors, listed next to each entry.

No third-party dependency: the kernel must run in any environment.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple

__all__ = [
    "UnitError",
    "Quantity",
    "parse_quantity",
    "convert",
    "to_si",
    "dimension_of",
    "R",
    "F",
    "N_A",
    "H_PLANCK",
    "K_B",
]

# ── Physical constants (CODATA 2018) ───────────────────────────────────────
R = 8.314462618          # J mol^-1 K^-1   (exact by SI redefinition)
F = 96485.33212          # C mol^-1        (Faraday constant)
N_A = 6.02214076e23      # mol^-1          (exact)
H_PLANCK = 6.62607015e-34  # J s           (exact)
K_B = 1.380649e-23       # J K^-1         (exact)

_CAL = 4.184             # J, thermochemical calorie (exact by definition)
_EV_J = 1.602176634e-19  # J (exact)
_HARTREE_KJ_MOL = 2625.4996394799  # kJ mol^-1


class UnitError(ValueError):
    """Raised when a unit is missing, unknown, or dimensionally wrong."""


# ── Unit registry ──────────────────────────────────────────────────────────
# canonical unit string -> (dimension, factor to the dimension's SI base)
_UNITS: Dict[str, Tuple[str, float]] = {
    # dimensionless
    "": ("dimensionless", 1.0),
    "1": ("dimensionless", 1.0),
    "%": ("dimensionless", 0.01),
    # molar energy  (base: J/mol)
    "J/mol": ("energy_molar", 1.0),
    "kJ/mol": ("energy_molar", 1e3),
    "cal/mol": ("energy_molar", _CAL),
    "kcal/mol": ("energy_molar", 1e3 * _CAL),
    # per-particle energies, expressed per mole by the usual chemistry convention
    "eV": ("energy_molar", _EV_J * N_A),
    "hartree": ("energy_molar", _HARTREE_KJ_MOL * 1e3),
    "cm^-1": ("energy_molar", 11.9626565982),  # hc*N_A in J/mol per cm^-1
    # bulk energy (base: J) - deliberately a different dimension from J/mol
    "J": ("energy", 1.0),
    "kJ": ("energy", 1e3),
    "cal": ("energy", _CAL),
    "kcal": ("energy", 1e3 * _CAL),
    # molar entropy / heat capacity (base: J/(mol K))
    "J/(mol*K)": ("entropy_molar", 1.0),
    "kJ/(mol*K)": ("entropy_molar", 1e3),
    "cal/(mol*K)": ("entropy_molar", _CAL),
    "kcal/(mol*K)": ("entropy_molar", 1e3 * _CAL),
    "eu": ("entropy_molar", _CAL),  # entropy unit = cal/(mol K)
    # temperature (base: K) - offsets handled separately
    "K": ("temperature", 1.0),
    "degC": ("temperature", 1.0),
    "degF": ("temperature", 1.0),
    # amount (base: mol)
    "mol": ("amount", 1.0),
    "mmol": ("amount", 1e-3),
    "umol": ("amount", 1e-6),
    "nmol": ("amount", 1e-9),
    "pmol": ("amount", 1e-12),
    # mass (base: kg)
    "kg": ("mass", 1.0),
    "g": ("mass", 1e-3),
    "mg": ("mass", 1e-6),
    "ug": ("mass", 1e-9),
    "ng": ("mass", 1e-12),
    # molar mass (base: g/mol = Da)
    "g/mol": ("molar_mass", 1.0),
    "Da": ("molar_mass", 1.0),
    "u": ("molar_mass", 1.0),
    "kDa": ("molar_mass", 1e3),
    # volume (base: L)
    "L": ("volume", 1.0),
    "mL": ("volume", 1e-3),
    "uL": ("volume", 1e-6),
    "nL": ("volume", 1e-9),
    "m^3": ("volume", 1e3),
    "cm^3": ("volume", 1e-3),
    # concentration (base: mol/L)
    "M": ("concentration", 1.0),
    "mol/L": ("concentration", 1.0),
    "mM": ("concentration", 1e-3),
    "uM": ("concentration", 1e-6),
    "nM": ("concentration", 1e-9),
    "pM": ("concentration", 1e-12),
    "fM": ("concentration", 1e-15),
    # time (base: s)
    "s": ("time", 1.0),
    "ms": ("time", 1e-3),
    "us": ("time", 1e-6),
    "ns": ("time", 1e-9),
    "ps": ("time", 1e-12),
    "fs": ("time", 1e-15),
    "min": ("time", 60.0),
    "h": ("time", 3600.0),
    "d": ("time", 86400.0),
    # first-order rate (base: 1/s)
    "s^-1": ("rate_first_order", 1.0),
    "min^-1": ("rate_first_order", 1.0 / 60.0),
    "h^-1": ("rate_first_order", 1.0 / 3600.0),
    # second-order rate (base: 1/(M s))
    "M^-1*s^-1": ("rate_second_order", 1.0),
    "mM^-1*s^-1": ("rate_second_order", 1e3),
    "uM^-1*s^-1": ("rate_second_order", 1e6),
    # pressure (base: Pa)
    "Pa": ("pressure", 1.0),
    "kPa": ("pressure", 1e3),
    "bar": ("pressure", 1e5),
    "mbar": ("pressure", 1e2),
    "atm": ("pressure", 101325.0),
    "torr": ("pressure", 101325.0 / 760.0),
    "mmHg": ("pressure", 101325.0 / 760.0),
    # length (base: m)
    "m": ("length", 1.0),
    "cm": ("length", 1e-2),
    "mm": ("length", 1e-3),
    "um": ("length", 1e-6),
    "nm": ("length", 1e-9),
    "A": ("length", 1e-10),
    "pm": ("length", 1e-12),
    # charge-ish helpers
    "C/mol": ("charge_molar", 1.0),
    # molar absorptivity (base: 1/(M cm))
    "M^-1*cm^-1": ("absorptivity", 1.0),
    "mM^-1*cm^-1": ("absorptivity", 1e3),
}

# Spellings people and models actually write -> canonical key above.
_ALIASES: Dict[str, str] = {
    "kjmol": "kJ/mol", "kj/mol": "kJ/mol", "kj*mol^-1": "kJ/mol",
    "kj mol-1": "kJ/mol", "kjpermol": "kJ/mol",
    "kcalmol": "kcal/mol", "kcal*mol^-1": "kcal/mol", "kcal mol-1": "kcal/mol",
    "kcalpermol": "kcal/mol",
    "j/molk": "J/(mol*K)", "j/mol/k": "J/(mol*K)", "j*mol^-1*k^-1": "J/(mol*K)",
    "jmol-1k-1": "J/(mol*K)",
    "cal/mol/k": "cal/(mol*K)", "cal*mol^-1*k^-1": "cal/(mol*K)",
    "kcal/mol/k": "kcal/(mol*K)",
    "kj/mol/k": "kJ/(mol*K)", "kj*mol^-1*k^-1": "kJ/(mol*K)",
    "celsius": "degC", "c": "degC", "degreec": "degC", "oc": "degC",
    "fahrenheit": "degF", "degreef": "degF",
    "kelvin": "K",
    "molar": "M", "mol/l": "M", "moll^-1": "M", "mol*l^-1": "M",
    "micromolar": "uM", "nanomolar": "nM", "millimolar": "mM",
    "mum": "uM", "nm_conc": "nM",
    "dalton": "Da", "amu": "u", "g*mol^-1": "g/mol", "gmol-1": "g/mol",
    "angstrom": "A", "ang": "A",
    "1/s": "s^-1", "sec^-1": "s^-1", "s-1": "s^-1", "persecond": "s^-1",
    "1/min": "min^-1", "min-1": "min^-1",
    "1/h": "h^-1", "h-1": "h^-1",
    "m^-1s^-1": "M^-1*s^-1", "1/(m*s)": "M^-1*s^-1",
    "m-1s-1": "M^-1*s^-1", "m^-1*s^-1": "M^-1*s^-1",
    "liter": "L", "litre": "L", "l": "L", "ml": "mL", "ul": "uL",
    "cm-1": "cm^-1", "wavenumber": "cm^-1",
    "hartrees": "hartree", "ha": "hartree", "au": "hartree",
    "ev": "eV", "electronvolt": "eV",
    "m^-1cm^-1": "M^-1*cm^-1", "m-1cm-1": "M^-1*cm^-1",
    "unitless": "", "none": "", "dimensionless": "", "ratio": "",
    "kcalmol-1": "kcal/mol", "kjmol-1": "kJ/mol", "jmol-1": "J/mol",
    "calmol-1": "cal/mol", "kcalmol-1k-1": "kcal/(mol*K)",
    "kjmol-1k-1": "kJ/(mol*K)", "calmol-1k-1": "cal/(mol*K)",
}

def _fold(key: str) -> str:
    return key.replace(" ", "").replace("_", "").replace("\u00b7", "*").lower()


# Lookup table used at runtime: aliases plus every canonical key that is
# unambiguous when case is dropped.
_LOOKUP: Dict[str, str] = {_fold(k): v for k, v in _ALIASES.items()}

# Units whose alias collides with a case-sensitive canonical unit must never be
# lowercased blindly: M (molar) vs m (metre), K vs k, etc.
_CASE_SENSITIVE = {"M", "m", "K", "k", "C", "c", "A", "a", "u", "U", "T", "t",
                   "N", "n", "L", "l", "s", "S", "h", "H", "d", "D"}


for _canon in _UNITS:
    if _canon and _canon not in _CASE_SENSITIVE:
        _LOOKUP.setdefault(_fold(_canon), _canon)


def _normalise(unit: str) -> str:
    """Fold the common typographic variants onto the registry keys."""
    if unit is None:
        raise UnitError("missing unit: every quantity must carry one")
    u = unit.strip()
    if u in _UNITS:
        return u
    # typographic cleanup
    repl = {
        "·": "*", "⋅": "*", "×": "*", "−": "-", "–": "-",
        "⁻": "^-", "¹": "1", "²": "2", "³": "3",
        "Å": "A", "μ": "u", "µ": "u", "°": "deg",
        " ": "", "_": "",
    }
    for a, b in repl.items():
        u = u.replace(a, b)
    if u in _UNITS:
        return u
    # Case-sensitive single letters (M vs m, K vs k) are never folded.
    if u in _CASE_SENSITIVE:
        if u in _UNITS:
            return u
        if u in _ALIASES:
            return _ALIASES[u]
        raise UnitError(
            f"ambiguous or unknown single-letter unit {unit!r}: spell it out, "
            f"since case alone separates e.g. M (molar) from m (metre)"
        )
    folded = _fold(u)
    if folded in _LOOKUP:
        return _LOOKUP[folded]
    raise UnitError(
        f"unknown unit {unit!r}. Add it to alkyl.units._UNITS rather than "
        f"letting the kernel guess."
    )


@dataclass(frozen=True)
class Quantity:
    """A number that knows what it measures."""

    value: float
    unit: str

    @property
    def canonical_unit(self) -> str:
        return _normalise(self.unit)

    @property
    def dimension(self) -> str:
        return _UNITS[self.canonical_unit][0]

    def to(self, unit: str) -> "Quantity":
        return Quantity(convert(self.value, self.unit, unit), unit)

    @property
    def si(self) -> float:
        """Value in the dimension's base unit (J/mol, K, mol/L, s, ...)."""
        return to_si(self.value, self.unit)

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        return f"{self.value:g} {self.unit}".strip()


def dimension_of(unit: str) -> str:
    return _UNITS[_normalise(unit)][0]


def to_si(value: float, unit: str) -> float:
    canon = _normalise(unit)
    dim, factor = _UNITS[canon]
    if dim == "temperature":
        if canon == "degC":
            return value + 273.15
        if canon == "degF":
            return (value - 32.0) * 5.0 / 9.0 + 273.15
        return value
    return value * factor


def from_si(value: float, unit: str) -> float:
    canon = _normalise(unit)
    dim, factor = _UNITS[canon]
    if dim == "temperature":
        if canon == "degC":
            return value - 273.15
        if canon == "degF":
            return (value - 273.15) * 9.0 / 5.0 + 32.0
        return value
    return value / factor


def convert(value: float, from_unit: str, to_unit: str) -> float:
    d_from, d_to = dimension_of(from_unit), dimension_of(to_unit)
    if d_from != d_to:
        raise UnitError(
            f"cannot convert {from_unit!r} ({d_from}) to {to_unit!r} ({d_to}): "
            f"different physical dimensions"
        )
    return from_si(to_si(value, from_unit), to_unit)


def parse_quantity(spec, default_unit: str | None = None) -> Quantity:
    """Accept 2.5, "2.5 kJ/mol", [2.5, "kJ/mol"], {"value":..,"unit":..}."""
    if isinstance(spec, Quantity):
        return spec
    if isinstance(spec, dict):
        if "value" not in spec:
            raise UnitError(f"quantity object without a 'value' key: {spec!r}")
        unit = spec.get("unit", spec.get("units", default_unit))
        if unit is None:
            raise UnitError(f"quantity {spec!r} has no unit and no default")
        _normalise(unit)
        return Quantity(float(spec["value"]), unit)
    if isinstance(spec, (list, tuple)) and len(spec) == 2:
        _normalise(spec[1])
        return Quantity(float(spec[0]), str(spec[1]))
    if isinstance(spec, (int, float)):
        if default_unit is None:
            raise UnitError(
                f"bare number {spec!r} with no unit: state the unit explicitly"
            )
        return Quantity(float(spec), default_unit)
    if isinstance(spec, str):
        text = spec.strip()
        # split leading number from trailing unit
        i = 0
        seen_digit = False
        while i < len(text):
            ch = text[i]
            if ch.isdigit():
                seen_digit = True
            elif ch in "+-.":
                pass
            elif ch in "eE" and seen_digit and i + 1 < len(text) and (
                text[i + 1].isdigit() or text[i + 1] in "+-"
            ):
                pass
            else:
                break
            i += 1
        if not seen_digit:
            raise UnitError(f"cannot read a number from {spec!r}")
        number = float(text[:i])
        unit = text[i:].strip() or default_unit
        if unit is None:
            raise UnitError(f"quantity {spec!r} has no unit and no default")
        _normalise(unit)
        return Quantity(number, unit)
    raise UnitError(f"unsupported quantity specification: {spec!r}")
