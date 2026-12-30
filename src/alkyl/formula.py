"""Molecular formula parsing and arithmetic.

Supports the notation chemists write: nested groups Ca3(PO4)2, hydrates
CuSO4.5H2O, charges [NH4]+ / SO4 2- / Fe3+, and coefficients 2 H2O.
"""

from __future__ import annotations

import re
from collections import Counter
from typing import Dict, Optional, Tuple

from .elements import atomic_weight, is_element, monoisotopic_mass

__all__ = ["Formula", "FormulaError", "parse_formula"]

_TOKEN = re.compile(
    r"(?P<open>[\(\[\{])"
    r"|(?P<close>[\)\]\}])(?P<after>\d*)"
    r"|(?P<elem>[A-Z][a-z]?)(?P<count>\d*)"
    r"|(?P<dot>[.\u00b7*])"
    r"|(?P<charge>[+-]\d*|\d+[+-])$"
)


class FormulaError(ValueError):
    """Raised when a formula cannot be read as written."""


class Formula:
    """An atom count plus a net charge."""

    __slots__ = ("counts", "charge", "text")

    def __init__(self, counts: Dict[str, int], charge: int = 0, text: str = ""):
        self.counts = {k: v for k, v in counts.items() if v}
        self.charge = charge
        self.text = text

    # ── arithmetic ────────────────────────────────────────────────────────
    def __add__(self, other: "Formula") -> "Formula":
        c = Counter(self.counts)
        c.update(other.counts)
        return Formula(dict(c), self.charge + other.charge)

    def __mul__(self, k: int) -> "Formula":
        return Formula({e: n * k for e, n in self.counts.items()},
                       self.charge * k)

    __rmul__ = __mul__

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Formula):
            return NotImplemented
        return self.counts == other.counts and self.charge == other.charge

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return f"Formula({self.hill!r}, charge={self.charge})"

    # ── views ─────────────────────────────────────────────────────────────
    @property
    def hill(self) -> str:
        """Hill notation: C first, then H, then the rest alphabetically."""
        items = dict(self.counts)
        parts = []
        if "C" in items:
            parts.append(("C", items.pop("C")))
            if "H" in items:
                parts.append(("H", items.pop("H")))
        for sym in sorted(items):
            parts.append((sym, items[sym]))
        out = "".join(s if n == 1 else f"{s}{n}" for s, n in parts)
        if self.charge:
            sign = "+" if self.charge > 0 else "-"
            mag = abs(self.charge)
            out += sign if mag == 1 else f"{mag}{sign}"
        return out

    @property
    def n_atoms(self) -> int:
        return sum(self.counts.values())

    @property
    def unknown_elements(self) -> Tuple[str, ...]:
        return tuple(sorted(e for e in self.counts if not is_element(e)))

    def mass(self) -> Optional[float]:
        """Average molar mass in g/mol, or None if any element is unknown."""
        total = 0.0
        for sym, n in self.counts.items():
            w = atomic_weight(sym)
            if w is None:
                return None
            total += w * n
        return total

    def exact_mass(self) -> Optional[float]:
        """Monoisotopic mass in u, or None if any element is unknown."""
        total = 0.0
        for sym, n in self.counts.items():
            m = monoisotopic_mass(sym)
            if m is None:
                return None
            total += m * n
        return total


_CHARGE_PATTERNS = (
    # " 2-"  separated by whitespace            -> SO4 2-
    re.compile(r"\s+(?P<mag>\d*)(?P<sign>[+-])\s*$"),
    # "^2-"  explicit caret                     -> SO4^2-
    re.compile(r"\^(?P<mag>\d*)(?P<sign>[+-])\s*$"),
    # "]3-"  right after a closing bracket      -> [Fe(CN)6]3-
    re.compile(r"(?<=[\]\)\}])\s*(?P<mag>\d*)(?P<sign>[+-])\s*$"),
    # whole body is one element symbol + digits -> Fe3+, Ca2+, S2-
    re.compile(r"^[A-Z][a-z]?(?P<mag>\d+)(?P<sign>[+-])\s*$"),
    # bare trailing signs, digits belong to the formula -> MnO4-, NH4+, Ca++
    re.compile(r"(?P<signs>[+-]+)\s*$"),
)


def _split_charge(text: str) -> tuple:
    """Separate a trailing charge from the atom part.

    Digits glued to a sign are read as the charge only where the notation is
    unambiguous: after whitespace (SO4 2-), after a caret (SO4^2-), after a
    closing bracket ([Fe(CN)6]3-), or on a lone element symbol (Fe3+). In
    MnO4- or NH4+ the digits are atom counts and the sign alone gives the
    charge. Write SO4 2- or [SO4]2- rather than SO42-, which no convention
    resolves.
    """
    stripped = text.rstrip()
    for pattern in _CHARGE_PATTERNS:
        m = pattern.search(stripped)
        if not m:
            continue
        groups = m.groupdict()
        if groups.get("signs"):
            signs = groups["signs"]
            charge = signs.count("+") - signs.count("-")
            start = m.start("signs")
        else:
            mag = int(groups["mag"]) if groups.get("mag") else 1
            charge = mag if groups["sign"] == "+" else -mag
            start = m.start("mag") if groups.get("mag") else m.start("sign")
            # for the lone-symbol pattern the match starts at 0; keep the symbol
            if pattern.pattern.startswith("^[A-Z]"):
                start = m.start("mag")
        body = stripped[:start].rstrip().rstrip("^")
        if not body:
            raise FormulaError(f"charge with no atoms: {text!r}")
        return body, charge
    return stripped, 0


def _parse_segment(text: str) -> Formula:
    """Parse one dot-free segment, honouring nested groups."""
    text, charge = _split_charge(text)
    text = text.replace(" ", "").replace("\t", "")
    stack = [Counter()]
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch in "([{":
            stack.append(Counter())
            i += 1
            continue
        if ch in ")]}":
            if len(stack) == 1:
                raise FormulaError(f"unbalanced bracket in {text!r}")
            group = stack.pop()
            i += 1
            m = re.match(r"\d+", text[i:])
            mult = int(m.group()) if m else 1
            if m:
                i += m.end()
            for sym, cnt in group.items():
                stack[-1][sym] += cnt * mult
            continue
        m = re.match(r"([A-Z][a-z]?)(\d*)", text[i:])
        if m and m.group(1):
            sym, cnt = m.group(1), m.group(2)
            if not is_element(sym) and sym not in ("R", "X", "M"):
                # keep it, but it will surface via unknown_elements
                pass
            stack[-1][sym] += int(cnt) if cnt else 1
            i += m.end()
            continue
        m = re.match(r"(\d+)?([+-])", text[i:])
        if m:
            mag = int(m.group(1)) if m.group(1) else 1
            charge += mag if m.group(2) == "+" else -mag
            i += m.end()
            continue
        m = re.match(r"([+-])(\d+)", text[i:])
        if m:
            mag = int(m.group(2))
            charge += mag if m.group(1) == "+" else -mag
            i += m.end()
            continue
        if ch in " \t":
            i += 1
            continue
        raise FormulaError(f"cannot read {text[i:]!r} in formula {text!r}")
    if len(stack) != 1:
        raise FormulaError(f"unbalanced bracket in {text!r}")
    return Formula(dict(stack[0]), charge, text)


def parse_formula(text: str) -> Formula:
    """Parse a formula, with optional leading coefficient and hydrate dots."""
    if text is None or not str(text).strip():
        raise FormulaError("empty formula")
    raw = str(text).strip().replace("\u00b7", ".").replace(" . ", ".")
    # leading stoichiometric coefficient: "2 H2O", "3H2O"
    m = re.match(r"^(\d+)\s*(?=[A-Z\(\[])", raw)
    coeff = 1
    if m:
        coeff = int(m.group(1))
        raw = raw[m.end():]
    total = Formula({}, 0)
    for part in re.split(r"[.*]", raw):
        part = part.strip()
        if not part:
            continue
        m = re.match(r"^(\d+)\s*(?=[A-Z\(\[])", part)
        k = 1
        if m:
            k = int(m.group(1))
            part = part[m.end():]
        total = total + _parse_segment(part) * k
    result = total * coeff
    result.text = str(text).strip()
    if not result.counts:
        raise FormulaError(f"no atoms found in {text!r}")
    return result
