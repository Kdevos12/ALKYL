"""Conservation checks on a reaction: atoms and charge."""

from __future__ import annotations

import re
from fractions import Fraction
from typing import Dict, List, Optional, Tuple

from ..claims import Claim, Verdict
from ..formula import Formula, FormulaError, parse_formula
from . import register
from .structure import mol_from, read_species, rdkit_version

__all__ = ["parse_reaction", "balance_coefficients"]

_ARROWS = ("<=>", "<->", "-->", "->", "=>", ">>", "→", "⇌", "⟶", "=")
_COEFF = re.compile(r"^(\d+)\s*(?=[A-Za-z\(\[])")


def _species_to_formula(text: str) -> Formula:
    """Turn one species into an atom count, via RDKit for SMILES.

    In an equation a string that reads both ways is taken as a formula, since
    "CO + 2 H2 -> CH3OH" means carbon monoxide, not methanol.
    """
    text = text.strip()
    kind, value, _ = read_species(text, prefer="formula")
    if kind == "formula":
        return value
    if kind == "smiles":
        from rdkit.Chem import rdMolDescriptors  # type: ignore
        return parse_formula(rdMolDescriptors.CalcMolFormula(value))
    raise FormulaError(
        f"cannot read species {text!r} as a formula"
        + ("" if rdkit_version() else
           " and RDKit is absent, so it cannot be read as SMILES either")
    )


def _split_side(side: str) -> List[Tuple[int, str]]:
    """Split one side into (coefficient, species) pairs."""
    # ' + ' separates species; a bare '+' is a charge, so require whitespace
    parts = re.split(r"\s+\+\s+|(?<=[\)\]a-zA-Z0-9])\s*\.\s*(?=[A-Za-z\(\[])",
                     side.strip())
    out: List[Tuple[int, str]] = []
    for part in parts:
        part = part.strip()
        if not part:
            continue
        m = _COEFF.match(part)
        coeff = 1
        if m:
            coeff = int(m.group(1))
            part = part[m.end():].strip()
        if part:
            out.append((coeff, part))
    return out


def parse_reaction(text: str) -> Tuple[List[Tuple[int, str]], List[Tuple[int, str]]]:
    """Split 'a A + b B -> c C' into its two sides."""
    raw = str(text).strip()
    for arrow in _ARROWS:
        if arrow in raw:
            left, _, right = raw.partition(arrow)
            if not left.strip() or not right.strip():
                raise FormulaError(f"one side of {text!r} is empty")
            return _split_side(left), _split_side(right)
    raise FormulaError(
        f"no reaction arrow in {text!r}; use '->', '=>', '>>' or '='"
    )


def _tally(side: List[Tuple[int, str]]) -> Tuple[Dict[str, int], int]:
    atoms: Dict[str, int] = {}
    charge = 0
    for coeff, species in side:
        formula = _species_to_formula(species)
        for sym, n in formula.counts.items():
            atoms[sym] = atoms.get(sym, 0) + n * coeff
        charge += formula.charge * coeff
    return atoms, charge


@register("reaction_balance",
          "A reaction conserves every element and the net charge.",
          self_evident=True)
def check_reaction_balance(claim: Claim) -> Verdict:
    """Count atoms on both sides and compare, charge included."""
    p = claim.payload
    text = p.get("reaction") or p.get("equation")
    try:
        if text:
            left, right = parse_reaction(str(text))
        elif p.get("reactants") and p.get("products"):
            left = [(int(s.get("coefficient", 1)), str(s["species"]))
                    if isinstance(s, dict) else (1, str(s))
                    for s in p["reactants"]]
            right = [(int(s.get("coefficient", 1)), str(s["species"]))
                     if isinstance(s, dict) else (1, str(s))
                     for s in p["products"]]
        else:
            return Verdict("unchecked", "reaction_balance",
                           "payload needs 'reaction' or 'reactants'+'products'")
        left_atoms, left_q = _tally(left)
        right_atoms, right_q = _tally(right)
    except FormulaError as exc:
        return Verdict("unchecked", "reaction_balance", str(exc))

    elements = sorted(set(left_atoms) | set(right_atoms))
    diffs = {e: right_atoms.get(e, 0) - left_atoms.get(e, 0) for e in elements}
    atom_errors = {e: d for e, d in diffs.items() if d}
    charge_error = right_q - left_q
    checker = f"reaction_balance.rdkit-{rdkit_version() or 'absent'}"

    if not atom_errors and charge_error == 0:
        return Verdict(
            "verified", checker,
            f"balanced over {len(elements)} element(s), charge {left_q:+d}",
            residual=0.0,
            data={"elements": elements, "charge": left_q,
                  "left": left_atoms, "right": right_atoms},
        )
    detail = []
    for e, d in atom_errors.items():
        detail.append(f"{e}: {left_atoms.get(e, 0)} on the left vs "
                      f"{right_atoms.get(e, 0)} on the right")
    if charge_error:
        detail.append(f"charge: {left_q:+d} vs {right_q:+d}")
    suggestion = None
    try:
        suggestion = balance_coefficients([s for _, s in left],
                                          [s for _, s in right])
    except Exception:
        suggestion = None
    data = {"atom_differences": atom_errors, "charge_difference": charge_error,
            "left": left_atoms, "right": right_atoms}
    if suggestion:
        data["balanced_coefficients"] = suggestion
    return Verdict(
        "refuted", checker, "not balanced - " + "; ".join(detail),
        residual=float(sum(abs(d) for d in atom_errors.values())
                       + abs(charge_error)),
        data=data,
    )


def balance_coefficients(reactants: List[str],
                         products: List[str]) -> Optional[Dict[str, object]]:
    """Smallest positive integer coefficients that balance the skeleton.

    Solves the conservation matrix exactly over the rationals. Returns None
    when the system has no single solution, rather than picking one.
    """
    species = [(_species_to_formula(s), s, +1) for s in reactants] + \
              [(_species_to_formula(s), s, -1) for s in products]
    elements = sorted({e for f, _, _ in species for e in f.counts})
    rows: List[List[Fraction]] = []
    for e in elements:
        rows.append([Fraction(f.counts.get(e, 0) * sign) for f, _, sign in species])
    rows.append([Fraction(f.charge * sign) for f, _, sign in species])

    n = len(species)
    # Gauss-Jordan over the rationals
    pivots: List[int] = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = rows[r][c]
        rows[r] = [x / inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                factor = rows[i][c]
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[r])]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    free = [c for c in range(n) if c not in pivots]
    if len(free) != 1:
        return None  # no solution, or a family of them
    free_col = free[0]
    sol = [Fraction(0)] * n
    sol[free_col] = Fraction(1)
    for row_i, col in enumerate(pivots):
        sol[col] = -rows[row_i][free_col]
    denom = 1
    for value in sol:
        denom = denom * value.denominator // _gcd(denom, value.denominator)
    ints = [int(value * denom) for value in sol]
    g = 0
    for value in ints:
        g = _gcd(g, abs(value))
    if g:
        ints = [value // g for value in ints]
    if any(value <= 0 for value in ints):
        return None  # a negative coefficient is not a chemical equation
    names = [s for _, s, _ in species]
    return {
        "reactants": {names[i]: ints[i] for i in range(len(reactants))},
        "products": {names[len(reactants) + i]: ints[len(reactants) + i]
                     for i in range(len(products))},
    }


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a or 1


@register("reaction_balanced_form",
          "Derive the balanced form of a reaction skeleton.",
          self_evident=True)
def check_balanced_form(claim: Claim) -> Verdict:
    """Return integer coefficients that balance an unbalanced skeleton."""
    p = claim.payload
    text = p.get("reaction") or p.get("equation")
    if not text:
        return Verdict("unchecked", "reaction_balanced_form",
                       "payload needs 'reaction'")
    try:
        left, right = parse_reaction(str(text))
        result = balance_coefficients([s for _, s in left],
                                      [s for _, s in right])
    except FormulaError as exc:
        return Verdict("unchecked", "reaction_balanced_form", str(exc))
    if result is None:
        return Verdict(
            "refuted", "reaction_balanced_form",
            "no single set of positive integer coefficients balances this "
            "skeleton: a species is missing, or the set admits several "
            "independent balances",
        )
    lhs = " + ".join(f"{n if n > 1 else ''}{s}".strip()
                     for s, n in result["reactants"].items())
    rhs = " + ".join(f"{n if n > 1 else ''}{s}".strip()
                     for s, n in result["products"].items())
    return Verdict("verified", "reaction_balanced_form",
                   f"{lhs} -> {rhs}",
                   data={"derived": True, **result,
                         "balanced_equation": f"{lhs} -> {rhs}"})
