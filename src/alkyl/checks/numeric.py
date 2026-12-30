"""Numeric checks: algebraic relations, stoichiometry, hard bounds, citations."""

from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Tuple

from ..claims import Claim, Verdict
from ..formula import FormulaError
from ..relations import PREFERRED_UNIT, RELATIONS, relation_names
from ..units import Quantity, UnitError, dimension_of, from_si, parse_quantity
from . import register

_RESERVED = {"relation", "law", "tolerance", "statement", "steps", "linear",
             "solve_for", "note", "units", "unit"}


def _collect(claim: Claim, rel) -> Tuple[Dict[str, float], Dict[str, str], List[str]]:
    """Map payload entries onto relation symbols, in SI, with dimension checks."""
    values: Dict[str, float] = {}
    given_units: Dict[str, str] = {}
    problems: List[str] = []
    for key, raw in claim.payload.items():
        if key in _RESERVED or raw is None:
            continue
        sym = rel.canonical_symbol(key)
        if sym is None:
            problems.append(
                f"{key!r} is not a symbol of relation {rel.name!r} "
                f"({', '.join(sorted(rel.symbols))})"
            )
            continue
        want_dim = rel.symbols[sym]
        try:
            q = parse_quantity(raw, default_unit=PREFERRED_UNIT.get(want_dim))
        except UnitError as exc:
            problems.append(f"{sym}: {exc}")
            continue
        got_dim = dimension_of(q.unit)
        if got_dim != want_dim:
            problems.append(
                f"{sym} must be a {want_dim} quantity, got {q.unit!r} "
                f"which is a {got_dim}"
            )
            continue
        values[sym] = q.si
        given_units[sym] = q.unit
    return values, given_units, problems


@register("relation",
          "An algebraic relation between quantities holds, or closes for the "
          "one missing quantity.")
def check_relation(claim: Claim) -> Verdict:
    """Check or close one of the registered relations."""
    p = claim.payload
    name = p.get("relation") or p.get("law")
    if not name:
        return Verdict("unchecked", "relation",
                       f"payload needs 'relation'; available: "
                       f"{', '.join(relation_names())}")
    rel = RELATIONS.get(str(name).strip().lower())
    if rel is None:
        return Verdict("unchecked", "relation",
                       f"unknown relation {name!r}; available: "
                       f"{', '.join(relation_names())}")

    values, given_units, problems = _collect(claim, rel)
    if problems:
        return Verdict("refuted", f"relation.{rel.name}",
                       "; ".join(problems),
                       data={"equation": rel.equation})

    # relation-specific extras
    if rel.name == "hess":
        steps = p.get("steps")
        if not steps:
            return Verdict("unchecked", "relation.hess",
                           "payload needs 'steps': a list of step energies")
        try:
            total = sum(parse_quantity(s, default_unit="kJ/mol").si
                        for s in steps)
        except UnitError as exc:
            return Verdict("refuted", "relation.hess", f"unit problem: {exc}")
        values["_steps_sum"] = total
    if rel.name == "vibrational_dof":
        values["_linear"] = 1.0 if p.get("linear") else 0.0

    for sym, (default_value, default_unit) in rel.defaults.items():
        if sym not in values:
            values[sym] = parse_quantity(default_value, default_unit).si
            given_units[sym] = default_unit + " (default)"

    required = set(rel.symbols)
    missing = sorted(required - set(values))

    if len(missing) > 1:
        return Verdict(
            "unchecked", f"relation.{rel.name}",
            f"{rel.equation} needs {', '.join(sorted(required))}; missing "
            f"{', '.join(missing)}",
            data={"equation": rel.equation, "missing": missing},
        )

    if len(missing) == 1:
        sym = missing[0]
        solver = rel.solutions.get(sym)
        if solver is None:
            return Verdict(
                "unchecked", f"relation.{rel.name}",
                f"cannot solve {rel.equation} for {sym}; supply it",
                data={"equation": rel.equation},
            )
        if rel.domain:
            why = rel.domain(values)
            if why:
                return Verdict("refuted", f"relation.{rel.name}", why,
                               data={"equation": rel.equation})
        try:
            si_value = solver(values)
        except (ValueError, ZeroDivisionError, OverflowError) as exc:
            return Verdict("refuted", f"relation.{rel.name}",
                           f"{rel.equation} has no solution for {sym} with "
                           f"these values ({exc})")
        unit = PREFERRED_UNIT.get(rel.symbols[sym], "")
        shown = from_si(si_value, unit) if unit else si_value
        return Verdict(
            "verified", f"relation.{rel.name}",
            f"{rel.equation} closes: {sym} = {shown:.6g} {unit}".strip()
            + " (derived, not measured)",
            data={"derived": True, "symbol": sym, "value": shown,
                  "unit": unit, "equation": rel.equation,
                  "inputs": given_units},
        )

    if rel.domain:
        why = rel.domain(values)
        if why:
            return Verdict("refuted", f"relation.{rel.name}", why,
                           data={"equation": rel.equation})
    try:
        residual = rel.residual(values)
        scale = abs(rel.scale(values))
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        return Verdict("refuted", f"relation.{rel.name}",
                       f"cannot evaluate {rel.equation}: {exc}")
    rel_tol = claim.tolerance if claim.tolerance is not None else 0.01
    limit = max(rel_tol * scale, 1e-12)
    ok = abs(residual) <= limit
    return Verdict(
        "verified" if ok else "refuted", f"relation.{rel.name}",
        f"{rel.equation}: residual {residual:.4g} {rel.residual_unit} "
        f"against a tolerance of {limit:.4g} "
        f"({rel_tol:.3g} of {scale:.4g})".strip(),
        residual=float(residual), tolerance=float(limit),
        data={"equation": rel.equation, "inputs": given_units,
              "relative_tolerance": rel_tol},
    )


# ── hard physical bounds ───────────────────────────────────────────────────
# Only values that are impossible, never values that are merely unusual.
BOUNDS: Dict[str, Tuple[Optional[float], Optional[float], str]] = {
    "yield": (0.0, 100.0, "a chemical yield lies between 0 and 100%"),
    "ee": (0.0, 100.0, "enantiomeric excess lies between 0 and 100%"),
    "de": (0.0, 100.0, "diastereomeric excess lies between 0 and 100%"),
    "purity": (0.0, 100.0, "purity lies between 0 and 100%"),
    "conversion": (0.0, 100.0, "conversion lies between 0 and 100%"),
    "mole_fraction": (0.0, 1.0, "a mole fraction lies between 0 and 1"),
    "probability": (0.0, 1.0, "a probability lies between 0 and 1"),
    "qed": (0.0, 1.0, "QED is defined on [0, 1]"),
    "temperature": (0.0, None, "temperature cannot be below absolute zero"),
    "concentration": (0.0, None, "a concentration cannot be negative"),
    "mass": (0.0, None, "a mass cannot be negative"),
    "molar_mass": (0.0, None, "a molar mass cannot be negative"),
    "volume": (0.0, None, "a volume cannot be negative"),
    "rate_constant": (0.0, None, "a rate constant cannot be negative"),
    "kd": (0.0, None, "a dissociation constant cannot be negative"),
    "ic50": (0.0, None, "an IC50 cannot be negative"),
    "tpsa": (0.0, None, "TPSA cannot be negative"),
    "heavy_atoms": (1.0, None, "a molecule has at least one heavy atom"),
    "sasa": (0.0, None, "a solvent-accessible surface cannot be negative"),
    "half_life": (0.0, None, "a half-life cannot be negative"),
}


@register("bounds",
          "A quantity lies inside its physically possible range.",
          self_evident=True)
def check_bounds(claim: Claim) -> Verdict:
    """Reject values that no measurement could ever take."""
    p = claim.payload
    prop = str(p.get("property", "")).strip().lower().replace(" ", "_")
    if not prop:
        return Verdict("unchecked", "bounds",
                       f"payload needs 'property'; known: "
                       f"{', '.join(sorted(BOUNDS))}")
    if prop not in BOUNDS:
        return Verdict("unchecked", "bounds",
                       f"no hard bound recorded for {prop!r}; known: "
                       f"{', '.join(sorted(BOUNDS))}")
    if "value" not in p:
        return Verdict("unchecked", "bounds", "payload needs 'value'")
    low, high, why = BOUNDS[prop]
    try:
        q = parse_quantity(p["value"], default_unit=p.get("unit", ""))
    except UnitError as exc:
        return Verdict("refuted", "bounds", f"unit problem: {exc}")
    value = q.si if q.canonical_unit not in ("", "%") else q.value
    if q.canonical_unit == "%":
        value = q.value
    outside = (low is not None and value < low) or \
              (high is not None and value > high)
    span = (f"[{low if low is not None else '-inf'}, "
            f"{high if high is not None else '+inf'}]")
    return Verdict(
        "refuted" if outside else "verified", "bounds",
        f"{prop} = {q} is outside {span}: {why}" if outside
        else f"{prop} = {q} is inside {span}",
        data={"property": prop, "value": value, "range": span},
    )


# ── stoichiometry ──────────────────────────────────────────────────────────
@register("stoichiometry_yield",
          "A reported yield is consistent with the limiting reagent.",
          self_evident=True)
def check_stoichiometry_yield(claim: Claim) -> Verdict:
    """Find the limiting reagent and compare the theoretical and actual yield."""
    from .balance import _species_to_formula, parse_reaction

    p = claim.payload
    reaction = p.get("reaction")
    amounts = p.get("amounts")
    product = p.get("product")
    if not reaction or not amounts or not product:
        return Verdict(
            "unchecked", "stoichiometry_yield",
            "payload needs 'reaction', 'amounts' (per reactant) and 'product'",
        )
    try:
        left, right = parse_reaction(str(reaction))
    except FormulaError as exc:
        return Verdict("unchecked", "stoichiometry_yield", str(exc))

    coeffs = {species: coeff for coeff, species in left}
    product_coeff = None
    for coeff, species in right:
        if species == product:
            product_coeff = coeff
    if product_coeff is None:
        return Verdict("unchecked", "stoichiometry_yield",
                       f"{product!r} is not among the products "
                       f"({', '.join(s for _, s in right)})")

    # moles of each reactant
    moles: Dict[str, float] = {}
    for species, spec in amounts.items():
        if species not in coeffs:
            return Verdict("unchecked", "stoichiometry_yield",
                           f"{species!r} is not a reactant of this reaction")
        try:
            q = parse_quantity(spec, default_unit="mol")
        except UnitError as exc:
            return Verdict("refuted", "stoichiometry_yield", str(exc))
        dim = dimension_of(q.unit)
        if dim == "amount":
            moles[species] = q.si
        elif dim == "mass":
            formula = _species_to_formula(species)
            mw = formula.mass()
            if mw is None:
                return Verdict("unchecked", "stoichiometry_yield",
                               f"no molar mass for {species!r}")
            moles[species] = (q.si * 1e3) / mw
        else:
            return Verdict(
                "refuted", "stoichiometry_yield",
                f"amount of {species!r} must be a mass or an amount, "
                f"got a {dim}",
            )
    if not moles:
        return Verdict("unchecked", "stoichiometry_yield", "no amounts given")

    equivalents = {s: moles[s] / coeffs[s] for s in moles}
    limiting = min(equivalents, key=equivalents.get)
    theoretical_mol = equivalents[limiting] * product_coeff

    data: Dict[str, Any] = {
        "limiting_reagent": limiting,
        "equivalents": {k: round(v, 9) for k, v in equivalents.items()},
        "theoretical_mol": theoretical_mol,
    }
    try:
        prod_formula = _species_to_formula(product)
        mw = prod_formula.mass()
        if mw:
            data["theoretical_mass_g"] = round(theoretical_mol * mw, 6)
    except FormulaError:
        mw = None

    obtained = p.get("obtained")
    if obtained is None:
        return Verdict(
            "verified", "stoichiometry_yield",
            f"limiting reagent is {limiting}; theoretical yield "
            f"{theoretical_mol:.6g} mol (derived)",
            data={"derived": True, **data},
        )
    try:
        q = parse_quantity(obtained, default_unit="mol")
    except UnitError as exc:
        return Verdict("refuted", "stoichiometry_yield", str(exc))
    dim = dimension_of(q.unit)
    if dim == "amount":
        obtained_mol = q.si
    elif dim == "mass":
        if not mw:
            return Verdict("unchecked", "stoichiometry_yield",
                           f"no molar mass for product {product!r}")
        obtained_mol = (q.si * 1e3) / mw
    else:
        return Verdict("refuted", "stoichiometry_yield",
                       f"obtained amount must be a mass or an amount, got a {dim}")
    percent = 100.0 * obtained_mol / theoretical_mol if theoretical_mol else math.inf
    data.update({"obtained_mol": obtained_mol, "yield_percent": round(percent, 3)})
    if percent > 100.0 + 1e-6:
        return Verdict(
            "refuted", "stoichiometry_yield",
            f"yield of {percent:.1f}% exceeds the theoretical maximum: "
            f"{obtained_mol:.6g} mol of {product} from {theoretical_mol:.6g} mol "
            f"available via {limiting}",
            residual=round(percent - 100.0, 6), tolerance=0.0, data=data,
        )
    stated = p.get("yield_percent")
    if stated is not None:
        tol = claim.tolerance if claim.tolerance is not None else 0.02
        residual = abs(float(stated) - percent)
        limit = max(tol * max(percent, 1.0), 0.1)
        ok = residual <= limit
        return Verdict(
            "verified" if ok else "refuted", "stoichiometry_yield",
            f"computed yield {percent:.1f}%, stated {float(stated):.1f}%",
            residual=round(residual, 4), tolerance=round(limit, 4), data=data,
        )
    return Verdict(
        "verified", "stoichiometry_yield",
        f"yield {percent:.1f}% of theory, limiting reagent {limiting}",
        data=data,
    )


# ── citation identifiers ───────────────────────────────────────────────────
_DOI = re.compile(r"^10\.\d{4,9}/\S+$")
_PDB = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
_PDB_EXT = re.compile(r"^pdb_[0-9]{4}[A-Za-z0-9]{4}$")
_CHEMBL = re.compile(r"^CHEMBL\d+$", re.I)
_PUBCHEM = re.compile(r"^(CID)?\d+$", re.I)
_CAS = re.compile(r"^\d{2,7}-\d{2}-\d$")
_UNIPROT = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
_ARXIV = re.compile(r"^\d{4}\.\d{4,5}(v\d+)?$")


def _cas_checksum(value: str) -> bool:
    digits = value.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    total = sum(int(d) * i for i, d in enumerate(reversed(body), start=1))
    return total % 10 == check


@register("citation_format",
          "An identifier is well formed (format only, not existence).",
          self_evident=True)
def check_citation_format(claim: Claim) -> Verdict:
    """Validate the shape of a DOI, PDB, ChEMBL, CAS, UniProt or arXiv id.

    This decides syntax, including the CAS check digit. It cannot decide that
    the record exists: resolve the identifier over the network for that, and
    record the result as a separate claim.
    """
    p = claim.payload
    value = str(p.get("identifier") or p.get("doi") or
                p.get("accession") or "").strip()
    if not value:
        return Verdict("unchecked", "citation_format",
                       "payload needs 'identifier'")
    kind = str(p.get("identifier_type", "auto")).strip().lower()
    value_clean = re.sub(r"^https?://(dx\.)?doi\.org/", "", value, flags=re.I)

    tests = {
        "doi": (_DOI, "a DOI looks like 10.1021/jacs.1c00001"),
        "pdb": (_PDB, "a PDB id is four characters starting with a digit"),
        "chembl": (_CHEMBL, "a ChEMBL id looks like CHEMBL25"),
        "pubchem": (_PUBCHEM, "a PubChem CID is numeric"),
        "cas": (_CAS, "a CAS number looks like 50-78-2"),
        "uniprot": (_UNIPROT, "a UniProt accession looks like P00533"),
        "arxiv": (_ARXIV, "an arXiv id looks like 2403.01234"),
    }
    if kind != "auto":
        if kind not in tests:
            return Verdict("unchecked", "citation_format",
                           f"unknown identifier type {kind!r}")
        candidates = [kind]
    else:
        candidates = list(tests)

    for name in candidates:
        pattern, _ = tests[name]
        if pattern.match(value_clean):
            if name == "cas" and not _cas_checksum(value_clean):
                return Verdict(
                    "refuted", "citation_format",
                    f"{value} has the shape of a CAS number but its check "
                    f"digit is wrong",
                    data={"identifier_type": "cas"},
                )
            return Verdict(
                "verified", "citation_format",
                f"{value_clean} is a well-formed {name} identifier; existence "
                f"was not checked",
                data={"identifier_type": name, "identifier": value_clean,
                      "existence_checked": False},
            )
    if kind != "auto":
        return Verdict("refuted", "citation_format",
                       f"{value!r} is not a valid {kind}: {tests[kind][1]}",
                       data={"identifier_type": kind})
    return Verdict("refuted", "citation_format",
                   f"{value!r} matches no known identifier format "
                   f"({', '.join(tests)})")
