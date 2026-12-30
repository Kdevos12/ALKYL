"""Structural checks: is this a molecule, and is it that molecule."""

from __future__ import annotations

from typing import Any, Dict, Optional, Tuple

from ..claims import Claim, Verdict
from ..formula import FormulaError, parse_formula
from ..units import UnitError, parse_quantity
from . import register

_SMILES_ONLY = set("=#@/\\%")
_AROMATIC = set("cnops")


def rdkit_version() -> Optional[str]:
    try:
        import rdkit  # type: ignore
        return rdkit.__version__
    except Exception:
        return None


def looks_like_smiles(text: str) -> bool:
    """True when a string can only be read as SMILES.

    Some strings are both: CCO is ethanol as SMILES and C2O as a formula, CO is
    methanol or carbon monoxide. `read_species` resolves those by stated
    preference and reports the ambiguity rather than hiding it.
    """
    if any(ch in _SMILES_ONLY for ch in text):
        return True
    for i, ch in enumerate(text):
        if ch in _AROMATIC and (i == 0 or not text[i - 1].isupper()):
            return True
    try:
        parse_formula(text)
        return False
    except FormulaError:
        return True


def has_smiles_syntax(text: str) -> bool:
    """True when the string uses notation only SMILES has.

    A formula's parentheses always carry a multiplier - Ca3(PO4)2 - while a
    SMILES branch does not: C(C)(C)C. Without this distinction an invalid
    SMILES string would quietly fall back to being read as a formula, turning
    a refutation into a pass.
    """
    if any(ch in _SMILES_ONLY for ch in text):
        return True
    for i, ch in enumerate(text):
        if ch in _AROMATIC and (i == 0 or not text[i - 1].isupper()):
            return True
    for i, ch in enumerate(text):
        if ch in ")]}":
            nxt = text[i + 1] if i + 1 < len(text) else ""
            if not nxt.isdigit():
                return True
    return False


def read_species(text: str, prefer: str = "smiles"):
    """Read a species, reporting how it was read and whether it was ambiguous.

    Returns (kind, value, ambiguity) where kind is "smiles" or "formula",
    value is an RDKit mol or a Formula, and ambiguity is a note or None.

    `prefer` decides the reading when a string is valid both ways. Standalone
    structures default to SMILES, which is how they are normally written;
    reaction equations ask for "formula", because CO in an equation is carbon
    monoxide, not methanol.
    """
    text = text.strip()
    as_formula = None
    try:
        as_formula = parse_formula(text)
        if as_formula.unknown_elements:
            as_formula = None
    except FormulaError:
        as_formula = None
    as_mol, _ = mol_from(text)

    if as_mol is not None and as_formula is not None:
        from rdkit.Chem import rdMolDescriptors  # type: ignore
        smiles_formula = parse_formula(rdMolDescriptors.CalcMolFormula(as_mol))
        if smiles_formula == as_formula:
            ambiguity = None
        else:
            other = ("the formula " + as_formula.hill if prefer == "smiles"
                     else "the SMILES string for " + smiles_formula.hill)
            ambiguity = (f"{text!r} reads both ways; taken as a "
                         f"{'SMILES string' if prefer == 'smiles' else 'formula'}, "
                         f"and it would be {other} the other way. Set "
                         f"'notation' to be explicit.")
        if prefer == "smiles":
            return "smiles", as_mol, ambiguity
        return "formula", as_formula, ambiguity
    if as_mol is not None:
        return "smiles", as_mol, None
    if has_smiles_syntax(text) and rdkit_version() is not None:
        # RDKit rejected it and no formula uses this notation: it is a broken
        # SMILES string, and saying so is the point.
        return "smiles", None, None
    if as_formula is not None:
        return "formula", as_formula, None
    return "none", None, None


def mol_from(text: str):
    """Parse a SMILES string with RDKit, or return (None, reason)."""
    try:
        from rdkit import Chem  # type: ignore
        from rdkit import RDLogger  # type: ignore
        RDLogger.DisableLog("rdApp.*")
    except Exception:
        return None, "rdkit not installed"
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return None, "RDKit rejected the SMILES (valence or syntax)"
    return mol, ""


def describe(mol) -> Dict[str, Any]:
    from rdkit import Chem  # type: ignore
    from rdkit.Chem import Descriptors, rdMolDescriptors  # type: ignore
    out = {
        "canonical_smiles": Chem.MolToSmiles(mol),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "formal_charge": Chem.GetFormalCharge(mol),
        "exact_mass": round(Descriptors.ExactMolWt(mol), 6),
        "average_mass": round(Descriptors.MolWt(mol), 4),
    }
    try:
        out["inchikey"] = Chem.MolToInchiKey(mol)
    except Exception:
        pass
    return out


@register("structure",
          "A SMILES or formula denotes a well-formed species.",
          self_evident=True)
def check_structure(claim: Claim) -> Verdict:
    """Parse a species and report what it actually is."""
    p = claim.payload
    text = p.get("smiles") or p.get("species") or p.get("formula")
    if not text:
        return Verdict("unchecked", "structure",
                       "payload needs 'smiles' or 'formula'")
    text = str(text).strip()
    notation = p.get("notation", "auto")
    ambiguity = None
    if notation == "auto":
        kind, _value, ambiguity = read_species(text, prefer="smiles")
        if kind == "none" and rdkit_version() is None:
            kind = "formula" if not looks_like_smiles(text) else "smiles"
        as_smiles = kind == "smiles" or (kind == "none" and looks_like_smiles(text))
    else:
        as_smiles = notation == "smiles"

    if as_smiles:
        mol, reason = mol_from(text)
        if mol is None and reason == "rdkit not installed":
            return Verdict(
                "unchecked", "structure.rdkit",
                "RDKit is not installed, so a SMILES string cannot be "
                "validated here. Install it (pip install rdkit) or state the "
                "molecular formula instead.",
                data={"input": text},
            )
        if mol is None:
            return Verdict("refuted", f"structure.rdkit-{rdkit_version()}",
                           reason, data={"input": text})
        data = describe(mol)
        expected = p.get("expected_formula")
        if expected:
            got = parse_formula(data["formula"])
            want = parse_formula(str(expected))
            if got != want:
                return Verdict(
                    "refuted", f"structure.rdkit-{rdkit_version()}",
                    f"SMILES gives {got.hill}, not the stated {want.hill}",
                    data=data,
                )
        detail = f"valid structure, {data['formula']}"
        if ambiguity:
            detail += f". Note: {ambiguity}"
            data["ambiguous_notation"] = ambiguity
        return Verdict("verified", f"structure.rdkit-{rdkit_version()}",
                       detail, data=data)

    try:
        formula = parse_formula(text)
    except FormulaError as exc:
        return Verdict("refuted", "structure.formula", str(exc),
                       data={"input": text})
    unknown = formula.unknown_elements
    if unknown:
        return Verdict(
            "unchecked", "structure.formula",
            f"unknown element symbol(s): {', '.join(unknown)}",
            data={"hill": formula.hill},
        )
    return Verdict(
        "verified", "structure.formula",
        f"well-formed formula {formula.hill}",
        data={"hill": formula.hill, "charge": formula.charge,
              "n_atoms": formula.n_atoms,
              "average_mass": formula.mass(),
              "exact_mass": formula.exact_mass(),
              "note": "composition only; connectivity is not described by a formula"},
    )


@register("identity",
          "Two representations denote the same species.",
          self_evident=True)
def check_identity(claim: Claim) -> Verdict:
    """Compare two species, by InChIKey when RDKit is available."""
    p = claim.payload
    a, b = p.get("a"), p.get("b")
    if not a or not b:
        return Verdict("unchecked", "identity",
                       "payload needs 'a' and 'b'")
    a, b = str(a).strip(), str(b).strip()
    kind_a, value_a, _ = read_species(a, prefer="smiles")
    kind_b, value_b, _ = read_species(b, prefer="smiles")
    mol_a = value_a if kind_a == "smiles" else None
    mol_b = value_b if kind_b == "smiles" else None

    if mol_a is not None and mol_b is not None:
        from rdkit import Chem  # type: ignore
        try:
            ka, kb = Chem.MolToInchiKey(mol_a), Chem.MolToInchiKey(mol_b)
            same = ka == kb
            return Verdict(
                "verified" if same else "refuted",
                f"identity.inchikey-{rdkit_version()}",
                "same InChIKey" if same else f"different species: {ka} vs {kb}",
                data={"inchikey_a": ka, "inchikey_b": kb},
            )
        except Exception:
            ca, cb = Chem.MolToSmiles(mol_a), Chem.MolToSmiles(mol_b)
            same = ca == cb
            return Verdict(
                "verified" if same else "refuted",
                f"identity.canonical-smiles-{rdkit_version()}",
                "same canonical SMILES" if same
                else f"different canonical SMILES: {ca} vs {cb}",
                data={"canonical_a": ca, "canonical_b": cb},
            )

    # Formula comparison can refute, but never confirm: isomers share a formula.
    try:
        fa, fb = parse_formula(a), parse_formula(b)
    except FormulaError as exc:
        return Verdict("unchecked", "identity.formula",
                       f"cannot compare these two representations: {exc}")
    if fa != fb:
        return Verdict(
            "refuted", "identity.formula",
            f"different composition: {fa.hill} vs {fb.hill}",
            data={"hill_a": fa.hill, "hill_b": fb.hill},
        )
    return Verdict(
        "unchecked", "identity.formula",
        f"both are {fa.hill}, but a formula cannot distinguish isomers. "
        f"Install RDKit or give SMILES to compare constitution.",
        data={"hill": fa.hill},
    )


@register("formula_mass",
          "A stated molar or monoisotopic mass matches the formula.",
          self_evident=True)
def check_formula_mass(claim: Claim) -> Verdict:
    """Recompute a mass from the formula and compare."""
    p = claim.payload
    text = p.get("formula") or p.get("species")
    if not text:
        return Verdict("unchecked", "formula_mass", "payload needs 'formula'")
    which = str(p.get("mass_type", "average")).lower()
    if which not in ("average", "monoisotopic", "exact"):
        return Verdict("unchecked", "formula_mass",
                       "'mass_type' must be 'average' or 'monoisotopic'")
    try:
        formula = parse_formula(str(text))
    except FormulaError as exc:
        return Verdict("refuted", "formula_mass", str(exc))
    computed = (formula.mass() if which == "average" else formula.exact_mass())
    if computed is None:
        return Verdict(
            "unchecked", "formula_mass",
            f"no mass data for element(s) {', '.join(formula.unknown_elements) or '?'}",
        )
    if "mass" not in p:
        return Verdict(
            "verified", "formula_mass",
            f"{which} mass of {formula.hill} is {computed:.4f} g/mol (derived)",
            data={"derived": True, "mass": round(computed, 6),
                  "unit": "g/mol", "hill": formula.hill},
        )
    try:
        stated = parse_quantity(p["mass"], default_unit="g/mol")
        stated_v = stated.to("g/mol").value
    except UnitError as exc:
        return Verdict("refuted", "formula_mass", f"unit problem: {exc}")
    tol = claim.tolerance if claim.tolerance is not None else 1e-3
    residual = abs(stated_v - computed)
    limit = max(tol * abs(computed), 1e-6)
    ok = residual <= limit
    return Verdict(
        "verified" if ok else "refuted", "formula_mass",
        f"{which} mass of {formula.hill}: computed {computed:.4f}, "
        f"stated {stated_v:.4f} g/mol",
        residual=round(residual, 8), tolerance=round(limit, 8),
        data={"computed": round(computed, 6), "stated": stated_v,
              "hill": formula.hill},
    )


@register("exact_mass_ion",
          "An observed m/z matches a formula, charge and adduct.",
          self_evident=True)
def check_exact_mass_ion(claim: Claim) -> Verdict:
    """Mass-spectrometry check: m/z of an ion from a neutral formula."""
    from ..elements import monoisotopic_mass
    p = claim.payload
    text = p.get("formula")
    if not text:
        return Verdict("unchecked", "exact_mass_ion", "payload needs 'formula'")
    try:
        neutral = parse_formula(str(text))
    except FormulaError as exc:
        return Verdict("refuted", "exact_mass_ion", str(exc))
    base = neutral.exact_mass()
    if base is None:
        return Verdict("unchecked", "exact_mass_ion",
                       "no isotope mass for one of the elements")
    adducts: Dict[str, Tuple[str, int]] = {
        "[M+H]+": ("H", 1), "[M+Na]+": ("Na", 1), "[M+K]+": ("K", 1),
        "[M+NH4]+": ("NH4", 1), "[M-H]-": ("-H", -1), "[M]+": ("", 1),
        "[M]-": ("", -1), "[M+2H]2+": ("H2", 2), "[M-2H]2-": ("-H2", -2),
    }
    adduct = str(p.get("adduct", "[M+H]+"))
    if adduct not in adducts:
        return Verdict("unchecked", "exact_mass_ion",
                       f"unknown adduct {adduct!r}; known: "
                       f"{', '.join(adducts)}")
    add_text, charge = adducts[adduct]
    mass = base
    if add_text.startswith("-"):
        mass -= parse_formula(add_text[1:]).exact_mass()
    elif add_text:
        mass += parse_formula(add_text).exact_mass()
    # electron mass matters at high resolution
    m_e = 0.00054857990907
    mass -= charge * m_e
    mz = mass / abs(charge)
    if "mz" not in p and "m_z" not in p:
        return Verdict("verified", "exact_mass_ion",
                       f"{adduct} of {neutral.hill} is m/z {mz:.4f} (derived)",
                       data={"derived": True, "mz": round(mz, 6),
                             "charge": charge, "hill": neutral.hill})
    observed = float(p.get("mz", p.get("m_z")))
    tol_ppm = float(p.get("tolerance_ppm", 10.0))
    residual_ppm = abs(observed - mz) / mz * 1e6
    ok = residual_ppm <= tol_ppm
    return Verdict(
        "verified" if ok else "refuted", "exact_mass_ion",
        f"{adduct} of {neutral.hill}: theoretical m/z {mz:.4f}, observed "
        f"{observed:.4f} ({residual_ppm:.1f} ppm)",
        residual=round(residual_ppm, 3), tolerance=tol_ppm,
        data={"theoretical_mz": round(mz, 6), "observed_mz": observed,
              "ppm": round(residual_ppm, 3), "hill": neutral.hill},
    )
