"""Algebraic relations the kernel can check or close.

Each relation declares the symbols it needs and the dimension each symbol must
have. Given every symbol, the kernel checks the equation within tolerance.
Given all but one, it solves for the missing one and labels the result as
derived — a derived number is `computed` support, not a measurement.

Adding a relation means adding one entry here. Nothing else changes.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable, Dict, Optional, Tuple

from .units import F, H_PLANCK, K_B, R

__all__ = ["Relation", "RELATIONS", "relation_names"]

# Friendly output unit per dimension, used when the kernel solves for a symbol.
PREFERRED_UNIT: Dict[str, str] = {
    "energy_molar": "kJ/mol",
    "entropy_molar": "J/(mol*K)",
    "temperature": "K",
    "concentration": "M",
    "amount": "mol",
    "mass": "g",
    "molar_mass": "g/mol",
    "volume": "L",
    "time": "s",
    "rate_first_order": "s^-1",
    "rate_second_order": "M^-1*s^-1",
    "pressure": "bar",
    "length": "cm",
    "absorptivity": "M^-1*cm^-1",
    "dimensionless": "",
    "energy": "kJ",
}


@dataclass
class Relation:
    """One equation, with the dimensions it is valid for."""

    name: str
    equation: str
    symbols: Dict[str, str]                       # symbol -> dimension
    residual: Callable[[Dict[str, float]], float]  # in SI, zero when it holds
    scale: Callable[[Dict[str, float]], float]     # magnitude for rel. tolerance
    solutions: Dict[str, Callable[[Dict[str, float]], float]] = field(default_factory=dict)
    defaults: Dict[str, Tuple[float, str]] = field(default_factory=dict)
    aliases: Dict[str, str] = field(default_factory=dict)
    residual_unit: str = ""
    note: str = ""
    domain: Optional[Callable[[Dict[str, float]], Optional[str]]] = None

    def canonical_symbol(self, key: str) -> Optional[str]:
        k = key.strip()
        if k in self.symbols:
            return k
        low = k.lower().replace(" ", "").replace("_", "").replace("-", "")
        for sym in self.symbols:
            if sym.lower() == low:
                return sym
        for alias, sym in self.aliases.items():
            if alias.lower().replace("_", "").replace("-", "") == low:
                return sym
        return None


RELATIONS: Dict[str, Relation] = {}


def _register(rel: Relation) -> Relation:
    RELATIONS[rel.name] = rel
    return rel


# ── thermodynamics ─────────────────────────────────────────────────────────
_register(Relation(
    name="gibbs",
    equation="dG = dH - T*dS",
    symbols={"dG": "energy_molar", "dH": "energy_molar",
             "T": "temperature", "dS": "entropy_molar"},
    defaults={"T": (298.15, "K")},
    aliases={"deltag": "dG", "deltah": "dH", "deltas": "dS",
             "dgibbs": "dG", "enthalpy": "dH", "entropy": "dS",
             "temperature": "T", "dg": "dG", "dh": "dH", "ds": "dS"},
    residual=lambda v: v["dG"] - (v["dH"] - v["T"] * v["dS"]),
    scale=lambda v: max(abs(v["dH"]), abs(v["T"] * v["dS"]), 1e3),
    residual_unit="J/mol",
    solutions={
        "dG": lambda v: v["dH"] - v["T"] * v["dS"],
        "dH": lambda v: v["dG"] + v["T"] * v["dS"],
        "dS": lambda v: (v["dH"] - v["dG"]) / v["T"],
        "T": lambda v: (v["dH"] - v["dG"]) / v["dS"],
    },
    note="Standard-state Gibbs relation. dS in J/(mol K), dG and dH per mole.",
))

_register(Relation(
    name="equilibrium",
    equation="dG = -R*T*ln(K)",
    symbols={"dG": "energy_molar", "T": "temperature", "K": "dimensionless"},
    defaults={"T": (298.15, "K")},
    aliases={"deltag": "dG", "dg": "dG", "keq": "K", "k_eq": "K",
             "temperature": "T"},
    residual=lambda v: v["dG"] + R * v["T"] * math.log(v["K"]),
    scale=lambda v: max(abs(v["dG"]), abs(R * v["T"] * math.log(v["K"])), 1e3),
    residual_unit="J/mol",
    solutions={
        "dG": lambda v: -R * v["T"] * math.log(v["K"]),
        "K": lambda v: math.exp(-v["dG"] / (R * v["T"])),
        "T": lambda v: -v["dG"] / (R * math.log(v["K"])),
    },
    domain=lambda v: "K must be positive" if v.get("K", 1) <= 0 else None,
    note="K is the dimensionless thermodynamic equilibrium constant.",
))

_register(Relation(
    name="vant_hoff",
    equation="ln(K2/K1) = -(dH/R)*(1/T2 - 1/T1)",
    symbols={"K1": "dimensionless", "K2": "dimensionless",
             "T1": "temperature", "T2": "temperature", "dH": "energy_molar"},
    aliases={"deltah": "dH", "dh": "dH"},
    residual=lambda v: math.log(v["K2"] / v["K1"])
    + (v["dH"] / R) * (1.0 / v["T2"] - 1.0 / v["T1"]),
    scale=lambda v: max(abs(math.log(v["K2"] / v["K1"])), 1e-3),
    residual_unit="(dimensionless)",
    solutions={
        "dH": lambda v: -R * math.log(v["K2"] / v["K1"])
        / (1.0 / v["T2"] - 1.0 / v["T1"]),
        "K2": lambda v: v["K1"] * math.exp(-(v["dH"] / R)
                                          * (1.0 / v["T2"] - 1.0 / v["T1"])),
        "K1": lambda v: v["K2"] / math.exp(-(v["dH"] / R)
                                          * (1.0 / v["T2"] - 1.0 / v["T1"])),
    },
    domain=lambda v: "K1 and K2 must be positive"
    if min(v.get("K1", 1), v.get("K2", 1)) <= 0 else None,
    note="Assumes dH constant over [T1, T2].",
))

_register(Relation(
    name="hess",
    equation="sum(steps) = overall",
    symbols={"overall": "energy_molar"},
    aliases={"total": "overall", "sum": "overall"},
    residual=lambda v: v["overall"] - v["_steps_sum"],
    scale=lambda v: max(abs(v["overall"]), abs(v["_steps_sum"]), 1e3),
    residual_unit="J/mol",
    solutions={"overall": lambda v: v["_steps_sum"]},
    note="Give the step energies in payload['steps'] as a list of quantities.",
))

_register(Relation(
    name="nernst",
    equation="E = E0 - (R*T/(n*F))*ln(Q)",
    symbols={"E": "dimensionless", "E0": "dimensionless",
             "n": "dimensionless", "Q": "dimensionless", "T": "temperature"},
    defaults={"T": (298.15, "K")},
    aliases={"e_cell": "E", "ecell": "E", "estandard": "E0", "e_0": "E0",
             "eo": "E0", "electrons": "n", "reactionquotient": "Q"},
    residual=lambda v: v["E"] - (v["E0"] - (R * v["T"] / (v["n"] * F))
                                 * math.log(v["Q"])),
    scale=lambda v: max(abs(v["E0"]), abs(v["E"]), 0.01),
    residual_unit="V",
    solutions={
        "E": lambda v: v["E0"] - (R * v["T"] / (v["n"] * F)) * math.log(v["Q"]),
        "E0": lambda v: v["E"] + (R * v["T"] / (v["n"] * F)) * math.log(v["Q"]),
        "Q": lambda v: math.exp((v["E0"] - v["E"]) * v["n"] * F / (R * v["T"])),
    },
    domain=lambda v: "Q must be positive" if v.get("Q", 1) <= 0 else
    ("n must be a positive integer number of electrons"
     if v.get("n", 1) <= 0 else None),
    note="Potentials are in volts, entered as dimensionless numbers.",
))

# ── kinetics ───────────────────────────────────────────────────────────────
_register(Relation(
    name="arrhenius",
    equation="k = A*exp(-Ea/(R*T))",
    symbols={"k": "rate_first_order", "A": "rate_first_order",
             "Ea": "energy_molar", "T": "temperature"},
    defaults={"T": (298.15, "K")},
    aliases={"ea": "Ea", "activationenergy": "Ea", "prefactor": "A",
             "rate": "k", "rateconstant": "k"},
    residual=lambda v: v["k"] - v["A"] * math.exp(-v["Ea"] / (R * v["T"])),
    scale=lambda v: max(abs(v["k"]), abs(v["A"]) * math.exp(-v["Ea"]
                                                            / (R * v["T"])), 1e-30),
    residual_unit="s^-1",
    solutions={
        "k": lambda v: v["A"] * math.exp(-v["Ea"] / (R * v["T"])),
        "A": lambda v: v["k"] / math.exp(-v["Ea"] / (R * v["T"])),
        "Ea": lambda v: -R * v["T"] * math.log(v["k"] / v["A"]),
        "T": lambda v: -v["Ea"] / (R * math.log(v["k"] / v["A"])),
    },
    domain=lambda v: "k and A must be positive"
    if min(v.get("k", 1), v.get("A", 1)) <= 0 else None,
    note="k and A must share the same reaction order and units.",
))

_register(Relation(
    name="eyring",
    equation="k = (kB*T/h)*exp(-dG_act/(R*T))",
    symbols={"k": "rate_first_order", "dG_act": "energy_molar",
             "T": "temperature"},
    defaults={"T": (298.15, "K")},
    aliases={"dgact": "dG_act", "dgdagger": "dG_act", "barrier": "dG_act",
             "deltagact": "dG_act", "dg": "dG_act"},
    residual=lambda v: v["k"] - (K_B * v["T"] / H_PLANCK)
    * math.exp(-v["dG_act"] / (R * v["T"])),
    scale=lambda v: max(abs(v["k"]), 1e-30),
    residual_unit="s^-1",
    solutions={
        "k": lambda v: (K_B * v["T"] / H_PLANCK)
        * math.exp(-v["dG_act"] / (R * v["T"])),
        "dG_act": lambda v: -R * v["T"]
        * math.log(v["k"] * H_PLANCK / (K_B * v["T"])),
    },
    domain=lambda v: "k must be positive" if v.get("k", 1) <= 0 else None,
    note="Transmission coefficient taken as 1.",
))

_register(Relation(
    name="half_life_first_order",
    equation="t_half = ln(2)/k",
    symbols={"t_half": "time", "k": "rate_first_order"},
    aliases={"thalf": "t_half", "halflife": "t_half", "t12": "t_half"},
    residual=lambda v: v["t_half"] - math.log(2.0) / v["k"],
    scale=lambda v: max(abs(v["t_half"]), 1e-12),
    residual_unit="s",
    solutions={
        "t_half": lambda v: math.log(2.0) / v["k"],
        "k": lambda v: math.log(2.0) / v["t_half"],
    },
    domain=lambda v: "k must be positive" if v.get("k", 1) <= 0 else None,
))

_register(Relation(
    name="residence_time",
    equation="tau = 1/koff",
    symbols={"tau": "time", "koff": "rate_first_order"},
    aliases={"residencetime": "tau", "rt": "tau", "k_off": "koff"},
    residual=lambda v: v["tau"] - 1.0 / v["koff"],
    scale=lambda v: max(abs(v["tau"]), 1e-12),
    residual_unit="s",
    solutions={"tau": lambda v: 1.0 / v["koff"],
               "koff": lambda v: 1.0 / v["tau"]},
    domain=lambda v: "koff must be positive" if v.get("koff", 1) <= 0 else None,
))

_register(Relation(
    name="kd_from_rates",
    equation="KD = koff/kon",
    symbols={"KD": "concentration", "koff": "rate_first_order",
             "kon": "rate_second_order"},
    aliases={"kd": "KD", "k_off": "koff", "k_on": "kon"},
    residual=lambda v: v["KD"] - v["koff"] / v["kon"],
    scale=lambda v: max(abs(v["KD"]), 1e-15),
    residual_unit="M",
    solutions={
        "KD": lambda v: v["koff"] / v["kon"],
        "koff": lambda v: v["KD"] * v["kon"],
        "kon": lambda v: v["koff"] / v["KD"],
    },
    domain=lambda v: "kon must be positive" if v.get("kon", 1) <= 0 else None,
))

_register(Relation(
    name="cheng_prusoff",
    equation="Ki = IC50/(1 + S/Km)",
    symbols={"Ki": "concentration", "IC50": "concentration",
             "S": "concentration", "Km": "concentration"},
    aliases={"ki": "Ki", "ic50": "IC50", "substrate": "S", "km": "Km"},
    residual=lambda v: v["Ki"] - v["IC50"] / (1.0 + v["S"] / v["Km"]),
    scale=lambda v: max(abs(v["Ki"]), abs(v["IC50"]), 1e-15),
    residual_unit="M",
    solutions={
        "Ki": lambda v: v["IC50"] / (1.0 + v["S"] / v["Km"]),
        "IC50": lambda v: v["Ki"] * (1.0 + v["S"] / v["Km"]),
    },
    domain=lambda v: "Km must be positive" if v.get("Km", 1) <= 0 else None,
    note="Competitive inhibition at a single substrate concentration.",
))

# ── acid-base, spectroscopy, solutions ─────────────────────────────────────
_register(Relation(
    name="henderson_hasselbalch",
    equation="pH = pKa + log10(base/acid)",
    symbols={"pH": "dimensionless", "pKa": "dimensionless",
             "base": "concentration", "acid": "concentration"},
    aliases={"ph": "pH", "pka": "pKa", "a_minus": "base", "conjugatebase": "base",
             "ha": "acid", "conjugateacid": "acid"},
    residual=lambda v: v["pH"] - (v["pKa"] + math.log10(v["base"] / v["acid"])),
    scale=lambda v: max(abs(v["pH"]), 1.0),
    residual_unit="pH units",
    solutions={
        "pH": lambda v: v["pKa"] + math.log10(v["base"] / v["acid"]),
        "pKa": lambda v: v["pH"] - math.log10(v["base"] / v["acid"]),
    },
    domain=lambda v: "concentrations must be positive"
    if min(v.get("base", 1), v.get("acid", 1)) <= 0 else None,
    note="Only the ratio matters, so base and acid may share any unit.",
))

_register(Relation(
    name="pic50",
    equation="pIC50 = -log10(IC50 in mol/L)",
    symbols={"pIC50": "dimensionless", "IC50": "concentration"},
    aliases={"pic50": "pIC50", "ic50": "IC50"},
    residual=lambda v: v["pIC50"] + math.log10(v["IC50"]),
    scale=lambda v: max(abs(v["pIC50"]), 1.0),
    residual_unit="log units",
    solutions={
        "pIC50": lambda v: -math.log10(v["IC50"]),
        "IC50": lambda v: 10 ** (-v["pIC50"]),
    },
    domain=lambda v: "IC50 must be positive" if v.get("IC50", 1) <= 0 else None,
))

_register(Relation(
    name="beer_lambert",
    equation="A = eps*l*c",
    symbols={"A": "dimensionless", "eps": "absorptivity",
             "l": "length", "c": "concentration"},
    defaults={"l": (1.0, "cm")},
    aliases={"absorbance": "A", "epsilon": "eps", "pathlength": "l",
             "path": "l", "concentration": "c"},
    # eps is in M^-1 cm^-1 and l in cm, so convert the SI length back to cm
    residual=lambda v: v["A"] - v["eps"] * (v["l"] * 100.0) * v["c"],
    scale=lambda v: max(abs(v["A"]), 1e-3),
    residual_unit="AU",
    solutions={
        "A": lambda v: v["eps"] * (v["l"] * 100.0) * v["c"],
        "c": lambda v: v["A"] / (v["eps"] * (v["l"] * 100.0)),
        "eps": lambda v: v["A"] / ((v["l"] * 100.0) * v["c"]),
    },
    note="Linear regime only; A above ~1.5 usually needs dilution.",
))

_register(Relation(
    name="dilution",
    equation="c1*V1 = c2*V2",
    symbols={"c1": "concentration", "V1": "volume",
             "c2": "concentration", "V2": "volume"},
    aliases={"cstock": "c1", "vstock": "V1", "cfinal": "c2", "vfinal": "V2"},
    residual=lambda v: v["c1"] * v["V1"] - v["c2"] * v["V2"],
    scale=lambda v: max(abs(v["c1"] * v["V1"]), 1e-15),
    residual_unit="mol",
    solutions={
        "c1": lambda v: v["c2"] * v["V2"] / v["V1"],
        "V1": lambda v: v["c2"] * v["V2"] / v["c1"],
        "c2": lambda v: v["c1"] * v["V1"] / v["V2"],
        "V2": lambda v: v["c1"] * v["V1"] / v["c2"],
    },
))

_register(Relation(
    name="ideal_gas",
    equation="P*V = n*R*T",
    symbols={"P": "pressure", "V": "volume", "n": "amount",
             "T": "temperature"},
    defaults={"T": (298.15, "K")},
    aliases={"pressure": "P", "volume": "V", "moles": "n", "amount": "n"},
    # V is in L, so use m^3 for the SI product
    residual=lambda v: v["P"] * (v["V"] * 1e-3) - v["n"] * R * v["T"],
    scale=lambda v: max(abs(v["n"] * R * v["T"]), 1e-6),
    residual_unit="J",
    solutions={
        "P": lambda v: v["n"] * R * v["T"] / (v["V"] * 1e-3),
        "V": lambda v: v["n"] * R * v["T"] / v["P"] * 1e3,
        "n": lambda v: v["P"] * (v["V"] * 1e-3) / (R * v["T"]),
        "T": lambda v: v["P"] * (v["V"] * 1e-3) / (v["n"] * R),
    },
))

_register(Relation(
    name="molarity",
    equation="c = n/V",
    symbols={"c": "concentration", "n": "amount", "V": "volume"},
    aliases={"concentration": "c", "moles": "n", "volume": "V"},
    residual=lambda v: v["c"] - v["n"] / v["V"],
    scale=lambda v: max(abs(v["c"]), 1e-12),
    residual_unit="M",
    solutions={
        "c": lambda v: v["n"] / v["V"],
        "n": lambda v: v["c"] * v["V"],
        "V": lambda v: v["n"] / v["c"],
    },
))

_register(Relation(
    name="moles_from_mass",
    equation="n = m/M",
    symbols={"n": "amount", "m": "mass", "M": "molar_mass"},
    aliases={"moles": "n", "mass": "m", "molarmass": "M", "mw": "M"},
    # m is SI kg, M is g/mol -> convert kg to g
    residual=lambda v: v["n"] - (v["m"] * 1e3) / v["M"],
    scale=lambda v: max(abs(v["n"]), 1e-12),
    residual_unit="mol",
    solutions={
        "n": lambda v: (v["m"] * 1e3) / v["M"],
        "m": lambda v: v["n"] * v["M"] * 1e-3,
        "M": lambda v: (v["m"] * 1e3) / v["n"],
    },
))

# ── structure-derived identities ───────────────────────────────────────────
_register(Relation(
    name="vibrational_dof",
    equation="modes = 3N - 6 (nonlinear) or 3N - 5 (linear)",
    symbols={"modes": "dimensionless", "N": "dimensionless"},
    aliases={"nmodes": "modes", "frequencies": "modes", "natoms": "N",
             "n_atoms": "N"},
    residual=lambda v: v["modes"] - (3 * v["N"] - (5 if v.get("_linear") else 6)),
    scale=lambda v: 1.0,
    residual_unit="modes",
    solutions={"modes": lambda v: 3 * v["N"] - (5 if v.get("_linear") else 6)},
    note="Set payload['linear'] = true for a linear molecule.",
))

_register(Relation(
    name="ligand_efficiency",
    equation="LE = 1.37*pIC50/HAC",
    symbols={"LE": "dimensionless", "pIC50": "dimensionless",
             "HAC": "dimensionless"},
    aliases={"le": "LE", "heavyatoms": "HAC", "hac": "HAC", "pic50": "pIC50",
             "pkd": "pIC50", "pki": "pIC50"},
    residual=lambda v: v["LE"] - 1.37 * v["pIC50"] / v["HAC"],
    scale=lambda v: max(abs(v["LE"]), 0.01),
    residual_unit="kcal/mol per heavy atom",
    solutions={
        "LE": lambda v: 1.37 * v["pIC50"] / v["HAC"],
        "pIC50": lambda v: v["LE"] * v["HAC"] / 1.37,
        "HAC": lambda v: 1.37 * v["pIC50"] / v["LE"],
    },
    domain=lambda v: "HAC must be positive" if v.get("HAC", 1) <= 0 else None,
    note="1.37 = RT*ln(10) in kcal/mol at 298 K.",
))

_register(Relation(
    name="lipophilic_efficiency",
    equation="LipE = pIC50 - logP",
    symbols={"LipE": "dimensionless", "pIC50": "dimensionless",
             "logP": "dimensionless"},
    aliases={"lipe": "LipE", "lle": "LipE", "pic50": "pIC50", "logp": "logP",
             "clogp": "logP", "pkd": "pIC50"},
    residual=lambda v: v["LipE"] - (v["pIC50"] - v["logP"]),
    scale=lambda v: max(abs(v["LipE"]), 0.1),
    residual_unit="log units",
    solutions={
        "LipE": lambda v: v["pIC50"] - v["logP"],
        "pIC50": lambda v: v["LipE"] + v["logP"],
        "logP": lambda v: v["pIC50"] - v["LipE"],
    },
))


def relation_names() -> Tuple[str, ...]:
    return tuple(sorted(RELATIONS))
