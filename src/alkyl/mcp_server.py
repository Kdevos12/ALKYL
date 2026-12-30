"""MCP server exposing the ALKYL kernel as typed tools.

Clients that speak MCP (Codex and ChatGPT, Claude Code, Cursor, VS Code,
Copilot, Gemini CLI, OpenCode and others) get the kernel as tools with a real
schema, instead of having to remember a command line.

Run it with `alkyl-mcp` or `python -m alkyl.mcp_server`.
Requires the MCP SDK: pip install "alkyl[mcp]".
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import __version__
from .checks import KIND_DOC, available_kinds, check
from .claims import Claim
from .ledger import Ledger
from .relations import RELATIONS, relation_names
from .report import render_markdown, verify_ledger

INSTRUCTIONS = """\
ALKYL is a verification kernel for chemistry, not a source of chemical facts.

Use it to decide what chemistry makes decidable: whether a structure parses,
whether a reaction conserves atoms and charge, whether units are coherent,
whether a relation holds within tolerance, whether an identifier is well
formed, whether a value is physically possible.

A verdict of `verified` means a stated check reproduced the claim from its
inputs. It is not a statement that the claim is true of the world. When you
record a claim, declare where its numbers come from: computed, measured,
literature, estimated, or asserted. The kernel never upgrades `asserted`.
"""


def _build_server():
    """Return an MCP server object, for SDK v2 or v1."""
    try:  # SDK >= 2
        from mcp.server.mcpserver import MCPServer

        return MCPServer(name="alkyl", version=__version__,
                         instructions=INSTRUCTIONS), "v2"
    except ImportError:
        try:  # SDK 1.x
            from mcp.server.fastmcp import FastMCP

            return FastMCP("alkyl", instructions=INSTRUCTIONS), "v1"
        except ImportError as exc:  # pragma: no cover
            raise SystemExit(
                "the MCP SDK is not installed: pip install 'alkyl[mcp]'"
            ) from exc


server, _sdk = _build_server()
TOOLS_DIR = Path(__file__).parent / "tools"


def _run(kind: str, payload: Dict[str, Any], support: Any = None,
         tolerance: Optional[float] = None, statement: str = "",
         ledger: Optional[str] = None) -> Dict[str, Any]:
    claim = Claim(kind=kind, payload={k: v for k, v in payload.items()
                                      if v is not None},
                  statement=statement, support=support or {},
                  tolerance=tolerance)
    verdict = check(claim)
    if ledger:
        Ledger(Path(ledger)).record_claim(claim, verdict)
    return {"claim": claim.to_dict(), "verdict": verdict.to_dict()}


@server.tool()
def alkyl_doctor() -> Dict[str, Any]:
    """Report the kernel version, the checks available, and any degraded check."""
    try:
        import rdkit  # type: ignore
        rdkit_version = rdkit.__version__
    except Exception:
        rdkit_version = None
    return {
        "kernel_version": __version__,
        "claim_kinds": {k: KIND_DOC.get(k, "") for k in available_kinds()},
        "relations": list(relation_names()),
        "rdkit": rdkit_version,
        "degraded": [] if rdkit_version else
        ["SMILES structure and identity checks return 'unchecked' without RDKit"],
    }


@server.tool()
def alkyl_check_structure(species: str, notation: str = "auto",
                          expected_formula: Optional[str] = None,
                          ledger: Optional[str] = None) -> Dict[str, Any]:
    """Check that a SMILES string or molecular formula denotes a real species.

    notation: "auto", "smiles" or "formula". Returns the canonical form, the
    molecular formula, the charge and the masses when RDKit is available.
    """
    key = "smiles" if notation == "smiles" else "species"
    return _run("structure", {key: species, "notation": notation,
                              "expected_formula": expected_formula},
                statement=f"{species} is a well-formed species", ledger=ledger)


@server.tool()
def alkyl_check_identity(a: str, b: str,
                         ledger: Optional[str] = None) -> Dict[str, Any]:
    """Decide whether two representations denote the same species.

    Compares InChIKeys when RDKit is available. With formulas only, it can
    refute (different composition) but reports `unchecked` for a match, since
    isomers share a formula.
    """
    return _run("identity", {"a": a, "b": b},
                statement=f"{a} and {b} are the same species", ledger=ledger)


@server.tool()
def alkyl_balance_reaction(reaction: str, solve: bool = False,
                           ledger: Optional[str] = None) -> Dict[str, Any]:
    """Check that a reaction conserves every element and the net charge.

    reaction: "CH4 + 2 O2 -> CO2 + 2 H2O"; species may be formulas or SMILES.
    With solve=true, derive the smallest positive integer coefficients instead.
    """
    kind = "reaction_balanced_form" if solve else "reaction_balance"
    return _run(kind, {"reaction": reaction},
                statement=f"{reaction} is balanced", ledger=ledger)


@server.tool()
def alkyl_formula_mass(formula: str, mass_type: str = "average",
                       stated_mass: Optional[str] = None,
                       tolerance: Optional[float] = None,
                       ledger: Optional[str] = None) -> Dict[str, Any]:
    """Recompute a molar or monoisotopic mass from a formula, and compare.

    stated_mass carries its unit, e.g. "180.16 g/mol". Omit it to derive the
    mass instead of checking one.
    """
    return _run("formula_mass",
                {"formula": formula, "mass_type": mass_type,
                 "mass": stated_mass},
                tolerance=tolerance,
                statement=f"{mass_type} mass of {formula}", ledger=ledger)


@server.tool()
def alkyl_exact_mass_ion(formula: str, adduct: str = "[M+H]+",
                         mz: Optional[float] = None,
                         tolerance_ppm: float = 10.0,
                         ledger: Optional[str] = None) -> Dict[str, Any]:
    """Match an observed m/z against a neutral formula, adduct and charge."""
    return _run("exact_mass_ion",
                {"formula": formula, "adduct": adduct, "mz": mz,
                 "tolerance_ppm": tolerance_ppm},
                statement=f"m/z of {adduct} of {formula}", ledger=ledger)


@server.tool()
def alkyl_list_relations(name: Optional[str] = None) -> Dict[str, Any]:
    """List the checkable relations, or describe one, with its symbols and units."""
    items = {n: {"equation": r.equation, "symbols": r.symbols,
                 "defaults": {k: f"{v[0]} {v[1]}" for k, v in r.defaults.items()},
                 "note": r.note}
             for n, r in sorted(RELATIONS.items())}
    if name:
        return items.get(name, {"error": f"unknown relation {name!r}",
                                "available": list(relation_names())})
    return items


@server.tool()
def alkyl_check_relation(relation: str, values: Dict[str, Any],
                         tolerance: Optional[float] = None,
                         steps: Optional[List[str]] = None,
                         ledger: Optional[str] = None) -> Dict[str, Any]:
    """Check an algebraic relation, or close it for the one missing quantity.

    values maps each symbol to a quantity with its unit, e.g.
    {"dH": "-45 kJ/mol", "dS": "-41.9 J/(mol*K)", "T": "298.15 K"}.
    Leave exactly one symbol out and the kernel derives it. A quantity whose
    unit has the wrong dimension is refuted, not coerced.
    """
    payload: Dict[str, Any] = {"relation": relation, **values}
    if steps:
        payload["steps"] = steps
    return _run("relation", payload, tolerance=tolerance,
                statement=f"{relation} relation holds", ledger=ledger)


@server.tool()
def alkyl_check_bounds(property: str, value: str,
                       ledger: Optional[str] = None) -> Dict[str, Any]:
    """Check that a value is physically possible (yield <= 100%, KD > 0, ...)."""
    return _run("bounds", {"property": property, "value": value},
                statement=f"{property} = {value} is possible", ledger=ledger)


@server.tool()
def alkyl_stoichiometry_yield(reaction: str, amounts: Dict[str, str],
                              product: str, obtained: Optional[str] = None,
                              ledger: Optional[str] = None) -> Dict[str, Any]:
    """Find the limiting reagent and check a reported yield against theory.

    amounts maps each reactant to a mass or an amount, e.g.
    {"C7H6O3": "5 g", "C4H6O3": "7 mL"}. Omit `obtained` to get the
    theoretical yield.
    """
    return _run("stoichiometry_yield",
                {"reaction": reaction, "amounts": amounts,
                 "product": product, "obtained": obtained},
                statement=f"yield of {product}", ledger=ledger)


@server.tool()
def alkyl_check_citation(identifier: str,
                         identifier_type: str = "auto") -> Dict[str, Any]:
    """Check the format of a DOI, PDB, ChEMBL, CAS, UniProt or arXiv identifier.

    Decides syntax only, the CAS check digit included. It cannot decide that
    the record exists.
    """
    return _run("citation_format",
                {"identifier": identifier, "identifier_type": identifier_type},
                statement=f"{identifier} is well formed")


@server.tool()
def alkyl_record_claim(kind: str, payload: Dict[str, Any], ledger: str,
                       support: str = "asserted", tool: Optional[str] = None,
                       doi: Optional[str] = None, method: Optional[str] = None,
                       statement: str = "",
                       tolerance: Optional[float] = None) -> Dict[str, Any]:
    """Check a claim of any kind and append it, with its verdict, to a ledger.

    support says where the numbers come from: computed, measured, literature,
    estimated or asserted. Name the tool, DOI or method behind them, otherwise
    the claim counts as untraced in the final report.
    """
    return _run(kind, payload,
                support={"tier": support, "tool": tool, "doi": doi,
                         "method": method},
                tolerance=tolerance, statement=statement, ledger=ledger)


@server.tool()
def alkyl_session_start(topic: str, ledger: str = ".alkyl/session.jsonl",
                        agent: str = "") -> Dict[str, Any]:
    """Open a session ledger: an append-only, hash-chained record of the work."""
    path = Path(ledger)
    if path.exists() and path.stat().st_size > 0:
        return {"ledger": str(path), "status": "already open",
                "chain": Ledger(path).check_chain()}
    led = Ledger.start(path, topic=topic, agent=agent)
    return {"ledger": str(path), "topic": topic, "status": "started",
            "head": led.read()[-1]["hash"]}


@server.tool()
def alkyl_verify_ledger(ledger: str, strict: bool = False,
                        markdown: bool = False) -> Dict[str, Any]:
    """Replay every claim in a ledger and report what still holds.

    Reports the hash chain, the counts, anything refuted, anything whose
    verdict changed on replay, and any verified relation that rests on
    untraced numbers.
    """
    cert = verify_ledger(ledger)
    out = cert.to_dict()
    out["passes"] = cert.complete if strict else cert.sound
    if markdown:
        out["report_markdown"] = render_markdown(cert)
    return out


@server.tool()
def alkyl_list_tools() -> Dict[str, Any]:
    """List the bundled RDKit-based cheminformatics tools."""
    return {"tools": sorted(p.stem for p in TOOLS_DIR.glob("*.py")
                            if not p.name.startswith("_"))}


@server.tool()
def alkyl_run_tool(tool: str, args: List[str]) -> Dict[str, Any]:
    """Run one bundled cheminformatics tool and return its JSON output.

    Example: tool="chem_props", args=["--smiles", "CCO", "--lipinski"].
    Results from these tools are `computed` support: name the tool when you
    record a claim built on them.
    """
    script = TOOLS_DIR / f"{tool}.py"
    if not script.exists():
        return {"error": f"no bundled tool named {tool!r}",
                "available": sorted(p.stem for p in TOOLS_DIR.glob("*.py"))}
    proc = subprocess.run([sys.executable, str(script), *args],
                          capture_output=True, text=True, timeout=600)
    out: Dict[str, Any] = {"tool": tool, "exit_code": proc.returncode,
                           "support": {"tier": "computed", "tool": tool}}
    try:
        out["result"] = json.loads(proc.stdout)
    except json.JSONDecodeError:
        out["stdout"] = proc.stdout
    if proc.stderr.strip():
        out["stderr"] = proc.stderr.strip()
    return out


def main() -> None:
    """Entry point for the `alkyl-mcp` console script."""
    server.run()


if __name__ == "__main__":  # pragma: no cover
    main()
