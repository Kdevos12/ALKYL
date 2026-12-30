"""Command line interface for the ALKYL kernel.

Every command prints JSON on stdout by default, because its first caller is an
agent. `--text` prints the human form. Exit status 0 means the kernel agreed,
1 means it refuted something, 2 means it could not decide.
"""

from __future__ import annotations

import argparse
import json
import os
import runpy
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import __version__
from .checks import KIND_DOC, available_kinds, check
from .claims import Claim, Support
from .ledger import Ledger
from .relations import RELATIONS, relation_names
from .report import render_markdown, verify_ledger

DEFAULT_LEDGER = Path(os.environ.get("ALKYL_LEDGER", ".alkyl/session.jsonl"))
TOOLS_DIR = Path(__file__).parent / "tools"

EXIT_OK, EXIT_REFUTED, EXIT_UNDECIDED = 0, 1, 2


def _emit(data: Any, as_text: bool = False, text: str = "") -> None:
    if as_text and text:
        print(text)
    else:
        print(json.dumps(data, indent=2, default=str, ensure_ascii=False))


def _status_exit(status: str) -> int:
    return {"verified": EXIT_OK, "refuted": EXIT_REFUTED,
            "unchecked": EXIT_UNDECIDED}.get(status, EXIT_UNDECIDED)


def _parse_kv(pairs: List[str]) -> Dict[str, Any]:
    """Read key=value arguments, keeping the value as a string for the unit parser."""
    out: Dict[str, Any] = {}
    for item in pairs:
        if "=" not in item:
            raise SystemExit(f"expected key=value, got {item!r}")
        key, _, value = item.partition("=")
        key, value = key.strip(), value.strip()
        if value.lower() in ("true", "false"):
            out[key] = value.lower() == "true"
            continue
        out[key] = value
    return out


def _load_payload(spec: Optional[str]) -> Dict[str, Any]:
    if not spec:
        return {}
    if spec == "-":
        return json.load(sys.stdin)
    path = Path(spec)
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    return json.loads(spec)


def _support_from_args(args) -> Support:
    return Support(
        tier=args.support,
        tool=getattr(args, "tool", None),
        version=getattr(args, "tool_version", None),
        doi=getattr(args, "doi", None),
        method=getattr(args, "method", None),
        note=getattr(args, "note", None),
    )


def _run_claim(claim: Claim, args) -> int:
    verdict = check(claim)
    if getattr(args, "ledger", None):
        Ledger(Path(args.ledger)).record_claim(claim, verdict)
    _emit({"claim": claim.to_dict(), "verdict": verdict.to_dict()},
          as_text=getattr(args, "text", False), text=str(verdict))
    return _status_exit(verdict.status)


# ── commands ───────────────────────────────────────────────────────────────
def cmd_doctor(args) -> int:
    report: Dict[str, Any] = {
        "kernel_version": __version__,
        "python": sys.version.split()[0],
        "claim_kinds": available_kinds(),
        "relations": list(relation_names()),
        "tools_dir": str(TOOLS_DIR),
        "default_ledger": str(DEFAULT_LEDGER),
        "optional_dependencies": {},
    }
    for module, why in (("rdkit", "SMILES parsing, InChIKey identity, formulas"),
                        ("mcp", "the MCP server"),
                        ("numpy", "used by some bundled tools")):
        try:
            mod = __import__(module)
            report["optional_dependencies"][module] = {
                "present": True,
                "version": getattr(mod, "__version__", "unknown"),
                "used_for": why,
            }
        except Exception:
            report["optional_dependencies"][module] = {
                "present": False, "used_for": why,
                "install": f"pip install {module}",
            }
    report["degraded_checks"] = (
        [] if report["optional_dependencies"]["rdkit"]["present"]
        else ["structure and identity on SMILES report 'unchecked' without RDKit"]
    )
    _emit(report, args.text,
          "\n".join([f"alkyl {__version__} on python {report['python']}",
                     f"claim kinds: {', '.join(report['claim_kinds'])}",
                     f"relations:   {len(report['relations'])}",
                     *(f"{k}: {'yes' if v['present'] else 'no'}"
                       for k, v in report["optional_dependencies"].items())]))
    return EXIT_OK


def cmd_paths(args) -> int:
    _emit({"kernel": str(Path(__file__).parent),
           "tools": str(TOOLS_DIR),
           "tools_available": sorted(p.stem for p in TOOLS_DIR.glob("*.py")
                                     if not p.name.startswith("_")),
           "ledger": str(DEFAULT_LEDGER)}, args.text)
    return EXIT_OK


def cmd_kinds(args) -> int:
    _emit({k: KIND_DOC.get(k, "") for k in available_kinds()}, args.text,
          "\n".join(f"{k:24} {KIND_DOC.get(k, '')}" for k in available_kinds()))
    return EXIT_OK


def cmd_relations(args) -> int:
    data = {name: {"equation": rel.equation,
                   "symbols": rel.symbols,
                   "defaults": {k: f"{v[0]} {v[1]}" for k, v in rel.defaults.items()},
                   "note": rel.note}
            for name, rel in sorted(RELATIONS.items())}
    if args.name:
        if args.name not in data:
            _emit({"error": f"unknown relation {args.name!r}",
                   "available": list(relation_names())})
            return EXIT_UNDECIDED
        data = {args.name: data[args.name]}
    _emit(data, args.text,
          "\n".join(f"{n:26} {d['equation']}" for n, d in data.items()))
    return EXIT_OK


def cmd_check(args) -> int:
    payload = _load_payload(args.payload)
    payload.update(_parse_kv(args.set or []))
    claim = Claim(kind=args.kind, payload=payload, statement=args.statement or "",
                  support=_support_from_args(args), tolerance=args.tolerance)
    return _run_claim(claim, args)


def cmd_balance(args) -> int:
    claim = Claim(kind="reaction_balanced_form" if args.solve else "reaction_balance",
                  payload={"reaction": args.reaction},
                  statement=args.statement or f"{args.reaction} is balanced",
                  support=_support_from_args(args))
    return _run_claim(claim, args)


def cmd_structure(args) -> int:
    payload: Dict[str, Any] = {"smiles" if args.smiles else "formula": args.species}
    if args.expected_formula:
        payload["expected_formula"] = args.expected_formula
    claim = Claim(kind="structure", payload=payload,
                  statement=args.statement or f"{args.species} is well formed",
                  support=_support_from_args(args))
    return _run_claim(claim, args)


def cmd_mass(args) -> int:
    payload: Dict[str, Any] = {"formula": args.formula,
                               "mass_type": args.mass_type}
    if args.expect:
        payload["mass"] = args.expect
    claim = Claim(kind="formula_mass", payload=payload,
                  statement=args.statement or f"mass of {args.formula}",
                  support=_support_from_args(args), tolerance=args.tolerance)
    return _run_claim(claim, args)


def cmd_relation(args) -> int:
    payload: Dict[str, Any] = {"relation": args.name}
    payload.update(_parse_kv(args.assignments))
    if args.steps:
        payload["steps"] = args.steps
    claim = Claim(kind="relation", payload=payload,
                  statement=args.statement or f"{args.name} relation",
                  support=_support_from_args(args), tolerance=args.tolerance)
    return _run_claim(claim, args)


def cmd_session(args) -> int:
    path = Path(args.ledger or DEFAULT_LEDGER)
    if args.action == "start":
        if path.exists() and path.stat().st_size > 0 and not args.force:
            _emit({"error": f"{path} already exists",
                   "hint": "pass --force to start a new one, or append to it"})
            return EXIT_UNDECIDED
        if args.force and path.exists():
            path.unlink()
        ledger = Ledger.start(path, topic=args.topic or "", agent=args.agent or "")
        _emit({"ledger": str(path), "topic": args.topic,
               "head": ledger.read()[-1]["hash"]}, args.text,
              f"session started: {path}")
        return EXIT_OK
    if args.action == "status":
        if not path.exists():
            _emit({"error": f"no ledger at {path}"})
            return EXIT_UNDECIDED
        ledger = Ledger(path)
        entries = ledger.read()
        _emit({"ledger": str(path), "entries": len(entries),
               "chain": ledger.check_chain(),
               "claims": sum(1 for e in entries if e.get("type") == "claim")},
              args.text)
        return EXIT_OK
    if args.action == "note":
        Ledger(path).note(args.topic or "")
        _emit({"ledger": str(path), "noted": args.topic}, args.text)
        return EXIT_OK
    return EXIT_UNDECIDED


def cmd_verify(args) -> int:
    cert = verify_ledger(args.ledger)
    if args.markdown:
        print(render_markdown(cert))
    else:
        _emit(cert.to_dict(), args.text, render_markdown(cert))
    if not cert.sound:
        return EXIT_REFUTED
    if args.strict and not cert.complete:
        return EXIT_UNDECIDED
    return EXIT_OK


def cmd_tools(args) -> int:
    tools = sorted(p.stem for p in TOOLS_DIR.glob("*.py")
                   if not p.name.startswith("_"))
    _emit({"tools": tools, "run": "alkyl run <tool> -- --help"}, args.text,
          "\n".join(tools))
    return EXIT_OK


def cmd_run(args) -> int:
    script = TOOLS_DIR / f"{args.tool}.py"
    if not script.exists():
        _emit({"error": f"no bundled tool named {args.tool!r}",
               "available": sorted(p.stem for p in TOOLS_DIR.glob("*.py"))})
        return EXIT_UNDECIDED
    sys.argv = [str(script), *args.args]
    try:
        runpy.run_path(str(script), run_name="__main__")
    except SystemExit as exc:
        return int(exc.code or 0)
    return EXIT_OK


# ── parser ─────────────────────────────────────────────────────────────────
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="alkyl",
        description="Checkable chemistry for agents: claims in, verdicts out.",
    )
    parser.add_argument("--version", action="version",
                        version=f"alkyl {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    def common(p, ledger=True, support=True, tolerance=False):
        p.add_argument("--text", action="store_true",
                       help="human-readable output instead of JSON")
        if ledger:
            p.add_argument("--ledger", help="append the claim to this ledger")
        if support:
            p.add_argument("--support", default="asserted",
                           choices=["computed", "measured", "literature",
                                    "estimated", "asserted"],
                           help="where the numbers come from (default: asserted)")
            p.add_argument("--tool", help="tool that produced them")
            p.add_argument("--tool-version", dest="tool_version")
            p.add_argument("--doi")
            p.add_argument("--method")
            p.add_argument("--note")
        if tolerance:
            p.add_argument("--tolerance", type=float,
                           help="relative tolerance (default 0.01)")
        p.add_argument("--statement", help="one line of plain English")

    p = sub.add_parser("doctor", help="what the kernel can and cannot do here")
    p.add_argument("--text", action="store_true")
    p.set_defaults(func=cmd_doctor)

    p = sub.add_parser("paths", help="where the kernel and its tools live")
    p.add_argument("--text", action="store_true")
    p.set_defaults(func=cmd_paths)

    p = sub.add_parser("kinds", help="list claim kinds")
    p.add_argument("--text", action="store_true")
    p.set_defaults(func=cmd_kinds)

    p = sub.add_parser("relations", help="list or describe relations")
    p.add_argument("name", nargs="?")
    p.add_argument("--text", action="store_true")
    p.set_defaults(func=cmd_relations)

    p = sub.add_parser("check", help="check an explicit claim")
    p.add_argument("--kind", required=True, choices=available_kinds())
    p.add_argument("--payload", help="JSON, a file path, or - for stdin")
    p.add_argument("--set", action="append", metavar="KEY=VALUE",
                   help="payload entry, repeatable")
    common(p, tolerance=True)
    p.set_defaults(func=cmd_check)

    p = sub.add_parser("balance", help="check or derive a balanced reaction")
    p.add_argument("reaction", help='e.g. "CH4 + 2 O2 -> CO2 + 2 H2O"')
    p.add_argument("--solve", action="store_true",
                   help="derive the coefficients instead of checking them")
    common(p)
    p.set_defaults(func=cmd_balance)

    p = sub.add_parser("structure", help="check a species")
    p.add_argument("species")
    p.add_argument("--smiles", action="store_true",
                   help="force SMILES reading")
    p.add_argument("--expected-formula")
    common(p)
    p.set_defaults(func=cmd_structure)

    p = sub.add_parser("mass", help="check or derive a mass from a formula")
    p.add_argument("formula")
    p.add_argument("--mass-type", default="average",
                   choices=["average", "monoisotopic"])
    p.add_argument("--expect", help='stated mass, e.g. "180.16 g/mol"')
    common(p, tolerance=True)
    p.set_defaults(func=cmd_mass)

    p = sub.add_parser("relation", help="check or close a relation")
    p.add_argument("name", choices=list(relation_names()))
    p.add_argument("assignments", nargs="*", metavar="SYMBOL=VALUE",
                   help='e.g. dH="-45 kJ/mol" dS="-41.9 J/(mol*K)"')
    p.add_argument("--steps", action="append",
                   help="step energy for the hess relation, repeatable")
    common(p, tolerance=True)
    p.set_defaults(func=cmd_relation)

    p = sub.add_parser("session", help="start or inspect a session ledger")
    p.add_argument("action", choices=["start", "status", "note"])
    p.add_argument("--topic")
    p.add_argument("--agent")
    p.add_argument("--ledger")
    p.add_argument("--force", action="store_true")
    p.add_argument("--text", action="store_true")
    p.set_defaults(func=cmd_session)

    p = sub.add_parser("verify", help="replay every claim in a ledger")
    p.add_argument("ledger")
    p.add_argument("--strict", action="store_true",
                   help="fail on undecided or untraced claims too")
    p.add_argument("--markdown", action="store_true")
    p.add_argument("--text", action="store_true")
    p.set_defaults(func=cmd_verify)

    p = sub.add_parser("tools", help="list the bundled cheminformatics tools")
    p.add_argument("--text", action="store_true")
    p.set_defaults(func=cmd_tools)

    p = sub.add_parser("run", help="run a bundled tool")
    p.add_argument("tool")
    p.add_argument("args", nargs=argparse.REMAINDER)
    p.set_defaults(func=cmd_run)
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except BrokenPipeError:  # pragma: no cover
        return EXIT_OK
    except Exception as exc:  # surface the reason, never a bare traceback
        _emit({"error": type(exc).__name__, "detail": str(exc)})
        return EXIT_UNDECIDED


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
