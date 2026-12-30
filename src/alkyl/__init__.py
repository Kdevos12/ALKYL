"""ALKYL kernel — a checkable layer under chemistry agents.

What this kernel does, and what it does not:

* It decides the questions chemistry makes decidable: does a formula parse,
  does a reaction conserve atoms and charge, are the units coherent, does an
  algebraic relation hold within tolerance, is an identifier well formed, is a
  value physically possible.
* It records every claim and verdict in an append-only, hash-chained ledger
  that anyone can replay with `alkyl verify`.
* It never decides whether a chemical statement is true of the world. No proof
  system does that for an empirical science. A verdict of `verified` means the
  statement survived a stated, reproducible check, nothing more.

The analogy with a proof assistant is deliberate but bounded: the kernel is the
small trusted part, the checks are its tactics, and the ledger is the proof
object a reviewer can re-run. The axioms here are conservation laws and the
definitions of the quantities, not a theory of chemistry.
"""

from __future__ import annotations

__version__ = "0.2.0"
__all__ = [
    "__version__",
    "Claim", "Support", "Verdict",
    "Ledger",
    "check", "check_payload", "available_kinds",
    "RELATIONS", "relation_names",
    "Quantity", "parse_quantity", "convert",
    "parse_formula", "Formula",
]

from .claims import Claim, Support, Verdict  # noqa: E402
from .formula import Formula, parse_formula  # noqa: E402
from .ledger import Ledger  # noqa: E402
from .relations import RELATIONS, relation_names  # noqa: E402
from .units import Quantity, convert, parse_quantity  # noqa: E402
from .checks import available_kinds, check  # noqa: E402


def check_payload(kind: str, payload: dict, support=None,
                  tolerance: float | None = None,
                  statement: str = "") -> Verdict:
    """Convenience wrapper: build a claim from plain data and check it."""
    claim = Claim(kind=kind, payload=payload, statement=statement,
                  support=support or {}, tolerance=tolerance)
    return check(claim)
