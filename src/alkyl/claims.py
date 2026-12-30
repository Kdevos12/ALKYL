"""Claims, support and verdicts — the vocabulary of the ALKYL kernel.

The kernel separates two questions that agents routinely conflate:

* **Is the statement internally sound?** Decided by a checker: conservation of
  atoms and charge, valence, dimensional coherence, an algebraic relation
  holding within tolerance. The answer is a `Verdict`.
* **Where does the number come from?** Decided by the `Support` attached to the
  claim: a computation, a measurement, a paper, a model estimate, or nothing at
  all. A relation can be perfectly consistent and still rest on invented
  numbers, so the two are reported separately and never merged into one score.
"""

from __future__ import annotations

import hashlib
import json
import uuid
from dataclasses import dataclass, field, asdict
from typing import Any, Dict, Optional

__all__ = [
    "SUPPORT_TIERS", "STATUSES", "Support", "Claim", "Verdict",
    "ClaimError", "new_claim_id",
]

# Ordered from strongest to weakest.
SUPPORT_TIERS = ("computed", "measured", "literature", "estimated", "asserted")

#: verified  - the checker reproduced the statement from the inputs
#: refuted   - the checker contradicted it
#: unchecked - no checker could decide (missing input, absent dependency)
STATUSES = ("verified", "refuted", "unchecked")


class ClaimError(ValueError):
    """Raised when a claim is malformed."""


def new_claim_id() -> str:
    return uuid.uuid4().hex[:12]


@dataclass
class Support:
    """Where the content of a claim comes from.

    tier `asserted` is the honest label for a number an agent produced without
    computing, measuring or citing it. The kernel never upgrades it.
    """

    tier: str = "asserted"
    tool: Optional[str] = None           # e.g. "orca", "rdkit", "chem_props.py"
    version: Optional[str] = None
    input_hash: Optional[str] = None     # hash of the inputs that produced it
    doi: Optional[str] = None            # literature
    accession: Optional[str] = None      # ChEMBL/PDB/CAS identifier
    instrument: Optional[str] = None     # measurement
    method: Optional[str] = None         # "DFT B3LYP/def2-TZVP", "SPR", "ML"
    note: Optional[str] = None

    def __post_init__(self) -> None:
        if self.tier not in SUPPORT_TIERS:
            raise ClaimError(
                f"unknown support tier {self.tier!r}; expected one of "
                f"{', '.join(SUPPORT_TIERS)}"
            )

    @property
    def is_traceable(self) -> bool:
        """True when the claim can be traced back to something outside the model."""
        if self.tier == "asserted":
            return False
        if self.tier == "literature":
            return bool(self.doi or self.accession)
        if self.tier == "computed":
            return bool(self.tool)
        if self.tier == "measured":
            return bool(self.instrument or self.method or self.note)
        if self.tier == "estimated":
            return bool(self.method or self.tool)
        return False

    def to_dict(self) -> Dict[str, Any]:
        return {k: v for k, v in asdict(self).items() if v is not None}

    @classmethod
    def from_dict(cls, data: Any) -> "Support":
        if data is None:
            return cls()
        if isinstance(data, str):
            return cls(tier=data)
        if isinstance(data, Support):
            return data
        known = {f for f in cls.__dataclass_fields__}
        unknown = set(data) - known
        if unknown:
            raise ClaimError(f"unknown support field(s): {sorted(unknown)}")
        return cls(**data)


@dataclass
class Claim:
    """One checkable chemical statement."""

    kind: str
    payload: Dict[str, Any] = field(default_factory=dict)
    statement: str = ""
    support: Support = field(default_factory=Support)
    tolerance: Optional[float] = None
    id: str = field(default_factory=new_claim_id)
    tags: Dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.kind or not isinstance(self.kind, str):
            raise ClaimError("a claim needs a 'kind'")
        self.support = Support.from_dict(self.support)
        if not isinstance(self.payload, dict):
            raise ClaimError("'payload' must be an object")

    @property
    def fingerprint(self) -> str:
        """Stable hash of the claim's content, independent of its id."""
        blob = json.dumps(
            {"kind": self.kind, "payload": self.payload},
            sort_keys=True, separators=(",", ":"), default=str,
        )
        return hashlib.sha256(blob.encode()).hexdigest()[:16]

    def to_dict(self) -> Dict[str, Any]:
        out: Dict[str, Any] = {
            "id": self.id,
            "kind": self.kind,
            "payload": self.payload,
            "support": self.support.to_dict(),
            "fingerprint": self.fingerprint,
        }
        if self.statement:
            out["statement"] = self.statement
        if self.tolerance is not None:
            out["tolerance"] = self.tolerance
        if self.tags:
            out["tags"] = self.tags
        return out

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "Claim":
        if not isinstance(data, dict):
            raise ClaimError(f"a claim must be an object, got {type(data).__name__}")
        data = dict(data)
        data.pop("fingerprint", None)
        known = {f for f in cls.__dataclass_fields__}
        unknown = set(data) - known
        if unknown:
            raise ClaimError(f"unknown claim field(s): {sorted(unknown)}")
        return cls(**data)


@dataclass
class Verdict:
    """A checker's decision about one claim."""

    status: str
    checker: str
    detail: str = ""
    residual: Optional[float] = None       # |lhs - rhs| in the check's own units
    tolerance: Optional[float] = None
    data: Dict[str, Any] = field(default_factory=dict)
    claim_id: Optional[str] = None
    claim_fingerprint: Optional[str] = None
    support_traceable: Optional[bool] = None
    support_tier: Optional[str] = None

    def __post_init__(self) -> None:
        if self.status not in STATUSES:
            raise ClaimError(
                f"unknown verdict status {self.status!r}; expected one of "
                f"{', '.join(STATUSES)}"
            )

    @property
    def ok(self) -> bool:
        return self.status == "verified"

    def to_dict(self) -> Dict[str, Any]:
        return {k: v for k, v in asdict(self).items()
                if v is not None and v != {}}

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        mark = {"verified": "verified", "refuted": "REFUTED",
                "unchecked": "unchecked"}[self.status]
        return f"[{mark}] {self.checker}: {self.detail}"
