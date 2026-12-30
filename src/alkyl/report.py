"""Replay a ledger and summarise what it does and does not establish."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List

from .claims import Claim
from .checks import SELF_EVIDENT, check
from .ledger import Ledger

__all__ = ["Certificate", "verify_ledger", "render_markdown"]


@dataclass
class Certificate:
    """The outcome of replaying every claim in a ledger."""

    path: str
    chain: Dict[str, Any]
    counts: Dict[str, int] = field(default_factory=dict)
    refuted: List[Dict[str, Any]] = field(default_factory=list)
    unchecked: List[Dict[str, Any]] = field(default_factory=list)
    drift: List[Dict[str, Any]] = field(default_factory=list)
    untraceable: List[Dict[str, Any]] = field(default_factory=list)
    kernel_version: str = ""

    @property
    def sound(self) -> bool:
        """No broken chain, no refuted claim, no verdict that changed on replay."""
        return (bool(self.chain.get("intact"))
                and not self.refuted and not self.drift)

    @property
    def complete(self) -> bool:
        """Sound, and nothing left undecided or untraceable."""
        return self.sound and not self.unchecked and not self.untraceable

    def to_dict(self) -> Dict[str, Any]:
        return {
            "path": self.path,
            "kernel_version": self.kernel_version,
            "chain": self.chain,
            "counts": self.counts,
            "sound": self.sound,
            "complete": self.complete,
            "refuted": self.refuted,
            "unchecked": self.unchecked,
            "drift": self.drift,
            "untraceable_support": self.untraceable,
        }


def verify_ledger(path) -> Certificate:
    """Re-run every check recorded in a ledger and compare with what was stored."""
    from . import __version__

    ledger = Ledger(Path(path))
    cert = Certificate(path=str(path), chain=ledger.check_chain(),
                       kernel_version=__version__)
    counts = {"claims": 0, "verified": 0, "refuted": 0, "unchecked": 0}
    for entry in ledger.claims():
        body = entry.get("body", {})
        raw_claim = body.get("claim")
        if not raw_claim:
            continue
        counts["claims"] += 1
        claim = Claim.from_dict(raw_claim)
        fresh = check(claim)
        counts[fresh.status] = counts.get(fresh.status, 0) + 1
        item = {
            "seq": entry.get("seq"),
            "claim_id": claim.id,
            "kind": claim.kind,
            "statement": claim.statement or claim.kind,
            "checker": fresh.checker,
            "detail": fresh.detail,
        }
        recorded = body.get("verdict", {}).get("status")
        if recorded and recorded != fresh.status:
            cert.drift.append({**item, "recorded": recorded,
                               "on_replay": fresh.status})
        if fresh.status == "refuted":
            cert.refuted.append(item)
        elif fresh.status == "unchecked":
            cert.unchecked.append(item)
        if (fresh.status == "verified" and claim.kind not in SELF_EVIDENT
                and not claim.support.is_traceable):
            cert.untraceable.append({
                **item,
                "support_tier": claim.support.tier,
                "why": "the relation holds, but its inputs are not traced to a "
                       "computation, measurement or citation",
            })
    cert.counts = counts
    return cert


def render_markdown(cert: Certificate) -> str:
    """A short human report; the JSON form stays the machine-readable one."""
    lines = [f"# ALKYL verification report", "",
             f"- ledger: `{cert.path}`",
             f"- kernel: {cert.kernel_version}"]
    chain = cert.chain
    if chain.get("intact"):
        lines.append(f"- chain: intact over {chain.get('entries')} entries")
    else:
        lines.append(f"- chain: **BROKEN** at entry {chain.get('broken_at')} "
                     f"({chain.get('reason')})")
    c = cert.counts
    lines += [
        f"- claims: {c.get('claims', 0)} "
        f"(verified {c.get('verified', 0)}, refuted {c.get('refuted', 0)}, "
        f"unchecked {c.get('unchecked', 0)})",
        "",
        f"**Sound: {'yes' if cert.sound else 'NO'}** "
        f"· complete: {'yes' if cert.complete else 'no'}",
        "",
    ]
    def block(title: str, items: List[Dict[str, Any]], note: str = "") -> None:
        if not items:
            return
        lines.append(f"## {title}")
        if note:
            lines.append(f"_{note}_")
        lines.append("")
        for item in items:
            lines.append(f"- **{item.get('statement')}** "
                         f"(`{item.get('kind')}`, seq {item.get('seq')}): "
                         f"{item.get('detail')}")
        lines.append("")

    block("Refuted", cert.refuted, "the kernel contradicted these")
    block("Changed on replay", cert.drift,
          "the stored verdict differs from a fresh run")
    block("Undecided", cert.unchecked,
          "no checker could decide these with the inputs given")
    block("Consistent but untraced", cert.untraceable,
          "internally coherent, with no source behind the numbers")
    return "\n".join(lines).rstrip() + "\n"
