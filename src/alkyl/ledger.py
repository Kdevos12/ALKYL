"""Append-only, hash-chained session ledger.

Every claim and verdict of an ALKYL session is appended as one JSON line. Each
line carries the hash of the previous one, so a ledger cannot be edited after
the fact without the chain failing. `alkyl verify` re-runs every check in the
file and compares the result to what was recorded: that replay, not the
agent's word, is what makes a session auditable.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional

__all__ = ["Ledger", "LedgerError", "GENESIS"]

GENESIS = "0" * 64


class LedgerError(RuntimeError):
    """Raised when a ledger is unreadable or its chain is broken."""


def _canonical(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def _digest(seq: int, prev: str, body: Dict[str, Any]) -> str:
    return hashlib.sha256(
        f"{seq}|{prev}|{_canonical(body)}".encode()
    ).hexdigest()


@dataclass
class Ledger:
    """A session file. Open it, append to it, replay it."""

    path: Path

    def __post_init__(self) -> None:
        self.path = Path(self.path)

    # ── lifecycle ─────────────────────────────────────────────────────────
    @classmethod
    def start(cls, path, topic: str = "", agent: str = "",
              meta: Optional[Dict[str, Any]] = None) -> "Ledger":
        path = Path(path)
        if path.exists() and path.stat().st_size > 0:
            raise LedgerError(
                f"{path} already exists; append to it or choose another file"
            )
        path.parent.mkdir(parents=True, exist_ok=True)
        from . import __version__
        ledger = cls(path)
        ledger.append("session", {
            "topic": topic,
            "agent": agent,
            "kernel_version": __version__,
            "meta": meta or {},
        })
        return ledger

    @property
    def exists(self) -> bool:
        return self.path.exists() and self.path.stat().st_size > 0

    # ── writing ───────────────────────────────────────────────────────────
    def append(self, record_type: str, body: Dict[str, Any]) -> Dict[str, Any]:
        entries = self.read() if self.exists else []
        seq = len(entries)
        prev = entries[-1]["hash"] if entries else GENESIS
        payload = {"type": record_type, "body": body,
                   "ts": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        entry = {"seq": seq, "prev": prev, **payload}
        entry["hash"] = _digest(seq, prev, payload)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.path.open("a", encoding="utf-8") as fh:
            fh.write(_canonical(entry) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        return entry

    def record_claim(self, claim, verdict=None) -> Dict[str, Any]:
        body: Dict[str, Any] = {"claim": claim.to_dict()}
        if verdict is not None:
            body["verdict"] = verdict.to_dict()
        return self.append("claim", body)

    def note(self, text: str, **extra: Any) -> Dict[str, Any]:
        return self.append("note", {"text": text, **extra})

    # ── reading ───────────────────────────────────────────────────────────
    def read(self) -> List[Dict[str, Any]]:
        if not self.path.exists():
            raise LedgerError(f"no ledger at {self.path}")
        out: List[Dict[str, Any]] = []
        with self.path.open(encoding="utf-8") as fh:
            for lineno, line in enumerate(fh, 1):
                line = line.strip()
                if not line:
                    continue
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError as exc:
                    raise LedgerError(
                        f"{self.path}:{lineno} is not valid JSON ({exc})"
                    ) from exc
        return out

    def claims(self) -> Iterator[Dict[str, Any]]:
        for entry in self.read():
            if entry.get("type") == "claim":
                yield entry

    # ── integrity ─────────────────────────────────────────────────────────
    def check_chain(self) -> Dict[str, Any]:
        """Recompute every hash. Reports the first break, if any."""
        entries = self.read()
        prev = GENESIS
        for i, entry in enumerate(entries):
            body = {k: entry.get(k) for k in ("type", "body", "ts")}
            expected = _digest(i, prev, body)
            if entry.get("seq") != i:
                return {"intact": False, "broken_at": i,
                        "reason": f"sequence number {entry.get('seq')} != {i}"}
            if entry.get("prev") != prev:
                return {"intact": False, "broken_at": i,
                        "reason": "previous hash does not match"}
            if entry.get("hash") != expected:
                return {"intact": False, "broken_at": i,
                        "reason": "record was modified after it was written"}
            prev = entry["hash"]
        return {"intact": True, "entries": len(entries), "head": prev}
