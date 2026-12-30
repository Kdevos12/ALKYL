"""Checker registry.

A checker takes a `Claim` and returns a `Verdict`. It must either decide the
claim from its inputs or return `unchecked` saying what was missing. A checker
that cannot run (absent RDKit, unreadable input) says so; it never guesses, and
it never reports `verified` on the strength of the claim's own assertion.
"""

from __future__ import annotations

from typing import Callable, Dict, List

from ..claims import Claim, Verdict

__all__ = ["register", "check", "checker_for", "available_kinds", "CHECKERS",
           "KIND_DOC"]

CHECKERS: Dict[str, Callable[[Claim], Verdict]] = {}
KIND_DOC: Dict[str, str] = {}
#: kinds the kernel recomputes end to end from the payload; for these the
#: verdict stands on its own, whatever support the claim declares.
SELF_EVIDENT: set = set()


def register(kind: str, doc: str = "", self_evident: bool = False):
    def wrap(fn: Callable[[Claim], Verdict]) -> Callable[[Claim], Verdict]:
        CHECKERS[kind] = fn
        KIND_DOC[kind] = doc or (fn.__doc__ or "").strip().split("\n")[0]
        if self_evident:
            SELF_EVIDENT.add(kind)
        return fn
    return wrap


def checker_for(kind: str):
    return CHECKERS.get(kind)


def available_kinds() -> List[str]:
    return sorted(CHECKERS)


def check(claim: Claim) -> Verdict:
    """Run the checker for this claim's kind and stamp provenance on it."""
    fn = checker_for(claim.kind)
    if fn is None:
        verdict = Verdict(
            status="unchecked",
            checker="registry",
            detail=(f"no checker for kind {claim.kind!r}; known kinds: "
                    f"{', '.join(available_kinds())}"),
        )
    else:
        verdict = fn(claim)
    verdict.claim_id = claim.id
    verdict.claim_fingerprint = claim.fingerprint
    verdict.support_tier = claim.support.tier
    verdict.support_traceable = (
        True if claim.kind in SELF_EVIDENT else claim.support.is_traceable
    )
    return verdict


# Importing the modules populates CHECKERS.
from . import structure  # noqa: E402,F401
from . import balance    # noqa: E402,F401
from . import numeric    # noqa: E402,F401
