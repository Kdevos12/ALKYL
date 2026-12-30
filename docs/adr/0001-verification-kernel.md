# ADR 0001 — A verification kernel, and the limits of the proof-assistant analogy

- Status: accepted
- Date: 2026-12-30

## Context

A mathematics agent can hand a claim to Lean and get back a decision that
nobody has to trust it for. Chemistry agents have had no equivalent, so their
output is read either on faith or not at all. The failure mode is specific:
plausible numbers, in plausible units, with nothing behind them.

The temptation is to answer this with "a Lean for chemistry". That would be
dishonest. Lean decides whether a proof follows from axioms. Chemistry is
empirical: no axiom set entails that a compound binds a target, and any system
claiming otherwise is selling a feeling of rigour rather than rigour.

## Decision

Build a kernel that decides only what chemistry makes decidable, and name the
boundary in the output rather than in a footnote.

Decidable, and therefore in scope:

- **Conservation** — atoms and charge across a reaction.
- **Well-formedness** — a SMILES string parses with legal valences, a formula
  parses, two representations denote the same species.
- **Dimensional coherence** — every quantity carries a unit, and a unit of the
  wrong dimension is refuted rather than converted.
- **Named relations** — 21 equations (ΔG = ΔH − TΔS, ΔG° = −RT ln K, Arrhenius,
  Eyring, Nernst, Henderson–Hasselbalch, Beer–Lambert, Cheng–Prusoff, …)
  checked within an explicit tolerance, or closed for one missing symbol.
- **Arithmetic on composition** — molar and monoisotopic masses, m/z with
  adducts, limiting reagents and theoretical yields.
- **Hard bounds** — values no measurement can take.
- **Identifier syntax** — DOI, CAS with its check digit, PDB, ChEMBL, UniProt.
- **Provenance** — whether a number is computed, measured, cited, estimated or
  merely asserted.

Out of scope, permanently: whether a result is true, whether a method was
appropriate, whether a model generalises. The kernel reports three statuses —
`verified`, `refuted`, `unchecked` — and `verified` is defined in the code and
the documentation as "a stated check reproduced this claim from its inputs".

Where the analogy does hold: the kernel is small and conservative, the checks
are its tactics, and the ledger is a proof object a third party can re-run
without trusting the agent that produced it.

## Consequences

**Provenance is reported separately from the verdict.** A relation can be
perfectly consistent and rest on invented numbers. Merging the two into one
score would hide exactly the failure this exists to catch, so `alkyl verify`
lists verified relations whose inputs are untraced, and `--strict` fails on
them.

**`unchecked` is a first-class outcome.** Without RDKit a SMILES claim is
undecided, not assumed good. Two representations with the same formula are
undecided, not identical, because isomers share a formula. Reporting an
undecided claim as a pass is the one failure mode the kernel exists to prevent,
and the test suite asserts this behaviour directly.

**The kernel takes no dependency.** `import alkyl` works on a bare Python 3.9;
RDKit and the MCP SDK are extras. A kernel that cannot run is a kernel nobody
runs, and CI keeps `pytest -m "not rdkit"` green to prove it.

**Reference data is checked, not trusted.** The element table cites IUPAC and
NIST, prefers RDKit at runtime, and is cross-checked against RDKit in the
tests — which is how two stale values were found and the tolerance given a
documented reason.

**Ambiguity is disclosed rather than resolved silently.** `CCO` is ethanol as
SMILES and C2O as a formula. The kernel picks by context — SMILES for a
standalone structure, formula inside a reaction, since CO in an equation is
carbon monoxide — and says in the verdict that the string read both ways.
