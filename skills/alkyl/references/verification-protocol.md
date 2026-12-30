# The protocol, worked through

## Before stating a number

An agent writes: *"the reaction is exergonic, ΔG = −32.5 kJ/mol at 298 K, with
ΔH = −45 kJ/mol and ΔS = −41.9 J/(mol·K)"*.

Three claims hide in that sentence: the two inputs, and the arithmetic. Only
the arithmetic is decidable here:

```bash
alkyl relation gibbs dG="-32.5 kJ/mol" dH="-45 kJ/mol" dS="-41.9 J/(mol*K)" \
  --support computed --tool orca --method "B3LYP/def2-TZVP" --ledger .alkyl/s.jsonl
```

→ `verified`, residual 7.5 J/mol against a 450 J/mol tolerance. The report will
still note that the claim is `computed` support from ORCA, which is a fact
about where the numbers came from, not a guarantee that the functional was
appropriate. That remains the chemist's judgement, and saying so is part of the
answer.

## When the check refutes you

```
[REFUTED] relation.gibbs: dG = dH - T*dS: residual 1.251e+04 J/mol
          against a tolerance of 450 (0.01 of 4.5e+04)
```

The gap is 12.5 kJ/mol — almost exactly T·ΔS. Something was dropped or a sign
was flipped. Fix the statement, recompute, and keep both claims in the ledger:
the refutation is part of the record, not something to quietly overwrite.

Do not respond to a refutation by widening the tolerance. If a wider tolerance
is genuinely right, say in the answer why — an experimental uncertainty, a
method's known error — and pass it with `--tolerance`.

## Dimensional errors

```bash
alkyl relation gibbs dH="-45 kJ/mol" dS="-41.9 kJ/mol" dG="-32 kJ/mol"
# [REFUTED] dS must be a entropy_molar quantity, got 'kJ/mol' which is a energy_molar
```

This is the single most productive check in the set. Entropies in kJ/mol rather
than J/(mol·K), kcal mistaken for kJ, and nanomolar read as micromolar account
for a large share of wrong chemistry, and all three are caught before any
chemistry is discussed.

## Reactions

```bash
alkyl balance "C6H12O6 -> 2 C2H5OH + 2 CO2"      # verified
alkyl balance "KMnO4 + HCl -> KCl + MnCl2 + H2O + Cl2" --solve
```

The solver works over the rationals, so it either returns exact integer
coefficients or nothing. Nothing usually means a species is missing — a proton,
a water, a counter-ion — which is itself the finding worth reporting.

## Provenance, honestly

A number you are recalling is `asserted`. That is the default for a reason, and
the end-of-session report lists every verified relation whose inputs are
untraced, so recalled numbers surface instead of blending into the verified
ones.

To move a number up a tier, do the work: run a tool (`computed`, name it), cite
a paper (`literature`, give the DOI), or point at the assay (`measured`). The
kernel takes your word for the tier — it cannot audit your honesty — which is
exactly why the tier is written down where a reader can question it.

## What a session looks like

```bash
alkyl session start --topic "lead series triage" --ledger .alkyl/triage.jsonl
alkyl structure "Cc1ccc(cc1)S(=O)(=O)N" --smiles --ledger .alkyl/triage.jsonl \
  --support computed --tool rdkit
alkyl relation pic50 IC50="45 nM" --ledger .alkyl/triage.jsonl \
  --support measured --method "fluorescence polarisation, n=3"
alkyl relation ligand_efficiency pIC50=7.35 HAC=15 --ledger .alkyl/triage.jsonl
alkyl verify .alkyl/triage.jsonl --markdown
```

The ledger is the deliverable a reviewer can act on: they re-run `alkyl verify`
and see for themselves, rather than taking the agent's summary on trust.
