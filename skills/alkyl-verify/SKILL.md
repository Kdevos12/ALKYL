---
name: alkyl-verify
description: Check a specific chemical claim, or audit an ALKYL session ledger, without opening a full session. Use when asked to verify, check, validate or audit a reaction balance, a molar or exact mass, an m/z, a yield, a thermodynamic or kinetic relation (dG/dH/dS, K, Arrhenius, Eyring, pKa, IC50, KD, ligand efficiency), a unit conversion, a physical bound, a DOI/CAS/PDB/ChEMBL identifier, or a structure written as SMILES or a formula - and when reviewing chemistry produced by someone else, including another agent.
license: MIT
metadata:
  version: "0.2.0"
  project: ALKYL
---

# ALKYL — verify one claim

For a single question. To conduct a whole piece of chemistry work, load the
`alkyl` skill instead; it holds the session protocol and the routing table.

## Reaching the kernel

Prefer MCP tools named `alkyl_*` when they exist, otherwise the `alkyl`
command, otherwise `PYTHONPATH=/path/to/ALKYL/src python3 -m alkyl.cli`. Run
`alkyl doctor` once to see what is available and what is degraded. If none of
these exist, say so and label the answer unverified rather than imitating a
verdict.

## Pick the check

| The question | The check |
|---|---|
| "is this equation balanced?" | `alkyl balance "CH4 + 2 O2 -> CO2 + 2 H2O"` |
| "balance this for me" | `alkyl balance "..." --solve` |
| "is this SMILES valid?" | `alkyl structure "..." --smiles` |
| "are these the same compound?" | `--kind identity --set a=... --set b=...` |
| "is the MW right?" | `alkyl mass C9H8O4 --expect "180.16 g/mol"` |
| "does this m/z fit?" | `--kind exact_mass_ion` with `formula`, `adduct`, `mz` |
| "do these ΔG, ΔH, ΔS agree?" | `alkyl relation gibbs dG=... dH=... dS=...` |
| "what ΔG does this K give?" | `alkyl relation equilibrium K=1e6` |
| "is this yield possible?" | `--kind stoichiometry_yield` |
| "is this value physical?" | `--kind bounds --set property=yield --set value="112 %"` |
| "is this DOI real?" | `--kind citation_format` (syntax only) |
| "does this ledger hold up?" | `alkyl verify path.jsonl --markdown` |

`alkyl kinds` and `alkyl relations` list everything the kernel decides.
[The alkyl skill's claim-kinds reference](../alkyl/references/claim-kinds.md)
documents each payload.

## Read the verdict properly

- **verified** — the check reproduced the claim from its inputs. Not a
  statement that the chemistry is right, and not a judgement on the method
  behind the numbers.
- **refuted** — the claim is wrong as written. Report the residual and what it
  points at: a residual close to T·ΔS is a dropped entropy term, an unbalanced
  element is usually a missing species, a 10-fold error in a concentration is
  usually a nM/µM slip.
- **unchecked** — the kernel could not decide. Say which input was missing or
  which dependency was absent. Reporting an `unchecked` as a pass is the one
  failure mode this kernel exists to prevent.

Dimensional refutations are not pedantry: `dS must be a entropy_molar quantity,
got 'kJ/mol'` is usually a real factor-of-1000 error on its way into a report.

## Auditing a ledger

```bash
alkyl verify session.jsonl --markdown     # 0 sound, 1 refuted, 2 undecided under --strict
```

It re-runs every check from the stored payloads, so you need the file and the
kernel, not trust in whoever produced it. Four findings matter: a broken hash
chain means the file was edited after the fact; `refuted` means a claim fails
now; `changed on replay` means the stored verdict disagrees with a fresh run;
`consistent but untraced` means a relation holds but its numbers have no
computation, measurement or citation behind them.

Summarise what the replay found, name what is still undecided, and leave the
chemistry judgement to the reader with the evidence in hand.
