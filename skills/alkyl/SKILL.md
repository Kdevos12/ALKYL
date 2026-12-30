---
name: alkyl
description: Open and run an ALKYL session for any computational chemistry, cheminformatics or drug discovery work - molecular structures, reactions, properties, docking, MD, QM/DFT, free energy, QSAR, generative design, synthesis planning. Routes to the right domain skill and puts every quantitative claim through the ALKYL verification kernel (conservation of atoms and charge, dimensional coherence, named relations, physical bounds, identifier formats) with a replayable session ledger. Use it at the start of chemistry work, and whenever a chemical number, structure or reaction is about to be stated.
license: MIT
metadata:
  version: "0.2.0"
  project: ALKYL
---

# ALKYL — a session with checkable ground

An agent doing mathematics can discharge its claims to a proof assistant. An
agent doing chemistry has no such thing, because chemistry is empirical: no
kernel decides whether a molecule binds a target. What a kernel *can* decide is
narrower and still worth a great deal — and almost every wrong answer in
computational chemistry fails one of these before it fails an experiment:

| Decidable | Example of what it catches |
|---|---|
| Atom and charge conservation | a reaction that quietly loses a carbon |
| Dimensional coherence | ΔS entered in kJ/mol, ΔG off by a factor of 1000 |
| Named relations | ΔG and K that cannot both be right at 298 K |
| Composition arithmetic | a molar mass that does not match its formula |
| Physical bounds | a 112% yield, a negative KD |
| Identifier syntax | an invented DOI, a CAS number failing its check digit |
| Provenance | a number with no computation, measurement or citation behind it |

ALKYL makes those checks explicit, records them, and lets anyone replay them.
This skill is the entry point: it opens the session, routes the work to the
right domain skill, and holds the verification protocol.

## 1 — Reach the kernel

Find the kernel once, at the start, and say which route you took:

1. **MCP tools** named `alkyl_*` (`alkyl_doctor`, `alkyl_balance_reaction`,
   `alkyl_check_relation`, …). Prefer these when present.
2. **The `alkyl` command**: run `alkyl doctor` (JSON) or `alkyl doctor --text`.
3. **A checkout, uninstalled**: `python3 /path/to/ALKYL/bin/alkyl-mcp.py` for
   the server, or `PYTHONPATH=/path/to/ALKYL/src python3 -m alkyl.cli doctor`.

`alkyl doctor` also reports which checks are degraded: without RDKit, SMILES
structure and identity checks return `unchecked` rather than a guess.

If no route exists, say so in one line, carry on with the chemistry, and label
every quantitative result as unverified. Do not imitate the kernel's verdicts
by hand — a verdict nobody can replay is worse than no verdict.

## 2 — Open the ledger

```bash
alkyl session start --topic "hERG liability of compound series X" --ledger .alkyl/session.jsonl
```

The ledger is an append-only JSONL file, each line carrying the hash of the one
before it. It is the session's proof object: `alkyl verify` re-runs every check
in it, and an edited line breaks the chain. Pass `--ledger` on every later call
so the claims land in it.

For a one-off question (a single balance check, one mass), skip the ledger and
just run the check.

## 3 — The protocol

**Check before you state, not after.** The order matters: a number that has
been published to the user and then corrected has already done its damage.

For each quantitative claim you are about to make:

1. **Classify its support** — and be honest about it:
   - `computed` — a tool produced it; name the tool and its version
   - `measured` — an experiment produced it; name the instrument or assay
   - `literature` — a paper reports it; give the DOI or accession
   - `estimated` — a model, a rule of thumb, an analogy; name the method
   - `asserted` — you are recalling it. The kernel never upgrades this tier.
2. **Pick the check** that bites. See
   [references/claim-kinds.md](references/claim-kinds.md) for the full list and
   the payload each one takes.
3. **Run it and obey it.** A `refuted` verdict means the statement is wrong as
   written: fix it, do not soften it. An `unchecked` verdict means the kernel
   could not decide — say so, rather than reporting it as a pass.
4. **Record it** with `--ledger`, or `alkyl_record_claim`.

What the kernel will not do for you: decide whether a result is *right*.
`verified` means one stated check reproduced the claim from its inputs. A
perfectly consistent relation can rest on invented numbers, which is why
support is reported separately and `alkyl verify` lists every verified relation
whose inputs are untraced.

See [references/verification-protocol.md](references/verification-protocol.md)
for worked examples, including what to do when a check refutes you.

## 4 — Route the chemistry

The kernel checks; the domain skills do the work. Load the one that matches and
follow it. Each is a full skill with its own references.

**Foundations**
| Skill | Use for |
|---|---|
| `daylight-theory` | SMILES, SMARTS, SMIRKS, fingerprints, similarity |
| `rdkit` | I/O, descriptors, fingerprints, conformers, reactions, drawing |
| `openbabel` | format conversion across 146 formats, 3D generation |
| `organic-mechanisms` | polar mechanisms, SN1/SN2/E1/E2, arrow pushing, retrosynthesis |

**Structure and simulation**
| Skill | Use for |
|---|---|
| `qm-dft` | ORCA, xTB, PySCF: Opt/Freq, TD-DFT, NMR, transition states |
| `ase` | geometry optimisation, MD, NEB, vibrational analysis |
| `force-fields` | AMBER/CHARMM/OpenFF, OpenMM setup, parameterisation, charges |
| `mdanalysis` | trajectory analysis: RMSD/RMSF, contacts, H-bonds, PCA |
| `coarse-grained` | MARTINI 3, membranes, backmapping |
| `homology-modeling` | MODELLER, ColabFold, ESMFold, model quality |
| `py3dmol` | 3D visualisation of structures and poses |

**Binding and design**
| Skill | Use for |
|---|---|
| `docking` | Vina/Gnina, receptor prep, virtual screening, pose analysis |
| `free-energy` | FEP/TI/MBAR, RBFE, ABFE, convergence diagnostics |
| `binding-kinetics` | kon/koff, residence time, SPR and ITC fitting, τRAMD |
| `pharmacophore` | feature definitions, ligand- and structure-based screening |
| `fbdd` | fragment libraries, Rule of 3, LE/LLE, growing and merging |
| `mmpa` | matched molecular pairs, activity cliffs, SAR transforms |
| `generative-design` | SELFIES, REINVENT, JT-VAE, diffusion-based SBDD |
| `pepflex` | peptide libraries and evolutionary optimisation |

**Models and campaigns**
| Skill | Use for |
|---|---|
| `deepchem` | molecular ML: MoleculeNet, featurisation, GCN, QSAR |
| `torchdrug` | GNNs, retrosynthesis, molecular generation |
| `uncertainty-qsar` | conformal prediction, GP, MC-dropout, applicability domain |
| `active-learning` | acquisition functions, batch selection, DMTA loops |
| `synkit` | reaction rules, ITS graphs, synthesis planning |
| `nextflow` | HPC and cloud pipelines |

**Thinking and sourcing**
| Skill | Use for |
|---|---|
| `chem-brainstorm` | framing a problem before touching a tool |
| `lit-rescue` | last resort when confidence is low: literature first |
| `alkyl-verify` | auditing claims or a ledger, on its own |

Reach for `chem-brainstorm` when the problem is not yet well posed, and for
`lit-rescue` when you notice you are reconstructing a parameter from memory.

## 5 — The bundled tools

Twenty-two RDKit-based tools ship with the kernel. They print JSON on stdout:

```bash
alkyl tools                                   # list them
alkyl run chem_props -- --smiles "CCO" --lipinski --pains
alkyl run chem_admet -- --smiles "CC(=O)Oc1ccccc1C(=O)O"
```

Through MCP: `alkyl_list_tools` and `alkyl_run_tool`. Anything they produce is
`computed` support — name the tool when you record a claim on it.

Parse their JSON before answering. If RDKit is absent they say so; report that
rather than filling the gap from memory.

## 6 — Close the session

```bash
alkyl verify .alkyl/session.jsonl --markdown
```

Finish with what the replay says, in plain words: what was verified, what was
refuted and fixed, what stayed undecided, and which numbers have no source
behind them. `--strict` makes undecided and untraced claims fail too.

A session that ends with "3 claims undecided, 2 resting on recalled numbers" is
a better deliverable than one that ends with unqualified confidence.

## Working in a chemistry repository

The conventions for contributing to ALKYL itself, including how to add a
relation or a skill, are in `AGENTS.md` at the repository root. This skill is
for using ALKYL, not for changing it.
