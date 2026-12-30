# ALKYL

**Checkable chemistry for AI agents.** A verification kernel, 29 Agent Skills
and 22 cheminformatics tools, installable in any agent that reads the open
standards.

An agent doing mathematics can discharge its claims to a proof assistant. An
agent doing chemistry has had nothing to discharge them to. ALKYL is not a
proof assistant for chemistry — no such thing can exist for an empirical
science — but it decides the part of chemistry that *is* decidable, records
every verdict, and lets anyone replay the record.

```bash
$ alkyl balance "CH4 + O2 -> CO2 + H2O"
[REFUTED] not balanced - H: 4 on the left vs 2 on the right; O: 2 vs 3
          balanced_coefficients: CH4 + 2 O2 -> CO2 + 2 H2O

$ alkyl relation gibbs dG="-32 kJ/mol" dH="-45 kJ/mol" dS="-41.9 kJ/mol"
[REFUTED] dS must be a entropy_molar quantity, got 'kJ/mol' which is a energy_molar

$ alkyl verify .alkyl/session.jsonl --markdown
- chain: intact over 6 entries
- claims: 5 (verified 3, refuted 1, unchecked 1)
**Sound: NO** - one refutation, and one number with no source behind it
```

## What the kernel decides

| Check | What it catches |
|---|---|
| Atom and charge conservation | a reaction that quietly loses a carbon |
| Dimensional coherence | ΔS in kJ/mol, so ΔG is wrong by a factor of 1000 |
| 21 named relations | ΔG and K that cannot both hold at 298 K |
| Composition arithmetic | a molar mass that does not match its formula |
| Exact mass and adducts | an m/z assignment that is 40 ppm out |
| Stoichiometry | a yield above what the limiting reagent allows |
| Physical bounds | a 112% yield, a negative KD, a QED of 1.4 |
| Identifier syntax | an invented DOI, a CAS number failing its check digit |
| Provenance | a number with no computation, measurement or citation |

What it does **not** decide: whether a compound binds, whether a functional
suits a system, whether a result is right. `verified` means a stated check
reproduced a claim from its inputs — nothing more, and the reports say so.

## Install

ALKYL ships as one repository that satisfies three conventions at once:
[Agent Skills](https://agentskills.io) for the skills,
[Agent Plugins 1.1.0](https://agent-plugins.org) for the package, and
[MCP](https://modelcontextprotocol.io) for the tools. No per-client fork.

**Claude Code**

```
/plugin marketplace add Kdevos12/ALKYL
/plugin install alkyl@alkyl
```

**Codex / ChatGPT, GitHub Copilot, Cursor, VS Code, Kiro, Antigravity, Devin,
OpenHands** and other Agent Plugins clients: point them at this repository, or
clone it into the plugin directory your client uses. The root `plugin.json`,
`skills/` and `mcp.json` are what they read.

```bash
codex plugin marketplace add Kdevos12/ALKYL && codex plugin add alkyl@alkyl
```

**Gemini CLI**

```bash
gemini extensions install https://github.com/Kdevos12/ALKYL
```

**Any client that reads `SKILL.md`** (OpenCode and others): clone and link the
skills where that client looks, commonly `~/.agents/skills/`:

```bash
git clone https://github.com/Kdevos12/ALKYL.git ~/ALKYL
mkdir -p ~/.agents/skills
ln -s ~/ALKYL/skills/* ~/.agents/skills/
```

**The kernel, on its own** — it is useful without any agent:

```bash
pip install -e ~/ALKYL           # the alkyl command, no required dependency
pip install -e ~/ALKYL"[all]"    # with RDKit and the MCP SDK
alkyl doctor --text
```

Then wire the MCP server into whatever your client uses, with no install step:

```json
{ "mcpServers": { "alkyl": {
  "command": "python3", "args": ["/path/to/ALKYL/bin/alkyl-mcp.py"] } } }
```

Upgrading from the `alkyl.sh install` of v0.1: see
[docs/migration-v0.2.md](docs/migration-v0.2.md). The old installer edited your
global `CLAUDE.md`; it is gone, and there is a one-line command to undo it.

## Use it

Ask your agent for chemistry and the `alkyl` skill opens a session, routes the
work, and puts the numbers through the kernel. By hand:

```bash
alkyl session start --topic "aspirin synthesis" --ledger .alkyl/s.jsonl
alkyl structure "CC(=O)Oc1ccccc1C(=O)O" --smiles --expected-formula C9H8O4 \
      --support computed --tool rdkit --ledger .alkyl/s.jsonl
alkyl balance "C7H6O3 + C4H6O3 -> C9H8O4 + C2H4O2" --ledger .alkyl/s.jsonl
alkyl check --kind stoichiometry_yield --ledger .alkyl/s.jsonl --payload '{
  "reaction": "C7H6O3 + C4H6O3 -> C9H8O4 + C2H4O2",
  "amounts": {"C7H6O3": "2.0 g", "C4H6O3": "5.0 g"},
  "product": "C9H8O4", "obtained": "2.1 g"}'
alkyl verify .alkyl/s.jsonl --markdown
```

Exit codes: `0` the kernel agreed, `1` it refuted something, `2` it could not
decide. That makes it a CI gate as much as an agent tool.

The ledger is an append-only JSONL file where each line carries the hash of the
one before it. `alkyl verify` re-runs every check from the stored payloads, so
a reviewer needs the file and the kernel — not trust in the agent that produced
it. Editing a line breaks the chain and the report says where.

### Through MCP

Sixteen typed tools: `alkyl_doctor`, `alkyl_check_structure`,
`alkyl_check_identity`, `alkyl_balance_reaction`, `alkyl_formula_mass`,
`alkyl_exact_mass_ion`, `alkyl_check_relation`, `alkyl_list_relations`,
`alkyl_check_bounds`, `alkyl_stoichiometry_yield`, `alkyl_check_citation`,
`alkyl_record_claim`, `alkyl_session_start`, `alkyl_verify_ledger`,
`alkyl_list_tools`, `alkyl_run_tool`.

## The 29 skills

Two for the kernel — `alkyl` (open a session, route the work, hold the
protocol) and `alkyl-verify` (check one claim, audit a ledger) — and 27 for the
chemistry:

| Area | Skills |
|---|---|
| Foundations | `daylight-theory` `rdkit` `openbabel` `organic-mechanisms` |
| Structure and simulation | `qm-dft` `ase` `force-fields` `mdanalysis` `coarse-grained` `homology-modeling` `py3dmol` |
| Binding and design | `docking` `free-energy` `binding-kinetics` `pharmacophore` `fbdd` `mmpa` `generative-design` `pepflex` |
| Models and campaigns | `deepchem` `torchdrug` `uncertainty-qsar` `active-learning` `synkit` `nextflow` |
| Thinking and sourcing | `chem-brainstorm` `lit-rescue` |

Each is a directory with a `SKILL.md` under 500 lines and its detail in
`references/`, so a client loads roughly 100 tokens per skill until one is
actually needed.

## The 22 tools

RDKit-based, JSON on stdout, reachable as `alkyl run <tool>` or through
`alkyl_run_tool`:

`chem_props` `chem_analyze` `chem_standardize` `chem_convert` `chem_3d`
`chem_batch` `chem_search` `chem_scaffold` `chem_compare` `chem_filter`
`chem_react` `chem_tautomers` `chem_enum` `chem_pka` `chem_metabolism`
`chem_diversity` `chem_cluster` `chem_rgroup` `chem_admet` `chem_highlight`
`chem_lead` `chem_qm`

```bash
alkyl run chem_props -- --smiles "CCO" --lipinski --pains
alkyl run chem_admet -- --smiles "CC(=O)Oc1ccccc1C(=O)O"
```

## Requirements

Python 3.9 or later, and nothing else for the kernel — `import alkyl` works on
a bare interpreter, and CI proves it on 3.9, 3.11 and 3.13. RDKit unlocks
SMILES parsing, InChIKey identity and the bundled tools; without it those
checks report `unchecked` rather than guessing. The MCP SDK is needed only for
the server. ORCA, GROMACS, AutoDock Vina and the rest are external programs the
domain skills tell you how to drive; ALKYL does not bundle them.

## Contributing

`AGENTS.md` holds the conventions, the ground rules for the kernel, and how to
add a relation, a check, a skill or an element. `CLAUDE.md` and `GEMINI.md`
point at it rather than repeating it.

```bash
pip install -e ".[dev]"
pytest                  # 319 tests
pytest -m "not rdkit"    # the kernel alone
```

The element table is cross-checked against RDKit, every relation is checked
against its own closed forms, every skill is validated against the Agent Skills
specification, and the manifests are checked for drift. A relation arrives with
a test seed or CI fails.

## License

MIT. See [LICENSE](LICENSE).

Built on RDKit, ASE, OpenMM, MDAnalysis, DeepChem, AutoDock Vina, ORCA, xTB,
MODELLER and the other projects the skills describe; ALKYL adds the kernel and
the skills, and credit for the science belongs to them.
