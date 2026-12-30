# Changelog

## 0.2.0 — 2026-12-30

Two changes: ALKYL gained a verification kernel, and it became installable in
any agent that reads the open standards rather than in one client only.

### Added

- **Verification kernel** (`src/alkyl/`, no required dependency): quantities
  with dimensions, formula parsing and arithmetic, an element table
  cross-checked against RDKit, claims with support tiers, verdicts, and an
  append-only hash-chained session ledger.
- **Ten claim kinds**: `structure`, `identity`, `formula_mass`,
  `exact_mass_ion`, `reaction_balance`, `reaction_balanced_form`, `relation`,
  `bounds`, `stoichiometry_yield`, `citation_format`.
- **Twenty-one named relations**, checked within an explicit tolerance or
  closed for one missing symbol, with an exact rational solver for reaction
  coefficients.
- **`alkyl` command**: `doctor`, `paths`, `kinds`, `relations`, `check`,
  `balance`, `structure`, `mass`, `relation`, `session`, `verify`, `tools`,
  `run`. Exit codes 0 verified, 1 refuted, 2 undecided.
- **MCP server** with 16 typed tools, launchable from a checkout with
  `bin/alkyl-mcp.py`, no install step.
- **Two skills**: `alkyl` (opens a session, routes the work, holds the
  verification protocol) and `alkyl-verify` (one claim, or an audit).
- **Cross-agent packaging**: root `plugin.json` (Agent Plugins 1.1.0),
  `mcp.json`, `.claude-plugin/marketplace.json`, `gemini-extension.json`,
  `AGENTS.md` with `CLAUDE.md` and `GEMINI.md` as pointers.
- **393 tests** and CI across Python 3.9, 3.11 and 3.13, including a run with
  no RDKit, an MCP handshake, and an end-to-end session.
- Architecture decisions in `docs/adr/`, migration guide in
  `docs/migration-v0.2.md`.

### Fixed

- `.mcp.json` had no `mcpServers` wrapper, so none of the three literature MCP
  servers ever loaded.
- Four skills (`binding-kinetics`, `daylight-theory`, `fbdd`, `synkit`) had
  unquoted descriptions containing a colon, which is invalid YAML; a strict
  loader would have dropped them without a word.
- `pyproject.toml` pointed `testpaths` at a `tests/` directory that had been
  deleted.
- The plugin manifest advertised 23 skills; there were 27.

### Changed

- **Breaking:** `alkyl.sh` is gone, with it the `sed` injection into
  `~/.claude/CLAUDE.md` and the write into `installed_plugins.json`. Install
  through your client. `bin/alkyl-uninstall-legacy.sh` removes what v0.1 left.
- **Breaking:** the skill `py3Dmol` is now `py3dmol`; the Agent Skills
  specification requires lowercase names.
- **Breaking:** `scripts/chem_*.py` moved to `src/alkyl/tools/`; call them with
  `alkyl run chem_props -- …`. Their JSON output is unchanged.
- `config/CLAUDE.md` is gone. Repository conventions live in `AGENTS.md`, and
  session guidance in the `alkyl` skill, so nothing is loaded into unrelated
  sessions.
- `README.md` rewritten around what the kernel decides and the install path for
  each client.

### Removed

- `install.sh`, `uninstall.sh`, `setup-perplexity.sh` (shims around
  `alkyl.sh`), `skills/rdkit.md` (a tombstone), `skills/cheminformatics.md`
  (superseded by the `rdkit` and `daylight-theory` skills), `scripts/.gitkeep`.

## 0.1.0

First release: 27 skills, 22 cheminformatics scripts, `alkyl.sh` installer.
