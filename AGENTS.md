# ALKYL — working on this repository

ALKYL gives chemistry agents something to check their work against: a small
verification kernel, a set of domain skills, and tools that print JSON. This
file is for agents and people *changing* the repository. To *use* ALKYL in
chemistry work, load the `alkyl` skill — it holds the session protocol and the
routing table, and this file deliberately does not repeat them.

## What is where

```
plugin.json              Agent Plugins 1.1.0 manifest (the portable one)
mcp.json / .mcp.json     MCP servers: alkyl, pubmed, chembl, arxiv
.claude-plugin/          Claude Code manifest and marketplace entry
gemini-extension.json    Gemini CLI extension manifest
AGENTS.md                this file; CLAUDE.md and GEMINI.md point here
bin/alkyl-mcp.py         runs the MCP server from a checkout, no install
src/alkyl/               the kernel (a Python package, no required deps)
  units.py               quantities, dimensions, conversions
  elements.py            element data; RDKit first, embedded table second
  formula.py             formula parsing and arithmetic
  claims.py              Claim, Support, Verdict
  ledger.py              append-only hash-chained session file
  relations.py           the 21 named relations
  checks/                the checkers, one registry
  report.py              ledger replay and certificate
  cli.py                 the `alkyl` command
  mcp_server.py          the MCP server
  tools/                 22 RDKit-based cheminformatics tools
skills/<name>/SKILL.md   29 Agent Skills, portable across clients
tests/                   pytest; `-m "not rdkit"` runs without RDKit
docs/adr/                architecture decisions, numbered
```

## Conventions this repo follows

- **Agent Skills** (agentskills.io): one directory per skill, `SKILL.md` with
  `name` matching the directory, `description` under 1024 characters saying
  what it does *and when to use it*, body under 500 lines, detail in
  `references/`. No client-specific syntax in a skill body.
- **Agent Plugins 1.1.0** (agent-plugins.org): root `plugin.json`, `skills/`,
  `mcp.json`, optional `hooks.json`. This is what makes one repository
  installable in Codex and ChatGPT, VS Code, Cursor, Copilot, Kiro,
  Antigravity, Devin, OpenHands and the rest, without a per-client fork.
- **AGENTS.md** (Agentic AI Foundation): one canonical instruction file.
  `CLAUDE.md` and `GEMINI.md` are pointers, never copies.
- **MCP** for tools, so a client that cannot run a shell still reaches the
  kernel.

Native wrappers (`.claude-plugin/`, `gemini-extension.json`) exist only because
those clients read their own manifest. They must not drift from the root
`plugin.json`: `tests/test_manifests.py` fails if versions or names diverge.

## Ground rules for the kernel

The kernel is the trusted part, so it stays small and conservative.

1. **No required dependency.** `import alkyl` must work on a bare Python 3.9.
   RDKit and the MCP SDK are optional extras. A check that needs an absent
   dependency returns `unchecked` and names it.
2. **Never guess.** An unknown unit, an element outside the table, an
   ambiguous formula: raise or return `unchecked`. The kernel exists because
   silent coercion is how wrong numbers become confident answers.
3. **`verified` is a narrow word.** It means a stated check reproduced a claim
   from its inputs. Nothing in this repository may use it to mean "true".
4. **Support tiers are never upgraded.** `asserted` stays `asserted`.
5. **Reference data carries its source.** `elements.py` cites IUPAC and NIST
   and is cross-checked against RDKit in the tests. Add data the same way or
   not at all.

## Adding things

**A relation**: one entry in `src/alkyl/relations.py` — symbols with their
dimensions, a residual in SI, a scale for the relative tolerance, closed forms
where they exist, and a `domain` guard for values the equation cannot take.
Then a test, and a row in `skills/alkyl/references/claim-kinds.md`
(`tests/test_docs.py` checks that every relation is documented).

**A check**: a module under `src/alkyl/checks/`, a `@register("kind", doc,
self_evident=...)` decorator, and an import in `checks/__init__.py`. Mark it
`self_evident` only when the kernel recomputes the whole claim from the
payload, so that provenance adds nothing.

**A skill**: a directory under `skills/`, validated by
`tests/test_skills.py` and, if you have it, `skills-ref validate ./skills/<name>`.

**An element**: both masses, with the source in the comment, and let the RDKit
cross-check in `tests/test_elements.py` confirm it.

## Running things

```bash
pip install -e ".[dev]"        # kernel, RDKit and pytest
pytest                         # everything
pytest -m "not rdkit"          # the kernel alone, no RDKit
alkyl doctor --text            # what works here
python3 bin/alkyl-mcp.py       # the MCP server over stdio
```

Keep `pytest -m "not rdkit"` green: it is the guarantee that the kernel has no
hidden dependency.

## Style

Comments explain *why*, never *what*. Error messages name the fix. Docstrings
on anything a caller touches. No emoji in code, output or documentation. When a
limit is real — chemistry a kernel cannot decide, a check that only covers
syntax — write it down rather than letting the reader assume more than is true.
