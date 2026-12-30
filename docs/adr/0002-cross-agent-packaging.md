# ADR 0002 — One repository, every agent

- Status: accepted
- Date: 2026-12-30
- Supersedes: the `alkyl.sh install` mechanism of v0.1

## Context

v0.1 installed itself by appending a marked block to the user's global
`~/.claude/CLAUDE.md` with `sed`, resolving a path placeholder in place, and
writing an entry into `~/.claude/plugins/installed_plugins.json`. That is:

- **invasive** — it edits a file the user owns and shares with every project,
  and loads roughly 150 lines of chemistry context into every unrelated
  session;
- **fragile** — it depends on an internal file of one client, and crashes if
  that file is absent;
- **single-client** — it does nothing for Codex, Cursor, Copilot, Gemini CLI,
  OpenCode or anything else;
- **redundant** — it listed every skill by hand, which skill discovery already
  does, and the list drifted (23 claimed, 27 present).

Meanwhile the ecosystem settled on conventions, all of which ALKYL already
nearly satisfied.

## Decision

Satisfy the open standards and let each client's own mechanism do the
installing.

| Layer | Standard | In this repository |
|---|---|---|
| Knowledge | Agent Skills (agentskills.io) | `skills/<name>/SKILL.md`, portable |
| Package | Agent Plugins 1.1.0 (agent-plugins.org, LF) | `plugin.json`, `skills/`, `mcp.json` |
| Tools | MCP | `mcp.json`, `bin/alkyl-mcp.py`, 16 typed tools |
| Instructions | AGENTS.md (Agentic AI Foundation) | `AGENTS.md`, with `CLAUDE.md` and `GEMINI.md` pointing at it |

Native wrappers stay, because those clients read their own manifest:
`.claude-plugin/plugin.json` and `.claude-plugin/marketplace.json` for Claude
Code, `gemini-extension.json` for Gemini CLI. They are wrappers, not forks:
`tests/test_manifests.py` fails if the name or version drifts from the root
`plugin.json`.

The MCP server is launched through `bin/alkyl-mcp.py`, which puts `src/` on the
path and runs from a checkout. A client therefore needs no install step, and a
missing MCP SDK produces one line saying what to install instead of a
traceback.

## Consequences

- The global `CLAUDE.md` is no longer touched. Context arrives through the
  `alkyl` skill, when chemistry is actually being done.
- `AGENTS.md` is for people and agents changing the repository; the `alkyl`
  skill is for using it. v0.1 conflated the two, which is why the context block
  had to be global.
- Skill names must be lowercase to satisfy the specification, so `py3Dmol`
  became `py3dmol`. The library keeps its own capitalisation in prose.
- Four skills had unquoted descriptions containing a colon, which is invalid
  YAML: a strict loader would have dropped them silently. They are quoted, and
  a test now parses every frontmatter.
- The 22 cheminformatics tools moved from `scripts/` into the package
  (`src/alkyl/tools/`), so they travel with a `pip install` and are reachable
  as `alkyl run <tool>` without a path placeholder to resolve.
