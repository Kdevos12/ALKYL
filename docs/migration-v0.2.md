# Migrating from v0.1

## Undo the old installer

v0.1 appended a block to your global `~/.claude/CLAUDE.md` between
`<!-- ALKYL-START -->` and `<!-- ALKYL-END -->`, and added an entry to
`~/.claude/plugins/installed_plugins.json`. Remove both:

```bash
bash bin/alkyl-uninstall-legacy.sh
```

Or by hand:

```bash
sed -i '/<!-- ALKYL-START -->/,/<!-- ALKYL-END -->/d' ~/.claude/CLAUDE.md
python3 - <<'PY'
import json, pathlib
p = pathlib.Path.home() / ".claude/plugins/installed_plugins.json"
if p.exists():
    d = json.loads(p.read_text())
    d.get("plugins", {}).pop("alkyl@local", None)
    p.write_text(json.dumps(d, indent=2))
PY
```

Then install the normal way for your client — see the README. Nothing writes
into your files any more.

## What changed

| v0.1 | v0.2 |
|---|---|
| `bash alkyl.sh install` | your client's own install command |
| chemistry context in every session | loaded by the `alkyl` skill, when relevant |
| `scripts/chem_props.py` | `alkyl run chem_props --` or `alkyl_run_tool` |
| `ALKYL_SCRIPTS_PATH` placeholder | nothing to resolve; the tools ship in the package |
| `bash alkyl.sh status` | `alkyl doctor` |
| `bash alkyl.sh setup-key perplexity KEY` | configure the MCP server in your client's own config |
| `.mcp.json` without `mcpServers` | fixed; it never loaded as written |
| skill `py3Dmol` | skill `py3dmol` (the specification requires lowercase) |
| 27 skills | 29, with `alkyl` and `alkyl-verify` |
| no kernel | `alkyl` CLI, 16 MCP tools, 21 relations, session ledger |

## If you scripted against v0.1

`alkyl.sh` is gone. The replacements are `alkyl doctor` for status, your
client's installer for installation, and `pip install -e .` for a development
checkout. Calls to `python scripts/chem_*.py` become `alkyl run chem_* -- …`,
and their JSON output is unchanged.

## The API key helper

v0.1 wrote a Perplexity key into `~/.claude/settings.json` for you. It no
longer does: writing secrets into another tool's configuration is not ALKYL's
business, and each client now has its own place for MCP server environment
variables. Configure the server where your client expects it, and keep the key
in your own secret store.
