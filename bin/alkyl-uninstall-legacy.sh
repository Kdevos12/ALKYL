#!/usr/bin/env bash
# Removes what the v0.1 installer wrote into your home directory.
# v0.2 installs through your client's own mechanism and touches none of this.
set -euo pipefail

CLAUDE_MD="$HOME/.claude/CLAUDE.md"
PLUGINS="$HOME/.claude/plugins/installed_plugins.json"

if [ -f "$CLAUDE_MD" ] && grep -q "<!-- ALKYL-START -->" "$CLAUDE_MD"; then
    cp "$CLAUDE_MD" "$CLAUDE_MD.alkyl-backup"
    sed -i.tmp '/<!-- ALKYL-START -->/,/<!-- ALKYL-END -->/d' "$CLAUDE_MD"
    rm -f "$CLAUDE_MD.tmp"
    echo "removed the ALKYL block from $CLAUDE_MD (backup: $CLAUDE_MD.alkyl-backup)"
else
    echo "no ALKYL block in $CLAUDE_MD"
fi

if [ -f "$PLUGINS" ]; then
    python3 - "$PLUGINS" <<'PY'
import json, sys
path = sys.argv[1]
with open(path) as fh:
    data = json.load(fh)
if data.get("plugins", {}).pop("alkyl@local", None) is not None:
    with open(path, "w") as fh:
        json.dump(data, fh, indent=2)
    print(f"removed alkyl@local from {path}")
else:
    print(f"no alkyl@local entry in {path}")
PY
fi

echo "done. Install v0.2 with your client's own command - see the README."
