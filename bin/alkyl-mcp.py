#!/usr/bin/env python3
"""Launcher for the ALKYL MCP server.

Runs the server straight from a checkout, with no install step: agent hosts
point their stdio command at this file. If the package was installed with pip,
the `alkyl-mcp` console script does the same thing.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
if SRC.is_dir():
    sys.path.insert(0, str(SRC))

try:
    from alkyl.mcp_server import main
except ImportError as exc:  # pragma: no cover
    missing = getattr(exc, "name", "") or str(exc)
    if "mcp" in missing:
        sys.stderr.write(
            "ALKYL: the MCP SDK is missing. Install it with:\n"
            "    pip install mcp\n"
            "or install ALKYL itself with:  pip install 'alkyl[all]'\n"
        )
    else:
        sys.stderr.write(f"ALKYL: cannot start the MCP server ({exc})\n")
    raise SystemExit(1)

if __name__ == "__main__":
    main()
