"""The portable manifest and the per-client wrappers must not drift apart."""

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).parent.parent


def load(name: str) -> dict:
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def test_agent_plugins_manifest():
    """Root plugin.json follows Agent Plugins 1.1.0."""
    data = load("plugin.json")
    assert data["$schema"] == \
        "https://agent-plugins.org/schemas/1.1.0/plugin.schema.json"
    name = data["name"]
    assert 1 <= len(name) <= 64
    assert name == name.lower()
    assert "--" not in name and ".." not in name
    assert name[0].isalnum() and name[-1].isalnum()


def test_versions_agree_everywhere():
    from alkyl import __version__
    versions = {
        "plugin.json": load("plugin.json")["version"],
        ".claude-plugin/plugin.json": load(".claude-plugin/plugin.json")["version"],
        "gemini-extension.json": load("gemini-extension.json")["version"],
        "src/alkyl/__init__.py": __version__,
    }
    assert len(set(versions.values())) == 1, f"versions disagree: {versions}"


def test_names_agree_everywhere():
    names = {load(f)["name"] for f in ("plugin.json", ".claude-plugin/plugin.json",
                                      "gemini-extension.json")}
    assert names == {"alkyl"}


def test_mcp_config_has_the_required_wrapper():
    """Both Claude Code and Agent Plugins expect a top-level mcpServers key."""
    for name in ("mcp.json", ".mcp.json"):
        data = load(name)
        assert "mcpServers" in data, f"{name} must wrap servers in 'mcpServers'"
        assert data["mcpServers"], f"{name} declares no server"
        for server, cfg in data["mcpServers"].items():
            assert "command" in cfg or "url" in cfg, f"{server} has no transport"
            if "args" in cfg:
                for arg in cfg["args"]:
                    assert "\\" not in arg, "use forward slashes in paths"


def test_root_and_dot_mcp_are_identical():
    assert load("mcp.json") == load(".mcp.json")


def test_alkyl_server_points_at_the_launcher():
    args = load("mcp.json")["mcpServers"]["alkyl"]["args"]
    launcher = args[0].replace("${PLUGIN_ROOT}/", "")
    assert (ROOT / launcher).exists(), f"missing launcher {launcher}"


def test_marketplace_entry():
    data = load(".claude-plugin/marketplace.json")
    for field in ("name", "owner", "plugins"):
        assert field in data, f"marketplace.json needs {field}"
    assert data["plugins"], "no plugin entries"
    for entry in data["plugins"]:
        assert "name" in entry and "source" in entry


def test_every_skill_directory_holds_a_skill_file():
    for child in (ROOT / "skills").iterdir():
        if child.is_dir():
            assert (child / "SKILL.md").exists(), f"{child.name} has no SKILL.md"
        else:
            pytest.fail(f"stray file in skills/: {child.name}")


def test_pointer_files_do_not_duplicate_agents_md():
    for name in ("CLAUDE.md", "GEMINI.md"):
        text = (ROOT / name).read_text(encoding="utf-8")
        assert len(text.splitlines()) < 15, \
            f"{name} should point at AGENTS.md, not copy it"
        assert "AGENTS.md" in text
