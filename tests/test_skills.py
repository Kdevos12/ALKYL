"""Every skill must satisfy the Agent Skills specification (agentskills.io)."""

import re
from pathlib import Path

import pytest
import yaml

SKILLS = sorted((Path(__file__).parent.parent / "skills").glob("*/SKILL.md"))
NAME = re.compile(r"^[a-z0-9]+(-[a-z0-9]+)*$")
KNOWN_FIELDS = {"name", "description", "license", "compatibility", "metadata",
                "allowed-tools"}


def frontmatter(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    assert text.startswith("---\n"), f"{path}: no YAML frontmatter"
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def test_there_are_skills():
    assert len(SKILLS) >= 29


@pytest.mark.parametrize("path", SKILLS, ids=lambda p: p.parent.name)
def test_skill_frontmatter(path):
    data = frontmatter(path)
    unknown = set(data) - KNOWN_FIELDS
    assert not unknown, f"fields outside the specification: {sorted(unknown)}"

    name = data.get("name")
    assert name, "name is required"
    assert len(name) <= 64, "name is capped at 64 characters"
    assert NAME.match(name), ("name must be lowercase alphanumeric with single "
                              f"hyphens, got {name!r}")
    assert name == path.parent.name, "name must match the directory name"

    description = data.get("description", "")
    assert description, "description is required"
    assert len(description) <= 1024, (
        f"description is {len(description)} characters, capped at 1024")
    assert len(description) >= 40, "a description this short will not route well"

    if "metadata" in data:
        assert isinstance(data["metadata"], dict)
        assert all(isinstance(v, str) for v in data["metadata"].values()), \
            "metadata values must be strings"
    if "compatibility" in data:
        assert len(data["compatibility"]) <= 500


@pytest.mark.parametrize("path", SKILLS, ids=lambda p: p.parent.name)
def test_skill_body_is_not_oversized(path):
    lines = path.read_text(encoding="utf-8").count("\n")
    assert lines <= 500, (f"{lines} lines; the specification recommends under "
                          f"500, with the detail in references/")


@pytest.mark.parametrize("path", SKILLS, ids=lambda p: p.parent.name)
def test_referenced_files_exist(path):
    body = path.read_text(encoding="utf-8")
    for link in re.findall(r"\]\((references/[^)]+)\)", body):
        assert (path.parent / link).exists(), f"{path}: broken link to {link}"


def test_no_duplicate_skill_names():
    names = [frontmatter(p)["name"] for p in SKILLS]
    assert len(names) == len(set(names))
