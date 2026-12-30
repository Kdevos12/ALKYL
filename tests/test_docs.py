"""Documentation that drifts from the code is worse than none."""

from pathlib import Path

import pytest

from alkyl.checks import available_kinds
from alkyl.relations import relation_names

ROOT = Path(__file__).parent.parent
CLAIM_KINDS_DOC = ROOT / "skills/alkyl/references/claim-kinds.md"
SKILL_ROUTER = ROOT / "skills/alkyl/SKILL.md"


@pytest.mark.parametrize("name", relation_names())
def test_every_relation_is_documented(name):
    assert f"`{name}`" in CLAIM_KINDS_DOC.read_text(encoding="utf-8"), (
        f"relation {name!r} is not in claim-kinds.md")


@pytest.mark.parametrize("kind", available_kinds())
def test_every_claim_kind_is_documented(kind):
    assert kind in CLAIM_KINDS_DOC.read_text(encoding="utf-8"), (
        f"claim kind {kind!r} is not in claim-kinds.md")


def test_router_lists_every_domain_skill():
    router = SKILL_ROUTER.read_text(encoding="utf-8")
    missing = []
    for path in sorted((ROOT / "skills").glob("*/SKILL.md")):
        name = path.parent.name
        if name in ("alkyl",):
            continue
        if f"`{name}`" not in router:
            missing.append(name)
    assert not missing, f"skills absent from the alkyl router: {missing}"


def test_readme_install_commands_name_the_repository():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "Kdevos12/ALKYL" in readme


def test_no_emoji_in_shipped_markdown():
    """House rule from AGENTS.md, checked rather than hoped for."""
    offenders = []
    for path in list((ROOT / "skills").rglob("*.md")) + \
            [ROOT / "AGENTS.md", ROOT / "README.md"]:
        if not path.exists():
            continue
        for ch in path.read_text(encoding="utf-8"):
            if ord(ch) >= 0x1F000:
                offenders.append(f"{path.relative_to(ROOT)}: {ch!r}")
                break
    assert not offenders, offenders
