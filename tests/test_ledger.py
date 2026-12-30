"""The ledger must be append-only in fact, not only by convention."""

import json

import pytest

from alkyl import Claim, Ledger, check
from alkyl.ledger import LedgerError
from alkyl.report import render_markdown, verify_ledger


@pytest.fixture
def session(tmp_path):
    path = tmp_path / "session.jsonl"
    ledger = Ledger.start(path, topic="test", agent="pytest")
    for payload in ({"reaction": "2 H2 + O2 -> 2 H2O"},
                    {"reaction": "CH4 + 2 O2 -> CO2 + 2 H2O"}):
        claim = Claim(kind="reaction_balance", payload=payload)
        ledger.record_claim(claim, check(claim))
    return path


def test_chain_is_intact_when_untouched(session):
    assert Ledger(session).check_chain()["intact"] is True


def test_editing_a_line_breaks_the_chain(session):
    lines = session.read_text().splitlines()
    entry = json.loads(lines[1])
    entry["body"]["claim"]["payload"]["reaction"] = "H2 + O2 -> H2O"
    lines[1] = json.dumps(entry, sort_keys=True, separators=(",", ":"))
    session.write_text("\n".join(lines) + "\n")
    chain = Ledger(session).check_chain()
    assert chain["intact"] is False
    assert chain["broken_at"] == 1


def test_deleting_a_line_breaks_the_chain(session):
    lines = session.read_text().splitlines()
    session.write_text("\n".join([lines[0], lines[2]]) + "\n")
    assert Ledger(session).check_chain()["intact"] is False


def test_starting_over_an_existing_ledger_is_refused(tmp_path):
    path = tmp_path / "s.jsonl"
    Ledger.start(path, topic="first")
    with pytest.raises(LedgerError):
        Ledger.start(path, topic="second")


def test_reading_a_missing_ledger_is_an_error(tmp_path):
    with pytest.raises(LedgerError):
        Ledger(tmp_path / "nope.jsonl").read()


def test_malformed_line_names_its_line_number(tmp_path):
    path = tmp_path / "s.jsonl"
    Ledger.start(path, topic="t")
    with path.open("a") as fh:
        fh.write("{not json}\n")
    with pytest.raises(LedgerError, match=":2"):
        Ledger(path).read()


# ── replay ─────────────────────────────────────────────────────────────────
def test_sound_ledger(session):
    cert = verify_ledger(session)
    assert cert.sound is True
    assert cert.counts["verified"] == 2


def test_refuted_claim_makes_the_ledger_unsound(tmp_path):
    path = tmp_path / "s.jsonl"
    ledger = Ledger.start(path, topic="t")
    claim = Claim(kind="reaction_balance", payload={"reaction": "CH4 + O2 -> CO2 + H2O"})
    ledger.record_claim(claim, check(claim))
    cert = verify_ledger(path)
    assert cert.sound is False
    assert len(cert.refuted) == 1


def test_a_doctored_verdict_shows_up_as_drift(tmp_path):
    """Rewriting a verdict to say 'verified' changes nothing on replay."""
    path = tmp_path / "s.jsonl"
    ledger = Ledger.start(path, topic="t")
    claim = Claim(kind="reaction_balance", payload={"reaction": "Fe + O2 -> Fe2O3"})
    ledger.record_claim(claim, check(claim))
    lines = path.read_text().splitlines()
    entry = json.loads(lines[1])
    entry["body"]["verdict"]["status"] = "verified"
    lines[1] = json.dumps(entry, sort_keys=True, separators=(",", ":"))
    path.write_text("\n".join(lines) + "\n")
    cert = verify_ledger(path)
    assert cert.drift and cert.drift[0]["on_replay"] == "refuted"
    assert cert.sound is False


def test_untraced_numbers_are_listed_but_still_sound(tmp_path):
    path = tmp_path / "s.jsonl"
    ledger = Ledger.start(path, topic="t")
    claim = Claim(kind="relation",
                  payload={"relation": "pic50", "IC50": "45 nM"},
                  support={"tier": "asserted"})
    ledger.record_claim(claim, check(claim))
    cert = verify_ledger(path)
    assert cert.sound is True        # the arithmetic holds
    assert cert.complete is False    # but nothing stands behind the number
    assert len(cert.untraceable) == 1


def test_markdown_report_mentions_the_outcome(session):
    text = render_markdown(verify_ledger(session))
    assert "Sound: yes" in text
    assert "chain: intact" in text
