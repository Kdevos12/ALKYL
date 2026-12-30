"""The CLI is an agent's interface, so its contract is its exit codes and JSON."""

import json
import subprocess
import sys

import pytest

from alkyl.cli import EXIT_OK, EXIT_REFUTED, EXIT_UNDECIDED, main


def run(args, capsys):
    code = main(args)
    out = capsys.readouterr().out
    return code, out


def test_doctor_reports_what_is_degraded(capsys):
    code, out = run(["doctor"], capsys)
    data = json.loads(out)
    assert code == EXIT_OK
    assert data["kernel_version"]
    assert "rdkit" in data["optional_dependencies"]


def test_balanced_reaction_exits_zero(capsys):
    code, out = run(["balance", "2 H2 + O2 -> 2 H2O"], capsys)
    assert code == EXIT_OK
    assert json.loads(out)["verdict"]["status"] == "verified"


def test_unbalanced_reaction_exits_one(capsys):
    code, _ = run(["balance", "H2 + O2 -> H2O"], capsys)
    assert code == EXIT_REFUTED


def test_undecidable_exits_two(capsys):
    code, _ = run(["relation", "gibbs", "dG=-32 kJ/mol"], capsys)
    assert code == EXIT_UNDECIDED


def test_relation_key_values(capsys):
    code, out = run(["relation", "gibbs", "dH=-45 kJ/mol",
                     "dS=-41.9 J/(mol*K)"], capsys)
    assert code == EXIT_OK
    assert json.loads(out)["verdict"]["data"]["derived"] is True


def test_malformed_key_value_is_reported(capsys):
    with pytest.raises(SystemExit):
        main(["relation", "gibbs", "dH"])


def test_session_and_verify_round_trip(tmp_path, capsys):
    ledger = str(tmp_path / "s.jsonl")
    assert run(["session", "start", "--topic", "t", "--ledger", ledger],
               capsys)[0] == EXIT_OK
    assert run(["balance", "2 H2 + O2 -> 2 H2O", "--ledger", ledger],
               capsys)[0] == EXIT_OK
    code, out = run(["verify", ledger], capsys)
    assert code == EXIT_OK
    assert json.loads(out)["sound"] is True


def test_verify_fails_on_a_refuted_claim(tmp_path, capsys):
    ledger = str(tmp_path / "s.jsonl")
    run(["session", "start", "--topic", "t", "--ledger", ledger], capsys)
    run(["balance", "Fe + O2 -> Fe2O3", "--ledger", ledger], capsys)
    assert run(["verify", ledger], capsys)[0] == EXIT_REFUTED


def test_strict_fails_on_untraced_numbers(tmp_path, capsys):
    ledger = str(tmp_path / "s.jsonl")
    run(["session", "start", "--topic", "t", "--ledger", ledger], capsys)
    run(["relation", "pic50", "IC50=45 nM", "--ledger", ledger], capsys)
    assert run(["verify", ledger], capsys)[0] == EXIT_OK
    assert run(["verify", ledger, "--strict"], capsys)[0] == EXIT_UNDECIDED


def test_tools_are_bundled(capsys):
    code, out = run(["tools"], capsys)
    tools = json.loads(out)["tools"]
    assert code == EXIT_OK
    assert "chem_props" in tools and len(tools) >= 20


def test_unknown_tool_is_reported(capsys):
    code, out = run(["run", "chem_nonexistent"], capsys)
    assert code == EXIT_UNDECIDED
    assert "available" in json.loads(out)


@pytest.mark.rdkit
def test_bundled_tool_runs_and_prints_json():
    proc = subprocess.run(
        [sys.executable, "-m", "alkyl.cli", "run", "chem_props",
         "--smiles", "CCO", "--lipinski"],
        capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr
    assert json.loads(proc.stdout)


def test_errors_surface_as_json_not_tracebacks(capsys):
    code, out = run(["verify", "/nonexistent/ledger.jsonl"], capsys)
    assert code == EXIT_UNDECIDED
    assert "error" in json.loads(out)
