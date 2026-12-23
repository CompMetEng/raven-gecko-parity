"""What the nightly writes down, and what it refuses to claim.

The one thing this report must never do is report a scenario that failed to run
as agreement. A missing result file means nobody knows the answer; printing
"MATCH" for it would turn a broken harness into a green light.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("nightly_report", ROOT / "scripts" / "nightly_report.py")
nightly_report = importlib.util.module_from_spec(_spec)
sys.modules["nightly_report"] = nightly_report
_spec.loader.exec_module(nightly_report)


@pytest.fixture
def workspace(tmp_path: Path, monkeypatch) -> Path:
    """A miniature parity root with one scenario and nothing else."""
    (tmp_path / "parity.toml").write_text(
        '[pairs.demo]\nledger = "ledgers/demo.yml"\n'
        '[pairs.demo.matlab]\nrepo = "org/DEMO"\nref = "develop3"\npath = "DEMO"\n'
        '[pairs.demo.python]\nrepo = "org/demopy"\npackage = "demopy"\npath = "demopy"\n',
        encoding="utf-8",
    )
    (tmp_path / "DEMO").mkdir()
    (tmp_path / "demopy").mkdir()
    scenario = tmp_path / "scenarios" / "demo_scenario"
    scenario.mkdir(parents=True)
    (scenario / "scenario.yml").write_text(
        "id: demo_scenario\npair: demo\ndescription: a scenario\n"
        "tolerance:\n  rel: 1.0e-9\n  abs: 1.0e-12\n",
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    return tmp_path


def result(workspace: Path, impl: str, value) -> None:
    path = workspace / "results" / impl / "demo_scenario.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps({"scenario": "demo_scenario", "implementation": impl, "results": {"x": value}}),
        encoding="utf-8",
    )


def run(workspace: Path, *extra: str) -> tuple[int, str]:
    code = nightly_report.main(
        ["--pair", "demo", "--state", "published/state.json", "--report", "published/report.md", *extra]
    )
    return code, (workspace / "published" / "report.md").read_text(encoding="utf-8")


def test_agreement_is_reported_and_exits_clean(workspace: Path):
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 1.0)
    code, report = run(workspace)
    assert code == 0
    assert "| `demo_scenario` | MATCH |" in report


def test_a_scenario_that_never_ran_is_an_error_not_a_match(workspace: Path):
    result(workspace, "python", 1.0)  # MATLAB side never produced anything
    code, report = run(workspace)
    assert code == 1
    assert "| `demo_scenario` | ERROR | no result from matlab |" in report
    assert "MATCH" not in report


def test_differences_are_quoted_in_the_report(workspace: Path):
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 2.0)
    code, report = run(workspace)
    assert code == 1
    assert "| `demo_scenario` | DIFFER | 1 difference(s) |" in report
    assert "results.x" in report


def test_state_records_the_revisions_the_next_run_compares_against(workspace: Path):
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 1.0)
    run(workspace, "--sha", "demo.matlab=abc", "--sha", "demo.python=def")

    state = json.loads((workspace / "published" / "state.json").read_text(encoding="utf-8"))
    assert state["revisions"] == {"demo.matlab": "abc", "demo.python": "def"}
    assert state["verdicts"] == {"demo_scenario": "MATCH"}


def test_the_report_names_the_branch_as_well_as_the_sha(workspace: Path):
    """A sha alone does not tell a reader which branch was compared."""
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 1.0)
    _, report = run(workspace, "--sha", "demo.matlab=0123456789abcdef")
    assert "org/DEMO @ `develop3` &mdash; `0123456789ab`" in report


def test_a_documented_difference_is_a_match_that_the_report_names(workspace: Path):
    spec = workspace / "scenarios" / "demo_scenario" / "scenario.yml"
    spec.write_text(
        spec.read_text(encoding="utf-8")
        + "known_differences:\n- {path: results.x, python: 1.0, matlab: 2.0, why: intended}\n",
        encoding="utf-8",
    )
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 2.0)
    code, report = run(workspace)
    assert code == 0
    assert "| `demo_scenario` | MATCH | 1 documented difference(s) |" in report

    result(workspace, "matlab", 3.0)
    code, report = run(workspace)
    assert code == 1
    assert "| `demo_scenario` | DIFFER |" in report


def test_the_state_keeps_the_last_run_in_which_everything_matched(workspace: Path):
    def state() -> dict:
        return json.loads((workspace / "published" / "state.json").read_text(encoding="utf-8"))

    result(workspace, "python", 1.0)
    result(workspace, "matlab", 1.0)
    run(workspace, "--stamp", "2026-01-01", "--sha", "demo.matlab=abc", "--run-url", "url1")
    result(workspace, "matlab", 2.0)
    run(workspace, "--stamp", "2026-01-02", "--sha", "demo.matlab=def", "--run-url", "url2")

    assert state()["last_pass"] == {"date": "2026-01-01", "revisions": {"demo.matlab": "abc"}}
    assert state()["run"] == "url2"


def test_a_run_of_one_scenario_reports_only_that_one(workspace: Path):
    other = workspace / "scenarios" / "other_scenario"
    other.mkdir()
    (other / "scenario.yml").write_text("id: other_scenario\npair: demo\n", encoding="utf-8")
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 1.0)

    assert run(workspace)[0] == 1
    code, report = run(workspace, "--scenario", "demo_scenario")
    assert code == 0
    assert "other_scenario" not in report


def test_an_unknown_scenario_is_not_a_pass(workspace: Path):
    assert run(workspace, "--scenario", "typing_error")[0] == 1


def test_ledger_errors_are_listed_and_do_not_fail_the_run(workspace: Path, monkeypatch):
    from types import SimpleNamespace

    finding = SimpleNamespace(kind="uncovered", subject="newFunction", message="has no ledger entry")
    monkeypatch.setattr(nightly_report, "run_check", lambda pair: SimpleNamespace(errors=[finding]))
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 1.0)
    code, report = run(workspace, "--ledger")
    assert code == 0
    assert "- uncovered: `newFunction`: has no ledger entry" in report


def test_a_title_replaces_the_heading_of_the_published_report(workspace: Path):
    """The revisions of a pull request are not the tip of the branch in parity.toml."""
    result(workspace, "python", 1.0)
    result(workspace, "matlab", 1.0)
    _, report = run(workspace, "--title", "Pull request", "--sha", "demo.matlab=abcdef1234567890")
    assert report.startswith("# Pull request\n")
    assert "nightly" not in report
    assert "- org/DEMO `abcdef123456`" in report
