"""The issue that the nightly keeps: one, only while the raven pair fails."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("nightly_issue", ROOT / "scripts" / "nightly_issue.py")
nightly_issue = importlib.util.module_from_spec(_spec)
sys.modules["nightly_issue"] = nightly_issue
_spec.loader.exec_module(nightly_issue)

RUN = "https://example.org/run/2"
REPOS = {"raven.matlab": "org/RAVEN", "raven.python": "org/toolbox"}


def state(**verdicts: str) -> dict:
    return {
        "run": RUN,
        "last_pass": {"date": "2026-01-01", "revisions": {"raven.matlab": "a" * 40, "raven.python": "c" * 40}},
        "revisions": {"raven.matlab": "b" * 40, "raven.python": "c" * 40},
        "verdicts": verdicts,
    }


def plan(state: dict, conclusion: str = "failure", issue: dict | None = None) -> list[list[str]]:
    return nightly_issue.plan(state, RUN, conclusion, "https://example.org/report", REPOS, issue)


def issue_after(state: dict) -> dict:
    return {"number": 7, "body": plan(state)[0][-1]}


def test_a_failure_opens_an_issue_with_scenarios_and_commits():
    [command] = plan(state(one="DIFFER", two="MATCH", three="ERROR"))
    body = command[-1]
    assert command[:2] == ["issue", "create"]
    assert "2 of 3 scenarios do not match" in body
    assert "| `one` | DIFFER |" in body and "| `three` | ERROR |" in body and "`two`" not in body
    assert f"https://github.com/org/RAVEN/compare/{'a' * 40}...{'b' * 40}" in body
    assert "org/toolbox: `cccccccccccc`, no change since then" in body
    assert "matched last on 2026-01-01" in body


def test_the_same_failure_updates_the_text_without_a_comment():
    issue = issue_after(state(one="DIFFER"))
    commands = plan(state(one="DIFFER"), issue=issue)
    assert [command[:3] for command in commands] == [["issue", "edit", "7"]]


def test_another_list_of_failures_adds_a_comment():
    issue = issue_after(state(one="DIFFER"))
    commands = plan(state(one="MATCH", two="ERROR"), issue=issue)
    assert [command[1] for command in commands] == ["edit", "comment"]
    assert "New: `two`." in commands[1][-1] and "Matching again: `one`." in commands[1][-1]


def test_a_full_match_closes_the_issue_and_is_silent_without_one():
    clean = state(one="MATCH")
    [command] = plan(clean, "success", issue_after(state(one="DIFFER")))
    assert command[:3] == ["issue", "close", "7"]
    assert plan(clean, "success") == []


def test_a_run_without_a_report_is_a_failure():
    """The state of an earlier run, or none, says nothing about this run."""
    earlier = {**state(one="MATCH"), "run": "https://example.org/run/1"}
    for unfinished in (earlier, {}):
        [command] = plan(unfinished, "cancelled")
        assert "did not finish (result of the job: cancelled)" in command[-1]


def test_an_unfinished_run_does_not_say_that_scenarios_match_again():
    commands = plan({}, "cancelled", issue_after(state(one="DIFFER")))
    assert [command[1] for command in commands] == ["edit"]


def test_a_failure_after_the_comparison_is_reported():
    [command] = plan(state(one="MATCH"), "failure")
    assert "Every scenario matches, but the job did not succeed" in command[-1]
