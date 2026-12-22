"""Open, update or close the GitHub issue about the nightly comparison of the raven pair.

One issue is open while the nightly fails. It names the scenarios that differ or have no
result, the revisions compared, and the commits since the last run in which every scenario
matched. Its text is replaced after each run, a comment is added only when the list of
failing scenarios changes, and it is closed when every scenario matches again. A run that did
not finish counts as a failure, so a broken workflow is reported too.

Run by the ``issue`` job of ``nightly.yml``::

    python scripts/nightly_issue.py --state published/state.json --run-url <url> \
        --conclusion <result of the compare job> --report-url <url> [--dry-run]

It uses the ``gh`` command line, which reads the repository and the token from the
environment.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from parity.config import load_config  # noqa: E402

TITLE = "The nightly comparison of RAVEN and raven-toolbox fails"
LABEL = "raven"
PAIR = "raven"
# Identifies the issue and holds the failing scenarios of the last run.
MARKER = re.compile(r"<!-- nightly-raven: (\[.*?\]) -->")


def failing_scenarios(state: dict, run_url: str) -> dict[str, str] | None:
    """Scenario id to verdict for every scenario that does not match; None without a verdict.

    The state file of an earlier run stays in place when a run stops before its report, so
    the run it names is compared with this one.
    """
    if not state or state.get("run") != run_url:
        return None
    return {key: value for key, value in state.get("verdicts", {}).items() if value != "MATCH"}


def render_body(state: dict, run_url: str, conclusion: str, report_url: str, repos: dict[str, str]) -> str:
    """Text of the issue for a run that failed."""
    failing = failing_scenarios(state, run_url)
    lines = [f"The [last nightly run]({run_url}) of the raven pair failed."]
    if failing is None:
        lines += ["", f"The run did not finish (result of the job: {conclusion}), so there are no verdicts."]
    elif failing:
        lines += [
            "",
            f"{len(failing)} of {len(state['verdicts'])} scenarios do not match. "
            f"The differences are in the [report]({report_url}).",
            "",
            "| Scenario | Result |",
            "|---|---|",
            *(f"| `{key}` | {value} |" for key, value in sorted(failing.items())),
        ]
    else:
        lines += ["", f"Every scenario matches, but the job did not succeed (result: {conclusion})."]

    last_pass = state.get("last_pass") or {}
    before = last_pass.get("revisions", {})
    now = state.get("revisions", {}) if failing is not None else {}
    if last_pass:
        lines += ["", f"Every scenario matched last on {last_pass.get('date') or 'an unknown date'}."]
    for key, repo in sorted(repos.items()):
        old, new = before.get(key), now.get(key)
        if old and new and old != new:
            lines.append(
                f"- {repo}: [commits since then](https://github.com/{repo}/compare/{old}...{new}), now at `{new[:12]}`"
            )
        elif new:
            lines.append(f"- {repo}: `{new[:12]}`" + (", no change since then" if old == new else ""))
    lines += [
        "",
        "A difference that is intended is listed under `known_differences` in the `scenario.yml` of the scenario. "
        "The `nightly` workflow replaces this text after each run and closes the issue when every scenario matches.",
        "",
        f"<!-- nightly-raven: {json.dumps(sorted(failing or {}))} -->",
    ]
    return "\n".join(lines) + "\n"


def plan(
    state: dict, run_url: str, conclusion: str, report_url: str, repos: dict[str, str], issue: dict | None
) -> list[list[str]]:
    """The ``gh`` commands for this run; *issue* is the open issue (number and body) or None."""
    failing = failing_scenarios(state, run_url)
    if failing == {} and conclusion == "success":
        if issue is None:
            return []
        comment = f"Every scenario matches in the [run of {state['last_pass']['date']}]({run_url})."
        return [["issue", "close", str(issue["number"]), "--comment", comment]]

    body = render_body(state, run_url, conclusion, report_url, repos)
    if issue is None:
        return [["issue", "create", "--title", TITLE, "--label", LABEL, "--body", body]]

    commands = [["issue", "edit", str(issue["number"]), "--body", body]]
    marker = MARKER.search(issue["body"])
    before = set(json.loads(marker.group(1))) if marker else set()
    if failing is not None and set(failing) != before:
        added, gone = sorted(set(failing) - before), sorted(before - set(failing))
        parts = []
        if added:
            parts.append("New: " + ", ".join(f"`{key}`" for key in added) + ".")
        if gone:
            parts.append("Matching again: " + ", ".join(f"`{key}`" for key in gone) + ".")
        commands.append(
            ["issue", "comment", str(issue["number"]), "--body", " ".join(parts) + f" ([run]({run_url}))"]
        )
    return commands


def open_issue() -> dict | None:
    """The open issue that this script wrote, found by the marker in its text."""
    listed = subprocess.run(
        ["gh", "issue", "list", "--state", "open", "--label", LABEL, "--limit", "200", "--json", "number,body"],
        check=True,
        capture_output=True,
        text=True,
    )
    found = [issue for issue in json.loads(listed.stdout) if MARKER.search(issue["body"])]
    return min(found, key=lambda issue: issue["number"]) if found else None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--state", required=True, help="state file of the raven pair; may be absent")
    parser.add_argument("--run-url", required=True)
    parser.add_argument("--conclusion", required=True, help="result of the compare job of the raven pair")
    parser.add_argument("--report-url", required=True)
    parser.add_argument("--dry-run", action="store_true", help="print the gh commands and change nothing")
    args = parser.parse_args(argv)

    path = Path(args.state)
    state = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
    pair = load_config().pair(PAIR)
    repos = {f"{PAIR}.matlab": pair.matlab.repo, f"{PAIR}.python": pair.python.repo}

    commands = plan(state, args.run_url, args.conclusion or "unknown", args.report_url, repos, open_issue())
    if not commands:
        print("every scenario matches and no issue is open")
    for command in commands:
        print("gh " + " ".join(command[:3]))
        if args.dry_run:
            print("\n".join(command[3:]))
        else:
            subprocess.run(["gh", *command], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
