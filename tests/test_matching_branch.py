"""The branch of the other repository that a pull request is compared with."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from test_workflows import BASH

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "ci" / "matching_branch.sh"
pytestmark = pytest.mark.skipif(BASH is None, reason="no usable bash")


@pytest.fixture
def repository(tmp_path: Path) -> Path:
    def git(*args):
        subprocess.run(["git", "-C", tmp_path, "-c", "user.name=t", "-c", "user.email=t@t", *args],
                       check=True, capture_output=True)
    git("init", "-b", "develop")
    git("commit", "--allow-empty", "-m", "x")
    git("branch", "main")
    git("branch", "feat/both")
    return tmp_path


def resolve(repository, ref: str, branch: str) -> subprocess.CompletedProcess:
    return subprocess.run([BASH, SCRIPT, repository, ref, branch], capture_output=True, text=True)


@pytest.mark.parametrize("ref, branch, expected", [
    ("develop", "feat/both", "feat/both"),
    ("develop", "both", "develop"),       # a part of a branch name is no match
    ("develop", "feat/one-side", "develop"),
    ("develop", "main", "develop"),
    ("develop", "", "develop"),           # started by hand
    ("0a1b2c3", "feat/both", "0a1b2c3"),  # the side of the pull request
])
def test_revision(repository, ref, branch, expected):
    assert resolve(repository, ref, branch).stdout.strip() == expected


def test_a_failed_request_is_an_error(tmp_path):
    assert resolve(tmp_path / "missing", "develop", "feat/both").returncode != 0
