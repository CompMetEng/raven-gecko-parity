"""The nightly reports go to a branch of their own and leave develop alone."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "ci" / "nightly_branch.sh"

pytestmark = pytest.mark.skipif(
    shutil.which("bash") is None or shutil.which("git") is None, reason="needs bash and git"
)


def call(*command: str, cwd: Path) -> str:
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return done.stdout.strip()


def branch_script(cwd: Path, *arguments: str) -> str:
    return call("bash", str(SCRIPT), *arguments, cwd=cwd)


@pytest.fixture
def origin(tmp_path: Path) -> Path:
    """A bare repository with one commit on develop."""
    seed = tmp_path / "seed"
    seed.mkdir()
    call("git", "init", "-q", "-b", "develop", cwd=seed)
    (seed / "code.txt").write_text("code\n", encoding="utf-8")
    call("git", "add", ".", cwd=seed)
    call("git", "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-qm", "first", cwd=seed)
    bare = tmp_path / "origin.git"
    call("git", "clone", "-q", "--bare", str(seed), str(bare), cwd=tmp_path)
    return bare


def night(origin: Path, workdir: Path, name: str, text: str) -> str:
    """One run: a shallow clone, as the checkout action makes, that publishes one file."""
    call("git", "clone", "-q", "--depth", "1", "-b", "develop", origin.as_uri(), str(workdir), cwd=origin.parent)
    branch_script(workdir, "fetch", "nightly-results", "published")
    (workdir / "published" / name).write_text(text, encoding="utf-8")
    return branch_script(workdir, "publish", "nightly-results", "published", f"nightly: {name}")


def test_reports_accumulate_on_the_results_branch_only(origin: Path, tmp_path: Path):
    before = call("git", "rev-parse", "develop", cwd=origin)
    assert "pushed" in night(origin, tmp_path / "one", "report.md", "first\n")
    assert "pushed" in night(origin, tmp_path / "two", "gecko-report.md", "gecko\n")
    assert "pushed" in night(origin, tmp_path / "three", "report.md", "second\n")
    assert "nothing changed" in night(origin, tmp_path / "four", "report.md", "second\n")

    files = call("git", "ls-tree", "--name-only", "nightly-results", cwd=origin).split()
    assert files == ["gecko-report.md", "report.md"]
    assert call("git", "show", "nightly-results:report.md", cwd=origin) == "second"
    assert call("git", "rev-list", "--count", "nightly-results", cwd=origin) == "3"
    assert call("git", "rev-parse", "develop", cwd=origin) == before


def test_an_unreachable_origin_is_an_error_and_not_an_empty_history(origin: Path, tmp_path: Path):
    workdir = tmp_path / "work"
    call("git", "clone", "-q", origin.as_uri(), str(workdir), cwd=tmp_path)
    call("git", "remote", "set-url", "origin", str(tmp_path / "missing.git"), cwd=workdir)
    done = subprocess.run(
        ["bash", str(SCRIPT), "fetch", "nightly-results", "published"], cwd=workdir, capture_output=True, text=True
    )
    assert done.returncode != 0
    assert "cannot read the branches" in done.stderr


def test_a_run_on_another_branch_has_its_own_results_branch(tmp_path: Path):
    assert branch_script(tmp_path, "name", "develop") == "nightly-results"
    assert branch_script(tmp_path, "name", "ci/nightly-repair") == "nightly-results-ci-nightly-repair"
