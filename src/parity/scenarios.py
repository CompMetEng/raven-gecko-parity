"""Cross-implementation behaviour tests.

A scenario is a directory holding a declaration (``scenario.yml``), a Python entry point
(``run.py``, exposing ``run(ctx) -> dict``) and a MATLAB entry point (``run.m``, returning a
struct). Both are handed the same inputs and both write their results to JSON in the same
shape; ``parity compare`` then diffs the two within a declared tolerance.

Name parity says the two toolboxes have the same functions. This says they still produce
the same numbers.
"""

from __future__ import annotations

import importlib.util
import json
import math
import os
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path

import yaml

RESULT_VERSION = 1


class ScenarioError(RuntimeError):
    """Raised when a scenario is malformed or cannot be executed."""


@dataclass(frozen=True)
class Tolerance:
    rel: float = 1e-6
    abs: float = 1e-9

    def close(self, left: float, right: float) -> bool:
        return math.isclose(left, right, rel_tol=self.rel, abs_tol=self.abs)


@dataclass(frozen=True)
class KnownDifference:
    """A documented difference between the two sides: one path and the value on each side.

    A side that does not have the path has the value None.
    """

    path: str
    python: object
    matlab: object
    why: str


@dataclass(frozen=True)
class Scenario:
    id: str
    pair: str
    description: str
    directory: Path
    inputs: dict
    entries: tuple[str, ...] = ()
    tolerance: Tolerance = field(default_factory=Tolerance)
    known_differences: tuple[KnownDifference, ...] = ()

    @property
    def python_entry(self) -> Path:
        return self.directory / "run.py"

    @property
    def matlab_entry(self) -> Path:
        """``<id>.m``, not ``run.m`` --- ``run`` is a MATLAB builtin, and a file per scenario
        named after the scenario keeps two scenarios from shadowing each other on the path."""
        return self.directory / f"{self.id}.m"


def load_scenario(directory: Path) -> Scenario:
    """Read one scenario directory."""
    spec_file = directory / "scenario.yml"
    if not spec_file.is_file():
        raise ScenarioError(f"no scenario.yml in {directory}")

    data = yaml.safe_load(spec_file.read_text(encoding="utf-8")) or {}
    tolerance = data.get("tolerance") or {}
    return Scenario(
        id=data.get("id", directory.name),
        pair=data.get("pair", ""),
        description=data.get("description", ""),
        directory=directory,
        inputs=data.get("inputs") or {},
        entries=tuple(data.get("entries") or ()),
        tolerance=Tolerance(
            rel=float(tolerance.get("rel", 1e-6)),
            abs=float(tolerance.get("abs", 1e-9)),
        ),
        known_differences=_known_differences(data.get("known_differences"), spec_file),
    )


_KNOWN_DIFFERENCE_KEYS = ("path", "python", "matlab", "why")


def _known_differences(items, spec_file: Path) -> tuple[KnownDifference, ...]:
    """Read the ``known_differences`` list of a scenario.yml; every key is required."""
    if not items:
        return ()
    if not isinstance(items, list):
        raise ScenarioError(f"{spec_file}: known_differences must be a list")
    known: list[KnownDifference] = []
    for item in items:
        if not isinstance(item, dict) or set(item) != set(_KNOWN_DIFFERENCE_KEYS):
            raise ScenarioError(
                f"{spec_file}: a known difference has the keys {', '.join(_KNOWN_DIFFERENCE_KEYS)}, not {item!r}"
            )
        if not str(item["why"] or "").strip():
            raise ScenarioError(f"{spec_file}: the known difference {item['path']!r} has no reason in 'why'")
        if item["path"] in {entry.path for entry in known}:
            raise ScenarioError(f"{spec_file}: the known difference {item['path']!r} is listed twice")
        known.append(KnownDifference(**item))
    return tuple(known)


def list_scenarios(root: Path, pair: str | None = None) -> list[Scenario]:
    """Every scenario under *root*, optionally filtered to one pair."""
    if not root.is_dir():
        return []
    found = [load_scenario(child) for child in sorted(root.iterdir()) if (child / "scenario.yml").is_file()]
    return [s for s in found if not pair or s.pair == pair]


_SOLVER_OVERRIDES = {
    "matlab_solver": "PARITY_MATLAB_SOLVER",
    "python_solver": "PARITY_PYTHON_SOLVER",
}


def build_context(scenario: Scenario, repo_root: Path, pair=None) -> dict:
    """The inputs handed identically to both implementations.

    PARITY_MATLAB_SOLVER and PARITY_PYTHON_SOLVER replace the ``matlab_solver`` and
    ``python_solver`` inputs of the scenarios that declare them.

    String inputs may use ``{scenario_dir}``, ``{repo_root}``, ``{matlab_repo}`` and
    ``{python_repo}`` placeholders, and bare relative paths resolve against the scenario
    directory. Both sides therefore read the same bytes off disk --- which matters more than
    it sounds: a scenario that quietly fed the two implementations different files would
    report differences that are nothing to do with the code.
    """
    substitutions = {
        "scenario_dir": scenario.directory.resolve().as_posix(),
        "repo_root": repo_root.resolve().as_posix(),
    }
    if pair is not None:
        substitutions["matlab_repo"] = pair.matlab.path.as_posix()
        substitutions["python_repo"] = pair.python.path.as_posix()

    resolved = {}
    for key, value in scenario.inputs.items():
        resolved[key] = _resolve_input(value, scenario.directory, substitutions)

    # A scenario that declares a solver for a side can be run on another one: the variable
    # replaces the declared name on that side and leaves scenarios without a declaration alone.
    for key, variable in _SOLVER_OVERRIDES.items():
        if key in resolved and os.environ.get(variable):
            resolved[key] = os.environ[variable]

    return {
        "scenario": scenario.id,
        "scenario_dir": substitutions["scenario_dir"],
        "repo_root": substitutions["repo_root"],
        "inputs": resolved,
    }


_INPUT_PLACEHOLDERS = ("matlab_repo", "python_repo", "scenario_dir")


def _resolve_input(value, scenario_dir: Path, substitutions: dict[str, str]):
    if not isinstance(value, str):
        return value

    built_as_path = False
    if "{" in value:
        try:
            expanded = value.format(**substitutions)
        except KeyError as exc:
            raise ScenarioError(f"unknown placeholder {exc} in scenario input {value!r}") from None
        # The placeholders of the code repositories and of the scenario folder name files
        # that exist; {repo_root} also names files the scenarios write, so it is not checked.
        built_as_path = any(f"{{{name}}}" in value for name in _INPUT_PLACEHOLDERS)
        value = expanded

    candidate = Path(value)
    if not candidate.is_absolute():
        candidate = scenario_dir / value
    if candidate.exists():
        # Native separators, not posix. Python accepts either, but RAVEN's
        # checkFileExistence decides whether a path is absolute with
        # regexpi(files,'^[a-z]\:\\') --- a drive letter followed by a
        # *backslash*. Handed "C:/Work/...", it concludes the path is relative
        # and prefixes the current directory, producing
        # "C:\somewhere\C:\Work\..." and a file-not-found. Everything else in
        # MATLAB accepts forward slashes, so this is worth an upstream fix, but
        # the harness should not depend on one.
        return str(candidate.resolve())

    if built_as_path:
        raise ScenarioError(f"scenario input {value!r} does not exist")

    # Not a path --- a number-as-string, an identifier, a flag.
    return value


def _canonical(value):
    """Reduce a result to JSON-safe primitives, without losing numeric precision."""
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        if math.isnan(value):
            return "NaN"
        if math.isinf(value):
            return "Infinity" if value > 0 else "-Infinity"
        return value
    if isinstance(value, dict):
        return {str(k): _canonical(v) for k, v in sorted(value.items(), key=lambda kv: str(kv[0]))}
    if isinstance(value, (list, tuple)):
        return [_canonical(v) for v in value]
    if hasattr(value, "tolist"):  # numpy arrays, pandas Series/Index
        return _canonical(value.tolist())
    if hasattr(value, "to_dict"):  # pandas DataFrame
        return _canonical(value.to_dict(orient="list"))
    return str(value)


def run_python(scenario: Scenario, repo_root: Path, pair=None) -> dict:
    """Execute a scenario's Python side in this interpreter."""
    entry = scenario.python_entry
    if not entry.is_file():
        raise ScenarioError(f"scenario {scenario.id} has no run.py")

    spec = importlib.util.spec_from_file_location(f"parity_scenario_{scenario.id}", entry)
    if spec is None or spec.loader is None:
        raise ScenarioError(f"cannot load {entry}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    if not hasattr(module, "run"):
        raise ScenarioError(f"{entry} defines no run(ctx) function")

    results = module.run(build_context(scenario, repo_root, pair))
    if not isinstance(results, dict):
        raise ScenarioError(f"{entry}: run(ctx) must return a dict of named results")

    return {
        "result_version": RESULT_VERSION,
        "scenario": scenario.id,
        "implementation": "python",
        "runtime": f"python {sys.version.split()[0]}",
        "results": _canonical(results),
    }


def matlab_output_file(scenario: Scenario) -> Path:
    """Where the MATLAB side leaves its result document."""
    return scenario.directory / ".matlab_result.json"


def prepare_matlab(scenario: Scenario, repo_root: Path, pair=None, guard: bool = False) -> str:
    """Write the scenario's context file and return the MATLAB statement to run.

    Split out of :func:`run_matlab` so the statement can be handed to something
    other than a subprocess. On GitHub-hosted runners it has to be: MATLAB is
    licensed for public repositories only through ``matlab-actions/run-command``,
    so a `matlab -batch` we spawn ourselves gets no licence and dies with
    ``License Manager Error -1``.
    """
    entry = scenario.matlab_entry
    if not entry.is_file():
        raise ScenarioError(f"scenario {scenario.id} has no {scenario.id}.m")

    context_file = scenario.directory / ".context.json"
    context_file.write_text(json.dumps(build_context(scenario, repo_root, pair), indent=2), encoding="utf-8")

    setup = f"{pair.matlab.setup_command}; " if pair is not None else ""
    statement = "addpath('{harness}'); {setup}parity_run('{directory}', '{context}', '{output}');".format(
        harness=(repo_root / "matlab").as_posix(),
        setup=setup,
        directory=scenario.directory.as_posix(),
        context=context_file.as_posix(),
        output=matlab_output_file(scenario).as_posix(),
    )
    if not guard:
        return statement
    # Several scenarios go into one script, because each MATLAB start is
    # expensive. Unguarded, the first one to error takes the rest of the run with
    # it, and they would be reported as "no result" with no way to tell that they
    # never got the chance. The missing result file still marks this one failed.
    return "try, {statement} catch parityErr, fprintf(2, 'parity: {sid} failed: %s{nl}', parityErr.message); end".format(
        statement=statement,
        sid=scenario.id,
        nl=r"\n",
    )


def collect_matlab(scenario: Scenario) -> dict:
    """Read the result document the MATLAB side wrote.

    Kept separate from running it so a run driven by `matlab-actions/run-command`
    --- or by a person sitting in the MATLAB IDE --- can be picked up the same
    way as one this tool spawned.
    """
    output_file = matlab_output_file(scenario)
    if not output_file.is_file():
        raise ScenarioError(
            f"no MATLAB result for {scenario.id} at {output_file}. Run the MATLAB "
            f"side first --- `parity prepare {scenario.id}` prints the statement."
        )
    return json.loads(output_file.read_text(encoding="utf-8"))


def run_matlab(scenario: Scenario, repo_root: Path, pair=None, matlab: str = "matlab") -> dict:
    """Execute a scenario's MATLAB side via ``matlab -batch``.

    For a local checkout with MATLAB on PATH. CI cannot use this --- see
    :func:`prepare_matlab`.
    """
    harness = repo_root / "matlab"
    command = prepare_matlab(scenario, repo_root, pair)
    output_file = matlab_output_file(scenario)
    try:
        completed = subprocess.run([matlab, "-batch", command], capture_output=True, text=True, check=False)
    except FileNotFoundError as exc:
        raise ScenarioError(
            f"{matlab!r} is not on PATH --- run the scenario from inside MATLAB instead:\n"
            f"    addpath('{harness.as_posix()}')\n"
            f"    parity_run('{scenario.directory.as_posix()}')"
        ) from exc

    if completed.returncode != 0 or not output_file.is_file():
        raise ScenarioError(
            f"MATLAB run of {scenario.id} failed (exit {completed.returncode}):\n"
            f"{completed.stdout.strip()}\n{completed.stderr.strip()}"
        )

    return collect_matlab(scenario)


@dataclass
class Difference:
    path: str
    left: object
    right: object
    note: str

    def format(self) -> str:
        return f"  {self.path}\n      {self.note}\n      left={self.left!r}  right={self.right!r}"


def compare_values(left, right, tolerance: Tolerance, path: str = "results") -> list[Difference]:
    """Structurally compare two result trees within *tolerance*."""
    if isinstance(left, bool) or isinstance(right, bool):
        # Checked before the numeric branch, and by type as well as value: in Python
        # ``True == 1``, so a flag on one side and a count on the other would otherwise
        # compare equal. That is a shape disagreement between the two harnesses, and the
        # whole point is to surface it.
        if isinstance(left, bool) != isinstance(right, bool):
            return [Difference(path, left, right, "one side is a boolean, the other is not")]
        return [] if left == right else [Difference(path, left, right, "boolean mismatch")]

    if isinstance(left, (int, float)) and isinstance(right, (int, float)):
        if not tolerance.close(float(left), float(right)):
            delta = abs(float(left) - float(right))
            return [Difference(path, left, right, f"numeric mismatch (|delta| = {delta:.6g})")]
        return []

    if isinstance(left, dict) and isinstance(right, dict):
        differences: list[Difference] = []
        for key in sorted(set(left) - set(right)):
            differences.append(Difference(f"{path}.{key}", left[key], None, "present on the left only"))
        for key in sorted(set(right) - set(left)):
            differences.append(Difference(f"{path}.{key}", None, right[key], "present on the right only"))
        for key in sorted(set(left) & set(right)):
            differences.extend(compare_values(left[key], right[key], tolerance, f"{path}.{key}"))
        return differences

    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            return [Difference(path, len(left), len(right), "length mismatch")]
        differences = []
        for index, (a, b) in enumerate(zip(left, right)):
            differences.extend(compare_values(a, b, tolerance, f"{path}[{index}]"))
        return differences

    if left != right:
        return [Difference(path, left, right, f"mismatch ({type(left).__name__} vs {type(right).__name__})")]
    return []


def compare_results(left: dict, right: dict, tolerance: Tolerance) -> list[Difference]:
    """Compare two result documents produced by :func:`run_python` / :func:`run_matlab`."""
    if left.get("scenario") != right.get("scenario"):
        return [
            Difference(
                "scenario",
                left.get("scenario"),
                right.get("scenario"),
                "these results are from different scenarios",
            )
        ]
    return compare_values(left.get("results"), right.get("results"), tolerance)


def apply_known_differences(
    differences: list[Difference], scenario: Scenario, left: str | None, right: str | None
) -> tuple[list[Difference], list[KnownDifference]]:
    """Separate the documented differences of a scenario from the others.

    *left* and *right* are the ``implementation`` of the two result documents. The list
    applies only when one is ``python`` and the other ``matlab``. Returns the open
    differences and the documented ones that occur with the documented values. A documented
    difference with other values, and one that no longer occurs, are open differences.
    """
    if {left, right} != {"python", "matlab"}:
        return differences, []

    found = {difference.path: difference for difference in differences}
    accepted: list[KnownDifference] = []
    missing: list[Difference] = []
    for known in scenario.known_differences:
        want_left, want_right = getattr(known, str(left)), getattr(known, str(right))
        difference = found.get(known.path)
        if difference is None:
            missing.append(
                Difference(
                    known.path,
                    want_left,
                    want_right,
                    "documented in known_differences and does not occur; remove the entry from scenario.yml",
                )
            )
        elif compare_values(want_left, _canonical(difference.left), scenario.tolerance) or compare_values(
            want_right, _canonical(difference.right), scenario.tolerance
        ):
            found[known.path] = Difference(
                difference.path,
                difference.left,
                difference.right,
                f"{difference.note}; known_differences has left={want_left!r}  right={want_right!r}",
            )
        else:
            accepted.append(known)
            del found[known.path]
    return list(found.values()) + missing, accepted


def write_result(document: dict, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path
