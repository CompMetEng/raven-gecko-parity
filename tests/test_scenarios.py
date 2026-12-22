"""Comparing results across two languages, where the traps are floats and shapes."""

from __future__ import annotations

from pathlib import Path

import pytest

from parity.scenarios import (
    ScenarioError,
    Tolerance,
    _canonical,
    apply_known_differences,
    build_context,
    compare_results,
    compare_values,
    load_scenario,
)

TIGHT = Tolerance(rel=1e-9, abs=1e-12)


def diff_paths(left, right, tolerance=TIGHT):
    return [d.path for d in compare_values(left, right, tolerance)]


def test_identical_results_match():
    assert not diff_paths({"a": [1, 2.0], "b": "x"}, {"a": [1, 2.0], "b": "x"})


def test_last_bit_float_noise_is_tolerated():
    """The two toolboxes sum the same coefficients in a different order."""
    assert not diff_paths({"v": -8.799999999999994}, {"v": -8.799999999999997})


def test_a_real_numeric_disagreement_is_reported():
    assert diff_paths({"v": 1.0}, {"v": 1.01}) == ["results.v"]


def test_zero_tolerance_still_admits_exact_equality():
    assert not diff_paths({"v": 2.0}, {"v": 2}, Tolerance(rel=0, abs=0))


def test_a_missing_key_is_located_by_name():
    assert diff_paths({"a": 1, "b": 2}, {"a": 1}) == ["results.b"]


def test_differences_are_reported_with_a_navigable_path():
    differences = compare_values({"outer": [{"inner": 1.0}]}, {"outer": [{"inner": 2.0}]}, TIGHT)
    assert differences[0].path == "results.outer[0].inner"


def test_a_length_mismatch_is_reported_once_not_per_element():
    assert diff_paths({"xs": [1, 2, 3]}, {"xs": [1]}) == ["results.xs"]


def test_booleans_are_not_compared_as_numbers():
    """Python's True == 1 would otherwise let a flag masquerade as a count."""
    assert diff_paths({"flag": True}, {"flag": 1}) == ["results.flag"]


def test_results_from_different_scenarios_refuse_to_compare():
    differences = compare_results(
        {"scenario": "a", "results": {}}, {"scenario": "b", "results": {}}, TIGHT
    )
    assert differences[0].path == "scenario"


def test_non_finite_floats_survive_json():
    assert _canonical({"a": float("nan"), "b": float("inf"), "c": float("-inf")}) == {
        "a": "NaN",
        "b": "Infinity",
        "c": "-Infinity",
    }


def test_canonical_form_sorts_keys():
    assert list(_canonical({"z": 1, "a": 2})) == ["a", "z"]


def write_scenario(tmp_path: Path, body: str) -> Path:
    directory = tmp_path / "demo"
    directory.mkdir()
    (directory / "scenario.yml").write_text(body, encoding="utf-8")
    return directory


def test_the_matlab_entry_is_named_after_the_scenario(tmp_path):
    """`run.m` would shadow a MATLAB builtin."""
    scenario = load_scenario(write_scenario(tmp_path, "id: demo\npair: fake\n"))
    assert scenario.matlab_entry.name == "demo.m"
    assert scenario.python_entry.name == "run.py"


def test_repo_placeholders_are_substituted(tmp_path, fake_pair):
    directory = write_scenario(tmp_path, "id: demo\npair: fake\ninputs:\n  where: '{matlab_repo}/core/addRxns.m'\n")
    context = build_context(load_scenario(directory), tmp_path, fake_pair)

    resolved = Path(context["inputs"]["where"])
    assert resolved.parts[-2:] == ("core", "addRxns.m")
    assert resolved.is_file(), "an existing path resolves to an absolute one"


def test_resolved_paths_use_native_separators(tmp_path, fake_pair):
    r"""RAVEN cannot read a Windows path written with forward slashes.

    ``checkFileExistence`` tests absoluteness with ``regexpi(files,'^[a-z]\:\\')``
    --- a drive letter followed by a *backslash*. Given ``C:/Work/...`` it
    concludes the path is relative, prefixes the working directory, and fails to
    find the file. Posix-style paths would therefore break every scenario on
    Windows, however valid they are everywhere else in MATLAB.
    """
    directory = write_scenario(
        tmp_path,
        "id: demo\npair: fake\ninputs:\n  where: '{matlab_repo}/core/addRxns.m'\n",
    )
    context = build_context(load_scenario(directory), tmp_path, fake_pair)

    assert context["inputs"]["where"] == str(Path(context["inputs"]["where"]))


def test_solver_variables_replace_only_declared_solvers(tmp_path, fake_pair, monkeypatch):
    directory = write_scenario(tmp_path, "id: demo\npair: fake\ninputs:\n  matlab_solver: gurobi\n")
    monkeypatch.setenv("PARITY_MATLAB_SOLVER", "glpk")
    monkeypatch.setenv("PARITY_PYTHON_SOLVER", "scipy")
    context = build_context(load_scenario(directory), tmp_path, fake_pair)

    assert context["inputs"] == {"matlab_solver": "glpk"}, "a side without a declared solver gets none"

    monkeypatch.delenv("PARITY_MATLAB_SOLVER")
    context = build_context(load_scenario(directory), tmp_path, fake_pair)
    assert context["inputs"]["matlab_solver"] == "gurobi"


def test_an_unknown_placeholder_is_an_error_not_a_silent_literal(tmp_path, fake_pair):
    directory = write_scenario(tmp_path, "id: demo\npair: fake\ninputs:\n  where: '{nonesuch}/x'\n")
    with pytest.raises(ScenarioError, match="nonesuch"):
        build_context(load_scenario(directory), tmp_path, fake_pair)


def test_a_missing_repository_path_is_an_error(tmp_path, fake_pair):
    directory = write_scenario(tmp_path, "id: demo\npair: fake\ninputs:\n  where: '{matlab_repo}/core/renamedAway.m'\n")
    with pytest.raises(ScenarioError, match="renamedAway.m"):
        build_context(load_scenario(directory), tmp_path, fake_pair)


def test_a_missing_scenario_folder_path_is_an_error(tmp_path, fake_pair):
    directory = write_scenario(tmp_path, "id: demo\npair: fake\ninputs:\n  where: '{scenario_dir}/absent.tsv'\n")
    with pytest.raises(ScenarioError, match="absent.tsv"):
        build_context(load_scenario(directory), tmp_path, fake_pair)


def test_an_output_path_under_the_repository_root_need_not_exist(tmp_path, fake_pair):
    directory = write_scenario(tmp_path, "id: demo\npair: fake\ninputs:\n  out: '{repo_root}/results/x.tsv'\n")
    context = build_context(load_scenario(directory), tmp_path, fake_pair)
    assert context["inputs"]["out"].endswith("x.tsv")


def test_non_path_inputs_pass_through_untouched(tmp_path, fake_pair):
    directory = write_scenario(tmp_path, "id: demo\npair: fake\ninputs:\n  seed: 42\n  mode: strict\n")
    context = build_context(load_scenario(directory), tmp_path, fake_pair)
    assert context["inputs"] == {"seed": 42, "mode": "strict"}


def test_check_lists_scenarios_whose_input_paths_are_missing(tmp_path, fake_pair):
    from parity.cli import _unresolved_scenario_inputs

    root = tmp_path / "scenarios"
    root.mkdir()
    for name, where in (("good", "{scenario_dir}/scenario.yml"), ("stale", "{matlab_repo}/core/renamedAway.m")):
        (root / name).mkdir()
        (root / name / "scenario.yml").write_text(
            f"id: {name}\npair: {fake_pair.name}\ninputs:\n  where: '{where}'\n", encoding="utf-8"
        )
    problems = _unresolved_scenario_inputs(tmp_path, fake_pair)
    assert len(problems) == 1
    assert problems[0].startswith("stale:") and "renamedAway.m" in problems[0]


KNOWN = """known_differences:
- {path: results.flag, python: true, matlab: false, why: intended}
- {path: results.only, python: 1.0, matlab: null, why: MATLAB has no such value}
"""


def open_and_accepted(directory: Path, python: dict, matlab: dict, sides=("python", "matlab")):
    scenario = load_scenario(directory)
    documents = {"python": python, "matlab": matlab}
    differences = compare_values(documents[sides[0]], documents[sides[1]], scenario.tolerance)
    found, accepted = apply_known_differences(differences, scenario, *sides)
    return [difference.path for difference in found], [known.path for known in accepted]


def test_documented_differences_are_accepted_from_either_side(tmp_path):
    directory = write_scenario(tmp_path, KNOWN)
    python, matlab = {"flag": True, "only": 1.0 + 1e-13, "x": 1}, {"flag": False, "x": 1}
    for sides in (("python", "matlab"), ("matlab", "python")):
        assert open_and_accepted(directory, python, matlab, sides) == ([], ["results.flag", "results.only"])


def test_an_undocumented_difference_stays_open(tmp_path):
    directory = write_scenario(tmp_path, KNOWN)
    found, _ = open_and_accepted(directory, {"flag": True, "only": 1.0, "x": 1}, {"flag": False, "x": 2})
    assert found == ["results.x"]


def test_a_documented_difference_with_another_value_is_open(tmp_path):
    directory = write_scenario(tmp_path, KNOWN)
    found, accepted = open_and_accepted(directory, {"flag": True, "only": 3.0}, {"flag": False})
    assert (found, accepted) == (["results.only"], ["results.flag"])


def test_a_documented_difference_that_is_gone_is_open(tmp_path):
    """Otherwise the list keeps entries that would hide the difference when it returns."""
    directory = write_scenario(tmp_path, KNOWN)
    found, accepted = open_and_accepted(directory, {"flag": True, "only": 1.0}, {"flag": True})
    assert (found, accepted) == (["results.flag"], ["results.only"])


def test_known_differences_do_not_apply_to_two_results_of_one_side(tmp_path):
    scenario = load_scenario(write_scenario(tmp_path, KNOWN))
    assert apply_known_differences([], scenario, "python", "python") == ([], [])


@pytest.mark.parametrize(
    "entry",
    [
        "{path: results.x, python: 1, matlab: 2}",
        "{path: results.x, python: 1, matlab: 2, why: ''}",
        "{path: results.x, python: 1, matlab: 2, why: a, extra: 1}",
        "{path: results.x, python: 1, matlab: 2, why: a}\n- {path: results.x, python: 1, matlab: 3, why: b}",
    ],
)
def test_an_incomplete_known_difference_is_an_error(tmp_path, entry):
    with pytest.raises(ScenarioError):
        load_scenario(write_scenario(tmp_path, f"known_differences:\n- {entry}\n"))
