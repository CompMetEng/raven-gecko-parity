"""The generated models and the rules that ``parity fuzz`` judges them by, without either toolbox."""

from __future__ import annotations

import json

import pytest

from parity.fuzz import FUNCTIONS, _reactions, _same_rule, generate, judge, to_json

MODEL = {
    "id": "g0", "minimise": False,
    "mets": [{"id": "a", "name": "A", "comp": "c"}],
    "rxns": [
        {"id": "IN", "mets": ["a"], "coefs": [1], "lb": 0, "ub": 5, "c": 0, "rule": "G1"},
        {"id": "OUT", "mets": ["a"], "coefs": [-1], "lb": 0, "ub": 9, "c": 1, "rule": ""},
    ],
}


def changed(**values) -> dict:
    """The reactions of MODEL, with *values* set on OUT."""
    return _reactions([MODEL["rxns"][0], {**MODEL["rxns"][1], **values}])


def test_a_seed_gives_the_same_model():
    assert generate(7) == generate(7) != generate(8)


def test_infinite_bounds_are_written_as_text():
    bounds = {r[side] for m in json.loads(to_json([generate(i) for i in range(50)]))
              for r in m["rxns"] for side in ("lb", "ub")}
    assert {"inf", "-inf"} <= bounds and all(isinstance(b, str) for b in bounds)


@pytest.mark.parametrize("values, text", [
    ({"ub": 8}, "upper bound"), ({"c": 2}, "objective coefficient"),
    ({"coefs": [-2]}, "stoichiometry"), ({"rule": "G2"}, "gene rule"), ({"id": "X"}, "only in Python"),
])
def test_a_difference_between_the_sides_is_reported(values, text):
    assert text in judge(MODEL, "contractModel", changed(), [], changed(**values))


def test_an_error_on_one_side_is_reported():
    assert "MATLAB raises" in judge(MODEL, "sortModel", changed(), [], "an error")
    assert "Python raises" in judge(MODEL, "sortModel", "an error", [], changed())
    assert "both sides raise" in judge(MODEL, "sortModel", "an error", [], "an error")


def test_a_changed_optimum_is_reported_when_both_sides_agree():
    pytest.importorskip("scipy")
    both = changed(ub=1)
    assert judge(MODEL, "contractModel", both, [], both) is None  # has no rule for the optimum
    assert "change the optimum" in judge(MODEL, "convertToIrrev", both, [], both)


def test_a_loop_that_cancels_keeps_its_part_of_the_optimum():
    pytest.importorskip("scipy")
    rest = {"IN": changed()["IN"]}
    model = {**MODEL, "rxns": [*MODEL["rxns"],
                               {**MODEL["rxns"][1], "id": "BACK", "coefs": [1], "c": 0, "ub": 3}]}
    after = {**rest, "IN": (rest["IN"][0], 0.0, 0.0, 0.0, "G1")}
    # OUT can reach 8 in the model (IN 5 and BACK 3), and 3 in the loop alone
    assert "change the optimum" in judge(model, "mergeLinear", after, [{"OUT", "BACK"}], after)
    model["rxns"][0] = {**MODEL["rxns"][0], "ub": 0}
    assert judge(model, "mergeLinear", after, [{"OUT", "BACK"}], after) is None


def test_python_may_refuse_a_model_without_a_solution():
    pytest.importorskip("scipy")
    impossible = {**MODEL, "rxns": [MODEL["rxns"][0], {**MODEL["rxns"][1], "lb": 7}]}
    crossed = changed(lb=7, ub=5)
    assert judge(impossible, "mergeLinear", "ValueError: bounds", [], crossed) is None
    assert "Python raises" in judge(impossible, "contractModel", "ValueError: bounds", [], crossed)
    assert "Python raises" in judge(MODEL, "mergeLinear", "ValueError: bounds", [], changed())


def test_gene_rules_are_compared_by_their_meaning():
    assert _same_rule("G4 or (G4 and G5)", "G4")
    assert _same_rule("(G1 or G2) and G3", "(G1 and G3) or (G2 and G3)")
    assert not _same_rule("G1 and G2", "G1 or G2")
    assert not _same_rule("", "G1")
    assert not _same_rule("or G1", "G1")


def test_every_function_has_a_rule():
    assert all(isinstance(kept, bool) and text for kept, text in FUNCTIONS.values())
