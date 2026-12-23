"""Generated models: run six functions of the raven pair on random small models and compare them.

The models come from a seed, so a report can be repeated. Each function has one rule for a
model (:data:`FUNCTIONS`). A report is a difference from that rule and needs a person to judge
it: it can be an error in one toolbox, or a case for which the rule has to be extended.

The generator writes plain data and needs neither toolbox. The Python side needs raven_toolbox.
"""

from __future__ import annotations

import json
import math
import random
import subprocess
import warnings
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from parity.scenarios import ScenarioError

INF = math.inf
#: Gene that ``removeGenes`` removes.
REMOVED_GENE = "G1"
GENES = ("G1", "G2", "G3", "G4", "G5")
RULES = ("", "G1", "G1 and G2", "G3 or G1", "(G1 or G2) and G3", "G4 or (G4 and G5)")
#: Bounds and their weights: forward, reversible, backward only, forced, narrow and infinite.
BOUNDS = {
    (0, 1000): 12, (-1000, 1000): 12, (-1000, 0): 3, (-7.5, 3): 3, (2, 5): 1, (-5, -1): 1,
    (0, 2000): 1, (-INF, INF): 1, (0, INF): 1, (1500, 2500): 0.3,
}

#: MATLAB function: (does it keep the optimum, the rule in words).
FUNCTIONS = {
    "convertToIrrev": (True, "same reactions, optimum kept"),
    "sortModel": (True, "with sortReversible: same reactions, optimum kept"),
    "expandModel": (False, "same reactions"),
    "contractModel": (False, "same reactions: widest bounds, largest objective coefficient"),
    "mergeLinear": (True, "same reactions, optimum kept with that of the loops that cancel; "
                          "Python refuses a model without a solution"),
    "removeGenes": (False, "same reactions"),
}


def generate(seed: int) -> dict:
    """A model with 3 to 7 metabolites in one or two compartments and 4 to 13 reactions."""
    rng = random.Random(seed)
    mets = []
    for i in range(rng.randint(3, 7)):
        for comp in ("c",) if rng.random() < 0.7 else ("c", "e"):
            mets.append({"id": f"m{i}_{comp}", "name": f"M{i}", "comp": comp})
    rxns = []
    for j in range(rng.randint(4, 12)):
        used = rng.sample(mets, min(rng.choice((1, 1, 2, 2, 2, 3)), len(mets)))
        lb, ub = rng.choices(list(BOUNDS), list(BOUNDS.values()))[0]
        rxns.append({
            "id": f"R{j}", "mets": [m["id"] for m in used],
            "coefs": [rng.choice((-1, 1, 1, -1, 2, -2, 0.5)) for _ in used],
            "lb": lb, "ub": ub, "c": 0, "rule": rng.choice(RULES),
        })
    if rng.random() < 0.5:  # a duplicate, in the same or in the opposite direction
        source, sign = rng.choice(rxns), rng.choice((1, -1))
        lb, ub = rng.choice(((source["lb"], source["ub"]), (-source["ub"], -source["lb"]), (-3, 8)))
        rxns.append({**source, "id": "DUP", "coefs": [sign * c for c in source["coefs"]],
                     "lb": lb, "ub": ub, "rule": "G5"})
    for rxn in rng.sample(rxns, rng.choice((1, 1, 2))):
        rxn["c"] = rng.choice((1, 1, -1, 2))
    # The coefficients are for maximisation; Python writes them as a minimised objective here.
    return {"id": f"g{seed}", "mets": mets, "rxns": rxns, "minimise": rng.random() < 0.15}


def to_json(models: list[dict]) -> str:
    """The models for MATLAB, with the bounds as text because JSON has no infinity."""
    return json.dumps([
        {**m, "genes": GENES,
         "rxns": [{**r, "lb": str(r["lb"]), "ub": str(r["ub"])} for r in m["rxns"]]}
        for m in models
    ])


def _reactions(items) -> dict:
    """``{id: (stoichiometry, lb, ub, c, rule)}`` from reactions as :func:`generate` writes them."""
    return {
        r["id"]: ({m: float(c) for m, c in zip(r["mets"], r["coefs"], strict=True) if c},
                  float(r["lb"]), float(r["ub"]), float(r["c"]), r["rule"])
        for r in items
    }


def optimum(reactions: dict) -> tuple:
    """``("optimal", value)``, ``("infeasible",)`` or ``("unbounded",)`` of the maximisation."""
    import numpy as np
    from scipy.optimize import linprog

    if not reactions:
        return ("optimal", 0.0)
    rows = {m: i for i, m in enumerate(sorted({m for r in reactions.values() for m in r[0]}))}
    stoich = np.zeros((len(rows), len(reactions)))
    for j, rxn in enumerate(reactions.values()):
        for met, coef in rxn[0].items():
            stoich[rows[met], j] = coef
    if any(r[1] > r[2] for r in reactions.values()):
        return ("infeasible",)
    solution = linprog(
        [-r[3] for r in reactions.values()], A_eq=stoich if rows else None,
        b_eq=np.zeros(len(rows)) if rows else None, bounds=[(r[1], r[2]) for r in reactions.values()],
    )
    if solution.status == 0:
        return ("optimal", -float(solution.fun))
    status = {2: "infeasible", 3: "unbounded"}.get(solution.status)
    if status is None:
        raise ScenarioError(f"the LP of a generated model was not solved: {solution.message}")
    return (status,)


def _same_optimum(a: tuple, b: tuple) -> bool:
    if a[0] != b[0]:
        return False
    return a[0] != "optimal" or math.isclose(a[1], b[1], rel_tol=1e-4, abs_tol=1e-4)


def _sum_optima(parts: list[tuple]) -> tuple:
    """The optimum of independent parts of a model."""
    for status in ("infeasible", "unbounded"):
        if any(p[0] == status for p in parts):
            return (status,)
    return ("optimal", sum(p[1] for p in parts))


def _build(spec: dict):
    import cobra

    model = cobra.Model(spec["id"])
    mets = {m["id"]: cobra.Metabolite(m["id"], name=m["name"], compartment=m["comp"], formula="C")
            for m in spec["mets"]}
    model.add_metabolites(list(mets.values()))
    model.genes += [cobra.Gene(g) for g in GENES]
    rxns = []
    for r in spec["rxns"]:
        rxn = cobra.Reaction(r["id"], name=r["id"], lower_bound=r["lb"], upper_bound=r["ub"])
        rxn.add_metabolites({mets[m]: c for m, c in zip(r["mets"], r["coefs"], strict=True)})
        rxn.gene_reaction_rule = r["rule"]
        rxns.append(rxn)
    model.add_reactions(rxns)
    sign = -1 if spec["minimise"] else 1
    model.objective = {model.reactions.get_by_id(r["id"]): sign * r["c"] for r in spec["rxns"] if r["c"]}
    model.objective_direction = "min" if spec["minimise"] else "max"
    return model


def _dump(model) -> dict:
    sign = 1 if model.objective_direction == "max" else -1
    return {
        r.id: ({m.id: float(c) for m, c in r.metabolites.items() if c}, float(r.lower_bound),
               float(r.upper_bound), sign * float(r.objective_coefficient), r.gene_reaction_rule)
        for r in model.reactions
    }


def run_python(spec: dict, function: str) -> tuple[dict | str, list[set[str]]]:
    """The reactions after *function*, or the text of its error, and the loops that it removed.

    A loop is a group of reactions that ``merge_linear`` merged into one without metabolites.
    """
    from raven_toolbox import manipulation
    from raven_toolbox.init import merge_linear
    from raven_toolbox.utils import sort_model

    model, loops = _build(spec), []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            if function == "mergeLinear":
                model, ids, groups, _ = merge_linear(model)
                left = {g for i, g in zip(ids, groups, strict=True) if i in model.reactions}
                loops = [{i for i, g in zip(ids, groups, strict=True) if g == gone}
                         for gone in sorted(set(groups) - left - {0})]
            elif function == "removeGenes":
                manipulation.remove_genes(model, [REMOVED_GENE])
            else:
                {"convertToIrrev": manipulation.convert_to_irreversible,
                 "sortModel": lambda m: sort_model(m, sort_reversible=True),
                 "expandModel": manipulation.expand_model,
                 "contractModel": manipulation.contract_model}[function](model)
        except Exception as error:  # noqa: BLE001 - every error of the function is a result
            return f"{type(error).__name__}: {error}", []
    return _dump(model), loops


def _same_rule(a: str, b: str) -> bool:
    """Whether two gene rules are true for the same sets of genes; one that cannot be read is not."""
    if not a or not b:
        return a == b
    try:
        left, right = (compile(rule.strip(), "<rule>", "eval") for rule in (a, b))
    except SyntaxError:
        return False
    genes = sorted({*left.co_names, *right.co_names})
    for bits in range(2 ** len(genes)):
        present = {g: bool(bits >> i & 1) for i, g in enumerate(genes)}
        if eval(left, {"__builtins__": {}}, present) != eval(right, {"__builtins__": {}}, present):
            return False
    return True


def _difference(python: dict, matlab: dict) -> str | None:
    """The first difference between the reactions of the two sides, in words."""
    if set(python) != set(matlab):
        return (f"reactions only in Python {sorted(set(python) - set(matlab))}, "
                f"only in MATLAB {sorted(set(matlab) - set(python))}")
    for rid in python:
        p, m = python[rid], matlab[rid]
        if set(p[0]) != set(m[0]) or any(abs(p[0][k] - m[0][k]) > 1e-9 for k in p[0]):
            return f"{rid}: stoichiometry, Python {p[0]}, MATLAB {m[0]}"
        for index, name in ((1, "lower bound"), (2, "upper bound"), (3, "objective coefficient")):
            if p[index] != m[index] and not abs(p[index] - m[index]) <= 1e-9 * max(1, abs(p[index])):
                return f"{rid}: {name}, Python {p[index] + 0.0:g}, MATLAB {m[index] + 0.0:g}"
        if not _same_rule(p[4], m[4]):
            return f"{rid}: gene rule, Python {p[4]!r}, MATLAB {m[4]!r}"
    return None


def judge(spec: dict, function: str, python: dict | str, loops: list[set[str]], matlab: dict | str) -> str | None:
    """What the results of *function* on *spec* break of its rule, or ``None``."""
    before = _reactions(spec["rxns"])
    if isinstance(python, str) and isinstance(matlab, str):
        return f"both sides raise, Python {python}, MATLAB {matlab}"
    if isinstance(matlab, str):
        return f"MATLAB raises {matlab}"
    if isinstance(python, str):
        if (function == "mergeLinear" and python.startswith("ValueError")
                and optimum(before) == optimum(matlab) == ("infeasible",)):
            return None
        return f"Python raises {python}"
    found = _difference(python, matlab)
    if found or not FUNCTIONS[function][0]:
        return found
    parts = [optimum({r: before[r] for r in loop}) for loop in loops]
    old, new = optimum(before), _sum_optima([optimum(python), *parts])
    return None if _same_optimum(old, new) else f"both sides change the optimum from {old} to {new}"


@dataclass
class Report:
    seed: int
    function: str
    text: str


def run_matlab(models: list[dict], directory: Path, pair, repo_root: Path, matlab: str) -> list[dict]:
    """Run the MATLAB side in one session; one ``{function: reactions or error}`` per model."""
    source, target = directory / "models.json", directory / "matlab.json"
    source.write_text(to_json(models), encoding="utf-8")
    target.unlink(missing_ok=True)
    statement = (f"addpath('{(repo_root / 'matlab').as_posix()}'); {pair.matlab.setup_command}; "
                 f"parity_fuzz('{source.as_posix()}', '{target.as_posix()}', '{REMOVED_GENE}');")
    try:
        done = subprocess.run([matlab, "-batch", statement], capture_output=True, text=True, check=False)
    except FileNotFoundError as exc:
        raise ScenarioError(f"{matlab!r} is not on PATH") from exc
    if done.returncode != 0 or not target.is_file():
        raise ScenarioError(f"MATLAB failed (exit {done.returncode}):\n{done.stdout.strip()}\n{done.stderr.strip()}")
    results = json.loads(target.read_text(encoding="utf-8"))
    return [{f: r["error"] if r["error"] else _reactions(r["rxns"]) for f, r in result.items()}
            for result in results]


def compare(models: list[dict], matlab: list[dict]) -> tuple[Counter, list[Report]]:
    """Run the Python side and judge every function on every model."""
    counts, reports = Counter(), []
    for spec, other in zip(models, matlab, strict=True):
        for function in FUNCTIONS:
            python, loops = run_python(spec, function)
            text = judge(spec, function, python, loops, other[function])
            counts[function, text is None] += 1
            if text:
                reports.append(Report(int(spec["id"][1:]), function, text))
    return counts, reports
