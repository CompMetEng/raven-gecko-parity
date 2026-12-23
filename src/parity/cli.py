"""The ``parity`` command line.

    parity check              validate the ledgers against both repos
    parity sync               add ledger rows for anything newly public
    parity ledger-audit       parity rows must name the differences their scenarios show
    parity report             render the Markdown parity document
    parity mirror             what does my current change mean for the other side?
    parity docs render        compose CONTRIBUTING.md and the templates into each sibling
    parity docs check         report which sibling repos have stale or missing docs
    parity scenarios          list the cross-implementation scenarios
    parity refs               print the branch each repo is compared at
    parity run                run one scenario against one implementation
    parity prepare            write a scenario's context; print the MATLAB statement
    parity collect            record a result MATLAB wrote elsewhere
    parity compare            diff two scenario result files
    parity fuzz               compare six functions of the raven pair on generated models
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from parity.config import Config, ConfigError, Pair, load_config
from parity.docs import DocsError
from parity.inventory import build_inventory
from parity.ledger import LedgerError, load_ledger, save_ledger
from parity.scenarios import (
    KnownDifference,
    ScenarioError,
    Tolerance,
    apply_known_differences,
    build_context,
    collect_matlab,
    compare_results,
    list_scenarios,
    load_scenario,
    prepare_matlab,
    run_matlab,
    run_python,
    write_result,
)


def _pairs(config: Config, requested: str | None) -> list[Pair]:
    if requested:
        return [config.pair(requested)]
    return [config.pairs[name] for name in sorted(config.pairs)]


def _scenario_root(config: Config) -> Path:
    return config.root / "scenarios"


def cmd_check(args: argparse.Namespace, config: Config) -> int:
    from parity.check import downgrade_known, run_check
    from parity.report import render_check

    from parity.mirror import describe

    baseline = Path(args.baseline).resolve() if args.baseline else None
    if baseline and not (baseline / "ledgers").is_dir():
        raise ConfigError(f"--baseline {baseline} is not a checkout of this repository (it has no ledgers folder)")

    failed = False
    for index, pair in enumerate(_pairs(config, args.pair)):
        if index:
            print()
        result = run_check(pair)
        unresolved = _unresolved_scenario_inputs(config.root, pair)
        inherited: set[str] = set()
        if baseline:
            ledger_file = baseline / pair.ledger.relative_to(config.root)
            if ledger_file.is_file():
                # The same scan of the code repositories, so only the ledger differs.
                downgrade_known(result, run_check(pair, inventory=result.inventory, ledger=load_ledger(ledger_file)))
            inherited = {
                problem.replace(baseline.as_posix(), config.root.resolve().as_posix())
                for problem in _unresolved_scenario_inputs(baseline, pair)
            }
        revisions = (describe(pair.matlab.path), describe(pair.python.path))
        print(render_check(result, strict=args.strict, revisions=revisions))
        failed = failed or not result.ok(strict=args.strict)
        for problem in unresolved:
            known = problem in inherited
            print(f"scenario input{' (warning, also in the baseline)' if known else ''}: {problem}")
            failed = failed or args.strict or not known
    return 1 if failed else 0


def _unresolved_scenario_inputs(root: Path, pair) -> list[str]:
    """Scenarios of ``pair`` in the checkout ``root`` whose input paths point at files that do not exist."""
    problems = []
    for scenario in list_scenarios(root / "scenarios", pair.name):
        try:
            build_context(scenario, root, pair)
        except ScenarioError as error:
            problems.append(f"{scenario.id}: {error}")
    return problems


def cmd_ledger_audit(args: argparse.Namespace, config: Config) -> int:
    from parity.audit import audit_ledger, read_differences, read_results

    results = read_results(Path(args.results)) if args.results else None
    failed = False
    for pair in _pairs(config, args.pair):
        scenarios = list_scenarios(_scenario_root(config), pair.name)
        read_errors: dict[str, str] = {}
        differences = read_differences(Path(args.results), scenarios, read_errors) if args.results else None
        findings = audit_ledger(load_ledger(pair.ledger), scenarios, results, differences, read_errors)
        for finding in findings:
            print(f"{pair.name}: {finding.format()}")
        if not findings:
            print(f"{pair.name}: ledger audit clean")
        failed = failed or bool(findings)
    return 1 if failed else 0


def cmd_sync(args: argparse.Namespace, config: Config) -> int:
    from parity.seed import sync_ledger

    for pair in _pairs(config, args.pair):
        ledger, added, summary = sync_ledger(pair)
        pairing = (
            f"{summary.exact} exact + {summary.expanded} expanded name pairings, "
            f"{summary.matlab_unmatched} MATLAB and {summary.python_unmatched} Python left unpaired"
        )
        if args.dry_run:
            print(f"{pair.name}: {added} row(s) would be added to {pair.ledger}")
            print(f"{'':<{len(pair.name) + 2}}{pairing}")
            continue
        save_ledger(ledger, pair.ledger)
        print(f"{pair.name}: {added} row(s) added, {len(ledger.entries)} total -> {pair.ledger}")
        print(f"{'':<{len(pair.name) + 2}}{pairing}")
    return 0


def cmd_report(args: argparse.Namespace, config: Config) -> int:
    from parity.check import run_check
    from parity.report import render

    for pair in _pairs(config, args.pair):
        inventory = build_inventory(pair)
        ledger = load_ledger(pair.ledger)
        result = run_check(pair, inventory=inventory, ledger=ledger)
        text = render(ledger, result)

        if args.output:
            target = Path(args.output)
            # A path without a .md suffix is a directory to write <pair>.md into --- which is
            # also the only thing that can work when rendering more than one pair.
            if target.suffix != ".md":
                target.mkdir(parents=True, exist_ok=True)
                target = target / f"{pair.name}.md"
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(text, encoding="utf-8")
            print(f"{pair.name}: wrote {target}")
        else:
            print(text)
    return 0


def cmd_mirror(args: argparse.Namespace, config: Config) -> int:
    from parity import mirror

    pair, side = _resolve_repo(config, args)
    result = mirror.analyse(pair, side, since=args.since)
    print(mirror.render(result, pair, brief=args.brief))
    if args.fail_on_parity and result.needs_attention:
        return 1
    return 0


def _resolve_repo(config: Config, args: argparse.Namespace) -> tuple[Pair, str]:
    """Work out which side of which pair the user means.

    With no flags, the current working directory decides --- so the git hook needs no
    arguments at all.
    """
    if args.pair and args.side:
        return config.pair(args.pair), args.side

    here = Path(args.repo).resolve() if args.repo else Path.cwd().resolve()
    for pair in config.pairs.values():
        for side in ("matlab", "python"):
            root = pair.side(side).path
            if here == root or root in here.parents:
                return pair, side
    raise ConfigError(
        f"{here} is not inside any repo configured in parity.toml --- "
        "pass --pair and --side, or run from inside one of the four repos"
    )


def cmd_docs_render(args: argparse.Namespace, config: Config) -> int:
    from parity import docs

    written = docs.render(config, args.pair)
    for target, paths in written:
        for filename, path in paths.items():
            print(f"{target.pair}/{target.side} ({target.repo}): wrote {filename} -> {path}")
    return 0


def cmd_docs_check(args: argparse.Namespace, config: Config) -> int:
    from parity import docs

    drift = docs.check(config, args.pair)
    if not drift:
        print("all sibling docs match the rendered output")
        return 0
    for item in drift:
        print(f"{item.target.pair}/{item.target.side} ({item.target.repo}): {item.filename} is {item.status}")
    return 1


def cmd_refs(args: argparse.Namespace, config: Config) -> int:
    """Print the repo/ref pairs the ledgers are written against.

    The workflows check the four repos out from this, so the branch each pair is
    compared at is stated once, in parity.toml, and cannot drift between the two
    workflow files that need it.
    """
    rows = []
    for name, pair in sorted(config.pairs.items()):
        if args.pair and name != args.pair:
            continue
        rows.append((name, "matlab", pair.matlab.repo, pair.matlab.ref))
        rows.append((name, "python", pair.python.repo, pair.python.ref))
    if not rows:
        print(f"no such pair: {args.pair}", file=sys.stderr)
        return 2

    for pair_name, side, repo, ref in rows:
        if args.format == "shell":
            # The repo slug too, not just the ref: a workflow that needs to
            # `git ls-remote` or check out a pair it does not already know the
            # name of (the nightly matrix, one entry per pair) would otherwise
            # have to hard-code repo names that already live in parity.toml ---
            # the same "one source of truth" this command exists to give the
            # ref itself.
            print(f"{pair_name}_{side}_repo={repo}")
            print(f"{pair_name}_{side}_ref={ref}")
        else:
            print(f"{pair_name:<8} {side:<7} {repo}@{ref}")
    return 0


def cmd_scenarios(args: argparse.Namespace, config: Config) -> int:
    scenarios = list_scenarios(_scenario_root(config), args.pair)
    if not scenarios:
        print("no scenarios defined")
        return 0
    for scenario in scenarios:
        covers = ", ".join(scenario.entries) or "--"
        print(f"{scenario.id:<32} [{scenario.pair}]  {scenario.description}")
        print(f"{'':<32} covers: {covers}")
    return 0


def cmd_run(args: argparse.Namespace, config: Config) -> int:
    directory = _scenario_root(config) / args.scenario
    if not directory.is_dir():
        print(f"no such scenario: {args.scenario}", file=sys.stderr)
        return 2

    scenario = load_scenario(directory)
    pair = config.pair(scenario.pair) if scenario.pair else None
    if args.impl == "python":
        document = run_python(scenario, config.root, pair)
    else:
        document = run_matlab(scenario, config.root, pair, matlab=args.matlab)

    target = Path(args.output) if args.output else config.root / "results" / args.impl / f"{scenario.id}.json"
    write_result(document, target)
    print(f"{scenario.id} [{args.impl}] -> {target}")
    return 0


def _scenario(config: Config, scenario_id: str):
    directory = _scenario_root(config) / scenario_id
    if not directory.is_dir():
        raise ScenarioError(f"no such scenario: {scenario_id}")
    return directory, load_scenario(directory)


def cmd_prepare(args: argparse.Namespace, config: Config) -> int:
    """Write a scenario's context file and print the MATLAB statement to run.

    For driving MATLAB from something that is not this process --- CI, where the
    licence only comes through `matlab-actions/run-command`, or a person with the
    IDE open. Pair with `parity collect` afterwards.
    """
    directory, scenario = _scenario(config, args.scenario)
    pair = config.pair(scenario.pair) if scenario.pair else None
    print(prepare_matlab(scenario, config.root, pair, guard=args.guard))
    return 0


def cmd_collect(args: argparse.Namespace, config: Config) -> int:
    """Turn the file MATLAB wrote into a result document under results/matlab/."""
    directory, scenario = _scenario(config, args.scenario)
    document = collect_matlab(scenario)
    target = Path(args.output) if args.output else config.root / "results" / "matlab" / f"{scenario.id}.json"
    write_result(document, target)
    print(f"{scenario.id} [matlab] -> {target}")
    return 0


def cmd_compare(args: argparse.Namespace, config: Config) -> int:
    left = json.loads(Path(args.left).read_text(encoding="utf-8"))
    right = json.loads(Path(args.right).read_text(encoding="utf-8"))

    tolerance = Tolerance(rel=args.rel, abs=args.abs)
    scenario = load_scenario(_scenario_root(config) / args.scenario) if args.scenario else None
    if scenario:
        tolerance = scenario.tolerance

    differences = compare_results(left, right, tolerance)
    accepted: list[KnownDifference] = []
    if scenario:
        differences, accepted = apply_known_differences(
            differences, scenario, left.get("implementation"), right.get("implementation")
        )
    label = f"{left.get('implementation', '?')} vs {right.get('implementation', '?')}"
    print(f"scenario: {left.get('scenario', '?')}  ({label})")
    print(f"tolerance: rel={tolerance.rel:g} abs={tolerance.abs:g}")
    for known in accepted:
        print(f"documented difference: {known.path} (python {known.python!r}, matlab {known.matlab!r}): {known.why}")

    if not differences:
        print("result:   MATCH")
        return 0

    print(f"\n{len(differences)} difference(s):")
    for difference in differences[: args.limit]:
        print(difference.format())
    if len(differences) > args.limit:
        print(f"  ... and {len(differences) - args.limit} more")
    print("\nresult:   DIFFER")
    return 1


def cmd_seeds(args: argparse.Namespace, config: Config) -> int:
    """Run the Python side of scenarios under several hash seeds and require the same result."""
    import os
    import subprocess
    import sys
    import tempfile

    root = _scenario_root(config)
    scenarios = [load_scenario(root / name) for name in args.scenarios] or list_scenarios(root, args.pair)
    code = "import sys; from parity.cli import main; sys.exit(main(sys.argv[1:]))"
    failed = False
    for scenario in scenarios:
        documents = {}
        with tempfile.TemporaryDirectory(prefix="parity_seeds_") as workdir:
            for seed in args.seeds:
                target = Path(workdir) / f"seed{seed}.json"
                command = [sys.executable, "-c", code]
                if args.config:
                    command += ["--config", args.config]
                command += ["run", scenario.id, "--impl", "python", "-o", str(target)]
                env = {**os.environ, "PYTHONHASHSEED": str(seed)}
                done = subprocess.run(command, env=env, capture_output=True, text=True)
                if done.returncode != 0:
                    print(f"{scenario.id}: seed {seed} failed (exit {done.returncode})")
                    print(done.stderr.strip()[-400:])
                    failed = True
                    break
                documents[seed] = json.loads(target.read_text(encoding="utf-8"))
        if len(documents) != len(args.seeds):
            continue
        first = args.seeds[0]
        differing = []
        for seed in args.seeds[1:]:
            differences = compare_results(documents[first], documents[seed], scenario.tolerance)
            if differences:
                differing.append((seed, differences))
        if not differing:
            print(f"{scenario.id}: same result under seeds {', '.join(map(str, args.seeds))}")
            continue
        failed = True
        for seed, differences in differing:
            print(f"{scenario.id}: seed {seed} differs from seed {first} ({len(differences)} difference(s))")
            for difference in differences[: args.limit]:
                print(difference.format())
    return 1 if failed else 0


def cmd_fuzz(args: argparse.Namespace, config: Config) -> int:
    """Compare the functions of the raven pair on generated models. Needs MATLAB and raven_toolbox."""
    import tempfile

    import raven_toolbox

    from parity import fuzz

    pair = config.pair("raven")
    models = [fuzz.generate(seed) for seed in range(args.first, args.first + args.models)]
    with tempfile.TemporaryDirectory(prefix="parity_fuzz_") as workdir:
        matlab = fuzz.run_matlab(models, Path(workdir), pair, config.root, args.matlab)
    counts, reports = fuzz.compare(models, matlab)

    print(f"{len(models)} models from seed {args.first}")
    print(f"matlab: {pair.matlab.path}\npython: {Path(raven_toolbox.__file__).parent}\n")
    for function, (_, rule) in fuzz.FUNCTIONS.items():
        mine = [r for r in reports if r.function == function]
        print(f"{function:<15} {counts[function, True]} follow the rule, {len(mine)} do not ({rule})")
        for report in mine[: args.limit]:
            print(f"    seed {report.seed}: {report.text}")
        if len(mine) > args.limit:
            print(f"    ... and {len(mine) - args.limit} more")
    return 1 if reports else 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="parity", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "-c",
        "--config",
        help="path to parity.toml (default: $PARITY_CONFIG, else the nearest one above the cwd)",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    check = sub.add_parser("check", help="validate the ledgers against both repos")
    check.add_argument("--pair", help="only this pair (default: all)")
    check.add_argument("--strict", action="store_true", help="also fail on warnings and unreviewed rows")
    check.add_argument(
        "--baseline",
        metavar="DIR",
        help="an earlier checkout of this repository: a function without a row, a row for a function that is gone "
        "and a missing scenario input are warnings when that checkout has them too",
    )
    check.set_defaults(func=cmd_check)

    audit = sub.add_parser("ledger-audit", help="check that parity rows name the differences their scenarios show")
    audit.add_argument("--pair", help="only this pair (default: all)")
    audit.add_argument("--results", help="directory with the last results, <id>.txt or status/<id>.txt holding MATCH, DIFFER or ERROR")
    audit.set_defaults(func=cmd_ledger_audit)

    sync = sub.add_parser("sync", help="add ledger rows for anything newly public")
    sync.add_argument("--pair", help="only this pair (default: all)")
    sync.add_argument("-n", "--dry-run", action="store_true", help="report what would be added, write nothing")
    sync.set_defaults(func=cmd_sync)

    report = sub.add_parser("report", help="render the Markdown parity document")
    report.add_argument("--pair", help="only this pair (default: all)")
    report.add_argument("-o", "--output", help="write to this file or directory instead of stdout")
    report.set_defaults(func=cmd_report)

    mirror_cmd = sub.add_parser("mirror", help="what does my current change mean for the other side?")
    mirror_cmd.add_argument("--pair", help="pair name (default: inferred from the cwd)")
    mirror_cmd.add_argument("--side", choices=("matlab", "python"), help="side (default: inferred from the cwd)")
    mirror_cmd.add_argument("--repo", help="look at this checkout instead of the cwd")
    mirror_cmd.add_argument("--since", help="a rev or range, e.g. 'HEAD~1' or 'develop..HEAD' (default: uncommitted work)")
    mirror_cmd.add_argument("--brief", action="store_true", help="hook-sized output")
    mirror_cmd.add_argument(
        "--fail-on-parity",
        action="store_true",
        help="exit non-zero when a function declared at parity was touched",
    )
    mirror_cmd.set_defaults(func=cmd_mirror)

    docs_cmd = sub.add_parser("docs", help="compose CONTRIBUTING.md and the templates for the sibling repos")
    docs_sub = docs_cmd.add_subparsers(dest="docs_command", required=True)

    docs_render = docs_sub.add_parser("render", help="write the composed docs into each sibling checkout")
    docs_render.add_argument("--pair", help="only this pair (default: all)")
    docs_render.set_defaults(func=cmd_docs_render)

    docs_check = docs_sub.add_parser("check", help="report which sibling docs are missing or stale")
    docs_check.add_argument("--pair", help="only this pair (default: all)")
    docs_check.set_defaults(func=cmd_docs_check)

    refs = sub.add_parser("refs", help="print the branch each repo is compared at")
    refs.add_argument("--pair", help="only this pair")
    refs.add_argument("--format", choices=("text", "shell"), default="text",
                      help="'shell' emits KEY=value lines for $GITHUB_OUTPUT")
    refs.set_defaults(func=cmd_refs)

    scenarios = sub.add_parser("scenarios", help="list the cross-implementation scenarios")
    scenarios.add_argument("--pair", help="only this pair")
    scenarios.set_defaults(func=cmd_scenarios)

    run = sub.add_parser("run", help="run one scenario against one implementation")
    run.add_argument("scenario")
    run.add_argument("--impl", choices=("python", "matlab"), required=True)
    run.add_argument("-o", "--output", help="result JSON path (default: results/<impl>/<scenario>.json)")
    run.add_argument("--matlab", default="matlab", help="MATLAB executable (default: matlab)")
    run.set_defaults(func=cmd_run)

    prepare = sub.add_parser(
        "prepare", help="write a scenario's context and print the MATLAB statement to run"
    )
    prepare.add_argument("scenario")
    prepare.add_argument(
        "--guard",
        action="store_true",
        help="wrap the statement in try/catch, so one failure does not abort a shared script",
    )
    prepare.set_defaults(func=cmd_prepare)

    collect = sub.add_parser(
        "collect", help="record the result MATLAB wrote, after running it elsewhere"
    )
    collect.add_argument("scenario")
    collect.add_argument("-o", "--output", help="result JSON path (default: results/matlab/<scenario>.json)")
    collect.set_defaults(func=cmd_collect)

    seeds = sub.add_parser(
        "seeds",
        help="run the Python side under several PYTHONHASHSEED values and compare the results",
    )
    seeds.add_argument("scenarios", nargs="*", help="scenario ids (default: all, or those of --pair)")
    seeds.add_argument("--pair", help="only scenarios of this pair")
    seeds.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2, 3], help="hash seeds (default: 0 1 2 3)")
    seeds.add_argument("--limit", type=int, default=10, help="differences to print per seed")
    seeds.set_defaults(func=cmd_seeds)

    fuzz_cmd = sub.add_parser("fuzz", help="compare six functions of the raven pair on generated models")
    fuzz_cmd.add_argument("--models", type=int, default=300, help="number of models (default: 300)")
    fuzz_cmd.add_argument("--first", type=int, default=0, help="first seed (default: 0); one model is --first N --models 1")
    fuzz_cmd.add_argument("--limit", type=int, default=5, help="reports to print per function (default: 5)")
    fuzz_cmd.add_argument("--matlab", default="matlab", help="MATLAB executable (default: matlab)")
    fuzz_cmd.set_defaults(func=cmd_fuzz)

    compare = sub.add_parser("compare", help="diff two scenario result files")
    compare.add_argument("left")
    compare.add_argument("right")
    compare.add_argument("--scenario", help="take the tolerance and the known differences from this scenario's declaration")
    compare.add_argument("--rel", type=float, default=1e-6, help="relative tolerance (default: 1e-6)")
    compare.add_argument("--abs", type=float, default=1e-9, help="absolute tolerance (default: 1e-9)")
    compare.add_argument("--limit", type=int, default=25, help="max differences to print (default: 25)")
    compare.set_defaults(func=cmd_compare)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    # PARITY_CONFIG lets `parity mirror` work from inside any of the four repos without
    # flags --- which is what the git hooks rely on.
    configured = args.config or os.environ.get("PARITY_CONFIG")
    try:
        config = load_config(Path(configured) if configured else None)
        return args.func(args, config)
    except (ConfigError, DocsError, LedgerError, ScenarioError, FileNotFoundError) as exc:
        print(f"parity: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
