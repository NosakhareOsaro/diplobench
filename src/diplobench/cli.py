"""Command line interface.

Built on argparse so the package keeps a standard-library-only runtime.

Exit codes are meaningful, because this is expected to run in CI:

0
    Ran, and every threshold that was set was met.
1
    Ran, but a threshold was not met. The report is still written.
2
    Could not run: bad arguments, missing inputs, unparseable truth set.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import sys
from pathlib import Path

from . import __version__
from .adapters import AdapterError, available_adapters, get_adapter
from .adapters.base import CallSet
from .benchmark import DEFAULT_STRATA, BenchmarkRun, run_benchmark
from .cohort import Cohort, CohortError
from .compare import MatchLevel
from .nomenclature import ParseError, parse_diplotype
from .phenotype import PhenotypeTable, PhenotypeUnavailable, load_default_table
from .provenance import Manifest, git_revision
from .report import render_markdown
from .truth import TruthSet, TruthSetError

EXIT_OK = 0
EXIT_THRESHOLD = 1
EXIT_USAGE = 2


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="diplobench",
        description=(
            "Benchmark pharmacogene star allele callers against a consensus "
            "truth set, stratified by population group."
        ),
    )
    parser.add_argument(
        "--version", action="version", version=f"diplobench {__version__}"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    run = subparsers.add_parser(
        "run",
        help="compare one or more call sets against a truth set",
        description=(
            "Each --calls argument takes ADAPTER=PATH, for example "
            "pharmcat=results/pharmcat or table=calls.tsv. Repeat it once "
            "per tool."
        ),
    )
    run.add_argument(
        "--truth",
        required=True,
        type=Path,
        help="truth set JSON, carrying calls and provenance",
    )
    run.add_argument(
        "--calls",
        required=True,
        action="append",
        metavar="ADAPTER=PATH",
        help="call set to compare; repeat per tool",
    )
    run.add_argument(
        "--panel",
        type=Path,
        help="cohort panel for stratification (1000 Genomes panel format or CSV/TSV)",
    )
    run.add_argument(
        "--gene",
        action="append",
        dest="genes",
        help="restrict to this gene; repeat for several (default: every gene in the truth set)",
    )
    run.add_argument(
        "--level",
        action="append",
        dest="levels",
        choices=[level.value for level in MatchLevel],
        help="match level; repeat for several (default: core and phenotype)",
    )
    run.add_argument(
        "--stratify-by",
        action="append",
        dest="strata",
        help=f"stratification level; repeat for several (default: {', '.join(DEFAULT_STRATA)})",
    )
    run.add_argument(
        "--phenotype-table",
        type=Path,
        help="phenotype table JSON (default: the reduced table bundled with this package)",
    )
    run.add_argument(
        "--no-phenotype-table",
        action="store_true",
        help="do not load any phenotype table, making phenotype comparisons unsupported",
    )
    run.add_argument(
        "--min-stratum-size",
        type=int,
        default=1,
        metavar="N",
        help="omit strata with fewer than N scored comparisons from the stratified tables",
    )
    run.add_argument(
        "--out",
        type=Path,
        default=Path("diplobench-out"),
        help="output directory (default: diplobench-out)",
    )
    run.add_argument(
        "--include-comparisons",
        action="store_true",
        help="write every per-sample comparison into the JSON output",
    )
    run.add_argument(
        "--title",
        default="Star allele calling concordance",
        help="report title",
    )
    run.add_argument(
        "--min-concordance",
        type=float,
        metavar="P",
        help=(
            "exit 1 if any tool, gene and level combination falls below P. "
            "Compares the lower bound of the interval, not the point estimate."
        ),
    )
    run.add_argument(
        "--max-no-call-rate",
        type=float,
        metavar="P",
        help="exit 1 if any tool, gene and level combination exceeds P",
    )

    validate = subparsers.add_parser(
        "validate-truth", help="check that a truth set loads and parses"
    )
    validate.add_argument("path", type=Path)

    subparsers.add_parser("adapters", help="list registered adapters")

    pheno = subparsers.add_parser(
        "phenotype", help="describe the phenotype table, or map one diplotype"
    )
    pheno.add_argument("--table", type=Path, help="phenotype table JSON")
    pheno.add_argument("--gene", help="gene symbol, with --diplotype")
    pheno.add_argument("--diplotype", help="diplotype to map, with --gene")

    parse = subparsers.add_parser(
        "parse", help="parse a diplotype and show its normalised forms"
    )
    parse.add_argument("diplotype")

    return parser


def _load_call_sets(specs: list[str], manifest: Manifest) -> list[CallSet]:
    call_sets: list[CallSet] = []
    for index, spec in enumerate(specs):
        if "=" not in spec:
            raise AdapterError(
                f"--calls must be ADAPTER=PATH, got {spec!r}; "
                f"available adapters: {', '.join(available_adapters())}"
            )
        name, _, raw_path = spec.partition("=")
        path = Path(raw_path).expanduser()
        if not path.exists():
            raise AdapterError(f"{path} does not exist (from --calls {spec!r})")

        adapter = get_adapter(name)
        call_set = adapter.load(path)
        call_set.version = call_set.version or adapter.target_version
        call_sets.append(call_set)
        manifest.record_input(f"calls[{index}]:{call_set.tool}", path)
    return call_sets


def _command_run(args: argparse.Namespace) -> int:
    manifest = Manifest(
        tool_version=__version__,
        git_revision=git_revision(Path(__file__).resolve().parent),
    )

    try:
        truth = TruthSet.from_json(args.truth)
    except (TruthSetError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return EXIT_USAGE
    manifest.record_input("truth", args.truth)

    cohort = None
    if args.panel:
        try:
            cohort = (
                Cohort.from_table(args.panel)
                if args.panel.suffix.lower() in {".csv", ".tsv"}
                else Cohort.from_panel(args.panel)
            )
        except (CohortError, OSError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return EXIT_USAGE
        manifest.record_input("panel", args.panel)

    try:
        call_sets = _load_call_sets(args.calls, manifest)
    except (AdapterError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return EXIT_USAGE

    phenotypes: PhenotypeTable | None = None
    if not args.no_phenotype_table:
        try:
            if args.phenotype_table:
                phenotypes = PhenotypeTable.from_path(args.phenotype_table)
                manifest.record_input("phenotype_table", args.phenotype_table)
            else:
                phenotypes = load_default_table()
                manifest.record_parameter("phenotype_table", "bundled reduced table")
        except (OSError, ValueError, KeyError) as exc:
            print(f"error: phenotype table could not be loaded: {exc}", file=sys.stderr)
            return EXIT_USAGE

    levels = (
        tuple(MatchLevel(value) for value in args.levels)
        if args.levels
        else (MatchLevel.CORE, MatchLevel.PHENOTYPE)
    )
    strata = tuple(args.strata) if args.strata else DEFAULT_STRATA

    manifest.record_parameter("levels", [level.value for level in levels])
    manifest.record_parameter("strata", list(strata))
    manifest.record_parameter("genes", args.genes)
    manifest.record_parameter("min_stratum_size", args.min_stratum_size)

    try:
        run = run_benchmark(
            truth=truth,
            call_sets=call_sets,
            cohort=cohort,
            genes=args.genes,
            levels=levels,
            strata=strata,
            phenotypes=phenotypes,
            min_stratum_size=args.min_stratum_size,
        )
    except (ValueError, CohortError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return EXIT_USAGE

    out_dir: Path = args.out
    out_dir.mkdir(parents=True, exist_ok=True)

    report_path = out_dir / "report.md"
    report_path.write_text(render_markdown(run, title=args.title), encoding="utf-8")

    results_path = out_dir / "results.json"
    results_path.write_text(
        json.dumps(
            run.as_dict(include_comparisons=args.include_comparisons),
            indent=2,
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    manifest_path = out_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest.as_dict(), indent=2), encoding="utf-8")

    for warning in run.warnings:
        print(f"warning: {warning}", file=sys.stderr)

    print(f"report:   {report_path}")
    print(f"results:  {results_path}")
    print(f"manifest: {manifest_path}")

    return _check_thresholds(run, args)


def _check_thresholds(run: BenchmarkRun, args: argparse.Namespace) -> int:
    failures: list[str] = []

    for result in run.results:
        overall = result.overall
        label = f"{result.tool}/{result.gene}/{result.level.value}"

        if args.min_concordance is not None:
            ci = overall.concordance_ci
            if ci is None:
                failures.append(f"{label}: no scored comparisons")
            elif ci[0] < args.min_concordance:
                failures.append(
                    f"{label}: concordance lower bound {ci[0]:.3f} is below "
                    f"{args.min_concordance:.3f} "
                    f"(point estimate {overall.concordance:.3f}, "
                    f"n={overall.n_scored})"
                )

        if args.max_no_call_rate is not None:
            rate = overall.no_call_rate
            if rate is not None and rate > args.max_no_call_rate:
                failures.append(
                    f"{label}: no-call rate {rate:.3f} exceeds "
                    f"{args.max_no_call_rate:.3f}"
                )

    if failures:
        print("", file=sys.stderr)
        for failure in failures:
            print(f"threshold not met: {failure}", file=sys.stderr)
        return EXIT_THRESHOLD

    return EXIT_OK


def _command_validate_truth(args: argparse.Namespace) -> int:
    try:
        truth = TruthSet.from_json(args.path)
    except (TruthSetError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return EXIT_USAGE

    print(f"name:     {truth.name}")
    print(f"source:   {truth.provenance.source}")
    print(f"version:  {truth.provenance.version}")
    print(f"checksum: {truth.provenance.checksum}")
    print(f"samples:  {len(truth.samples)}")
    print(f"calls:    {len(truth)}")
    print("coverage per gene:")
    for gene, count in truth.coverage().items():
        print(f"  {gene}: {count}")
    if truth.provenance.limitations:
        print("limitations:")
        for item in truth.provenance.limitations:
            print(f"  - {item}")
    return EXIT_OK


def _command_adapters(_: argparse.Namespace) -> int:
    for name in available_adapters():
        print(f"{name}: {get_adapter(name).describe()}")
    return EXIT_OK


def _command_phenotype(args: argparse.Namespace) -> int:
    try:
        table = (
            PhenotypeTable.from_path(args.table) if args.table else load_default_table()
        )
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return EXIT_USAGE

    if args.gene and args.diplotype:
        try:
            diplotype = parse_diplotype(args.diplotype, gene=args.gene)
        except ParseError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return EXIT_USAGE
        if diplotype is None:
            print("error: that is a no-call, not a diplotype", file=sys.stderr)
            return EXIT_USAGE
        try:
            print(f"diplotype: {diplotype}")
            print(f"phenotype: {table.phenotype(args.gene, diplotype)}")
            # Only activity score genes have one, so its absence is
            # normal rather than a failure to report.
            with contextlib.suppress(PhenotypeUnavailable):
                print(f"activity:  {table.activity_score(args.gene, diplotype)}")
        except PhenotypeUnavailable as exc:
            print(f"unsupported: {exc}", file=sys.stderr)
            return EXIT_USAGE
        return EXIT_OK

    if args.gene or args.diplotype:
        print("error: --gene and --diplotype must be given together", file=sys.stderr)
        return EXIT_USAGE

    print(table.describe())
    return EXIT_OK


def _command_parse(args: argparse.Namespace) -> int:
    try:
        diplotype = parse_diplotype(args.diplotype)
    except ParseError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return EXIT_USAGE

    if diplotype is None:
        print("no call")
        return EXIT_OK

    print(f"exact:            {diplotype}")
    print(f"core:             {diplotype.to_core()}")
    print(f"core, no copy no: {diplotype.to_core().without_copies()}")
    copies = diplotype.total_copies
    print(f"total copies:     {'unresolved' if copies is None else copies}")
    return EXIT_OK


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    handlers = {
        "run": _command_run,
        "validate-truth": _command_validate_truth,
        "adapters": _command_adapters,
        "phenotype": _command_phenotype,
        "parse": _command_parse,
    }
    return handlers[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
