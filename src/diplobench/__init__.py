"""Concordance benchmarking for pharmacogene star allele callers.

Compares diplotype calls from several callers against a published
consensus, stratified by population group, and reports concordance with
intervals and no-call rates side by side.

The package has no runtime dependencies outside the standard library.
That is deliberate: it is meant to be installed into an environment that
already holds the genotyping tools and their pinned requirements, and a
benchmark that forces a dependency resolution is a benchmark that gets
skipped.
"""

from __future__ import annotations

__version__ = "0.1.0"

from .adapters import (
    AdapterError,
    CallerAdapter,
    CallSet,
    available_adapters,
    get_adapter,
)
from .benchmark import BenchmarkRun, GeneResult, run_benchmark
from .cohort import Cohort, CohortError, Sample
from .compare import Comparison, MatchLevel, Outcome, compare_calls, compare_strings
from .metrics import (
    ConcordanceResult,
    HomogeneityResult,
    homogeneity_test,
    stratify,
    summarise,
    wilson_interval,
)
from .nomenclature import Allele, Diplotype, Haplotype, ParseError, parse_diplotype
from .phenotype import PhenotypeTable, PhenotypeUnavailable, load_default_table
from .provenance import Manifest
from .report import render_markdown, render_summary_table
from .truth import Provenance, TruthSet, TruthSetError

__all__ = [
    "__version__",
    "AdapterError",
    "Allele",
    "BenchmarkRun",
    "CallSet",
    "CallerAdapter",
    "Cohort",
    "CohortError",
    "Comparison",
    "ConcordanceResult",
    "Diplotype",
    "GeneResult",
    "Haplotype",
    "HomogeneityResult",
    "Manifest",
    "MatchLevel",
    "Outcome",
    "ParseError",
    "PhenotypeTable",
    "PhenotypeUnavailable",
    "Provenance",
    "Sample",
    "TruthSet",
    "TruthSetError",
    "available_adapters",
    "compare_calls",
    "compare_strings",
    "get_adapter",
    "homogeneity_test",
    "load_default_table",
    "parse_diplotype",
    "render_markdown",
    "render_summary_table",
    "run_benchmark",
    "stratify",
    "summarise",
    "wilson_interval",
]
