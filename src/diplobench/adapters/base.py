"""Adapter contract.

An adapter reads a caller's own output and returns diplotype strings. It
does not run the caller. That separation is deliberate: pinning the
runtime of four genotyping tools into one environment is a packaging
problem with no good solution, and a benchmark that can only run where
all four install is a benchmark nobody runs. The expected workflow is to
run each tool however it is normally run, then point this at the output.

Adapters must not normalise nomenclature. They return the string the
tool produced, unchanged apart from whitespace. Normalisation belongs in
:mod:`diplobench.nomenclature`, where it is tested once and applied to
every tool identically. An adapter that tidies its own output makes its
tool look better than the others for reasons that have nothing to do
with genotyping.

Output shapes are version-specific. Each adapter documents the version
it was written against, and the fixtures under ``tests/fixtures`` define
the contract. When a tool changes its output, the fixture is what tells
you.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path

__all__ = [
    "CallSet",
    "CallerAdapter",
    "AdapterError",
    "register",
    "get_adapter",
    "available_adapters",
]


class AdapterError(RuntimeError):
    """Raised when output cannot be parsed in the shape the adapter expects."""


@dataclass(slots=True)
class CallSet:
    """Diplotype calls from one tool on one cohort.

    ``calls`` is keyed sample then gene. A sample absent from the
    mapping is distinct from a sample present with a no-call token: the
    first was never processed, the second was processed and declined.
    The harness treats both as no-calls but reports them separately,
    because the first usually means a pipeline dropped a sample and the
    second is a genuine result.
    """

    tool: str
    version: str | None = None
    calls: dict[str, dict[str, str]] = field(default_factory=dict)
    source_files: list[Path] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def add(self, sample: str, gene: str, diplotype: str) -> None:
        self.calls.setdefault(sample, {})[gene.upper()] = diplotype.strip()

    def get(self, sample: str, gene: str) -> str | None:
        return self.calls.get(sample, {}).get(gene.upper())

    @property
    def samples(self) -> tuple[str, ...]:
        return tuple(sorted(self.calls))

    @property
    def genes(self) -> tuple[str, ...]:
        found: set[str] = set()
        for per_gene in self.calls.values():
            found.update(per_gene)
        return tuple(sorted(found))

    def __len__(self) -> int:
        return sum(len(per_gene) for per_gene in self.calls.values())


class CallerAdapter(ABC):
    """Reads one tool's output into a :class:`CallSet`."""

    #: Short identifier used in configuration and report output.
    name: str = ""

    #: Tool version or output format version this adapter targets.
    target_version: str = "unspecified"

    @abstractmethod
    def load(self, path: Path) -> CallSet:
        """Parse ``path``, which may be a file or a directory of files."""

    def describe(self) -> str:
        return f"{self.name} (targets {self.target_version})"


_REGISTRY: dict[str, type[CallerAdapter]] = {}


def register(cls: type[CallerAdapter]) -> type[CallerAdapter]:
    """Class decorator adding an adapter to the registry."""
    if not cls.name:
        raise ValueError(f"{cls.__name__} must set a name")
    key = cls.name.lower()
    if key in _REGISTRY and _REGISTRY[key] is not cls:
        raise ValueError(f"adapter name {cls.name!r} is already registered")
    _REGISTRY[key] = cls
    return cls


def get_adapter(name: str) -> CallerAdapter:
    try:
        return _REGISTRY[name.lower()]()
    except KeyError:
        raise AdapterError(
            f"no adapter named {name!r}; available: "
            f"{', '.join(sorted(_REGISTRY)) or 'none'}"
        ) from None


def available_adapters() -> tuple[str, ...]:
    return tuple(sorted(_REGISTRY))
