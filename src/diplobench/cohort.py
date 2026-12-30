"""Cohort panels and ancestry strata.

A panel maps each sample to the labels used for stratification. For the
1000 Genomes reference panel those are the three-letter population code
and the super-population grouping.

The super-population labels are a coarse and contested summary of
population structure. They are used here because they are the labels the
reference panels and the published reference material tables carry, so
they are what makes results comparable with existing work, and because a
group of five samples supports no useful interval. They should not be
read as biological categories. Where sample counts allow, the
population-level stratification is the more informative one and both are
reported.
"""

from __future__ import annotations

import csv
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

__all__ = ["Sample", "Cohort", "CohortError"]


class CohortError(RuntimeError):
    """Raised when a panel file cannot be read in a usable shape."""


@dataclass(frozen=True, slots=True)
class Sample:
    identifier: str
    population: str | None = None
    super_population: str | None = None
    sex: str | None = None
    source: str | None = None


class Cohort:
    """Samples with their stratification labels."""

    def __init__(self, samples: list[Sample], *, name: str = "cohort") -> None:
        self.name = name
        self._samples: dict[str, Sample] = {}
        for sample in samples:
            if sample.identifier in self._samples:
                raise CohortError(f"duplicate sample {sample.identifier!r} in panel")
            self._samples[sample.identifier] = sample

    def __len__(self) -> int:
        return len(self._samples)

    def __contains__(self, identifier: object) -> bool:
        return identifier in self._samples

    def __iter__(self) -> Iterator[Sample]:
        return iter(self._samples.values())

    @property
    def identifiers(self) -> tuple[str, ...]:
        return tuple(sorted(self._samples))

    def get(self, identifier: str) -> Sample | None:
        return self._samples.get(identifier)

    def stratum_key(self, level: str) -> dict[str, str]:
        """Sample to label mapping for a stratification level.

        ``level`` is ``population``, ``super_population`` or ``sex``.
        Samples with no value at that level are omitted, which puts them
        in the harness's ``unassigned`` bucket rather than inventing a
        label for them.
        """
        attribute = {
            "population": "population",
            "pop": "population",
            "super_population": "super_population",
            "superpop": "super_population",
            "super_pop": "super_population",
            "sex": "sex",
        }.get(level.lower())

        if attribute is None:
            raise CohortError(
                f"unknown stratification level {level!r}; use population, "
                f"super_population or sex"
            )

        return {
            sample.identifier: getattr(sample, attribute)
            for sample in self._samples.values()
            if getattr(sample, attribute)
        }

    def counts(self, level: str) -> dict[str, int]:
        return dict(sorted(Counter(self.stratum_key(level).values()).items()))

    def restricted_to(self, identifiers: set[str], *, name: str | None = None) -> Cohort:
        """A cohort containing only the named samples."""
        return Cohort(
            [s for s in self._samples.values() if s.identifier in identifiers],
            name=name or f"{self.name}:subset",
        )

    @classmethod
    def from_panel(cls, path: str | Path, *, name: str | None = None) -> Cohort:
        """Read a 1000 Genomes style panel file.

        The canonical file is whitespace separated with the columns
        ``sample``, ``pop``, ``super_pop``, ``gender`` and may or may not
        carry a header row. Both forms are accepted: a first line whose
        first field is literally ``sample`` is treated as a header.
        """
        path = Path(path)
        samples: list[Sample] = []

        with open(path, encoding="utf-8-sig") as handle:
            lines = [line for line in (raw.strip() for raw in handle) if line]

        if not lines:
            raise CohortError(f"{path} is empty")

        start = 1 if lines[0].split()[0].lower() in {"sample", "sample_id"} else 0

        for line_number, line in enumerate(lines[start:], start=start + 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) < 2:
                raise CohortError(
                    f"{path}:{line_number} has {len(fields)} field(s); "
                    f"a panel needs at least sample and population"
                )
            samples.append(
                Sample(
                    identifier=fields[0],
                    population=fields[1] if len(fields) > 1 else None,
                    super_population=fields[2] if len(fields) > 2 else None,
                    sex=fields[3] if len(fields) > 3 else None,
                    source=str(path),
                )
            )

        return cls(samples, name=name or path.stem)

    @classmethod
    def from_table(cls, path: str | Path, *, name: str | None = None) -> Cohort:
        """Read a CSV or TSV panel with a named header row."""
        path = Path(path)
        with open(path, encoding="utf-8-sig", newline="") as handle:
            first = handle.readline()
            handle.seek(0)
            delimiter = "\t" if first.count("\t") >= first.count(",") else ","
            reader = csv.DictReader(handle, delimiter=delimiter)
            if reader.fieldnames is None:
                raise CohortError(f"{path} has no header row")

            lowered = {n.strip().lower(): n for n in reader.fieldnames}

            def column(*candidates: str) -> str | None:
                for candidate in candidates:
                    if candidate in lowered:
                        return lowered[candidate]
                return None

            id_col = column("sample", "sample_id", "sampleid", "id", "iid")
            if id_col is None:
                raise CohortError(
                    f"{path} has no sample column; header was "
                    f"{', '.join(reader.fieldnames)}"
                )
            pop_col = column("pop", "population")
            super_col = column("super_pop", "super_population", "superpop")
            sex_col = column("sex", "gender")

            samples = [
                Sample(
                    identifier=(row.get(id_col) or "").strip(),
                    population=(row.get(pop_col) or "").strip() or None
                    if pop_col
                    else None,
                    super_population=(row.get(super_col) or "").strip() or None
                    if super_col
                    else None,
                    sex=(row.get(sex_col) or "").strip() or None if sex_col else None,
                    source=str(path),
                )
                for row in reader
            ]

        samples = [s for s in samples if s.identifier]
        if not samples:
            raise CohortError(f"{path} contained no samples")
        return cls(samples, name=name or path.stem)
