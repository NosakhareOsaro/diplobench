#!/usr/bin/env python3
"""Build a diplobench truth set from the GeT-RM consolidated tables.

The consolidated tables are written for human readers. They carry
notation that a parser has to be told about, and they carry entries that
are not calls at all. Both are handled here, explicitly, and the counts
go into the truth set so a reader can see what was dropped and why.

The governing rule is that an ambiguous consensus is not a truth value.
Where the table offers two readings, the entry is excluded rather than
resolved to the first one. Resolving it would make a caller that picked
either reading look correct about half the time, which is a measurement
artefact and not a result. The same applies to entries that say outright
that no consensus was reached.

Notation is a separate matter from ambiguity. ``(*28 + *60)`` is one
haplotype carrying two variants, written with spaces and brackets; it
means the same thing as ``*28+*60`` and is rewritten as such. That is
transcription, not interpretation, and every rule applied is listed in
the output.

Usage::

    python3 scripts/build_getrm_truth.py
    python3 scripts/build_getrm_truth.py --check-only
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from diplobench.nomenclature import ParseError, parse_diplotype  # noqa: E402

SOURCE_DIR = ROOT / "data" / "truth" / "sources" / "getrm_v4"
DEFAULT_OUTPUT = ROOT / "data" / "truth" / "getrm_v4.json"

CYP2C_TABLE = SOURCE_DIR / "getrm_consolidated_v4_cyp2c.tsv"
ONCOLOGY_TABLE = SOURCE_DIR / "getrm_consolidated_v4_oncology.tsv"
CYP2D6_JSON = SOURCE_DIR / "getrm_consensus_genotypes.json"

# DPYD is in the oncology table but is not read. CPIC no longer names
# DPYD alleles with star nomenclature, the table gives them as HGVS cDNA
# changes with zygosity, and diplobench's phenotype table excludes the
# gene for the same reason. Converting those strings into diplotypes
# would be a mapping exercise with its own error modes.
GENES_FROM_ONCOLOGY = ("CYP2D6", "NUDT15", "TPMT", "UGT1A1")
GENES_FROM_CYP2C = ("CYP2C9", "CYP2C19")

# Entries that state there is no consensus, rather than giving one.
_NOT_A_CALL = re.compile(
    r"^(no consensus|undefined|duplication|not determined|nd|n/?a)$",
    re.IGNORECASE,
)

# "*1/*4 or *4/*17" - the table offering two readings.
_ALTERNATIVE = re.compile(r"\bor\b", re.IGNORECASE)

# "*1/*1 (*1/*17)" - a parenthetical holding a whole alternative
# diplotype, which is the same ambiguity written differently.
_PARENTHETICAL_DIPLOTYPE = re.compile(r"\(([^)]*/[^)]*)\)")

# "*2(*35)/*4" - a parenthetical naming an alternative for one allele,
# with no separator before it. Also ambiguous.
_INLINE_ALLELE_ALTERNATIVE = re.compile(r"\*\s*[\w.]+\s*\(\s*\*[^)]*\)")

# "(*28 + *60)" - one haplotype carrying two variants. Notation only.
_BRACKETED_TANDEM = re.compile(r"\(\s*(\*[\w.]+(?:\s*\+\s*\*[\w.]+)+)\s*\)")

# "(*60)" standing as one side of the pair - an inferred allele. The
# identity is not in doubt, only how it was established, so the brackets
# are dropped and the limitation is recorded on the truth set.
_BRACKETED_SINGLE = re.compile(r"\(\s*(\*[\w.]+)\s*\)")

# "*novel", "hybrid" - named as present but not identified.
_UNIDENTIFIED = re.compile(r"\*?\b(novel|hybrid|unknown)\b", re.IGNORECASE)


CONSOLIDATED = "getrm-consolidated-v4"
CN_AWARE = "gaedigk-2019-cn-aware"

# Where two sources give a different consensus for the same sample and
# gene, the earlier entry here wins and the override is recorded. The
# 2019 CYP2D6 study resolved copy number and structural arrangements
# that the consolidated table does not distinguish, so it is preferred
# for the samples it covers.
PRECEDENCE = (CN_AWARE, CONSOLIDATED)


@dataclass(frozen=True)
class Accepted:
    sample: str
    gene: str
    diplotype: str
    rule: str
    source: str


@dataclass(frozen=True)
class Rejection:
    sample: str
    gene: str
    raw: str
    reason: str


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalise(raw: str) -> tuple[str | None, str, str]:
    """Return ``(diplotype, rule, reason)`` for one table entry.

    ``diplotype`` is None when the entry cannot be used. ``rule`` names
    the notation rule applied, or ``"verbatim"`` when the string was
    already a diplotype.
    """
    text = " ".join(raw.split())
    if not text:
        return None, "", "empty"
    if _NOT_A_CALL.match(text):
        return None, "", "no consensus reached"
    if _UNIDENTIFIED.search(text):
        return None, "", "allele present but not identified"
    if _ALTERNATIVE.search(text):
        return None, "", "two readings offered, ambiguous"
    if _PARENTHETICAL_DIPLOTYPE.search(text):
        return None, "", "alternative diplotype in parentheses, ambiguous"
    if _INLINE_ALLELE_ALTERNATIVE.search(text):
        return None, "", "alternative allele in parentheses, ambiguous"

    rules: list[str] = []
    if _BRACKETED_TANDEM.search(text):
        text = _BRACKETED_TANDEM.sub(lambda m: m.group(1), text)
        rules.append("bracketed tandem unwrapped")
    if _BRACKETED_SINGLE.search(text):
        text = _BRACKETED_SINGLE.sub(lambda m: m.group(1), text)
        rules.append("inferred allele unbracketed")
    text = re.sub(r"\s*\+\s*", "+", text)
    text = re.sub(r"\s*/\s*", "/", text)
    if not rules and text != " ".join(raw.split()):
        rules.append("whitespace normalised")

    return text, "; ".join(rules) or "verbatim", ""


def read_rows(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def collect() -> tuple[list[Accepted], list[Rejection]]:
    """Return ``(accepted, rejected)`` across all three source files."""
    raw_entries: list[tuple[str, str, str, str]] = []

    for row in read_rows(CYP2C_TABLE):
        for gene in GENES_FROM_CYP2C:
            if row.get(gene, "").strip():
                raw_entries.append(
                    (row["coriell_id"], gene, row[gene].strip(), CONSOLIDATED)
                )

    for row in read_rows(ONCOLOGY_TABLE):
        for gene in GENES_FROM_ONCOLOGY:
            if row.get(gene, "").strip():
                raw_entries.append(
                    (row["coriell_id"], gene, row[gene].strip(), CONSOLIDATED)
                )

    with open(CYP2D6_JSON, encoding="utf-8") as handle:
        payload = json.load(handle)
    for item in payload["samples"]:
        raw_entries.append(
            (
                item["coriell_id"],
                item["gene"],
                item["consensus_diplotype"],
                CN_AWARE,
            )
        )

    accepted: list[Accepted] = []
    rejected: list[Rejection] = []
    for sample, gene, raw, source in raw_entries:
        text, rule, reason = normalise(raw)
        if text is None:
            rejected.append(Rejection(sample, gene, raw, reason))
            continue
        try:
            parse_diplotype(text, gene=gene)
        except ParseError as exc:
            rejected.append(Rejection(sample, gene, raw, f"unparseable: {exc}"))
            continue
        accepted.append(Accepted(sample, gene, text, rule, source))

    return accepted, rejected


def build() -> dict[str, Any]:
    accepted, rejected = collect()

    calls: dict[str, dict[str, str]] = {}
    chosen_source: dict[tuple[str, str], str] = {}
    overrides: list[dict[str, str]] = []
    conflicts: list[str] = []

    for item in accepted:
        key = (item.sample, item.gene)
        existing = calls.setdefault(item.sample, {}).get(item.gene)
        if existing is None:
            calls[item.sample][item.gene] = item.diplotype
            chosen_source[key] = item.source
            continue
        if existing == item.diplotype:
            continue
        held, incoming = chosen_source[key], item.source
        if PRECEDENCE.index(incoming) < PRECEDENCE.index(held):
            calls[item.sample][item.gene] = item.diplotype
            chosen_source[key] = incoming
            overrides.append(
                {
                    "sample": item.sample,
                    "gene": item.gene,
                    "kept": item.diplotype,
                    "kept_source": incoming,
                    "discarded": existing,
                    "discarded_source": held,
                }
            )
        elif PRECEDENCE.index(incoming) > PRECEDENCE.index(held):
            overrides.append(
                {
                    "sample": item.sample,
                    "gene": item.gene,
                    "kept": existing,
                    "kept_source": held,
                    "discarded": item.diplotype,
                    "discarded_source": incoming,
                }
            )
        else:
            conflicts.append(
                f"{item.sample}/{item.gene}: {existing!r} vs "
                f"{item.diplotype!r} (both from {held})"
            )

    if conflicts:
        raise SystemExit(
            "the sources disagree with each other, at equal precedence, for "
            f"{len(conflicts)} sample/gene pair(s):\n  " + "\n  ".join(conflicts)
        )

    # Counted from the resolved calls, not from ``accepted``: the same
    # sample and gene can appear in two sources, and the duplicates are
    # collapsed above. Counting the inputs would overstate the set.
    per_gene: Counter[str] = Counter()
    for genes in calls.values():
        per_gene.update(genes.keys())
    total_calls = sum(per_gene.values())
    rules_used = Counter(item.rule for item in accepted if item.rule != "verbatim")
    reasons = Counter(r.reason.split(":")[0] for r in rejected)

    return {
        "name": "getrm-v4",
        "provenance": {
            "source": (
                "GeT-RM consolidated pharmacogenetic reference material "
                "consensus genotypes, transcribed from the published "
                "collaborative studies"
            ),
            "version": "V4",
            "retrieved": datetime.now(UTC).date().isoformat(),
            "url": (
                "https://www.coriell.org/1/NIGMS/Additional-Resources/"
                "Multiply-Confirmed-Mutations-GeT-RM"
            ),
            "coverage_note": (
                f"{len(calls)} samples, {total_calls} consensus calls across "
                f"{len(per_gene)} genes: "
                + ", ".join(f"{g} {n}" for g, n in sorted(per_gene.items()))
                + f". {len(rejected)} further entries were present in the "
                "sources and were not used; see excluded_entries."
            ),
            "limitations": [
                "Reference material panels over-represent normal-function "
                "alleles, so an overall concordance figure against this set "
                "is not an estimate of accuracy on a clinical population.",
                "The consensus genotypes were transcribed from published "
                "PDF and HTML tables rather than parsed from a machine-"
                "readable release, so transcription error is possible. "
                "Verify against the primary source before relying on any "
                "individual call.",
                "An allele invisible to the methods used to establish the "
                "consensus is absent from the consensus, not absent from the "
                "sample. A caller disagreeing with this set is not "
                "automatically wrong.",
                "Entries where the source offered two readings, or stated "
                "that no consensus was reached, were excluded rather than "
                "resolved. Resolving them would credit a caller for picking "
                "either reading.",
                "Where an allele was given in parentheses as inferred rather "
                "than directly observed, the brackets were dropped and the "
                "allele kept. Those calls rest on inference in the source.",
                "DPYD is in the oncology source table but is not included. "
                "The source gives DPYD as HGVS cDNA changes with zygosity, "
                "not star alleles, and CPIC no longer names DPYD alleles "
                "with star nomenclature.",
                "CYP2D6 consensus for 11 samples comes from the CN-aware "
                "2019 study and the rest from the consolidated table; the "
                "two were established by different method sets.",
            ],
            "citations": {
                "CYP2D6": (
                    "Gaedigk A, et al. Characterization of Reference "
                    "Materials for Genetic Testing of CYP2D6 Alleles: A "
                    "GeT-RM Collaborative Project. J Mol Diagn. 2019. "
                    "PMID:31401124"
                ),
                "CYP2C9, CYP2C19, NUDT15, TPMT, UGT1A1": (
                    "Pratt VM, et al. Characterization of 137 Genomic DNA "
                    "Reference Materials for 28 Pharmacogenetic Genes: A "
                    "GeT-RM Collaborative Project. J Mol Diagn. 2016. "
                    "PMID:26621101"
                ),
            },
            "source_files": {
                path.name: {
                    "sha256": file_sha256(path),
                    "bytes": path.stat().st_size,
                }
                for path in (CYP2C_TABLE, ONCOLOGY_TABLE, CYP2D6_JSON)
            },
        },
        "calls": {sample: dict(sorted(g.items())) for sample, g in sorted(calls.items())},
        "notation_rules_applied": dict(sorted(rules_used.items())),
        "source_overrides": overrides,
        "excluded_entries": {
            "total": len(rejected),
            "by_reason": dict(sorted(reasons.items())),
            "entries": [
                {
                    "sample": r.sample,
                    "gene": r.gene,
                    "source_value": r.raw,
                    "reason": r.reason,
                }
                for r in sorted(rejected, key=lambda r: (r.gene, r.sample))
            ],
        },
    }


def report(payload: dict[str, Any]) -> None:
    calls = payload["calls"]
    per_gene: Counter[str] = Counter()
    for genes in calls.values():
        per_gene.update(genes.keys())
    total = sum(per_gene.values())
    excluded = payload["excluded_entries"]

    print(f"samples            {len(calls)}")
    print(f"consensus calls    {total}")
    for gene, n in sorted(per_gene.items()):
        print(f"  {gene:9s}        {n}")
    print("\nnotation rules applied")
    for rule, n in payload["notation_rules_applied"].items():
        print(f"  {n:4d}  {rule}")
    print(f"\nexcluded           {excluded['total']}")
    for reason, n in excluded["by_reason"].items():
        print(f"  {n:4d}  {reason}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="build and report without writing the file",
    )
    args = parser.parse_args()

    payload = build()
    report(payload)

    if args.check_only:
        print("\n--check-only: nothing written")
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    print(f"\nwrote {args.output.relative_to(ROOT)}")

    # Load it back through the real loader, which parses every call and
    # refuses the file if any one of them fails.
    from diplobench.truth import TruthSet

    truth = TruthSet.from_json(args.output)
    print(f"reloaded: {len(truth)} calls, {len(truth.samples)} samples, ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
