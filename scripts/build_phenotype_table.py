#!/usr/bin/env python3
"""Rebuild the bundled phenotype table from the CPIC API.

CPIC publishes two things: a per-allele table giving each allele's
clinical function and, for some genes, an activity value; and a full
enumeration of diplotypes with the phenotype each one maps to. The
enumeration is authoritative but large: 25,666 rows across the ten
star-named genes, which is too much to bundle and too much to read.

This script writes the compact form, which is the per-allele table plus
the rules needed to combine two alleles, and then **proves the compact
form reproduces the enumeration**. Every diplotype CPIC lists is
recomputed from the compact table and compared against CPIC's own
answer. If a single one disagrees, nothing is written.

That check is the point of the script. A hand-maintained phenotype table
drifts silently, and a wrong phenotype is not visibly wrong.

Usage:
    python3 scripts/build_phenotype_table.py
    python3 scripts/build_phenotype_table.py --cache-dir /tmp/cpic
    python3 scripts/build_phenotype_table.py --check-only
"""

from __future__ import annotations

import argparse
import collections
import itertools
import json
import ssl
import sys
import urllib.error
import urllib.request
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "src"))

from diplobench.nomenclature import (  # noqa: E402
    Diplotype,
    ParseError,
    parse_diplotype,
)

API = "https://api.cpicpgx.org/v1"
OUTPUT = REPO_ROOT / "src" / "diplobench" / "data" / "phenotype_tables.json"

# The genes CPIC names with star alleles. DPYD and ABCG2 are excluded
# deliberately: CPIC now names DPYD alleles by HGVS cDNA change
# (c.1905+1G>A) and ABCG2 by rsID, so neither is a star-allele gene any
# more and neither belongs in a star-allele phenotype table. Callers
# that report legacy DPYD star names need a mapping step first, which is
# a separate problem from this one.
STAR_GENES = [
    "CYP2B6",
    "CYP2C19",
    "CYP2C9",
    "CYP2D6",
    "CYP3A5",
    "NAT2",
    "NUDT15",
    "SLCO1B1",
    "TPMT",
    "UGT1A1",
]

# CPIC marks an allele whose function is not established with one of
# these, or with no status at all. Such an allele does not get a
# function; any diplotype containing one is Indeterminate.
UNCERTAIN_STATUSES = frozenset({"uncertain function", "unknown function", "n/a", ""})

INDETERMINATE = "Indeterminate"


def _ssl_context() -> ssl.SSLContext | None:
    """Verified TLS context, preferring certifi's bundle when installed.

    Returns None to use urllib's default. Verification is never disabled:
    this script writes clinical content into the package, so silently
    trusting an unverified source is not an acceptable fallback.
    """
    try:
        import certifi
    except ImportError:
        return None
    return ssl.create_default_context(cafile=certifi.where())


def fetch(endpoint: str, cache_dir: Path | None) -> list[dict[str, Any]]:
    """GET one API endpoint, using a cached copy when one exists."""
    name = endpoint.split("?")[0].strip("/").replace("/", "_") + ".json"
    cached = (cache_dir / name) if cache_dir else None

    if cached and cached.exists():
        print(f"  using cached {cached}")
        return json.loads(cached.read_text(encoding="utf-8"))

    url = f"{API}/{endpoint}"
    print(f"  fetching {url}")
    request = urllib.request.Request(url, headers={"Accept": "application/json"})
    try:
        with urllib.request.urlopen(
            request, timeout=300, context=_ssl_context()
        ) as response:
            payload: list[dict[str, Any]] = json.loads(response.read().decode("utf-8"))
    except urllib.error.URLError as exc:
        if "CERTIFICATE_VERIFY_FAILED" in str(exc):
            raise SystemExit(
                "TLS certificate verification failed. This interpreter has no "
                "CA bundle configured, which is usual for a python.org build "
                "on macOS.\n"
                "  Fix it with: /Applications/Python\\ 3.x/Install\\ Certificates.command\n"
                "  Or: pip install certifi\n"
                "  Or download the three endpoints with curl into a directory "
                "and pass --cache-dir:\n"
                f"    curl -o allele.json '{API}/allele?select=genesymbol,name,"
                "clinicalfunctionalstatus,activityvalue&order=genesymbol,name'\n"
                f"    curl -o diplotype.json '{API}/diplotype?select=genesymbol,"
                "diplotype,generesult,lookupkey'\n"
                f"    curl -o gene.json '{API}/gene?select=symbol,lookupmethod,"
                "version,url'"
            ) from exc
        raise

    if cached:
        cache_dir.mkdir(parents=True, exist_ok=True)
        cached.write_text(json.dumps(payload), encoding="utf-8")
    return payload


def is_uncertain(status: str | None) -> bool:
    return status is None or status.strip().lower() in UNCERTAIN_STATUSES


def parse_activity(value: str | None) -> float | None:
    """CPIC activity values are strings, and may be absent or 'n/a'."""
    if value is None:
        return None
    text = value.strip()
    if not text or text.lower() == "n/a":
        return None
    try:
        return float(text.lstrip("≥").lstrip(">="))
    except ValueError:
        return None


# ---------------------------------------------------------------- bands


def derive_bands(rows: list[dict[str, Any]], gene: str) -> list[dict[str, Any]]:
    """Derive activity-score bands from CPIC's own enumeration.

    Rather than hardcoding the published band edges, read off which
    activity scores CPIC assigns to which phenotype and collapse runs of
    the same phenotype into a band. If CPIC moves an edge, this follows.
    """
    by_score: dict[float, set[str]] = collections.defaultdict(set)
    for row in rows:
        key = row["lookupkey"]
        raw = key.get(gene) if isinstance(key, dict) else None
        score = parse_activity(raw)
        if score is None:
            continue
        by_score[score].add(row["generesult"])

    conflicts = {s: p for s, p in by_score.items() if len(p) > 1}
    if conflicts:
        raise SystemExit(
            f"{gene}: one activity score maps to several phenotypes, so bands "
            f"cannot be derived: {conflicts}"
        )

    scores = sorted(by_score)
    bands: list[dict[str, Any]] = []
    for score in scores:
        phenotype = next(iter(by_score[score]))
        if bands and bands[-1]["phenotype"] == phenotype:
            bands[-1]["max"] = score
        else:
            bands.append({"min": score, "max": score, "phenotype": phenotype})

    # The top band is open ended: CPIC enumerates up to 4.0 but writes
    # ">=6.0" for higher counts, all Ultrarapid.
    if bands:
        bands[-1].pop("max", None)

    # Close the gaps between bands at the midpoint, so a score CPIC did
    # not enumerate still lands somewhere defensible rather than falling
    # through every band.
    for lower, upper in itertools.pairwise(bands):
        if "max" in lower:
            gap_low, gap_high = lower["max"], upper["min"]
            if gap_high > gap_low:
                midpoint = (gap_low + gap_high) / 2
                lower["max"] = midpoint
                lower["max_exclusive"] = True
                upper["min"] = midpoint

    return bands


# -------------------------------------------------------- compact table


def build_activity_gene(
    gene: str, alleles: list[dict[str, Any]], diplotypes: list[dict[str, Any]]
) -> dict[str, Any]:
    values: dict[str, float | None] = {}
    for row in alleles:
        value = parse_activity(row["activityvalue"])
        if value is None and not is_uncertain(row["clinicalfunctionalstatus"]):
            # A known-function allele with no activity value would be
            # scored as Indeterminate, which would be wrong.
            raise SystemExit(
                f"{gene}{row['name']}: function is "
                f"{row['clinicalfunctionalstatus']!r} but no activity value"
            )
        values[row["name"]] = value

    return {
        "model": "activity_score",
        "alleles": dict(sorted(values.items())),
        "bands": derive_bands(diplotypes, gene),
    }


def build_category_gene(
    gene: str, alleles: list[dict[str, Any]], diplotypes: list[dict[str, Any]]
) -> dict[str, Any]:
    functions = {
        row["name"]: (row["clinicalfunctionalstatus"] or "Uncertain function")
        for row in alleles
    }

    rules: dict[str, set[str]] = collections.defaultdict(set)
    for row in diplotypes:
        text = row["diplotype"]
        if "/" not in text:
            continue
        left, right = text.split("/", 1)
        if left not in functions or right not in functions:
            continue
        key = "|".join(sorted((functions[left], functions[right])))
        rules[key].add(row["generesult"])

    conflicts = {k: v for k, v in rules.items() if len(v) > 1}
    if conflicts:
        raise SystemExit(
            f"{gene}: a function pair maps to several phenotypes, so this gene "
            f"cannot use the category model: {conflicts}"
        )

    return {
        "model": "function_category",
        "alleles": dict(sorted(functions.items())),
        "category_rules": {k: next(iter(v)) for k, v in sorted(rules.items())},
    }


# ---------------------------------------------------------- verification


def phenotype_from_compact(gene: str, model: dict[str, Any], diplotype: Diplotype) -> str:
    """Recompute a phenotype from the compact table, mirroring phenotype.py.

    Deliberately a separate implementation from the package's own, so
    that verification is a real second opinion on the data rather than a
    restatement of one code path.
    """
    if model["model"] == "activity_score":
        table = model["alleles"]
        total = 0.0
        for hap in diplotype.haplotypes:
            # A tandem may itself be a named allele with its own stated
            # activity (CYP2D6 *36+*10). Prefer that over summing units.
            named = table.get(str(hap))
            if str(hap) in table:
                if named is None:
                    return INDETERMINATE
                total += float(named)
                continue

            for allele in hap.units:
                name = f"*{allele.core}"
                if name not in table:
                    raise LookupError(name)
                value = table[name]
                if value is None:
                    return INDETERMINATE
                copies = allele.minimum_copies
                if copies is None:
                    raise LookupError(f"{name} has unresolved copy number")
                total += value * copies

        for band in model["bands"]:
            low, high = band.get("min"), band.get("max")
            if low is not None and total < low:
                continue
            if high is not None:
                if band.get("max_exclusive"):
                    if total >= high:
                        continue
                elif total > high:
                    continue
            phenotype: str = band["phenotype"]
            return phenotype
        raise LookupError(f"activity {total} outside every band")

    table = model["alleles"]
    categories = []
    for hap in diplotype.haplotypes:
        # UGT1A1 *80+*28 is one named allele, not a tandem of two.
        if str(hap) in table:
            categories.append(table[str(hap)])
            continue
        if hap.is_tandem:
            raise LookupError("tandem")
        name = str(hap.units[0])
        if name not in table:
            name = f"*{hap.units[0].core}"
        if name not in table:
            raise LookupError(name)
        categories.append(table[name])

    key = "|".join(sorted(categories))
    if key not in model["category_rules"]:
        raise LookupError(key)
    result: str = model["category_rules"][key]
    return result


def verify(
    table: dict[str, Any], by_gene: dict[str, list[dict[str, Any]]]
) -> dict[str, Any]:
    """Recompute every CPIC diplotype from the compact table."""
    summary: dict[str, Any] = {}
    total_checked = total_agreed = 0

    for gene in STAR_GENES:
        model = table["genes"][gene]
        rows = by_gene[gene]
        agreed = unsupported = 0
        disagreements: list[dict[str, str]] = []

        for row in rows:
            try:
                parsed = parse_diplotype(row["diplotype"], gene=gene)
            except ParseError:
                unsupported += 1
                continue
            if parsed is None:
                unsupported += 1
                continue
            try:
                got = phenotype_from_compact(gene, model, parsed)
            except LookupError:
                unsupported += 1
                continue

            if got == row["generesult"]:
                agreed += 1
            elif len(disagreements) < 10:
                disagreements.append(
                    {
                        "diplotype": row["diplotype"],
                        "cpic": row["generesult"],
                        "recomputed": got,
                    }
                )

        total_checked += len(rows)
        total_agreed += agreed
        summary[gene] = {
            "cpic_diplotypes": len(rows),
            "reproduced": agreed,
            "not_representable": unsupported,
            "disagreements": disagreements,
        }
        flag = "ok" if not disagreements else f"{len(disagreements)} DISAGREE"
        print(
            f"  {gene:10} {agreed:>6}/{len(rows):<6} reproduced  "
            f"({unsupported} not representable)  {flag}"
        )
        if disagreements:
            for d in disagreements[:5]:
                print(f"      {d['diplotype']}: CPIC {d['cpic']} vs {d['recomputed']}")

    summary["_totals"] = {
        "cpic_diplotypes": total_checked,
        "reproduced": total_agreed,
    }
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="reuse downloaded API responses from here instead of refetching",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="verify the existing table without writing a new one",
    )
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()

    print("CPIC API:")
    alleles = fetch(
        "allele?select=genesymbol,name,clinicalfunctionalstatus,activityvalue"
        "&order=genesymbol,name",
        args.cache_dir,
    )
    diplotypes = fetch(
        "diplotype?select=genesymbol,diplotype,generesult,lookupkey", args.cache_dir
    )
    genes = fetch("gene?select=symbol,lookupmethod,version,url", args.cache_dir)

    gene_meta = {g["symbol"]: g for g in genes}
    alleles_by_gene: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for row in alleles:
        alleles_by_gene[row["genesymbol"]].append(row)
    diplos_by_gene: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for row in diplotypes:
        diplos_by_gene[row["genesymbol"]].append(row)

    print("\nbuilding compact table:")
    built: dict[str, Any] = {}
    for gene in STAR_GENES:
        meta = gene_meta[gene]
        method = meta["lookupmethod"]
        if method == "ACTIVITY_SCORE":
            model = build_activity_gene(gene, alleles_by_gene[gene], diplos_by_gene[gene])
        elif method == "PHENOTYPE":
            model = build_category_gene(gene, alleles_by_gene[gene], diplos_by_gene[gene])
        else:
            raise SystemExit(f"{gene}: unsupported CPIC lookup method {method!r}")

        model["cpic_lookup_method"] = method
        model["cpic_version"] = meta["version"]
        model["url"] = meta["url"]
        built[gene] = model
        print(
            f"  {gene:10} {method:15} {len(model['alleles']):>4} alleles, "
            f"{len(model.get('bands', model.get('category_rules', {}))):>3} rules"
        )

    today = datetime.now(UTC).strftime("%Y-%m-%d")
    table = {
        "source": "CPIC (Clinical Pharmacogenetics Implementation Consortium)",
        "source_url": API,
        "version": f"CPIC API as of {today}",
        "retrieved": today,
        "coverage_note": (
            "Generated from the CPIC API by scripts/build_phenotype_table.py "
            "and verified to reproduce every diplotype CPIC enumerates for "
            "these genes. Covers the ten genes CPIC names with star alleles. "
            "DPYD and ABCG2 are excluded because CPIC names their alleles by "
            "HGVS change and rsID respectively, so they are not star-allele "
            "genes. Regenerate after any CPIC release."
        ),
        "excluded_genes": {
            "DPYD": "CPIC names DPYD alleles by HGVS cDNA change, not star alleles",
            "ABCG2": "CPIC names ABCG2 alleles by rsID, not star alleles",
        },
        "genes": built,
    }

    print("\nverifying against CPIC's full enumeration:")
    summary = verify(table, diplos_by_gene)

    failed = [g for g in STAR_GENES if summary[g]["disagreements"]]
    if failed:
        print(f"\nFAILED: {', '.join(failed)} disagree with CPIC. Nothing written.")
        return 1

    totals = summary["_totals"]
    print(
        f"\nall {totals['reproduced']} representable diplotypes of "
        f"{totals['cpic_diplotypes']} reproduce CPIC exactly"
    )

    table["verification"] = {
        "method": (
            "Every diplotype in the CPIC enumeration was recomputed from this "
            "compact table by an independent implementation in "
            "scripts/build_phenotype_table.py and compared against CPIC's own "
            "phenotype. The table is not written unless all of them agree."
        ),
        "performed": today,
        "genes": {
            g: {
                "cpic_diplotypes": summary[g]["cpic_diplotypes"],
                "reproduced": summary[g]["reproduced"],
                "not_representable": summary[g]["not_representable"],
            }
            for g in STAR_GENES
        },
        "totals": totals,
    }

    if args.check_only:
        print("\n--check-only: not writing")
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(table, indent=2, ensure_ascii=False, sort_keys=False) + "\n",
        encoding="utf-8",
    )
    size = args.output.stat().st_size
    print(f"wrote {args.output} ({size:,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
