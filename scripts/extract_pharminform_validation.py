#!/usr/bin/env python3
"""Turn a PharmInform validation run into a call table diplobench can read.

PharmInform records its own validation as outcomes that already carry a
verdict. Only the call it made is taken here; the verdict is discarded
and recomputed, because a benchmark that trusts a tool's own scoring of
itself is not measuring anything.

Rows the run marked ``skipped_no_data`` are dropped rather than written
as no-calls. In those rows the tool was never given input, which is a
different thing from a tool declining to call, and writing them as
no-calls would attribute a gap in the sample panel to the caller.
Dropped rows are absent from the table, so diplobench records them as
output the tool did not produce, which is what happened.

The output of this run is not committed. It belongs to PharmInform, and
it is regenerated from the file named on the command line.

Usage::

    python3 scripts/extract_pharminform_validation.py \\
        ~/Documents/Projects/PharmInform/validation/getrm_30x_live_results.json \\
        -o /tmp/pharminform_30x.tsv
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

# Genes whose consensus this benchmark compares with star alleles.
# DPYD is recorded by PharmInform as HGVS cDNA changes, which is how
# CPIC names them now and is not star nomenclature, so it is not read.
STAR_GENES = ("CYP2C9", "CYP2C19", "CYP2D6", "NUDT15", "TPMT", "UGT1A1")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="a *_live_results.json file")
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()

    with open(args.results, encoding="utf-8") as handle:
        payload = json.load(handle)

    rows: list[tuple[str, str, str]] = []
    skipped: Counter[str] = Counter()

    for gene, block in payload.items():
        if gene not in STAR_GENES:
            skipped[f"{gene}: not compared as star alleles"] += len(
                block.get("outcomes", [])
            )
            continue
        for outcome in block.get("outcomes", []):
            called = outcome.get("called_diplotype")
            if called is None:
                skipped[f"{gene}: no input data for the sample"] += 1
                continue
            rows.append((outcome["coriell_id"], gene, called))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("sample", "gene", "diplotype"))
        writer.writerows(sorted(rows))

    print(f"wrote {len(rows)} calls to {args.output}")
    by_gene = Counter(gene for _, gene, _ in rows)
    for gene, n in sorted(by_gene.items()):
        print(f"  {gene:9s} {n}")
    print("\nnot written:")
    for reason, n in sorted(skipped.items()):
        print(f"  {n:4d}  {reason}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
