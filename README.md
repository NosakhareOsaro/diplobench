# diplobench

Concordance benchmarking for pharmacogene star allele callers, stratified by
population group.

Several open tools call star alleles from sequencing data, and their published
accuracy figures are not comparable with each other. They are measured against
different reference panels, at different levels of nomenclature resolution, and
with no-calls handled differently or not reported at all. This package makes
those three choices explicit and holds them fixed across every tool it compares.

**Status:** research software. Not a clinical tool, not a medical device, and
not validated for any clinical purpose. Concordance against a reference panel is
not clinical accuracy.

## What it does

Takes the output each caller already produces, compares it against a consensus
truth set, and reports:

- concordance with a 95% Wilson interval, over calls the tool attempted
- no-call rate, reported separately, over samples that have a consensus call
- both of the above broken down by population and super-population
- a homogeneity test across strata, withheld when the chi-square approximation
  does not hold
- every discordant call, so disagreements can be inspected rather than counted

It does not run the callers. Pinning four genotyping tools into one environment
is a packaging problem with no good answer, and a benchmark that only runs where
all four install is a benchmark nobody runs.

## Why the three choices matter

**Resolution.** A caller returning `*2.002/*4.001` against a consensus of
`*2/*4` has found the same two core alleles at finer resolution. Scoring that as
a mismatch measures suballele reporting, not genotyping. Four levels are
available and the one used is printed next to every figure:

| Level | Meaning |
|---|---|
| `exact` | suballele and copy number must match |
| `core` | suballeles collapsed, copy number compared |
| `core_cn_agnostic` | suballeles collapsed, copy number ignored |
| `phenotype` | compared as metaboliser phenotype |

`core_cn_agnostic` exists for comparing a short-read caller against a
consensus backed by long reads or qPCR. Scoring every duplication as a mismatch
there tells you only that short reads cannot see duplications, which was already
known.

`phenotype` is the clinically meaningful level. A wrong diplotype that lands in
the right phenotype band changes no prescription.

**No-calls.** A caller declining to call is a different failure from a caller
calling wrongly. Collapsing the two into one accuracy figure rewards a tool for
refusing the hard samples, which is the most common way a benchmark flatters
whatever it is benchmarking. Concordance here is computed over attempted calls,
with no-call rate alongside it. Neither number is interpretable alone.

**Population structure.** Star allele frequencies differ markedly between
populations, and the allele definition tables are built mostly from European
reference data. A single overall concordance figure averages over that. Reported
per population, the figure can differ substantially, and the direction of the
difference is the result.

Super-population labels are a coarse and contested summary. They are used
because they are what the reference panels and the published reference material
tables carry, and because five samples support no useful interval. They are not
biological categories. Population-level stratification is reported alongside
them wherever sample counts allow.

## Install

```sh
pip install -e .
```

Python 3.11 or newer. No runtime dependencies outside the standard library, so
it installs into an environment holding the genotyping tools without forcing a
dependency resolution.

## Use

```sh
diplobench run \
  --truth data/truth/getrm.json \
  --panel data/panels/1kgp.panel \
  --calls pharmcat=results/pharmcat \
  --calls stellarpgx=results/stellarpgx \
  --calls table=results/other_tool.tsv \
  --gene CYP2D6 --gene CYP2C19 \
  --level core --level phenotype \
  --out run-2026-12-30
```

Writes three files into `--out`:

- `report.md`, written to be read
- `results.json`, every figure, for further analysis
- `manifest.json`, what was compared and in what environment, with input
  checksums

Thresholds for CI use. `--min-concordance` compares the **lower bound** of the
interval, not the point estimate, so a small sample cannot pass by luck:

```sh
diplobench run --truth ... --calls ... --min-concordance 0.95 --max-no-call-rate 0.10
```

Exit codes: `0` met every threshold, `1` ran but a threshold was not met,
`2` could not run.

Other commands:

```sh
diplobench adapters                           # what can be read
diplobench validate-truth data/truth/x.json   # check a truth set before a long run
diplobench parse '*36+*10/*2'                 # show normalised forms
diplobench phenotype --gene CYP2D6 --diplotype '*1x2/*4'
```

## Adapters

`--calls` takes `ADAPTER=PATH`.

| Adapter | Reads | Targets |
|---|---|---|
| `table` | TSV or CSV with sample, gene, diplotype columns | any |
| `pharmcat` | reporter JSON | PharmCAT 2.x |
| `stellarpgx` | per-sample genotype text | StellarPGx 1.2 |
| `aldy` | `.aldy` solution files | Aldy 4.x |
| `pharminform` | report JSON | PharmInform 0.2 |

`table` is the path of least resistance and the one to use for a caller with no
adapter, or for calls pulled from a database or a published supplementary table.

Three things the adapters do deliberately:

1. **They do not normalise nomenclature.** The string the tool produced is
   carried through unchanged. Normalisation happens once, in one place, applied
   to every tool identically. An adapter that tidies its own output makes its
   tool look better for reasons unrelated to genotyping.

2. **Ambiguity becomes a no-call.** Where a tool reports several candidate
   diplotypes and no resolved call, that is recorded as a no-call rather than
   resolved by taking the first. Taking the first turns an ambiguous call into a
   correct one roughly half the time, which is a measurement artefact.

3. **Unrecognised strings raise.** Output that will not parse is reported as
   unparseable and attributed in the report, rather than absorbed into the
   no-call count. Check the adapter against the output version before reading
   those as tool failures.

Output shapes are version-specific. The fixtures under `tests/fixtures` define
the contract; when a tool changes its output, a fixture is what tells you.

## Truth sets

`data/truth/getrm_v4.json` ships with the package: 1,032 GeT-RM consensus calls
over 259 samples for CYP2C9, CYP2C19, CYP2D6, NUDT15, TPMT and UGT1A1, built by
`scripts/build_getrm_truth.py` from the consolidated tables under
`data/truth/sources/`. The build excludes rather than resolves the 51 entries
where the published table offers two readings or states that no consensus was
reached, and lists each one with its reason; see `data/truth/README.md`.

A truth set bundles calls with provenance in one file. Provenance is required,
not optional metadata:

```json
{
  "name": "getrm-2025",
  "provenance": {
    "source": "GeT-RM consolidated pharmacogenetic reference material genotypes",
    "version": "V4",
    "retrieved": "2026-12-30",
    "url": "https://www.cdc.gov/labquality/get-rm/",
    "limitations": [
      "Reference material panels over-represent normal-function alleles."
    ]
  },
  "calls": { "NA12878": { "CYP2C19": "*1/*17" } }
}
```

The file is checksummed at load and the checksum goes into the report, because a
path is not an identity.

**A truth set is not a gold standard.** Published consensus genotypes carry the
method bias of whatever established them. An allele invisible to the methods
used to build the consensus is absent from the consensus, not absent from the
sample. Where a caller and the consensus disagree, the caller is not
automatically wrong. That matters here specifically: novel star alleles
continue to be described in populations that the reference tables were not built
from, and a caller that finds one will be scored as discordant by a benchmark
that treats consensus as truth.

## Phenotype tables

Phenotype assignment is clinical content with a version and an owner, so it
lives in a data file with a recorded source rather than in code. Two models are
supported because CPIC uses both: activity score, where allele values are summed
and the total falls into a band, and function category, where a pair of allele
labels maps to a phenotype.

The bundled table at `src/diplobench/data/phenotype_tables.json` is generated
from the CPIC API by `scripts/build_phenotype_table.py` and covers the ten genes
CPIC names with star alleles: CYP2B6, CYP2C19, CYP2C9, CYP2D6, CYP3A5, NAT2,
NUDT15, SLCO1B1, TPMT and UGT1A1.

CPIC enumerates every diplotype for these genes, 25,666 in total. The bundled
table is the compact form of that, and the generator **verifies it reproduces
all 25,666 of CPIC's own answers** before writing it. A sample of the
enumeration is kept as a test fixture so the package is checked against CPIC on
every run, not just at generation time. Regenerate after any CPIC release:

```sh
python3 scripts/build_phenotype_table.py
```

DPYD and ABCG2 are excluded on purpose. CPIC now names DPYD alleles by HGVS
cDNA change (`c.1905+1G>A`) and ABCG2 alleles by rsID, so neither is a
star-allele gene any more. A caller emitting legacy DPYD star names needs a
mapping step first, which is a separate problem.

Three behaviours worth knowing:

- **An allele with no established function gives `Indeterminate`, not an
  error.** That is CPIC's own answer, and 111 of 208 CYP2D6 alleles are in that
  state. Treating it as a failure would move thousands of real calls out of the
  comparison.
- **An allele absent from the table raises.** The distinction matters: CPIC
  knows `*102` and declines to assign it a function, but has never heard of
  `*4321`. The first is an answer, the second is a gap. Assuming normal function
  for an unrecognised CYP2D6 allele is the single most consequential wrong
  default available here.
- **CPIC's hedged phenotypes are preserved.** `Likely Poor Metabolizer` is not
  collapsed into `Poor Metabolizer`, because collapsing them would overstate
  certainty.

## Documentation

- [`docs/design.md`](docs/design.md) covers the measurement decisions,
  why the homogeneity test is withheld rather than footnoted, what the
  stratification does and does not support, and the known limitations.
- [`docs/adding-an-adapter.md`](docs/adding-an-adapter.md) is the
  how-to for a new caller.
- [`data/truth/README.md`](data/truth/README.md) explains how to build a
  truth set and why it is not a gold standard.

## Development

```sh
pip install -e '.[dev]'
pytest
ruff check .
mypy
```

The test suite runs offline. The statistics are checked against published
chi-square quantiles and Wilson intervals rather than against the
implementation's own output.

## Licence

MIT. See `LICENSE`.
