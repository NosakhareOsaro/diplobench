# Changelog

Format follows Keep a Changelog. Versions follow semantic versioning.

## [Unreleased]

### Added

- `data/truth/getrm_v4.json`, a real truth set: 1,032 GeT-RM consensus
  calls over 259 samples for CYP2C9, CYP2C19, CYP2D6, NUDT15, TPMT and
  UGT1A1, with the source tables and their checksums under
  `data/truth/sources/`.
- `scripts/build_getrm_truth.py`, which builds it. Ambiguous entries
  are excluded rather than resolved, notation rewrites are named, and
  where two sources disagree the precedence applied is recorded with
  both values.
- `scripts/extract_pharminform_validation.py`, which turns a
  PharmInform validation run into a call table, discarding that run's
  own verdicts and keeping only the calls.
- `scripts/build_phenotype_table.py`, which regenerates the phenotype
  table from the CPIC API and verifies it reproduces all 25,666
  diplotypes CPIC enumerates for the ten star-named genes before
  writing it.
- Support for the `x≥3` copy-number form, a stated lower bound, kept
  distinct from an exact count and from `xN`. A bounded count still
  yields an exact phenotype when extra copies could not change the
  band, and raises when they could.
- Named tandem alleles. UGT1A1 `*80+*28` and CYP2D6 `*36+*10` are
  single CPIC alleles with their own stated function, not two alleles
  to combine.
- `Indeterminate` as a phenotype result for alleles CPIC lists without
  an established function, rather than treating them as unassignable.
- Phenotype table provenance and its verification totals are recorded on
  each run and printed in the report.

### Changed

- `phenotype_tables.json` is now generated from CPIC rather than
  hand-written, and covers ten genes instead of six.
- DPYD and ABCG2 are no longer covered. CPIC names DPYD alleles by HGVS
  cDNA change and ABCG2 alleles by rsID, so neither is a star-allele
  gene. The reason is recorded in the table and printed in the report.
- CPIC's hedged phenotypes (`Likely Poor Metabolizer`) are preserved
  rather than collapsed.

### Fixed

- `*1x1` compared unequal to `*1` although both state one copy. All
  spellings of one copy now normalise to the same call. Two tools
  reporting the same thing were being scored as disagreeing.
- `*1xN` parsed as suballele `XN` rather than as an unresolved copy
  number, because the letter-suballele branch of the regex consumed the
  copy-number suffix.
- An activity band carrying `min_exclusive` without `min` compared a
  float against `None`.

### To do before 0.2.0

- Adapters for PyPGx, ursaPGx and Cyrius. The published benchmark
  (see `docs/design.md`) rates PyPGx and Cyrius highly, so their absence
  is the most significant coverage gap here. Writing them needs real
  output from each tool: the project's own rule is that fixtures come
  from real runs, not from guessed schemas.
- Add a VCF-reading adapter for callers that emit diplotype calls in a
  VCF rather than their own format.
- Check the StellarPGx and Aldy adapters against current releases. Those
  fixtures were written from published output formats, not from a live
  run of each tool.
- Obtain a real truth set. The GeT-RM consensus genotypes are not
  available in machine-readable form from a free source, so they have
  to be transcribed from the published tables and checked with
  `diplobench validate-truth`.

## [0.1.0] - 2026-12-30

First release.

### Added

- Star allele nomenclature parsing: suballeles in both the numeric
  (`*2.001`) and legacy letter (`*3A`) forms, copy number including
  unresolved `xN`, tandem haplotypes (`*36+*10`), and order-independent
  diplotype comparison.
- Four comparison levels: `exact`, `core`, `core_cn_agnostic` and
  `phenotype`.
- Concordance over attempted calls with Wilson score intervals, and
  no-call rate reported separately over the same cohort.
- Stratification by population and super-population, with a chi-square
  homogeneity test that is withheld when any expected cell count falls
  below 5.
- Phenotype assignment from a versioned data file supporting both the
  CPIC activity score and function category models.
- Adapters for PharmCAT, StellarPGx, Aldy, PharmInform, and a generic
  delimited table.
- Run manifests recording the git revision, environment, and a SHA-256
  checksum of every input.
- `diplobench` command line interface with thresholds for CI use, which
  compare the lower bound of the interval rather than the point
  estimate.

### Notes

The no-dependency constraint is deliberate. The package has to install
into an environment that already holds the genotyping tools, several of
which pin numpy and scipy, so the regularised incomplete gamma function
behind the chi-square test is implemented here rather than imported.
