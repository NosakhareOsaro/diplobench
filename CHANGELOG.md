# Changelog

Format follows Keep a Changelog. Versions follow semantic versioning.

## [Unreleased]

### To do before 0.2.0

- Regenerate `phenotype_tables.json` from the current CPIC release. The
  bundled table is a reduced extract and must not be used for reported
  figures.
- Add a VCF-reading adapter so callers that emit variant calls rather
  than diplotypes can be included.
- Check the StellarPGx and Aldy adapters against current releases. The
  fixtures were written from published output formats, not from a live
  run of each tool.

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
