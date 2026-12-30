# Design notes

Why the measurement is set up this way. The README says what the tool
does; this says what it refuses to do and what that costs.

## The problem being solved

Published accuracy figures for star allele callers are not comparable.
Three things vary between papers and none of them are usually stated
precisely enough to adjust for:

1. The reference panel. Different sets of samples, with different allele
   frequency distributions.
2. The resolution of the comparison. Whether `*2.002` counts as `*2`,
   and whether a duplication counts at all.
3. The treatment of no-calls. Whether a declined call is a miss, is
   excluded, or is not mentioned.

The third is the one that moves numbers most and is reported least. A
caller that declines 30% of samples and is right on the rest can publish
97% accuracy, and a caller that attempts everything and is right 93% of
the time looks worse while being more useful.

This tool fixes all three and prints its choices next to every figure.

## Concordance is over attempted calls

A no-call and a wrong call are different failures with different
clinical consequences. A no-call sends the prescriber back to standard
dosing, which is where they already were. A wrong call changes the dose,
possibly in the wrong direction.

So:

```
concordance = matches / (matches + mismatches)
no-call rate = (no-calls + unparseable) / (samples with a consensus call)
```

The denominators differ on purpose and both are printed. A reader who
wants the single combined figure can compute it; a reader given only the
combined figure cannot recover these.

Unparseable output counts in the no-call numerator. It is a failure to
produce a usable call, even though it is not a declared no-call, and the
report lists it separately so it can be traced to an adapter mismatch
rather than assumed to be the tool's fault.

## Four resolutions, not one

| Level | Suballele | Copy number | Use |
|---|---|---|---|
| `exact` | compared | compared | suballele reporting fidelity |
| `core` | collapsed | compared | the usual default |
| `core_cn_agnostic` | collapsed | ignored | short reads against a long-read or qPCR consensus |
| `phenotype` | via table | via table | clinical consequence |

`phenotype` is the level that answers the question a prescriber has. A
diplotype error that stays inside the same metaboliser band changes no
prescription, and a benchmark that scores it as a failure overstates the
clinical cost. Both the structural and phenotype figures are reported
because they answer different questions, and the gap between them is
itself informative: a large gap means the tool's errors are mostly
clinically silent.

`core_cn_agnostic` exists because scoring every missed duplication as a
mismatch, when comparing a short-read caller against a consensus built
with copy number assays, measures the sequencing technology rather than
the caller.

## Iteration is driven by the truth set

The benchmark loops over consensus calls and asks each tool what it said
about them. It does not loop over each tool's output.

This is the structural reason a tool cannot flatter itself here. If
iteration were driven by the call files, a tool that emitted nothing for
the hard samples would have a smaller denominator and a higher score. By
driving from the truth set, absent output becomes a no-call for that
tool and lands in its no-call rate. Samples where a tool produced no
output at all are also tracked separately from explicit no-calls, since
the first usually means a pipeline failure and the second is a decision
the caller made.

## Intervals, and why thresholds use the lower bound

Reference material panels are small. GeT-RM covers on the order of a
hundred and change samples, and a per-population breakdown can leave
single digits per group. At n=8, 8/8 correct has a 95% Wilson interval
of roughly 0.68 to 1.00.

Point estimates at those counts are nearly meaningless, so:

- Every proportion is printed with its interval and its denominator.
- `--min-concordance` compares the **lower bound**. A tool cannot pass a
  CI gate by being tested on four samples.
- The report says, in the body rather than a footnote, that two strata
  only differ if their intervals separate.

Wilson rather than the normal approximation because the normal
approximation is wrong at exactly the proportions that matter here. At
10/10 it gives an interval of zero width at 1.0; at 0/10 it gives
0.0 to 0.0. Both are false. Wilson stays inside [0, 1] and does not
collapse at the boundaries.

## The homogeneity test is withheld, not footnoted

A chi-square test across strata is reported only when every expected
cell count is at least 5. Below that the approximation does not hold and
the p-value is not meaningful.

The choice was to withhold the number entirely rather than print it with
a caveat. A p-value printed with a warning gets quoted without the
warning. The report prints the smallest expected cell count instead, so
a reader can see why there is no test and what would be needed for one.

This means the default GeT-RM cohort will often produce no p-value. That
is the correct output for that sample size, and the intervals are what
the comparison rests on.

## Population stratification

Star allele frequencies differ substantially between populations, and
the allele definition tables and the validation panels behind most
callers are built largely from European-ancestry data. A single overall
figure averages across that and hides the thing most worth knowing: not
how accurate a caller is, but whether its accuracy is even.

The labels used are the super-population and population codes the
reference panels carry. They are a coarse and contested summary of
population structure, they conflate self-reported ancestry with genetic
variation, and they are not biological categories. They are used anyway
because they are what the public panels and the published reference
material tables provide, and because the alternative of finer labels
leaves too few samples per group to support any interval at all.

Three consequences are built in rather than left to the reader:

- Population-level results are reported alongside super-population
  results wherever counts allow, since the finer labels are less lossy.
- Samples absent from the panel go into an `unassigned` stratum rather
  than being dropped, so a mismatch between the panel and the call files
  is visible instead of silently shrinking the cohort.
- `--min-stratum-size` trims only the stratified tables. The overall
  figure never changes with a display threshold.

The strongest claim this design supports is that a caller performed
differently on the samples labelled one way than on the samples labelled
another way, in this panel, at this sample size. That is a narrower
claim than "worse for African populations" and it is the one the data
supports.

## No runtime dependencies

The constraint is that the package installs into an environment that
already holds the genotyping tools, several of which pin numpy and
scipy. A dependency conflict at that boundary means the benchmark
doesn't get run.

The cost is the regularised incomplete gamma function behind
`chi_square_sf`, implemented here as a series expansion below the
crossover and a modified Lentz continued fraction above it. That is
about sixty lines that scipy would have provided. It is tested against
published chi-square quantiles rather than against scipy, and the two
expansions are tested for agreement at their boundary.

This is the one place the no-dependency rule costs real complexity.
Everything else in the package is comfortably standard library work. CI
asserts the dependency list is still empty, because a dependency added
by accident would not fail any test.

## Phenotype tables are data, not code

Phenotype assignment is clinical content with a version, an owner and a
release schedule. It lives in a JSON file with its source recorded, and
the report prints that version.

The bundled table is generated from the CPIC API and verified against
it. CPIC enumerates 25,666 diplotypes across the ten star-named genes;
the generator recomputes every one of them from the compact table, using
a second implementation written separately from the package's own, and
refuses to write the file unless all 25,666 agree. A weighted sample is
kept as a test fixture so the check also runs on every test run.

The verification is the point. A hand-maintained phenotype table drifts
silently, and a wrong phenotype is not visibly wrong. Deriving the table
from the authority and proving equivalence is the only way to know it is
right, and the alternative, transcribing published band edges by hand,
is how the earlier reduced table in this repository came to reimplement
CYP2C19 as function-pair rules when CPIC in fact enumerates it.

Three distinctions the table has to preserve:

**Indeterminate is an answer.** CPIC assigns no function to 111 of 208
CYP2D6 alleles. Its answer for a diplotype containing one is
`Indeterminate`, not an error. Treating that as unassignable would move
roughly 72% of CYP2D6's enumerated diplotypes out of the comparison.

**An absent allele is not the same as an unassigned one.** CPIC knows
`*102` and declines to give it a function; it has never heard of
`*4321`. The first is a result, the second raises. Defaulting an
unrecognised allele to normal function would convert every gap in the
table into a silent concordance improvement, because both sides would
agree on the default.

**A tandem can be one named allele.** UGT1A1 `*80+*28` and CYP2D6
`*36+*10` are single entries in CPIC's allele table with their own
stated function, not two alleles to be combined. Decomposing them is
what made 17 UGT1A1 diplotypes unrepresentable in the first attempt at
this table.

## Related work

The question this tool measures has been studied. Gros-La-Faige,
Génin and Herzig, "Benchmark of Open-Access Star-Allele Callers to
Accurately Assess Haplotypes and Phenotypes in Pharmacogenetic Studies",
*Clinical Pharmacology and Therapeutics* (2026), doi:10.1002/cpt.70365,
compares PyPGx, ursaPGx, PharmCAT and Aldy across several genes and
input data types, and reports how caller concordance varies with
population ancestry. They found PyPGx and Aldy generally strongest, with
ursaPGx best for CYP2D6 via Cyrius, and that imputation substantially
recovers performance when only SNP-chip or low-pass data is available.

So ancestry-stratified caller comparison is not a new idea, and this tool
should not be presented as if it were. What it adds is of a different
kind:

- It is a reusable, installed, tested harness rather than the analysis
  behind one paper. The measurement choices are enforced by code and
  checked by tests, so the same comparison can be rerun against a new
  caller release, or a different panel, without redoing the study.
- It separates no-calls from errors as a first-class output, reports
  intervals rather than point estimates, and withholds the homogeneity
  test when the approximation does not hold.
- It records provenance for every input and the phenotype table, so a
  figure can be traced to the files that produced it.
- It includes StellarPGx, which that benchmark does not. StellarPGx is
  the caller used in the published sub-Saharan African CYP2D6
  characterisations, so leaving it out means not measuring the state of
  the art for those populations.

Conversely, PyPGx, ursaPGx and Cyrius have no adapter here yet, and the
published comparison rates two of them highly. That is the most
significant coverage gap in this tool, and it is a gap in the comparison
most worth making.

## Building a truth set from a published table

The GeT-RM consolidated tables are typeset for human readers, and three
properties of them have to be handled before they are a truth set.

**An ambiguous consensus is not a truth value.** `*1/*1 (*1/*17)` means
the laboratories did not converge. Resolving it to the first reading
would credit a caller for picking either one about half the time, which
would be a measurement artefact sitting inside the thing everything
else is measured against. Those entries are excluded, individually, with
the reason recorded in the file. 51 of 1,083 entries went this way, and
the counts are printed next to the coverage figures so a reader can see
the denominator was chosen rather than found.

**Notation is not interpretation.** `(*28 + *60)` is one haplotype
carrying two variants, written with brackets and spaces; `*28+*60` is
the same call. Rewriting it is transcription. The rules applied are
named in the output so the rewrite can be checked, rather than being
buried in a regular expression.

**Sources disagree, so precedence has to be declared.** The 2019
CN-aware CYP2D6 study and the consolidated table give NA18564 as
`*2A/*36+*10` and `*2/*36+*10`. The study takes precedence for the
samples it covers, and the override is written out with both values
rather than silently applied.

The build refuses to write a file whose entries do not parse, and
reloads what it wrote through the ordinary loader before reporting
success. This matters more than it looks: an unparseable truth entry
discovered half way through a benchmark run wastes the run, and a
silently dropped one shrinks the denominator without saying so.

## Known limitations

- No VCF adapter yet, so a caller that emits variant calls rather than
  diplotypes cannot be included without a conversion step.
- The adapters were written against published output formats. Only the
  fixtures guarantee their shape, not a live run of each tool.
- Tandem arrangements that CPIC does not name as single alleles are
  still reported as unsupported at the phenotype level, because
  assigning a phenotype would be a guess. The common arrangements
  (`*36+*10` and relatives) are named by CPIC and are handled.
- DPYD and ABCG2 are out of scope for the phenotype table, since CPIC no
  longer names their alleles with star nomenclature.
- Lower-bounded copy numbers (`*10x≥3`) can be genuinely unassignable:
  if more copies than the stated minimum would cross a band edge, no
  phenotype is returned. Where the bounded allele has no activity, or
  the minimum already reaches the open-ended top band, the phenotype is
  exact despite the count being unknown.
- Concordance against a consensus is not clinical accuracy, and nothing
  here measures outcomes.
