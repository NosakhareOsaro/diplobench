# Truth sets

`getrm_v4.json` is the real one: 1,032 consensus calls over 259 samples
for CYP2C9, CYP2C19, CYP2D6, NUDT15, TPMT and UGT1A1, built from the
GeT-RM consolidated tables under `sources/getrm_v4/`. Rebuild it with:

```sh
python3 scripts/build_getrm_truth.py
```

`example_truth.json` is a worked example of the format, not a usable
truth set.

The source is the CDC Genetic Testing Reference Material Coordination
Program (GeT-RM), which publishes consensus pharmacogenetic genotypes
for Coriell reference materials, established across multiple
laboratories and platforms.

<https://www.cdc.gov/labquality/get-rm/>

## How the consolidated tables are read

The published tables are written for human readers, so the build script
has to make three kinds of decision, and records every one of them in
the file it writes.

**Ambiguity is excluded, not resolved.** `*1/*1 (*1/*17)` and
`*1/*4 or *4/*17` are the table offering two readings. Picking the first
would credit a caller for choosing either one, roughly half the time, so
these are dropped with the reason recorded. So are entries reading
`no consensus`. 51 entries were excluded this way, listed individually
under `excluded_entries`.

**Notation is rewritten, and the rules are named.** `(*28 + *60)` is one
haplotype carrying two variants, which is what `*28+*60` means. That is
transcription rather than interpretation. An allele in parentheses on
its own, `*28/(*60)`, is one the source inferred rather than observed;
the brackets are dropped, the allele is kept, and the truth set records
in its limitations that those calls rest on inference.

**Where two sources disagree, precedence is declared.** The CN-aware
2019 CYP2D6 study takes precedence over the consolidated table for the
samples it covers, and each override is written out with both values
under `source_overrides`.

One entry, `(*36+)10/*41`, is a typo in the source: the bracket is
misplaced and a `*` is missing. It is excluded rather than guessed at.

Build your own the same way: transcribe into the format shown in the
example, fill in the provenance block, which is required rather than
optional metadata, and run `diplobench validate-truth <file>`, which
checks the format, reports coverage per gene and prints the checksum
before a long run.

## What a truth set is not

It is not a gold standard. Published consensus genotypes carry the
method bias of whatever established them: an allele that the methods
used to build the consensus could not see is absent from the consensus,
not absent from the sample.

Two consequences for reading any figure this produces:

1. Where a caller disagrees with the consensus, the caller is not
   automatically wrong. Discordant calls are listed individually in the
   report so they can be inspected rather than only counted.

2. Reference material panels over-represent normal-function alleles and
   under-represent alleles first described in under-studied populations.
   A caller that correctly finds a novel allele will be scored as
   discordant. This matters most for exactly the comparison this tool
   exists to make.

Record both points in the `limitations` field, which the report prints
above the results rather than in a footnote.
