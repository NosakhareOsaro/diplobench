# Truth sets

`example_truth.json` is a worked example, not a usable truth set.

The intended real source is the CDC Genetic Testing Reference Material
Coordination Program (GeT-RM), which publishes consensus pharmacogenetic
genotypes for Coriell reference materials, established across multiple
laboratories and platforms.

<https://www.cdc.gov/labquality/get-rm/>

Transcribe the consensus table into the format shown in the example and
fill in the provenance block, which is required rather than optional
metadata. `diplobench validate-truth <file>` checks the format, reports
coverage per gene and prints the checksum before a long run.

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
