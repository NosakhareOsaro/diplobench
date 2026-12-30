# Adding an adapter

An adapter turns one tool's output into a `CallSet`: a mapping from
`(sample, gene)` to the diplotype string the tool produced.

Before writing one, check whether the `table` adapter will do. Many
tools can be coaxed into a three-column TSV with a short script, and a
TSV with a recorded checksum is easier to audit than an adapter.

## The contract

```python
from pathlib import Path

from diplobench.adapters.base import AdapterError, CallerAdapter, CallSet, register


@register
class MyToolAdapter(CallerAdapter):
    name = "mytool"
    target_version = "MyTool 3.x TSV output"

    def load(self, path: str | Path) -> CallSet:
        path = Path(path)
        call_set = CallSet(tool=self.name, source=str(path))
        # ... populate it ...
        return call_set
```

`@register` adds it to the registry, so `--calls mytool=PATH` works and
`diplobench adapters` lists it. Import the module in
`src/diplobench/adapters/__init__.py` so the registration happens.

Populate with `call_set.add(sample, gene, diplotype)`.

## Three rules

**1. Do not normalise the diplotype.**

Pass through the string the tool produced. Do not reorder haplotypes,
strip suballeles, expand `xN`, or rewrite separators. Normalisation
happens once, in `nomenclature.py`, applied identically to every tool.
An adapter that tidies its own tool's output makes that tool look better
for reasons unconnected to genotyping, and the effect is invisible in
the results.

Stripping a gene prefix (`CYP2D6*1/*4` to `*1/*4`) is not normalisation
and the parser handles it anyway.

**2. Ambiguity is a no-call.**

Where the tool reports several candidate diplotypes without resolving
between them, record `"no call"`, with the candidates kept in the string
if that is useful for the report:

```python
if len(candidates) > 1:
    call_set.add(sample, gene, "no call")
    call_set.note(f"{sample} {gene}: {len(candidates)} candidates reported")
    return
```

Taking the first candidate scores as correct roughly half the time by
chance, which inflates concordance with no genotyping behind it.

**3. Raise on output you do not recognise.**

```python
raise AdapterError(
    f"{path}: expected a 'Diplotype' column; "
    f"the adapter targets {self.target_version} and found {sorted(columns)}"
)
```

Do not return an empty `CallSet` or substitute a no-call for a parse
failure. A tool whose output format changed and a tool that called
nothing produce the same empty result but mean completely different
things. Name what was expected and what was found, so the person reading
the error can tell which it is.

## Distinguishing absent from declined

`CallSet.get` returns `None` for a sample or gene the tool has no row
for, and `"no call"` for one it explicitly declined. The benchmark
reports these separately: an absent sample usually means a pipeline
failure, a declined one is a decision the caller made.

So do not fill in no-calls for samples the tool did not emit. Record
only what is in the output.

## Filters

If the tool has a confidence score or similar, a filter may be worth
exposing as a constructor argument. Two requirements:

- **Default off.** Filtering one tool's output but not the others is not
  a like-for-like comparison.
- **Filtered calls become no-calls, not absences.** The cost of the
  filter has to land in the no-call rate, or filtering becomes a free
  way to raise concordance.

`pharminform.py` is the worked example.

## Tests

Add a fixture under `tests/fixtures/<tool>/` and a test class in
`tests/test_adapters.py`. Cover, at minimum:

- a normal call read correctly
- an ambiguous call becoming a no-call
- malformed input raising `AdapterError` with a useful message
- whatever the tool's no-call token is, passed through unchanged

The fixture is the format contract. When the tool changes its output,
the fixture is what tells you, so write it from real output and say in a
comment which version it came from.

If the tool's no-call token is not already in `NO_CALL_TOKENS` in
`nomenclature.py`, add it there, with a test. That list is why a token
like `not called` does not surface as an unparseable call.
