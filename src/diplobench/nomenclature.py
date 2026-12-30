"""Parsing and normalisation of star allele nomenclature.

Diplotype strings coming out of different callers are not directly
comparable as text. The same underlying call can be written
``*1/*2``, ``*2/*1``, ``*1.001/*2.002`` or ``CYP2D6*1/CYP2D6*2``, and
CYP2D6 adds copy number (``*1x2``) and tandem arrangements produced by
gene conversion (``*36+*10``). Comparing raw strings therefore
understates agreement, sometimes badly.

This module turns a diplotype string into a structure that can be
compared at a chosen level of resolution. It does not decide whether two
calls agree; that is :mod:`diplobench.compare`.

Nomenclature reference: PharmVar allele designations, plus the older
letter-suffixed suballeles (``*1A``) still emitted by some tools and
present in older consensus tables.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from functools import total_ordering
from typing import Any

__all__ = [
    "Allele",
    "Haplotype",
    "Diplotype",
    "ParseError",
    "parse_diplotype",
    "parse_haplotype",
    "is_no_call",
    "NO_CALL_TOKENS",
]


# Tokens that mean "this caller declined to make a call". Kept
# deliberately narrow: an unrecognised string is a parse error, not a
# silent no-call, because silently absorbing junk into the no-call
# bucket is how a benchmark ends up flattering a broken adapter.
NO_CALL_TOKENS = frozenset(
    {
        "",
        ".",
        "./.",
        "n/a",
        "na",
        "nocall",
        "no call",
        "no_call",
        "none",
        "null",
        "unknown",
        "indeterminate",
        "failed",
        "not called",
        "not_called",
        "notcalled",
        "ambiguous",
        "unresolved",
    }
)

# Gene name prefixes that some tools prepend to every allele.
_GENE_PREFIX = re.compile(r"^[A-Z][A-Z0-9]{2,}\*", re.IGNORECASE)

# One allele unit: *<core>[.<suballele> | <letter>][x[>=]<copies>]
#
# Core is numeric in PharmVar. The optional dotted suffix is the modern
# suballele form (*2.001); the optional trailing letter is the legacy
# form (*1A) that PharmVar retired but which still appears in GeT-RM
# consensus tables and in PharmCAT output for some genes.
#
# Three copy-number suffixes occur. ``x2`` is an exact count. ``xN`` is
# an unresolved multiple of unknown size. ``x≥3``, which CPIC writes
# with a Unicode greater-than-or-equal sign, is a stated lower bound:
# at least that many copies, exact number unresolved. The three are kept
# distinct because they support different conclusions.
_COPY_SUFFIX = r"x(?:≥|>=)?(?:\d+|N)"

_ALLELE_UNIT = re.compile(
    rf"""
    \*?                      # leading star is optional after a gene prefix
    (?P<core>\d+)            # core allele number
    (?:
        \.(?P<sub_numeric>\d+)      # .001
      | (?P<sub_letter>
            (?!{_COPY_SUFFIX}$)    # not the copy number suffix
            [A-Z]{{1,2}}
        )                           # A, AB
    )?
    (?:x(?P<at_least>≥|>=)?(?P<copies>\d+|N))?
    $
    """,
    re.VERBOSE | re.IGNORECASE,
)


class ParseError(ValueError):
    """Raised when a string is neither a valid diplotype nor a no-call."""


def is_no_call(text: str | None) -> bool:
    """True if ``text`` represents an absent call rather than a diplotype."""
    if text is None:
        return True
    return text.strip().lower() in NO_CALL_TOKENS


@total_ordering
@dataclass(frozen=True, slots=True)
class Allele:
    """A single star allele, possibly with suballele and copy number.

    Copy number comes in four states, which are kept distinct because
    they support different conclusions:

    =====================  ==========================  =================
    String                 ``copies``                  ``copies_at_least``
    =====================  ==========================  =================
    ``*1``                 ``None`` (asserts one)      ``False``
    ``*1x2``               ``2`` (exact)               ``False``
    ``*1xN``               ``UNRESOLVED_COPIES``       ``False``
    ``*1x≥3``              ``3`` (lower bound)         ``True``
    =====================  ==========================  =================

    ``xN`` asserts "more than one, count unknown", which bounds nothing.
    ``x≥3`` asserts "at least three", which is a usable lower bound: for
    a normal-function allele it can be enough to settle the phenotype
    even though the exact count is unknown.
    """

    core: str
    suballele: str | None = None
    copies: int | None = None
    copies_at_least: bool = False

    UNRESOLVED_COPIES = -1

    @property
    def has_unresolved_copies(self) -> bool:
        """True for ``xN``: a multiple of entirely unknown size."""
        return self.copies == self.UNRESOLVED_COPIES

    @property
    def has_exact_copies(self) -> bool:
        """True when the copy number is pinned to a single value."""
        return not self.has_unresolved_copies and not self.copies_at_least

    @property
    def minimum_copies(self) -> int | None:
        """Fewest copies consistent with the string, or None for ``xN``."""
        if self.has_unresolved_copies:
            return None
        return self.copies if self.copies is not None else 1

    def to_core(self) -> Allele:
        """Drop the suballele, keeping core identity and copy number."""
        return Allele(
            core=self.core,
            suballele=None,
            copies=self.copies,
            copies_at_least=self.copies_at_least,
        )

    def without_copies(self) -> Allele:
        return Allele(core=self.core, suballele=self.suballele, copies=None)

    def __str__(self) -> str:
        out = f"*{self.core}"
        if self.suballele is not None:
            out += f".{self.suballele}" if self.suballele.isdigit() else self.suballele
        if self.copies == self.UNRESOLVED_COPIES:
            out += "xN"
        elif self.copies is not None:
            out += f"x≥{self.copies}" if self.copies_at_least else f"x{self.copies}"
        return out

    def _sort_key(self) -> tuple[Any, ...]:
        # Core allele numbers sort numerically, not lexically, so that
        # *9 precedes *10. Suballeles sort after the bare core.
        return (
            int(self.core),
            self.suballele is not None,
            self.suballele or "",
            self.copies if self.copies is not None else 1,
            self.copies_at_least,
        )

    def __lt__(self, other: object) -> bool:
        if not isinstance(other, Allele):
            return NotImplemented
        return self._sort_key() < other._sort_key()


@total_ordering
@dataclass(frozen=True, slots=True)
class Haplotype:
    """One chromosome's worth of alleles.

    Usually a single allele. More than one unit means a tandem
    arrangement, written with ``+`` by PharmVar and the CYP2D6 callers,
    for example ``*36+*10``. Unit order is preserved because the
    arrangement is part of the call.
    """

    units: tuple[Allele, ...]

    def __post_init__(self) -> None:
        if not self.units:
            raise ParseError("haplotype must contain at least one allele")

    @property
    def is_tandem(self) -> bool:
        return len(self.units) > 1

    def to_core(self) -> Haplotype:
        return Haplotype(tuple(a.to_core() for a in self.units))

    def without_copies(self) -> Haplotype:
        return Haplotype(tuple(a.without_copies() for a in self.units))

    def __str__(self) -> str:
        return "+".join(str(a) for a in self.units)

    def _sort_key(self) -> tuple[Any, ...]:
        return tuple(a._sort_key() for a in self.units)

    def __lt__(self, other: object) -> bool:
        if not isinstance(other, Haplotype):
            return NotImplemented
        return self._sort_key() < other._sort_key()


@dataclass(frozen=True, slots=True)
class Diplotype:
    """A pair of haplotypes, stored in canonical (sorted) order.

    Sorting at construction is what makes ``*1/*2`` and ``*2/*1`` equal
    without every caller needing to agree on which chromosome to print
    first. Phase is not recoverable from these strings anyway.
    """

    haplotypes: tuple[Haplotype, ...]
    gene: str | None = None

    def __post_init__(self) -> None:
        if len(self.haplotypes) != 2:
            raise ParseError(f"expected 2 haplotypes, got {len(self.haplotypes)}: {self}")
        ordered = tuple(sorted(self.haplotypes))
        if ordered != self.haplotypes:
            object.__setattr__(self, "haplotypes", ordered)

    @property
    def total_copies(self) -> int | None:
        """Exact total gene copies, or None when the string does not pin it.

        Returns None if any unit carries ``xN`` or ``x≥n``, since neither
        states an exact count. Use :attr:`minimum_copies` for the lower
        bound. A whole-gene deletion (``*5``) contributes zero copies.
        This is used only for reporting; it is not part of call matching.
        """
        total = 0
        for hap in self.haplotypes:
            for allele in hap.units:
                if not allele.has_exact_copies:
                    return None
                if allele.core == "5":
                    continue
                total += allele.copies if allele.copies is not None else 1
        return total

    @property
    def minimum_copies(self) -> int | None:
        """Fewest gene copies consistent with the string, or None for ``xN``.

        ``*1x≥3/*4`` has no exact total but at least four copies, which
        can be enough to settle a question the exact count would not
        change.
        """
        total = 0
        for hap in self.haplotypes:
            for allele in hap.units:
                lowest = allele.minimum_copies
                if lowest is None:
                    return None
                if allele.core == "5":
                    continue
                total += lowest
        return total

    def to_core(self) -> Diplotype:
        return Diplotype(tuple(h.to_core() for h in self.haplotypes), gene=self.gene)

    def without_copies(self) -> Diplotype:
        return Diplotype(
            tuple(h.without_copies() for h in self.haplotypes), gene=self.gene
        )

    def __str__(self) -> str:
        return "/".join(str(h) for h in self.haplotypes)


def _strip_gene_prefix(token: str) -> str:
    match = _GENE_PREFIX.match(token)
    if match:
        return token[match.end() - 1 :]
    return token


def _parse_allele_unit(token: str) -> Allele:
    token = token.strip()
    if not token:
        raise ParseError("empty allele")

    match = _ALLELE_UNIT.match(token)
    if not match:
        raise ParseError(f"unrecognised allele: {token!r}")

    copies_raw = match.group("copies")
    at_least = match.group("at_least") is not None

    if copies_raw is None:
        copies = None
    elif copies_raw.upper() == "N":
        if at_least:
            # "at least an unknown number" states nothing at all, and is
            # more likely a mangled string than a real call.
            raise ParseError(f"'x>=N' bounds nothing: {token!r}")
        copies = Allele.UNRESOLVED_COPIES
    else:
        copies = int(copies_raw)
        if copies < 1:
            raise ParseError(f"copy number must be >= 1: {token!r}")

    if copies == 1:
        # One copy is what a bare allele already asserts, so ``*1``,
        # ``*1x1`` and ``*1x≥1`` are the same call. Collapsing them here
        # is what stops two spellings of one call comparing unequal.
        copies = None
        at_least = False

    suballele = match.group("sub_numeric")
    if suballele is None:
        letter = match.group("sub_letter")
        suballele = letter.upper() if letter else None

    return Allele(
        core=match.group("core"),
        suballele=suballele,
        copies=copies,
        copies_at_least=at_least,
    )


def parse_haplotype(text: str) -> Haplotype:
    """Parse one haplotype, including ``+``-joined tandem arrangements."""
    cleaned = _strip_gene_prefix(text.strip())
    units = tuple(
        _parse_allele_unit(_strip_gene_prefix(part))
        for part in cleaned.split("+")
        if part.strip()
    )
    if not units:
        raise ParseError(f"no alleles in haplotype: {text!r}")
    return Haplotype(units)


def parse_diplotype(text: str | None, *, gene: str | None = None) -> Diplotype | None:
    """Parse a diplotype string.

    Returns ``None`` for a recognised no-call. Raises :class:`ParseError`
    for anything else that will not parse, so adapter bugs surface as
    failures rather than as inflated no-call counts.

    A bare haplotype with no separator (``*1``) is read as homozygous.
    Several callers emit that form for genes they treat as haploid, and
    for hemizygous calls following a whole-gene deletion.
    """
    if text is None or is_no_call(text):
        return None

    raw = text.strip()

    # Some tools wrap the call in brackets or append a confidence tag.
    raw = raw.strip("[]()")
    if ";" in raw:
        raw = raw.split(";", 1)[0].strip()

    separators = [s for s in ("/", "|") if s in raw]
    if not separators:
        hap = parse_haplotype(raw)
        return Diplotype((hap, hap), gene=gene)

    sep = separators[0]
    parts = [p for p in raw.split(sep) if p.strip()]
    if len(parts) != 2:
        raise ParseError(f"expected 2 haplotypes in {text!r}, got {len(parts)}")

    return Diplotype((parse_haplotype(parts[0]), parse_haplotype(parts[1])), gene=gene)
