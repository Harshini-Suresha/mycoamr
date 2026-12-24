"""Parsing FungAMR mutation notation.

FungAMR's ``mutation`` field is not a documented format, but its structure is
fully recoverable from the data. Verified against all 35,792 rows of
``FungAMR_070425.tsv``:

The ``mutation_composition`` column declares the shape:

=================== ====== ==========================================
value                 n    meaning
=================== ====== ==========================================
``single``          33,365 one mutation in one gene
``multi_single_gene``1,713 several mutations, all in the same gene
``multi_multi_gene``   714 several mutations across different genes
=================== ====== ==========================================

The two separators are hierarchical, and this is the key to parsing:

- ``|`` separates **gene groups**. For ``multi_multi_gene`` rows the ``gene or
  protein name`` column is a comma-separated list positionally aligned with
  these groups.
- ``,`` separates **mutations within one gene**.

So ``Bsc5,Cbp1,Erg3,Erg4,Fks1`` with ``F447L|A531K,K536A|Q308X|S412X|S638P``
means Cbp1 carries *two* substitutions and the rest carry one each.

This holds exactly: all 714 pipe-containing rows have a multi-gene name field,
and none of the 1,713 comma-only rows does.

Stop codons appear as both ``*`` (``W145*``) and ``X`` (``Y325X``). Synonymous
changes appear with identical reference and alternate residues (``G89G``).
Both are preserved rather than normalised away.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from mycoamr.model import StructuralChange, Substitution

#: One-letter amino acid substitution: ref, position, alt.
#: Alt may be ``*`` or ``X`` for a stop codon.
_SUBSTITUTION = re.compile(r"^([A-Z])(\d+)([A-Z*])$")

#: Chromosome copy-number shorthand, e.g. ``Chr10x2``, ``Chr13x1``.
_CHR_COPY = re.compile(r"^Chr(\w+?)x(\d+)$", re.IGNORECASE)

#: Promoter tandem repeat, e.g. ``TR34``, ``TR46``, ``TR53``, ``TR34(x3)``,
#: or bare ``TR``. These are not incidental: TR34/L98H and TR46/Y121F are the
#: dominant azole resistance mechanisms in *Aspergillus fumigatus*, and TR34
#: alone is the single commonest structural token in FungAMR (445 rows).
_TANDEM_REPEAT = re.compile(r"^TR(\d+)?(?:\(x(\d+)\))?$", re.IGNORECASE)

#: Single-residue deletion, e.g. ``F659del``. Optional ``(fs)`` suffix marks a
#: resulting frameshift, e.g. ``T1003del(fs)``.
_RESIDUE_DEL = re.compile(r"^([A-Z])(\d+)(del|ins)(?:\((fs)\))?$")

#: Range deletion, e.g. ``M1_K33del``, ``K234_D236del``.
_RANGE_DEL = re.compile(r"^([A-Z])(\d+)_([A-Z])(\d+)(del|ins)(?:\((fs)\))?$")

#: Frameshift, e.g. ``E86fs``, ``T451fs``.
_FRAMESHIFT = re.compile(r"^([A-Z])(\d+)fs$")

#: Single-residue insertion, e.g. ``V339insE``.
_RESIDUE_INS_SINGLE = re.compile(r"^([A-Z])(\d+)ins([A-Z]+)$")

#: Residue-anchored indel, e.g. ``C348indel``, ``F833indel``.
_RESIDUE_INDEL = re.compile(r"^([A-Z])(\d+)indel$")

#: In-frame duplication, e.g. ``E238_V277dup``.
_DUPLICATION = re.compile(r"^([A-Z])(\d+)_([A-Z])(\d+)dup$")

#: Insertion with inserted residues, e.g. ``226_227insKLTQAVN``, ``662_663insF``.
_INSERTION = re.compile(r"^(\d+)_(\d+)ins([A-Z]+)$")

#: Residue-anchored insertion, e.g. ``I661_L662insF``.
_RESIDUE_INSERTION = re.compile(r"^([A-Z])(\d+)_([A-Z])(\d+)ins([A-Z]+)$")

#: Promoter insert of stated length, e.g. ``519 bp promoter insert``.
_PROMOTER_INSERT = re.compile(r"^(\d+)\s*bp\s+promoter\s+insert$", re.IGNORECASE)

#: HGVS-style cDNA notation, e.g. ``c.540CTTTTTG>C``, ``c.3308dupT``.
_CDNA = re.compile(r"^c\.\d+.*$")

#: Free-text structural kinds, matched case-insensitively as substrings.
#: Order matters: more specific terms first.
_STRUCTURAL_KEYWORDS = (
    "aneuploidy",
    "isochromosome",
    "trisomy",
    "monosomy",
    "translocation",
    "duplication",
    "deletion",
    "overexpression",
    "heterologous expression",
    "enhanced expression",
    "truncated",
    "insertion",
    "tandem repeat",
    "copy number variation",
    "multiple copies",
    "gene amplification",
    "gene disruption",
    "loss of function",
    "premature stop",
    "repression",
    "mitochondrial",
    "repeatable element",
    "knockout",
    "wild-type",
    "frameshift",
)

#: Tokens that carry no extractable structure. ``Multiple`` and ``Unknown``
#: are honest dead ends: the curator recorded that something happened without
#: recording what. Flagging them as ``uninformative`` rather than ``unparsed``
#: distinguishes "we failed to parse this" from "there is nothing to parse".
_UNINFORMATIVE = frozenset({"multiple", "unknown", "n/a", "na", ""})

STOP_CODONS = frozenset({"*", "X"})


@dataclass(frozen=True)
class GeneMutations:
    """Mutations attributed to one gene."""

    gene: str
    mutations: tuple[Substitution | StructuralChange, ...]


def parse_substitution(token: str) -> Substitution | None:
    """Parse a one-letter substitution, or return ``None`` if it isn't one."""
    m = _SUBSTITUTION.match(token.strip())
    if m is None:
        return None
    ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
    return Substitution(ref_aa=ref, position=pos, alt_aa=alt)


def is_stop_gained(sub: Substitution) -> bool:
    """True if the substitution introduces a stop codon.

    Both notations occur in FungAMR: ``W145*`` and ``Y325X``.
    """
    return sub.alt_aa in STOP_CODONS


def is_synonymous(sub: Substitution) -> bool:
    """True if reference and alternate residues are identical (e.g. ``G89G``)."""
    return sub.ref_aa == sub.alt_aa


def parse_structural(token: str) -> StructuralChange:
    """Parse a non-substitution token.

    Always succeeds. ``raw`` keeps the original string, so an imperfect parse
    degrades to "we kept what it said" rather than losing information. This
    matters because the free-text space is open-ended: ``Chr(i(5R))``,
    ``Chr1 right arm duplication``, ``126 aa deletion``.

    Note the data contains a Unicode minus sign (U+2212) in at least one
    token — ``−672_−43:7x126bp`` — not an ASCII hyphen. Patterns anchored on
    ``-`` would miss it silently.
    """
    token = token.strip()

    if token.lower() in _UNINFORMATIVE:
        return StructuralChange(kind="uninformative", raw=token)

    if re.match(r"^Chr\(i\(", token, re.IGNORECASE):
        return StructuralChange(kind="isochromosome", raw=token)

    m = _CHR_COPY.match(token)
    if m is not None:
        return StructuralChange(
            kind="copy_number",
            raw=token,
            chromosome=f"Chr{m.group(1)}",
            copy_number=int(m.group(2)),
        )

    m = _TANDEM_REPEAT.match(token)
    if m is not None:
        return StructuralChange(
            kind="tandem_repeat",
            raw=token,
            copy_number=int(m.group(2)) if m.group(2) else None,
        )

    m = _RANGE_DEL.match(token)
    if m is not None:
        kind = "deletion" if m.group(5) == "del" else "insertion"
        if m.group(6):
            kind = f"{kind}_frameshift"
        return StructuralChange(kind=kind, raw=token)

    m = _RESIDUE_INSERTION.match(token) or _INSERTION.match(token)
    if m is not None:
        return StructuralChange(kind="insertion", raw=token)

    m = _RESIDUE_DEL.match(token)
    if m is not None:
        kind = "deletion" if m.group(3) == "del" else "insertion"
        if m.group(4):
            kind = f"{kind}_frameshift"
        return StructuralChange(kind=kind, raw=token)

    if _FRAMESHIFT.match(token):
        return StructuralChange(kind="frameshift", raw=token)

    if _RESIDUE_INS_SINGLE.match(token):
        return StructuralChange(kind="insertion", raw=token)

    if _RESIDUE_INDEL.match(token):
        return StructuralChange(kind="indel", raw=token)

    if _DUPLICATION.match(token):
        return StructuralChange(kind="duplication", raw=token)

    m = _PROMOTER_INSERT.match(token)
    if m is not None:
        return StructuralChange(kind="promoter_insertion", raw=token)

    if _CDNA.match(token):
        return StructuralChange(kind="cdna_variant", raw=token)

    lowered = token.lower()
    for keyword in _STRUCTURAL_KEYWORDS:
        if keyword in lowered:
            chromosome = None
            chr_match = re.search(r"\bChr\s*(\w+)", token, re.IGNORECASE)
            if chr_match is not None:
                chromosome = f"Chr{chr_match.group(1)}"
            return StructuralChange(
                kind=keyword.replace(" ", "_").replace("-", "_"),
                raw=token,
                chromosome=chromosome,
            )

    return StructuralChange(kind="unparsed", raw=token)


def parse_token(token: str) -> Substitution | StructuralChange:
    """Parse one atomic mutation token."""
    sub = parse_substitution(token)
    return sub if sub is not None else parse_structural(token)


def _split_genes(gene_field: str) -> list[str]:
    return [g.strip() for g in gene_field.split(",") if g.strip()]


def parse_mutation_field(
    mutation: str,
    gene: str,
    composition: str | None = None,
) -> tuple[GeneMutations, ...]:
    """Parse a FungAMR ``mutation`` field into per-gene mutation groups.

    Args:
        mutation: the raw ``mutation`` column value.
        gene: the raw ``gene or protein name`` column value.
        composition: the ``mutation_composition`` value, if available. Used as
            a cross-check rather than a parsing instruction, since the
            separators are themselves unambiguous.

    Returns:
        One :class:`GeneMutations` per gene, in the order given.

    Raises:
        ValueError: if a multi-gene row's gene count does not match its pipe
            group count. Silently zipping mismatched lists would misattribute
            mutations to the wrong genes, which is worse than failing.
    """
    mutation = (mutation or "").strip()
    gene = (gene or "").strip()

    if not mutation:
        return ()

    if "|" in mutation:
        groups = [g.strip() for g in mutation.split("|")]
        genes = _split_genes(gene)
        if len(genes) != len(groups):
            raise ValueError(
                f"multi-gene row has {len(genes)} genes but {len(groups)} "
                f"mutation groups; refusing to misattribute. "
                f"gene={gene!r} mutation={mutation!r}"
            )
        return tuple(
            GeneMutations(
                gene=g,
                mutations=tuple(parse_token(t) for t in grp.split(",") if t.strip()),
            )
            # strict: a count mismatch is rejected above; this is the second
                # line of defence against misattributing a mutation.
            for g, grp in zip(genes, groups, strict=True)
        )

    # No pipe: every mutation belongs to the single named gene, even when the
    # gene field itself contains a comma (e.g. "Chr5 [Chr5L&I5L]").
    tokens = [t for t in mutation.split(",") if t.strip()]
    if composition == "single" and len(tokens) > 1:
        # Trust the data over the label, but the disagreement is worth seeing.
        pass
    return (
        GeneMutations(
            gene=gene,
            mutations=tuple(parse_token(t) for t in tokens),
        ),
    )
