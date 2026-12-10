"""Protein consequences from annotated VCFs.

A VCF gives genomic coordinates; FungAMR gives protein notation (``Y132F``).
Matching them needs the annotation an annotator adds — SnpEff's ``ANN`` field
or VEP's ``CSQ`` — and a translation between notations.

The notations do not agree. SnpEff and VEP emit three-letter HGVS
(``p.Tyr132Phe``); FungAMR uses bare one-letter (``Y132F``). Comparing them as
strings fails silently on every variant, which is the kind of mismatch that
makes a tool quietly report nothing and look like it worked.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from mycoamr.model import Substitution

#: Three-letter to one-letter amino acid codes. ``Ter`` is HGVS for a stop
#: codon; FungAMR writes the same thing as ``*`` or ``X``.
AA3_TO_AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Sec": "U", "Pyl": "O", "Asx": "B", "Glx": "Z", "Xaa": "X",
    "Ter": "*",
}

#: Three-letter HGVS protein substitution, e.g. ``p.Tyr132Phe``, ``p.Trp145Ter``.
_HGVS_P3 = re.compile(
    r"^p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?$"
)

#: One-letter HGVS protein substitution, e.g. ``p.Y132F``.
_HGVS_P1 = re.compile(r"^p\.\(?([A-Z])(\d+)([A-Z*])\)?$")

#: Synonymous shorthand, e.g. ``p.Gly89=`` or ``p.G89=``.
_HGVS_SYN = re.compile(r"^p\.\(?([A-Z][a-z]{2}|[A-Z])(\d+)=\)?$")

#: Frameshift, e.g. ``p.Glu86fs``, ``p.E86fs``.
_HGVS_FS = re.compile(r"^p\.\(?([A-Z][a-z]{2}|[A-Z])(\d+)[A-Za-z]*fs")

#: SnpEff ``ANN`` subfield order, from the SnpEff specification.
ANN_FIELDS = (
    "allele", "annotation", "impact", "gene_name", "gene_id",
    "feature_type", "feature_id", "transcript_biotype", "rank",
    "hgvs_c", "hgvs_p", "cdna_pos", "cds_pos", "protein_pos",
    "distance", "errors",
)

#: Consequence terms that change the protein and are therefore worth matching.
PROTEIN_ALTERING = frozenset(
    {
        "missense_variant",
        "stop_gained",
        "stop_lost",
        "start_lost",
        "frameshift_variant",
        "inframe_deletion",
        "inframe_insertion",
        "protein_altering_variant",
        "initiator_codon_variant",
        "disruptive_inframe_deletion",
        "disruptive_inframe_insertion",
    }
)


@dataclass(frozen=True)
class Consequence:
    """One annotator prediction for one variant.

    ``substitution`` is ``None`` when the consequence is not a simple
    substitution — a frameshift or an in-frame indel, say. That is not a
    failure; it means protein-level matching against a substitution table is
    not the right comparison for this variant.
    """

    gene: str
    annotation: str
    hgvs_p: str | None = None
    hgvs_c: str | None = None
    transcript: str | None = None
    impact: str | None = None
    substitution: Substitution | None = None

    @property
    def is_protein_altering(self) -> bool:
        return any(a in PROTEIN_ALTERING for a in self.annotation.split("&"))


def parse_hgvs_protein(hgvs: str | None) -> Substitution | None:
    """Convert an HGVS protein string to a :class:`Substitution`.

    Handles both three-letter and one-letter forms, and ``Ter`` for stop.
    Returns ``None`` for anything that is not a simple substitution —
    frameshifts, indels, and synonymous shorthand — rather than inventing a
    substitution that was not called.

    >>> parse_hgvs_protein("p.Tyr132Phe")
    Substitution(ref_aa='Y', position=132, alt_aa='F')
    >>> parse_hgvs_protein("p.Trp145Ter")
    Substitution(ref_aa='W', position=145, alt_aa='*')
    >>> parse_hgvs_protein("p.Glu86fs") is None
    True
    """
    if not hgvs:
        return None
    hgvs = hgvs.strip()

    m = _HGVS_P3.match(hgvs)
    if m is not None:
        ref = AA3_TO_AA1.get(m.group(1))
        alt = AA3_TO_AA1.get(m.group(3))
        if ref is None or alt is None:
            return None
        return Substitution(ref_aa=ref, position=int(m.group(2)), alt_aa=alt)

    m = _HGVS_P1.match(hgvs)
    if m is not None:
        return Substitution(
            ref_aa=m.group(1), position=int(m.group(2)), alt_aa=m.group(3)
        )

    m = _HGVS_SYN.match(hgvs)
    if m is not None:
        code = m.group(1)
        aa = AA3_TO_AA1.get(code, code if len(code) == 1 else None)
        if aa is None:
            return None
        # Synonymous: reference and alternate are the same residue. FungAMR
        # records these too (e.g. G89G), so keep it rather than dropping it.
        return Substitution(ref_aa=aa, position=int(m.group(2)), alt_aa=aa)

    return None


def parse_ann(value: str) -> tuple[Consequence, ...]:
    """Parse a SnpEff ``ANN`` INFO value.

    Several annotations per variant are normal — one per transcript — and all
    are kept. Picking one "canonical" transcript silently is an analytical
    choice that belongs to the caller, not to the parser.
    """
    out: list[Consequence] = []
    for entry in value.split(","):
        parts = entry.split("|")
        if len(parts) < 11:
            continue
        # strict=False: SnpEff may omit trailing fields, so a short record
            # is valid and the missing keys are simply absent.
        rec = dict(zip(ANN_FIELDS, parts, strict=False))
        hgvs_p = rec.get("hgvs_p") or None
        out.append(
            Consequence(
                gene=rec.get("gene_name", "").strip(),
                annotation=rec.get("annotation", "").strip(),
                hgvs_p=hgvs_p,
                hgvs_c=rec.get("hgvs_c") or None,
                transcript=rec.get("feature_id") or None,
                impact=rec.get("impact") or None,
                substitution=parse_hgvs_protein(hgvs_p),
            )
        )
    return tuple(out)


#: ``bcftools csq`` subfield order. Unlike VEP's, this one is fixed.
BCSQ_FIELDS = (
    "consequence",
    "gene",
    "transcript",
    "biotype",
    "strand",
    "amino_acid_change",
    "dna_change",
)

#: bcftools uses shorter consequence names than SnpEff and VEP. Mapping them
#: to the Sequence Ontology spellings keeps one vocabulary in the rest of the
#: package, so :data:`PROTEIN_ALTERING` does not need three variants of every
#: term.
BCSQ_TO_SO = {
    "missense": "missense_variant",
    "synonymous": "synonymous_variant",
    "stop_gained": "stop_gained",
    "stop_lost": "stop_lost",
    "stop_retained": "stop_retained_variant",
    "start_lost": "start_lost",
    "frameshift": "frameshift_variant",
    "inframe_deletion": "inframe_deletion",
    "inframe_insertion": "inframe_insertion",
    "inframe_altering": "protein_altering_variant",
    "splice_acceptor": "splice_acceptor_variant",
    "splice_donor": "splice_donor_variant",
    "splice_region": "splice_region_variant",
    "intron": "intron_variant",
    "non_coding": "non_coding_transcript_variant",
    "coding_sequence": "coding_sequence_variant",
    "5_prime_utr": "5_prime_UTR_variant",
    "3_prime_utr": "3_prime_UTR_variant",
    "intergenic": "intergenic_variant",
    "feature_elongation": "feature_elongation",
}

#: ``132Y>132F``. bcftools repeats the position on both sides.
_BCSQ_AA = re.compile(r"^(\d+)([A-Za-z*]+)>(\d+)([A-Za-z*]+)$")


def parse_bcsq_amino_acid(change: str | None) -> Substitution | None:
    """Convert a ``bcftools csq`` amino-acid change to a :class:`Substitution`.

    bcftools writes ``132Y>132F`` rather than HGVS, and repeats the position
    on both sides of the arrow.

    Returns ``None`` for anything that is not a single-residue substitution,
    including the multi-residue forms indels produce, rather than inventing a
    substitution that was not called.

    >>> parse_bcsq_amino_acid("132Y>132F")
    Substitution(ref_aa='Y', position=132, alt_aa='F')
    >>> parse_bcsq_amino_acid("98L>98H")
    Substitution(ref_aa='L', position=98, alt_aa='H')
    >>> parse_bcsq_amino_acid("45Q>45*")
    Substitution(ref_aa='Q', position=45, alt_aa='*')
    >>> parse_bcsq_amino_acid("132YF>132Y") is None
    True
    """
    if not change:
        return None
    m = _BCSQ_AA.match(change.strip())
    if m is None:
        return None
    ref_aa, alt_aa = m.group(2), m.group(4)
    if len(ref_aa) != 1 or len(alt_aa) != 1:
        # A multi-residue change. Protein-level matching against a
        # substitution table is not the right comparison for it.
        return None
    return Substitution(
        ref_aa=ref_aa.upper(), position=int(m.group(1)), alt_aa=alt_aa.upper()
    )


def parse_bcsq(value: str) -> tuple[Consequence, ...]:
    """Parse a ``bcftools csq`` ``BCSQ`` INFO value.

    Worth supporting alongside SnpEff and VEP for a reason specific to this
    package: ``bcftools csq`` is haplotype-aware, so in a diploid it reports
    the consequence of the two haplotypes as they actually are rather than
    treating each variant independently. That is the right behaviour for an
    obligate heterozygote, and it is also the annotator most likely to be
    already installed next to a VCF.

    Two bcftools-specific markers are handled:

    - a ``@`` record points at another position's annotation rather than
      carrying one, so it is skipped
    - a leading ``*`` means the consequence depends on another variant in the
      same codon. That is kept, because it is true and the caller should see
      it, but it is stripped from the term used for matching.
    """
    out: list[Consequence] = []
    for entry in value.split(","):
        entry = entry.strip()
        if not entry or entry.startswith("@"):
            # A pointer to another record, not an annotation of its own.
            continue
        parts = entry.split("|")
        # strict=False: bcftools omits trailing fields for consequences
        # that have no amino-acid change, e.g. an intron variant.
        rec = dict(zip(BCSQ_FIELDS, parts, strict=False))
        raw = rec.get("consequence", "").strip()
        compound = raw.startswith("*")
        term = raw.lstrip("*")
        # bcftools can join terms with '&', same as SnpEff.
        annotation = "&".join(
            BCSQ_TO_SO.get(t, t) for t in term.split("&") if t
        )
        aa_change = rec.get("amino_acid_change") or None
        out.append(
            Consequence(
                gene=rec.get("gene", "").strip(),
                annotation=annotation,
                hgvs_p=aa_change,
                hgvs_c=rec.get("dna_change") or None,
                transcript=rec.get("transcript") or None,
                impact="COMPOUND" if compound else None,
                substitution=parse_bcsq_amino_acid(aa_change),
            )
        )
    return tuple(out)


def parse_csq(value: str, field_order: tuple[str, ...]) -> tuple[Consequence, ...]:
    """Parse a VEP ``CSQ`` INFO value.

    VEP's subfield order is not fixed — it is declared in the VCF header — so
    it must be passed in. Guessing it is how annotations end up silently
    attributed to the wrong field.
    """
    lowered = tuple(f.lower() for f in field_order)
    out: list[Consequence] = []
    for entry in value.split(","):
        parts = entry.split("|")
        # strict=False: the header-declared field order and the record
        # can legitimately differ in length across VEP versions.
        rec = dict(zip(lowered, parts, strict=False))
        hgvs_p = rec.get("hgvsp") or rec.get("hgvs_p") or None
        if hgvs_p and ":" in hgvs_p:
            hgvs_p = hgvs_p.split(":", 1)[1]
        out.append(
            Consequence(
                gene=(rec.get("symbol") or rec.get("gene") or "").strip(),
                annotation=(rec.get("consequence") or "").strip(),
                hgvs_p=hgvs_p,
                hgvs_c=rec.get("hgvsc") or None,
                transcript=rec.get("feature") or None,
                impact=rec.get("impact") or None,
                substitution=parse_hgvs_protein(hgvs_p),
            )
        )
    return tuple(out)
