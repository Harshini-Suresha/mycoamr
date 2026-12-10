"""Gene identity: synonyms, paralogs and families.

Gene names in FungAMR are not identifiers. ``Erg11``, ``Erg16``, ``Cyp51``
and ``Cyp51A`` all occur for *Candida albicans*, and they are all the same
gene. Treating the strings as identities double-counts evidence and splits a
single gene's record across four buckets.

**The hard part is that you cannot infer this from the data.** FungAMR's
``ortho_homolog`` column groups all of them under ``Cyp51`` — but it groups
*A. fumigatus* ``Cyp51A`` and ``Cyp51B`` there too, and those are genuine
paralogs: distinct genes with distinct resistance profiles. The same surface
pattern, two opposite meanings:

================== ======================= ==============================
species            names                   relationship
================== ======================= ==============================
*C. albicans*      Erg11, Erg16, Cyp51     synonyms — one gene
*A. flavus*        Cyp51A, Cyp51B, Cyp51C  paralogs — three genes
================== ======================= ==============================

Co-occurrence within a species does not separate them. Neither does string
similarity. The distinction is biological: budding yeasts carry a single
*ERG11*/*CYP51*, while many filamentous fungi carry a *CYP51* family whose
members behave differently under azoles.

So synonymy here is **curated and species-scoped**, and the default is to
merge nothing. An uncurated name resolves to itself, which keeps evidence
separate — the conservative failure, and the one that cannot silently
manufacture agreement between records that describe different genes.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

#: Species in which the ergosterol 14-alpha-demethylase is single-copy, so all
#: its aliases denote one gene. Budding yeasts and dimorphic fungi.
_SINGLE_COPY_CYP51_SPECIES = frozenset(
    {
        "candida albicans",
        "candida dubliniensis",
        "candida orthopsilosis",
        "candida parapsilosis",
        "candida tropicalis",
        "candidozyma auris",
        "clavispora lusitaniae",
        "cryptococcus neoformans",
        "histoplasma capsulatum",
        "nakaseomyces glabratus",
        "pichia kudriavzevii",
        "saccharomyces cerevisiae",
    }
)


@dataclass(frozen=True)
class SynonymRule:
    """One curated statement that several names denote one gene.

    Args:
        canonical: the name this package reports.
        aliases: other names meaning the same gene.
        species: lowercased species names the rule applies to. Empty means
            the rule is species-independent, which should be rare.
        note: why this rule exists, for review.
    """

    canonical: str
    aliases: frozenset[str]
    species: frozenset[str] = field(default_factory=frozenset)
    note: str = ""

    def applies_to(self, species: str) -> bool:
        if not self.species:
            return True
        return species.strip().lower() in self.species


#: Curated synonym rules. Deliberately short: every entry is a claim that two
#: names are the same gene, and a wrong entry merges unrelated evidence.
RULES: tuple[SynonymRule, ...] = (
    SynonymRule(
        canonical="ERG11",
        aliases=frozenset({"erg11", "erg16", "cyp51", "cyp51a"}),
        species=_SINGLE_COPY_CYP51_SPECIES,
        note=(
            "Single-copy ERG11/CYP51 in these species. 'Cyp51A' appears for "
            "C. albicans by analogy with Aspergillus naming, not because a "
            "paralogue exists. Scoped by species so that Aspergillus and "
            "Fusarium CYP51A/B/C are never merged. Note that CGD treats "
            "'CYP51' as ambiguous, listing it as an alias of both ERG11 "
            "(the azole target) and CYP5 (a peptidyl-prolyl isomerase, where "
            "CYP means cyclophilin rather than cytochrome P450). This rule "
            "is a deliberate domain override: in a resistance database a "
            "Cyp51 row is an azole-target row, which was confirmed against "
            "FungAMR, where Erg11 and Cyp51 rows carry the same Y132F "
            "fluconazole evidence. GeneResolver still reports the ambiguity."
        ),
    ),
    SynonymRule(
        canonical="FKS1",
        aliases=frozenset({"fks1", "gsc1"}),
        species=frozenset(
            {
                "candida albicans",
                "candida orthopsilosis",
                "candida parapsilosis",
                "saccharomyces cerevisiae",
            }
        ),
        note="GSC1 is the former name for FKS1 (1,3-beta-glucan synthase).",
    ),
    SynonymRule(
        canonical="FCY1",
        aliases=frozenset({"fcy1", "fca1"}),
        species=frozenset({"candida albicans", "nakaseomyces glabratus"}),
        note="FCA1 is the Candida name for cytosine deaminase FCY1.",
    ),
)

#: Names that look like aliases but are distinct genes. Listed explicitly so
#: that a future broadening of the rules cannot quietly swallow them.
KNOWN_PARALOGS: dict[str, tuple[str, ...]] = {
    "nakaseomyces glabratus": ("Fks1", "Fks2", "Fks3"),
    "saccharomyces cerevisiae": ("Fks1", "Fks2"),
    "aspergillus fumigatus": ("Cyp51A", "Cyp51B", "Hmg1", "Hmg2"),
    "aspergillus flavus": ("Cyp51A", "Cyp51B", "Cyp51C"),
    "fusarium graminearum": ("Cyp51A", "Cyp51B"),
}


#: Assembly 22 systematic feature name, e.g. ``C5_00660C_A``, ``C1_04520W_B``.
#: Assembly 22 is the phased diploid *C. albicans* assembly and CGD's default
#: since 2014, so each locus has per-haplotype features. The trailing ``_A`` /
#: ``_B`` is the haplotype, not part of the locus.
_A22_SYSTEMATIC = re.compile(r"^(C(?:\d+|R)_\d+[CW])(?:_([AB]))?$", re.IGNORECASE)

#: Legacy ``orf19`` / ``orf6`` names, e.g. ``orf19.922``, ``CaO19.8538``.
_ORF_NAME = re.compile(r"^(?:Ca)?(?:orf|O)(\d+)\.(\d+)$", re.IGNORECASE)

#: Whole-genome-shotgun locus tags, e.g. ``CAWG_04460``.
_WGS_TAG = re.compile(r"^CAWG_\d+$", re.IGNORECASE)


@dataclass(frozen=True)
class SystematicName:
    """A parsed systematic identifier.

    Args:
        locus: the identifier without any haplotype suffix.
        haplotype: ``"A"`` or ``"B"`` for Assembly 22 features, else ``None``.
        scheme: which naming scheme it belongs to.
    """

    locus: str
    haplotype: str | None
    scheme: str

    def __str__(self) -> str:
        return self.locus if self.haplotype is None else f"{self.locus}_{self.haplotype}"


def parse_systematic_name(name: str) -> SystematicName | None:
    """Recognise a systematic identifier, or return ``None`` for a gene name.

    This matters because an annotator run against the CGD reference emits
    systematic names, not common ones. A VCF annotated against Assembly 22
    carries ``C5_00660C_A`` where this package's panels say ``ERG11`` — so
    every match silently fails and the tool looks like it worked.

    >>> parse_systematic_name("C5_00660C_A")
    SystematicName(locus='C5_00660C', haplotype='A', scheme='assembly22')
    >>> parse_systematic_name("orf19.922").scheme
    'orf19'
    >>> parse_systematic_name("ERG11") is None
    True
    """
    name = (name or "").strip()
    if not name:
        return None

    m = _A22_SYSTEMATIC.match(name)
    if m is not None:
        haplotype = m.group(2).upper() if m.group(2) else None
        return SystematicName(
            locus=m.group(1).upper(), haplotype=haplotype, scheme="assembly22"
        )

    m = _ORF_NAME.match(name)
    if m is not None:
        return SystematicName(locus=name.upper(), haplotype=None, scheme="orf19")

    if _WGS_TAG.match(name):
        return SystematicName(locus=name.upper(), haplotype=None, scheme="wgs_tag")

    return None


def looks_like_systematic_id(name: str) -> bool:
    """Whether a gene name is a systematic identifier rather than a gene name."""
    return parse_systematic_name(name) is not None


def _is_feature(name: str) -> bool:
    """True for names denoting a feature of a gene rather than the gene.

    ``Cyp51 promoter`` and ``Cyp51A promoter`` are separate entries in
    FungAMR with their own ``ortho_homolog``. A promoter tandem repeat is not
    a coding variant and must not collapse into the gene.
    """
    lowered = name.lower()
    return "promoter" in lowered or "terminator" in lowered


def canonical_gene(name: str, species: str) -> str:
    """Resolve a gene name to its canonical form for a species.

    Unknown names resolve to themselves, stripped. That is deliberate: a
    name this package has not been taught about keeps its own identity rather
    than being guessed into someone else's.

    >>> canonical_gene("Erg11", "Candida albicans")
    'ERG11'
    >>> canonical_gene("Cyp51A", "Candida albicans")
    'ERG11'
    >>> canonical_gene("Cyp51A", "Aspergillus fumigatus")
    'Cyp51A'
    """
    name = (name or "").strip()
    if not name or _is_feature(name):
        return name

    lowered = name.lower()
    for rule in RULES:
        if lowered in rule.aliases and rule.applies_to(species):
            return rule.canonical
    return name


def are_same_gene(a: str, b: str, species: str) -> bool:
    """Whether two names denote one gene in a species.

    >>> are_same_gene("Erg11", "Cyp51", "Candida albicans")
    True
    >>> are_same_gene("Cyp51A", "Cyp51B", "Aspergillus fumigatus")
    False
    """
    return canonical_gene(a, species) == canonical_gene(b, species)


def paralogs_for(species: str) -> tuple[str, ...]:
    """Names known to be distinct genes in this species."""
    return KNOWN_PARALOGS.get(species.strip().lower(), ())


def explain(name: str, species: str) -> str:
    """Human-readable account of a resolution, for audit trails."""
    resolved = canonical_gene(name, species)
    if resolved == name.strip():
        if name.strip().lower() in {
            p.lower() for p in paralogs_for(species)
        }:
            return (
                f"{name!r} kept as-is: a known distinct gene in {species}, "
                f"not an alias"
            )
        if _is_feature(name):
            return f"{name!r} kept as-is: denotes a gene feature, not a gene"
        return f"{name!r} kept as-is: no curated synonym rule applies"
    rule = next(
        r
        for r in RULES
        if name.strip().lower() in r.aliases and r.applies_to(species)
    )
    return f"{name!r} -> {resolved!r} in {species}: {rule.note}"
