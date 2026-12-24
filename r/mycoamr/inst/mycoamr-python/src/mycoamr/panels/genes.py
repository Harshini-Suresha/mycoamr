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
*C. tropicalis*    Mrr1, Mmr1              synonyms — one gene
*S. cerevisiae*    Mrr1, Mmr1              unrelated genes
================== ======================= ==============================

The last two rows are the same pair of strings with opposite meanings in two
species, which is why every rule here carries a species scope rather than a
global one.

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
        canonical="MRR1",
        aliases=frozenset({"mrr1", "mmr1"}),
        species=frozenset({"candida tropicalis"}),
        note=(
            "Keighley et al. 2022 (J Fungi 8:896), the only cross-sectional "
            "C. tropicalis cohort with per-isolate MICs, spells the "
            "multidrug-resistance regulator 'MMR1' throughout, while FungAMR "
            "spells it 'Mrr1' for every species that has it (C. albicans, "
            "C. parapsilosis, C. lusitaniae) and CGD's C. tropicalis entry is "
            "MRR1. Without this rule the paper's 28 MMR1 polymorphisms and "
            "the database's Mrr1 evidence sit in two buckets that never meet "
            "-- the same failure as the FCA1/FCY1 and GSC1/FKS1 phase bug. "
            "Scoped to C. tropicalis deliberately: MMR1 in Saccharomyces "
            "cerevisiae is a real and unrelated gene (a Myo2p receptor for "
            "mitochondrial inheritance), so a species-independent rule here "
            "would merge a transcription factor with a mitochondrial "
            "adaptor."
        ),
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
    "candida tropicalis": ("Cdr1", "Cdr2", "Mdr1", "Fks1", "Fks2", "Fks3"),
    "nakaseomyces glabratus": ("Fks1", "Fks2", "Fks3"),
    "saccharomyces cerevisiae": ("Fks1", "Fks2", "Mmr1", "Mrr1"),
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

#: *Candida tropicalis* MYA-3404 locus tags, e.g. ``CTRG_04661``. The
#: ASM633v3 RefSeq GFF leaves many genes unnamed and carries the locus tag in
#: ``Name=`` as well, so ``bcftools csq`` emits the tag as the gene -- see
#: :data:`SYSTEMATIC_ALIASES`.
_CTRG_TAG = re.compile(r"^CTRG_\d+$", re.IGNORECASE)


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

    if _CTRG_TAG.match(name):
        return SystematicName(locus=name.upper(), haplotype=None, scheme="ctrg")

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


#: Systematic identifiers that denote a panel gene, by species.
#:
#: This is a different kind of claim from a :class:`SynonymRule`, which says
#: two *names* mean one gene. Here an assembly's identifier is mapped to the
#: gene it annotates, which is a fact about one assembly and is evidenced by
#: a coordinate rather than by usage.
#:
#: **Why it has to exist.** The *C. tropicalis* reference the Keighley 2022
#: cohort was called against -- MYA-3404, ASM633v3, ``GCF_000006335.3`` --
#: leaves many genes unnamed, and for those the RefSeq GFF repeats the locus
#: tag in ``Name=``. ``bcftools csq`` reads that attribute, so a variant in
#: *FKS1* is reported against ``CTRG_04661``. Unmapped, it matches no panel
#: gene, no database row and no other isolate's call, and with
#: ``restrict_to_genes_of_interest`` it is dropped without a word: the panel
#: would quietly shrink from fifteen genes to the twelve this GFF happens to
#: name. That is the failure mode of 15b0879 again, moved one layer down.
#:
#: Each entry is justified by the gene's interval in that GFF agreeing with
#: Keighley et al.'s own Table S3, and the agreement is asserted in
#: ``tests/test_panel_ctropicalis.py`` against the committed interval table.
#: Entries are confined to genes the panel contains, so that none is
#: load-bearing for nothing.
#:
#: Deliberately absent: ``CTRG_02576`` and ``CTRG_02606``, two further
#: pleiotropic-drug-resistance ABC transporters. Table S3 labels the first
#: ``CDR11`` and the second ``CDR1`` -- the same name it gives
#: ``CTRG_02526``, so both cannot be right, and nothing public settles which.
#: They stay under their tags. Also absent: ``GSL1`` and ``GSL2``, which
#: Table S3 identifies as *FKS3* and *FKS2*; this panel carries neither, and
#: mapping a name into a gene the panel does not have would be curation
#: nothing checks. Note that *C. albicans* has its own, different GSL1 and
#: GSL2, which is why nothing here is species-independent.
#:
#: One correction is folded in. Table S3's second ``CDR1`` row gives
#: ``CTRG_02626`` at NW_003020055.1:1242326-1246822. In ASM633v3 that
#: interval is ``CTRG_02606``, while ``CTRG_02626`` is a 530 bp
#: Mg-dependent acid phosphatase elsewhere on the contig -- a transposed
#: digit in the table. Neither is mapped, so the correction changes no
#: result; it is recorded so the discrepancy is not rediscovered as a bug.
SYSTEMATIC_ALIASES: dict[str, dict[str, str]] = {
    "candida tropicalis": {
        # 1,3-beta-glucan synthase, the echinocandin target. The GFF gives it
        # no name; its mRNA product reads "1,3-beta-glucan synthase component
        # GLS1". Table S3: Fks1, CTRG_04661, NW_003020058.1:855888-859730.
        "ctrg_04661": "FKS1",
        # Pleiotropic drug resistance family ABC transporter. Table S3: CDR1,
        # CTRG_02526, NW_003020055.1:1045272-1049726.
        "ctrg_02526": "CDR1",
        # MFS transporter. Table S3: FLU1, CTRG_04985,
        # NW_003020059.1:344080-345867.
        "ctrg_04985": "FLU1",
    },
}


def systematic_alias(name: str, species: str) -> str | None:
    """The panel gene a systematic identifier annotates, if curated.

    >>> systematic_alias("CTRG_04661", "Candida tropicalis")
    'FKS1'
    >>> systematic_alias("CTRG_02606", "Candida tropicalis") is None
    True
    >>> systematic_alias("CTRG_04661", "Candida albicans") is None
    True
    """
    by_species = SYSTEMATIC_ALIASES.get(species.strip().lower())
    if not by_species:
        return None
    return by_species.get((name or "").strip().lower())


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
    >>> canonical_gene("CTRG_04661", "Candida tropicalis")
    'FKS1'
    """
    name = (name or "").strip()
    if not name or _is_feature(name):
        return name

    #: Before the synonym rules, because a locus tag is not a name and the
    #: rules say nothing about it.
    mapped = systematic_alias(name, species)
    if mapped is not None:
        return mapped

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


#: Gene tokens in FungAMR that name more than one candidate gene because the
#: source could not tell which carried the mutation. These are disjunctions:
#: the mutation is in one of these genes, not in all of them.
#:
#: Only one such token in the release carries a matchable substitution, and
#: FungAMR's own curators documented the reason: against *Nakaseomyces
#: glabratus* ``Fks1 or Fks2`` S629P (anidulafungin, confidence 8) the note
#: reads "FKS may be FKS1 or FKS2." Echinocandin resistance is reported
#: against "FKS" in much of the older literature, and Fks1 and Fks2 are
#: genuine paralogues in this species, so the attribution cannot be recovered
#: from the paper. Indexing it under neither gene loses a high-confidence
#: record; indexing it under one invents a fact. It is indexed under both and
#: flagged.
AMBIGUOUS_ATTRIBUTION: dict[str, tuple[str, ...]] = {
    "fks1 or fks2": ("Fks1", "Fks2"),
    "fks1/fks2": ("Fks1", "Fks2"),
}

#: Tokens that name several genes deleted *together* in one construct. These
#: are conjunctions, and the distinction from
#: :data:`AMBIGUOUS_ATTRIBUTION` matters: ``Hxt4/6/7`` with mutation
#: "Deletion" (Galocha 2022) is a combined knockout of three hexose
#: transporters, so the phenotype belongs to the set and cannot be
#: attributed to any one of them. Reading the slash as "or" here would
#: assert that deleting Hxt4 alone confers the phenotype, which the study
#: does not show.
COMBINED_DELETION: dict[str, tuple[str, ...]] = {
    "hxt4/6/7": ("Hxt4", "Hxt6", "Hxt7"),
    "hxt6/7": ("Hxt6", "Hxt7"),
}

#: Whole-token pattern for a chromosome designation in a gene column.
#:
#: FungAMR records aneuploidy and segmental duplication against the
#: chromosome rather than a gene: 273 rows carry a chromosome-like token, and
#: the mutations read ``Trisomy``, ``Chr5x1``, ``Chr1x2``, ``Segmental
#: duplication``. The curators' note on ``Chr3/Chr5/Chr7`` says "No candidate
#: genes, whole genome sequencing done." None of these belongs in a gene
#: index.
#:
#: The pattern is anchored to the whole token, and deliberately so. A
#: substring test for "chr" sweeps up **Cytochrome b**, which is a real gene
#: -- the QoI target, carrying G143A (45 records) and F129L (13) -- and
#: discarding it would throw away the best-attested resistance mutation in
#: the mould literature. Arabic and Roman numbering are both in use
#: (``Chr5``, ``ChrV``, ``ChrIV``), as is ``ChrR`` for the *C. albicans* R
#: chromosome, and lists appear joined by a comma, a slash or " or ".
_CHROMOSOME_PART = re.compile(
    r"""^
    (?:chr|chromosome)        # the designation
    \s*
    (?:[0-9]+|[ivxl]+|r)?     # arabic, roman, or R; or nothing at all
    (?:\s*\[[^\]]*\])?      # an optional bracketed detail
    $""",
    re.VERBOSE,
)


def ambiguous_attribution(name: str) -> tuple[str, ...] | None:
    """The candidate genes a disjunctive token could refer to.

    >>> ambiguous_attribution("Fks1 or Fks2")
    ('Fks1', 'Fks2')
    >>> ambiguous_attribution("Fks1") is None
    True
    """
    return AMBIGUOUS_ATTRIBUTION.get((name or "").strip().lower())


def combined_deletion(name: str) -> tuple[str, ...] | None:
    """The genes a conjunctive deletion token names.

    >>> combined_deletion("Hxt4/6/7")
    ('Hxt4', 'Hxt6', 'Hxt7')
    """
    return COMBINED_DELETION.get((name or "").strip().lower())


def is_aneuploidy_record(name: str) -> bool:
    """Whether a token names chromosomes rather than a gene.

    >>> is_aneuploidy_record("Chr3/Chr5/Chr7")
    True
    >>> is_aneuploidy_record("Chr1,Chr4")
    True
    >>> is_aneuploidy_record("ChrR")
    True
    >>> is_aneuploidy_record("ERG11")
    False
    >>> is_aneuploidy_record("Cytochrome b")
    False
    """
    token = (name or "").strip().lower()
    if not token:
        return False
    parts = [
        p.strip()
        for p in token.replace(" or ", "/").replace(",", "/").split("/")
        if p.strip()
    ]
    return bool(parts) and all(
        _CHROMOSOME_PART.match(p) for p in parts
    )
