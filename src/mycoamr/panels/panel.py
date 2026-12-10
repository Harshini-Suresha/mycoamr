"""Curated gene panels.

A panel is the set of genes worth looking at for a species, **independent of
what any database happens to contain**. That independence is the point.

The end-to-end test of this package found the problem it was written to
address. Annotating an isolate carrying a heterozygous *ERG251* nonsense
variant against FungAMR reported nothing for it: FungAMR has zero *ERG251*
rows, so a database-driven annotator treats the gene as irrelevant and drops
the variant. That is precisely the blindness this package exists to fix — the
variant shown in 2025 to drive azole tolerance is invisible to a tool that
only knows what its database knows.

So genes of interest come from a panel, and the panel is allowed to contain
genes no database covers. A variant in a panel gene with no database match is
reported as novel, which is a finding, rather than skipped, which is silence.
"""

from __future__ import annotations

from dataclasses import dataclass

#: Drug classes, as used in the resistance literature.
AZOLES = "azole"
ECHINOCANDINS = "echinocandin"
POLYENES = "polyene"
FLUCYTOSINE = "flucytosine"


@dataclass(frozen=True)
class PanelGene:
    """One gene in a panel, with why it is there.

    Args:
        name: canonical gene name, as :mod:`mycoamr.panels.genes` resolves it.
        drug_classes: drug classes the gene bears on.
        role: what the gene does, in a few words.
        source: citation for the resistance or tolerance association.
        in_fungamr: whether FungAMR describes this gene for the species.
            Recorded because a ``False`` here is the case the panel exists for.
    """

    name: str
    drug_classes: frozenset[str]
    role: str
    source: str
    in_fungamr: bool = True


@dataclass(frozen=True)
class Panel:
    """A species' genes of interest."""

    species: str
    genes: tuple[PanelGene, ...]
    note: str = ""

    def names(self) -> frozenset[str]:
        return frozenset(g.name for g in self.genes)

    def for_drug_class(self, drug_class: str) -> tuple[PanelGene, ...]:
        return tuple(g for g in self.genes if drug_class in g.drug_classes)

    def get(self, name: str) -> PanelGene | None:
        upper = name.strip().upper()
        return next((g for g in self.genes if g.name.upper() == upper), None)

    def absent_from_fungamr(self) -> tuple[PanelGene, ...]:
        """Panel genes no FungAMR row covers — the panel's reason to exist."""
        return tuple(g for g in self.genes if not g.in_fungamr)


CANDIDA_ALBICANS = Panel(
    species="Candida albicans",
    note=(
        "Obligately heterozygous diploid; no haploid or homozygous form exists. "
        "Zygosity is therefore part of every result, not an optional extra."
    ),
    genes=(
        PanelGene(
            name="ERG11",
            drug_classes=frozenset({AZOLES}),
            role="lanosterol 14-alpha-demethylase; the azole target",
            source="Flowers et al. 2015, Antimicrob Agents Chemother",
        ),
        PanelGene(
            name="ERG3",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="C-5 sterol desaturase; loss can give azole resistance",
            source="Morio et al. 2012, J Antimicrob Chemother",
        ),
        PanelGene(
            name="ERG251",
            drug_classes=frozenset({AZOLES}),
            role="C-4 methyl sterol oxidase; heterozygous loss drives tolerance",
            source="Scott et al. 2025, bioRxiv 2025.10.27.684856",
            in_fungamr=False,
        ),
        PanelGene(
            name="ERG6",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="sterol 24-C-methyltransferase",
            source="Vincent et al. 2013, Science",
        ),
        PanelGene(
            name="TAC1",
            drug_classes=frozenset({AZOLES}),
            role="transcription factor; gain of function upregulates CDR1/CDR2",
            source="Coste et al. 2006, Genetics",
        ),
        PanelGene(
            name="MRR1",
            drug_classes=frozenset({AZOLES}),
            role="transcription factor; gain of function upregulates MDR1",
            source="Dunkel et al. 2008, Eukaryot Cell",
        ),
        PanelGene(
            name="UPC2",
            drug_classes=frozenset({AZOLES}),
            role="transcription factor regulating ERG11 and ergosterol synthesis",
            source="Flowers et al. 2012, Eukaryot Cell",
        ),
        PanelGene(
            name="CDR1",
            drug_classes=frozenset({AZOLES}),
            role="ABC transporter efflux pump",
            source="Prasad et al. 1995, Curr Genet",
        ),
        PanelGene(
            name="CDR2",
            drug_classes=frozenset({AZOLES}),
            role="ABC transporter efflux pump",
            source="Sanglard et al. 1997, Antimicrob Agents Chemother",
        ),
        PanelGene(
            name="MDR1",
            drug_classes=frozenset({AZOLES}),
            role="major facilitator superfamily efflux pump",
            source="Wirsching et al. 2000, J Bacteriol",
        ),
        PanelGene(
            name="FKS1",
            drug_classes=frozenset({ECHINOCANDINS}),
            role="1,3-beta-glucan synthase; the echinocandin target",
            source="Perlin 2015, Ann N Y Acad Sci",
        ),
        PanelGene(
            name="FUR1",
            drug_classes=frozenset({FLUCYTOSINE}),
            role="uracil phosphoribosyltransferase",
            source="Dodgson et al. 2004, Antimicrob Agents Chemother",
        ),
        PanelGene(
            name="FCY1",
            drug_classes=frozenset({FLUCYTOSINE}),
            role="cytosine deaminase",
            source="Hope et al. 2004, J Bacteriol",
        ),
        PanelGene(
            name="FCY2",
            drug_classes=frozenset({FLUCYTOSINE}),
            role="purine-cytosine permease",
            source="Hope et al. 2004, J Bacteriol",
        ),
    ),
)


PANELS: dict[str, Panel] = {
    "candida albicans": CANDIDA_ALBICANS,
}


def get_panel(species: str) -> Panel | None:
    """The curated panel for a species, or ``None`` if there isn't one.

    Returning ``None`` rather than an empty panel keeps the two cases
    distinct: "no panel curated for this species" is not "this species has no
    resistance genes".
    """
    return PANELS.get(species.strip().lower())
