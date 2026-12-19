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

#: Agricultural fungicide classes. Not clinical drugs, but they belong in a
#: resistance panel for environmental moulds: azole-resistant *A. fumigatus*
#: with TR34/L98H and TR46 is understood to spread through the environment
#: under selection from agricultural azoles, and FungAMR records benzimidazole,
#: QoI and SDHI evidence for the same genes.
BENZIMIDAZOLES = "benzimidazole"
QOI = "qoi"
SDHI = "sdhi"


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
    """A species' genes of interest.

    ``ploidy`` is here rather than only on the sample because it changes how a
    result is read. In an obligate diploid an intermediate allele fraction is
    a heterozygous genotype. In a haploid it is not a genotype at all: it
    means a mixed infection, a subpopulation, or a diploid or aneuploid
    sector. Same number, different meaning, so the organism has to be part of
    the interpretation.
    """

    species: str
    genes: tuple[PanelGene, ...]
    ploidy: int = 2
    note: str = ""

    @property
    def is_haploid(self) -> bool:
        return self.ploidy == 1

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
    ploidy=2,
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


ASPERGILLUS_FUMIGATUS = Panel(
    species="Aspergillus fumigatus",
    ploidy=1,
    note=(
        "Haploid. An intermediate allele fraction is therefore NOT "
        "heterozygosity: it indicates a mixed infection, a subpopulation, or "
        "a diploid/aneuploid sector. Azole resistance here is also often "
        "environmental in origin, selected by agricultural azoles, which is "
        "why fungicide classes appear alongside clinical drugs."
    ),
    genes=(
        PanelGene(
            name="Cyp51A",
            drug_classes=frozenset({AZOLES}),
            role=(
                "sterol 14-alpha-demethylase; the azole target. TR34/L98H and "
                "TR46/Y121F/T289A account for over 90% of resistance, and "
                "neither the promoter repeat nor the substitution confers "
                "resistance alone"
            ),
            source="FungAMR PMID:32186508 (2,712 records)",
        ),
        PanelGene(
            name="Cyp51B",
            drug_classes=frozenset({AZOLES}),
            role="paralogue of Cyp51A; a distinct gene, never merged with it",
            source="FungAMR PMID:37367544 (45 records)",
        ),
        PanelGene(
            name="Hmg1",
            drug_classes=frozenset({AZOLES}),
            role=(
                "HMG-CoA reductase; sterol-sensing domain mutations give azole "
                "resistance. The commonest non-Cyp51A route, which matters "
                "because 20-50% of azole-resistant clinical isolates have no "
                "Cyp51A mutation"
            ),
            source="FungAMR PMID:38684680 (143 records)",
        ),
        PanelGene(
            name="Hmg2",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="second HMG-CoA reductase",
            source="FungAMR PMID:34641518 (29 records)",
        ),
        PanelGene(
            name="HapE",
            drug_classes=frozenset({AZOLES}),
            role="CCAAT-binding complex subunit; regulates Cyp51A",
            source="FungAMR PMID:37140376 (5 records)",
        ),
        PanelGene(
            name="Fks1",
            drug_classes=frozenset({ECHINOCANDINS}),
            role="1,3-beta-glucan synthase; the echinocandin target",
            source="FungAMR PMID:28923871 (11 records)",
        ),
        PanelGene(
            name="Cox10",
            drug_classes=frozenset({AZOLES}),
            role="haem A farnesyltransferase; respiration-linked azole response",
            source="FungAMR PMID:27799210 (3 records)",
        ),
        PanelGene(
            name="Beta-tubulin",
            drug_classes=frozenset({BENZIMIDAZOLES}),
            role="benzimidazole target; agricultural fungicide resistance",
            source="FungAMR PMID:34152819 (10 records)",
        ),
        PanelGene(
            name="Cytochrome b",
            drug_classes=frozenset({QOI}),
            role="QoI / strobilurin target; G143A is the canonical substitution",
            source="FungAMR PMID:34152819 (10 records)",
        ),
        PanelGene(
            name="SdhB",
            drug_classes=frozenset({SDHI}),
            role="succinate dehydrogenase subunit B; SDHI fungicide target",
            source="FungAMR PMID:34152819 (9 records)",
        ),
    ),
)


CANDIDOZYMA_AURIS = Panel(
    species="Candidozyma auris",
    ploidy=1,
    note=(
        "Haploid, with a highly plastic karyotype of five to seven "
        "chromosomes that can rearrange within a short time under stress. "
        "Because it is haploid, a single substitution is not buffered by a "
        "second homologue the way a recessive mutation is in diploid "
        "C. albicans, so SNVs act faster. Aneuploidy is a documented "
        "resistance route: experimentally evolved fluconazole-resistant "
        "strains carry an extra chromosome V. Formerly Candida auris."
    ),
    genes=(
        PanelGene(
            name="ERG11",
            drug_classes=frozenset({AZOLES}),
            role="lanosterol 14-alpha-demethylase; the azole target",
            source="FungAMR PMID:29593275 (413 records)",
        ),
        PanelGene(
            name="Fks1",
            drug_classes=frozenset({ECHINOCANDINS}),
            role="1,3-beta-glucan synthase; the echinocandin target",
            source="FungAMR PMID:35770999 (176 records)",
        ),
        PanelGene(
            name="Fcy1",
            drug_classes=frozenset({FLUCYTOSINE}),
            role="cytosine deaminase",
            source="FungAMR PMID:35770999 (74 records)",
        ),
        PanelGene(
            name="Cdr1",
            drug_classes=frozenset({AZOLES}),
            role="ABC transporter efflux pump; a dominant azole route here",
            source="FungAMR PMID:35770999 (70 records)",
        ),
        PanelGene(
            name="Erg6",
            drug_classes=frozenset({POLYENES, AZOLES}),
            role="sterol 24-C-methyltransferase; amphotericin B resistance",
            source="FungAMR PMID:39472696 (68 records)",
        ),
        PanelGene(
            name="Erg3",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="C-5 sterol desaturase",
            source="FungAMR PMID:39472696 (40 records)",
        ),
        PanelGene(
            name="Ncp1",
            drug_classes=frozenset({POLYENES, AZOLES}),
            role="NADP-cytochrome P450 reductase; partners Erg11",
            source="FungAMR PMID:39472696 (36 records)",
        ),
        PanelGene(
            name="Fur1",
            drug_classes=frozenset({FLUCYTOSINE}),
            role="uracil phosphoribosyltransferase",
            source="FungAMR PMID:35770999 (29 records)",
        ),
        PanelGene(
            name="Tac1B",
            drug_classes=frozenset({AZOLES}),
            role=(
                "transcription factor controlling CDR1. Note the B: this is "
                "not C. albicans TAC1, and the names must not be merged"
            ),
            source="FungAMR PMID:33820824 (12 records)",
        ),
        PanelGene(
            name="Erg10",
            drug_classes=frozenset({POLYENES}),
            role="acetyl-CoA acetyltransferase",
            source="FungAMR PMID:39472696 (10 records)",
        ),
        PanelGene(
            name="Hmg1",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="HMG-CoA reductase",
            source="FungAMR PMID:39472696 (10 records)",
        ),
    ),
)


NAKASEOMYCES_GLABRATUS = Panel(
    species="Nakaseomyces glabratus",
    ploidy=1,
    note=(
        "Haploid and prone to multidrug resistance. Two features shape this "
        "panel. FKS1, FKS2 and FKS3 are distinct paralogues, and FKS2 carries "
        "more echinocandin evidence than FKS1 here, so merging them would "
        "misattribute the commoner mechanism. MSH2 is a mismatch-repair gene: "
        "loss gives a hypermutator phenotype that accelerates resistance "
        "acquisition rather than conferring it directly. Formerly Candida "
        "glabrata."
    ),
    genes=(
        PanelGene(
            name="Pdr1",
            drug_classes=frozenset({AZOLES}),
            role=(
                "transcription factor; gain of function upregulates efflux. "
                "The dominant azole route in this species by record count"
            ),
            source="FungAMR PMID:35577042 (1,232 records)",
        ),
        PanelGene(
            name="Fks2",
            drug_classes=frozenset({ECHINOCANDINS}),
            role=(
                "1,3-beta-glucan synthase paralogue; carries more "
                "echinocandin evidence here than FKS1"
            ),
            source="FungAMR PMID:24126582 (862 records)",
        ),
        PanelGene(
            name="Fks1",
            drug_classes=frozenset({ECHINOCANDINS}),
            role="1,3-beta-glucan synthase; distinct gene from FKS2",
            source="FungAMR PMID:24126582 (396 records)",
        ),
        PanelGene(
            name="Msh2",
            drug_classes=frozenset({AZOLES, ECHINOCANDINS}),
            role=(
                "DNA mismatch repair; loss causes hypermutation. Raises the "
                "RATE of resistance acquisition rather than conferring "
                "resistance itself, so a hit here is a risk signal, not a "
                "resistance call"
            ),
            source="FungAMR PMID:35577042 (204 records)",
        ),
        PanelGene(
            name="ERG11",
            drug_classes=frozenset({AZOLES}),
            role=(
                "azole target. Notably minor here: 41 records against Pdr1's "
                "1,232, so an ERG11-centric panel would miss most resistance"
            ),
            source="FungAMR PMID:19196495 (41 records)",
        ),
        PanelGene(
            name="Erg3",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="C-5 sterol desaturase",
            source="FungAMR PMID:37233226 (20 records)",
        ),
        PanelGene(
            name="Erg6",
            drug_classes=frozenset({POLYENES, AZOLES}),
            role="sterol 24-C-methyltransferase",
            source="FungAMR PMID:37233226 (12 records)",
        ),
        PanelGene(
            name="Cdr1",
            drug_classes=frozenset({AZOLES}),
            role="ABC transporter efflux pump, regulated by Pdr1",
            source="FungAMR PMID:25132632 (10 records)",
        ),
        PanelGene(
            name="Erg4",
            drug_classes=frozenset({POLYENES}),
            role="sterol C-24 reductase",
            source="FungAMR PMID:37233226 (9 records)",
        ),
        PanelGene(
            name="Fks3",
            drug_classes=frozenset({ECHINOCANDINS}),
            role="third glucan synthase paralogue",
            source="FungAMR PMID:37233226 (6 records)",
        ),
        PanelGene(
            name="FCY1",
            drug_classes=frozenset({FLUCYTOSINE}),
            role="cytosine deaminase",
            source="FungAMR PMID:20823283 (8 records)",
        ),
        PanelGene(
            name="Fur1",
            drug_classes=frozenset({FLUCYTOSINE}),
            role="uracil phosphoribosyltransferase",
            source="FungAMR PMID:20823283 (8 records)",
        ),
    ),
)


CANDIDA_TROPICALIS = Panel(
    species="Candida tropicalis",
    ploidy=2,
    note=(
        "Diploid, and heterozygous enough for zygosity to carry information: "
        "2-6 heterozygous variants per kb, against 3.2-9.9 in C. albicans and "
        "0.16-0.95 in C. parapsilosis. That middle position is why this "
        "species, not C. parapsilosis, was chosen for the cross-sectional "
        "buffering replication (ANALYSIS_PLAN.md v1.13): a buffering "
        "hypothesis needs heterozygosity to lose.\n\n"
        "FungAMR describes only six genes for this species -- ERG11, FKS1, "
        "MDR1, ERG3, CDR1, CDR2 -- while the clinical literature screens "
        "fifteen for azoles alone. Nine of the genes below therefore carry "
        "in_fungamr=False. That is the panel's reason to exist rather than a "
        "gap in it: a database-driven annotator would report nothing for a "
        "TAC1 or MRR1 variant in this species, which is the blindness this "
        "package was written to fix.\n\n"
        "Gene naming here is a live hazard, not a hypothetical one. Keighley "
        "et al. 2022 spells MRR1 as 'MMR1' throughout; mycoamr.panels.genes "
        "carries a species-scoped rule so the two resolve together, because "
        "MMR1 in S. cerevisiae is an unrelated gene."
    ),
    genes=(
        PanelGene(
            name="ERG11",
            drug_classes=frozenset({AZOLES}),
            role=(
                "lanosterol 14-alpha-demethylase; the azole target. The "
                "dominant route here by evidence weight, and Y132F -- often "
                "with S154F -- is the substitution that carries the highest "
                "MICs in the bloodstream cohorts"
            ),
            source="FungAMR PMID:36135621 (132 records)",
        ),
        PanelGene(
            name="FKS1",
            drug_classes=frozenset({ECHINOCANDINS}),
            role="1,3-beta-glucan synthase; the echinocandin target",
            source="FungAMR PMID:30895218 (33 records)",
        ),
        PanelGene(
            name="MDR1",
            drug_classes=frozenset({AZOLES}),
            role="major facilitator superfamily efflux pump",
            source="FungAMR PMID:31520783 (9 records)",
        ),
        PanelGene(
            name="ERG3",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="C-5 sterol desaturase; loss can give azole resistance",
            source="FungAMR PMID:23629718 (7 records)",
        ),
        PanelGene(
            name="CDR1",
            drug_classes=frozenset({AZOLES}),
            role="ABC transporter efflux pump",
            source="FungAMR PMID:10817712 (6 records)",
        ),
        PanelGene(
            name="CDR2",
            drug_classes=frozenset({AZOLES}),
            role="ABC transporter efflux pump; paralogue of CDR1",
            source="FungAMR PMID:39354378 (1 record)",
        ),
        PanelGene(
            name="MRR1",
            drug_classes=frozenset({AZOLES}),
            role=(
                "transcription factor; gain of function upregulates MDR1. "
                "Spelled MMR1 by Keighley et al., who found 28 "
                "non-synonymous polymorphisms in it, second only to CDR1"
            ),
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="TAC1",
            drug_classes=frozenset({AZOLES}),
            role=(
                "transcription factor; gain of function upregulates CDR1. "
                "18 non-synonymous polymorphisms in Keighley et al., who also "
                "report LOH spanning ERG11/TAC1"
            ),
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="UPC2",
            drug_classes=frozenset({AZOLES}),
            role="transcription factor regulating ERG11 and ergosterol synthesis",
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="SNQ2",
            drug_classes=frozenset({AZOLES}),
            role="ABC transporter efflux pump; 27 polymorphisms in the cohort",
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="TPO3",
            drug_classes=frozenset({AZOLES}),
            role="polyamine transporter implicated in azole efflux",
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="ERG6",
            drug_classes=frozenset({AZOLES, POLYENES}),
            role="sterol 24-C-methyltransferase",
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="FLU1",
            drug_classes=frozenset({AZOLES}),
            role="major facilitator fluconazole efflux pump",
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="STB5",
            drug_classes=frozenset({AZOLES}),
            role="transcription factor, partner of MRR1 in MDR1 regulation",
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
        PanelGene(
            name="YOR1",
            drug_classes=frozenset({AZOLES}),
            role=(
                "ABC transporter; 31 non-synonymous polymorphisms in the "
                "cohort, the second-highest count after CDR1"
            ),
            source="Keighley et al. 2022, J Fungi 8:896 (no FungAMR rows)",
            in_fungamr=False,
        ),
    ),
)


PANELS: dict[str, Panel] = {
    "candida albicans": CANDIDA_ALBICANS,
    "candida tropicalis": CANDIDA_TROPICALIS,
    "aspergillus fumigatus": ASPERGILLUS_FUMIGATUS,
    "candidozyma auris": CANDIDOZYMA_AURIS,
    "nakaseomyces glabratus": NAKASEOMYCES_GLABRATUS,
}


def get_panel(species: str) -> Panel | None:
    """The curated panel for a species, or ``None`` if there isn't one.

    Returning ``None`` rather than an empty panel keeps the two cases
    distinct: "no panel curated for this species" is not "this species has no
    resistance genes".
    """
    return PANELS.get(species.strip().lower())
