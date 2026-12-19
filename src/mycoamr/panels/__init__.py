"""Gene panels and gene identity.

Two related things live here:

- :mod:`mycoamr.panels.genes` — resolving gene names, which needs
  species-scoped curation because the same name means different things in
  different species.
- :mod:`mycoamr.panels.panel` — which genes are worth looking at, kept
  independent of what any database happens to contain.
"""

from mycoamr.panels.genes import (
    KNOWN_PARALOGS,
    RULES,
    SYSTEMATIC_ALIASES,
    SynonymRule,
    SystematicName,
    ambiguous_attribution,
    are_same_gene,
    canonical_gene,
    combined_deletion,
    explain,
    is_aneuploidy_record,
    looks_like_systematic_id,
    paralogs_for,
    parse_systematic_name,
    systematic_alias,
)
from mycoamr.panels.panel import (
    ASPERGILLUS_FUMIGATUS,
    AZOLES,
    BENZIMIDAZOLES,
    CANDIDA_ALBICANS,
    CANDIDA_TROPICALIS,
    CANDIDOZYMA_AURIS,
    ECHINOCANDINS,
    FLUCYTOSINE,
    NAKASEOMYCES_GLABRATUS,
    PANELS,
    POLYENES,
    QOI,
    SDHI,
    Panel,
    PanelGene,
    get_panel,
)

__all__ = [
    "ASPERGILLUS_FUMIGATUS",
    "AZOLES",
    "BENZIMIDAZOLES",
    "CANDIDA_ALBICANS",
    "CANDIDA_TROPICALIS",
    "CANDIDOZYMA_AURIS",
    "ECHINOCANDINS",
    "FLUCYTOSINE",
    "KNOWN_PARALOGS",
    "NAKASEOMYCES_GLABRATUS",
    "PANELS",
    "POLYENES",
    "QOI",
    "RULES",
    "SDHI",
    "SYSTEMATIC_ALIASES",
    "Panel",
    "PanelGene",
    "SynonymRule",
    "SystematicName",
    "ambiguous_attribution",
    "are_same_gene",
    "canonical_gene",
    "combined_deletion",
    "explain",
    "get_panel",
    "is_aneuploidy_record",
    "looks_like_systematic_id",
    "paralogs_for",
    "parse_systematic_name",
    "systematic_alias",
]
