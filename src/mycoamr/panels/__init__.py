"""Gene panels and gene identity.

A gene name in a resistance database is a label, not an identifier. See
:mod:`mycoamr.panels.genes` for why resolving them needs species-scoped
curation rather than string matching.
"""

from mycoamr.panels.genes import (
    KNOWN_PARALOGS,
    RULES,
    SynonymRule,
    are_same_gene,
    canonical_gene,
    explain,
    paralogs_for,
)

__all__ = [
    "KNOWN_PARALOGS",
    "RULES",
    "SynonymRule",
    "are_same_gene",
    "canonical_gene",
    "explain",
    "paralogs_for",
]
