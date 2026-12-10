"""Matching variants against resistance databases.

Zygosity is attached to every call rather than consumed during matching, and
variants with no database entry are reported rather than dropped. See
:mod:`mycoamr.annotate.match`.
"""

from mycoamr.annotate.match import (
    AnnotatedCall,
    AnnotationReport,
    Caveat,
    ResistanceIndex,
    annotate,
)

__all__ = [
    "AnnotatedCall",
    "AnnotationReport",
    "Caveat",
    "ResistanceIndex",
    "annotate",
]
