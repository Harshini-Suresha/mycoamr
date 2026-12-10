"""Zygosity classification and loss-of-heterozygosity signal."""

from mycoamr.zygosity.loh import (
    DEFAULT_DEPLETION_RATIO,
    DEFAULT_MIN_CONSECUTIVE,
    DEFAULT_WINDOW,
    LOHCandidate,
    LOHMap,
    LOHReport,
    Window,
    merge_adjacent,
    scan,
)
from mycoamr.zygosity.phase import (
    CompoundHet,
    Phase,
    PhaseReport,
    alt_haplotypes,
    analyse,
    is_phased,
    phase_of,
)
from mycoamr.zygosity.thresholds import (
    DEFAULT,
    PRESETS,
    SCOTT_2025_CALLING,
    SCOTT_2025_COUNTING,
    ZygosityThresholds,
    get_preset,
)

__all__ = [
    "DEFAULT",
    "DEFAULT_DEPLETION_RATIO",
    "DEFAULT_MIN_CONSECUTIVE",
    "DEFAULT_WINDOW",
    "CompoundHet",
    "LOHCandidate",
    "LOHMap",
    "LOHReport",
    "Window",
    "PRESETS",
    "SCOTT_2025_CALLING",
    "SCOTT_2025_COUNTING",
    "ZygosityThresholds",
    "get_preset",
    "Phase",
    "PhaseReport",
    "alt_haplotypes",
    "analyse",
    "is_phased",
    "merge_adjacent",
    "phase_of",
    "scan",
]
