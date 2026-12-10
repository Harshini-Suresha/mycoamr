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
    "PRESETS",
    "SCOTT_2025_CALLING",
    "SCOTT_2025_COUNTING",
    "CompoundHet",
    "LOHCandidate",
    "LOHMap",
    "LOHReport",
    "Phase",
    "PhaseReport",
    "Window",
    "ZygosityThresholds",
    "alt_haplotypes",
    "analyse",
    "get_preset",
    "is_phased",
    "merge_adjacent",
    "phase_of",
    "scan",
]
