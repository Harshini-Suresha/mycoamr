"""Zygosity classification and loss-of-heterozygosity signal."""

from mycoamr.zygosity.hmm import (
    DEFAULT_MEAN_TRACT,
    DEFAULT_POSTERIOR,
    DEFAULT_RESIDUAL_RATE,
    HMMCandidate,
    HMMReport,
    scan_hmm,
)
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
from mycoamr.zygosity.proximity import (
    DEFAULT_FLANK,
    LocusProximity,
    locus_proximity,
    rank_proximities,
)
from mycoamr.zygosity.thresholds import (
    DEFAULT,
    PRESETS,
    SCOTT_2025_CALLING,
    SCOTT_2025_COUNTING,
    ZygosityThresholds,
    get_preset,
)
from mycoamr.zygosity.transitions import (
    BufferChange,
    Transition,
    TransitionReport,
    compare,
)

__all__ = [
    "DEFAULT",
    "DEFAULT_DEPLETION_RATIO",
    "DEFAULT_FLANK",
    "DEFAULT_MEAN_TRACT",
    "DEFAULT_MIN_CONSECUTIVE",
    "DEFAULT_POSTERIOR",
    "DEFAULT_RESIDUAL_RATE",
    "DEFAULT_WINDOW",
    "PRESETS",
    "SCOTT_2025_CALLING",
    "SCOTT_2025_COUNTING",
    "BufferChange",
    "CompoundHet",
    "HMMCandidate",
    "HMMReport",
    "LOHCandidate",
    "LOHMap",
    "LOHReport",
    "LocusProximity",
    "Phase",
    "PhaseReport",
    "Transition",
    "TransitionReport",
    "Window",
    "ZygosityThresholds",
    "alt_haplotypes",
    "analyse",
    "compare",
    "get_preset",
    "is_phased",
    "locus_proximity",
    "merge_adjacent",
    "phase_of",
    "rank_proximities",
    "scan",
    "scan_hmm",
]
