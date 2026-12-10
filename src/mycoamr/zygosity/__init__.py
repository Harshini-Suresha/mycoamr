"""Zygosity classification and loss-of-heterozygosity signal."""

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
    "PRESETS",
    "SCOTT_2025_CALLING",
    "SCOTT_2025_COUNTING",
    "ZygosityThresholds",
    "get_preset",
]
