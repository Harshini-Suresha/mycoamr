"""Zygosity thresholds.

These are parameters, not constants. Scott et al. (2025) use *two different*
heterozygosity windows in a single paper — 0.15-0.85 for calling variants, and
0.25-0.75 for counting heterozygous positions in genome-wide statistics. Other
groups use other values.

Hard-coding any one of them would silently bake one lab's convention into
every downstream result, which is exactly the kind of invisible analytical
choice this package exists to make explicit. So: named presets, an explicit
default, and the citation attached to each.
"""

from __future__ import annotations

from dataclasses import dataclass

from mycoamr.model import Zygosity


@dataclass(frozen=True)
class ZygosityThresholds:
    """Allele-fraction windows for assigning zygosity.

    Four regions, not three. Between ``hom_ref_max`` and ``het_min`` sits a
    band that is neither clean reference nor a balanced heterozygote: a
    variant seen in, say, 20% of reads. That can be a subclonal or minor
    population, and in *Candida* minor populations are exactly what the
    existing assembly-based tools are documented to miss. Calling it
    homozygous reference would be overconfident, so it is ``UNKNOWN``.

    Args:
        hom_ref_max: at or below this, call homozygous reference.
        het_min: lower bound of the heterozygous window (inclusive).
        het_max: upper bound of the heterozygous window (inclusive).
        hom_alt_min: at or above this, call homozygous alt.
        source: short citation for where these values come from.
    """

    het_min: float
    het_max: float
    hom_alt_min: float
    source: str
    hom_ref_max: float = 0.05

    def __post_init__(self) -> None:
        if not 0.0 <= self.hom_ref_max <= self.het_min:
            raise ValueError("require 0 <= hom_ref_max <= het_min")
        if not 0.0 <= self.het_min < self.het_max <= 1.0:
            raise ValueError("require 0 <= het_min < het_max <= 1")
        if not self.het_max <= self.hom_alt_min <= 1.0:
            raise ValueError("require het_max <= hom_alt_min <= 1")

    def classify(self, allele_fraction: float | None) -> Zygosity:
        """Assign zygosity from an allele fraction.

        ``None`` maps to ``UNKNOWN`` rather than to a guess. So do both
        ambiguous bands: below ``het_min`` but above ``hom_ref_max``
        (possible minor population), and above ``het_max`` but below
        ``hom_alt_min``. Reporting genuine ambiguity is more useful than
        rounding it away.
        """
        if allele_fraction is None:
            return Zygosity.UNKNOWN
        if allele_fraction <= self.hom_ref_max:
            return Zygosity.HOMOZYGOUS_REF
        if self.het_min <= allele_fraction <= self.het_max:
            return Zygosity.HETEROZYGOUS
        if allele_fraction >= self.hom_alt_min:
            return Zygosity.HOMOZYGOUS_ALT
        return Zygosity.UNKNOWN

    def is_possible_minor_population(self, allele_fraction: float | None) -> bool:
        """True for the low ambiguous band — worth flagging, not discarding."""
        if allele_fraction is None:
            return False
        return self.hom_ref_max < allele_fraction < self.het_min


#: Variant-calling window from Scott et al.: het 0.15-0.85, hom_alt > 0.98.
#:
#: The preprint these were read from (bioRxiv 2025.10.27.684856) has since
#: been peer-reviewed and published as Microb Genom 2026;12(2),
#: doi:10.1099/mgen.0.001659. The published version is cited here, with the
#: preprint doi kept alongside it because the values were taken from the
#: preprint's Methods and the published text has not been re-checked against
#: them.
SCOTT_2025_CALLING = ZygosityThresholds(
    het_min=0.15,
    het_max=0.85,
    hom_alt_min=0.98,
    source=(
        "Scott et al., Microb Genom 2026;12(2), doi:10.1099/mgen.0.001659 "
        "(variant calling); values read from preprint bioRxiv "
        "2025.10.27.684856"
    ),
)

#: Genome-wide heterozygosity-counting window from the same paper: 0.25-0.75.
#: Deliberately narrower; used for per-window statistics, not per-variant calls.
SCOTT_2025_COUNTING = ZygosityThresholds(
    het_min=0.25,
    het_max=0.75,
    hom_alt_min=0.98,
    source=(
        "Scott et al., Microb Genom 2026;12(2), doi:10.1099/mgen.0.001659 "
        "(heterozygosity counting); values read from preprint bioRxiv "
        "2025.10.27.684856"
    ),
)

#: What you get if you do not choose. Documented, cited, and overridable.
DEFAULT = SCOTT_2025_CALLING

PRESETS = {
    "scott2025-calling": SCOTT_2025_CALLING,
    "scott2025-counting": SCOTT_2025_COUNTING,
}


def get_preset(name: str) -> ZygosityThresholds:
    if name not in PRESETS:
        raise KeyError(f"unknown preset {name!r}; available: {sorted(PRESETS)}")
    return PRESETS[name]
