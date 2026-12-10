"""Loss of heterozygosity from a sample's own variants.

LOH matters here because it converts a buffered heterozygous variant into an
unbuffered homozygous one. The literature makes the mechanism explicit: in a
diploid, a recessive mutation is initially buffered by the other homologue,
which is why haploid species adapt faster under the same substitution. LOH
removes that buffer, so the same allele can mean something different before
and after.

**Why this does not use CGD's haplotype variations file.** That file was the
obvious candidate and was checked first. It is not fit for this purpose:

- every variation is listed twice (2,578 distinct rows presented as 5,156)
- the ``Hap A Seq`` and ``Hap B Seq`` columns are **empty throughout**
- the ``Affected Features`` column is **empty throughout**
- density is one marker per ~5.7 kb, against a real heterozygous SNP roughly
  every 267 bp in *C. albicans* — under 5% coverage

A reference marker panel that sparse, with no alleles, cannot support
window-level LOH calling. So LOH is computed from the sample's own
heterozygosity density instead, which is also how Scott et al. approached it,
and is the reason :data:`mycoamr.zygosity.SCOTT_2025_COUNTING` exists as a
separate, narrower window from the variant-calling one.

**What this cannot do.** LOH is a statement about genomic regions, so it needs
genome-wide variants. A VCF filtered to resistance genes cannot support it,
and :func:`scan` refuses rather than returning a confident-looking result from
too few markers.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from statistics import median

from mycoamr.model import Zygosity
from mycoamr.zygosity.thresholds import SCOTT_2025_COUNTING, ZygosityThresholds

#: Default window size in bases. 10 kb gives roughly 37 heterozygous sites per
#: window at the *C. albicans* background rate of one per ~267 bp, enough for
#: a density estimate without smoothing away short tracts.
DEFAULT_WINDOW = 10_000

#: A window is an LOH candidate when its heterozygous density falls to this
#: fraction of the genome-wide median or below. Explicit and overridable, for
#: the same reason the zygosity windows are: it is an analytical choice, not a
#: constant of nature.
DEFAULT_DEPLETION_RATIO = 0.2

#: Minimum variants in a window before its density is trusted.
DEFAULT_MIN_MARKERS = 10

#: Minimum windows with enough markers before a genome-wide median is trusted.
DEFAULT_MIN_WINDOWS = 20


@dataclass(frozen=True)
class Window:
    """One genomic window's zygosity composition."""

    chrom: str
    start: int
    end: int
    heterozygous: int
    homozygous: int
    unknown: int

    @property
    def informative(self) -> int:
        """Variants whose zygosity is known, so usable for a density."""
        return self.heterozygous + self.homozygous

    @property
    def het_fraction(self) -> float | None:
        """Heterozygous share of informative variants, or ``None`` if empty."""
        if self.informative == 0:
            return None
        return self.heterozygous / self.informative


@dataclass(frozen=True)
class LOHCandidate:
    """A window whose heterozygosity is depleted relative to the genome."""

    window: Window
    genome_median_het_fraction: float
    depletion_ratio: float

    @property
    def observed(self) -> float:
        return self.window.het_fraction or 0.0

    def __str__(self) -> str:
        return (
            f"{self.window.chrom}:{self.window.start}-{self.window.end} "
            f"het fraction {self.observed:.3f} vs genome median "
            f"{self.genome_median_het_fraction:.3f}"
        )


@dataclass
class LOHReport:
    """The outcome of an LOH scan, including refusal.

    ``usable`` is false when the input could not support a scan. The reason is
    in ``refusal``. A caller must not read ``candidates`` as "no LOH found"
    when ``usable`` is false — those are different statements, and conflating
    them is how a tool reports absence it never tested for.
    """

    species: str
    ploidy: int
    window_size: int
    usable: bool = False
    refusal: str = ""
    variants_considered: int = 0
    windows_total: int = 0
    windows_informative: int = 0
    genome_median_het_fraction: float | None = None
    candidates: list[LOHCandidate] = field(default_factory=list)

    @property
    def summary(self) -> str:
        if not self.usable:
            return f"LOH not assessed: {self.refusal}"
        n = len(self.candidates)
        return (
            f"{n} LOH candidate window(s) of {self.windows_informative} "
            f"informative, genome median heterozygous fraction "
            f"{self.genome_median_het_fraction:.3f}"
        )


def _window_key(pos: int, window_size: int) -> int:
    return (pos // window_size) * window_size


def scan(
    variants: list,
    species: str,
    ploidy: int = 2,
    window_size: int = DEFAULT_WINDOW,
    thresholds: ZygosityThresholds = SCOTT_2025_COUNTING,
    depletion_ratio: float = DEFAULT_DEPLETION_RATIO,
    min_markers: int = DEFAULT_MIN_MARKERS,
    min_windows: int = DEFAULT_MIN_WINDOWS,
) -> LOHReport:
    """Scan for loss-of-heterozygosity windows.

    Args:
        variants: :class:`mycoamr.variants.vcf.Variant` objects, **genome-wide**.
        species: for the report.
        ploidy: LOH is only meaningful above 1.
        window_size: bases per window.
        thresholds: zygosity windows. Defaults to
            :data:`SCOTT_2025_COUNTING`, the narrower pair that paper used for
            counting heterozygous positions rather than calling variants — the
            right choice here, and the reason both presets exist.
        depletion_ratio: a window is a candidate at or below this fraction of
            the genome-wide median heterozygous fraction.
        min_markers: minimum informative variants for a window to count.
        min_windows: minimum informative windows before a median is trusted.

    Returns:
        An :class:`LOHReport`. Check ``usable`` before reading ``candidates``.
    """
    report = LOHReport(
        species=species,
        ploidy=ploidy,
        window_size=window_size,
        variants_considered=len(variants),
    )

    if ploidy < 2:
        report.refusal = (
            f"{species} is haploid (ploidy {ploidy}); there is no "
            f"heterozygosity to lose, so LOH is not a meaningful question"
        )
        return report

    if not variants:
        report.refusal = "no variants supplied"
        return report

    # Re-classify with the counting thresholds rather than reusing whatever
    # the variant carries, so the statistic is internally consistent.
    buckets: dict[tuple[str, int], list[Zygosity]] = defaultdict(list)
    for variant in variants:
        if variant.af_source.is_measured:
            zygosity = thresholds.classify(variant.allele_fraction)
        else:
            zygosity = variant.zygosity
        buckets[(variant.chrom, _window_key(variant.pos, window_size))].append(
            zygosity
        )

    windows: list[Window] = []
    for (chrom, start), calls in sorted(buckets.items()):
        windows.append(
            Window(
                chrom=chrom,
                start=start,
                end=start + window_size,
                heterozygous=sum(1 for z in calls if z is Zygosity.HETEROZYGOUS),
                homozygous=sum(
                    1
                    for z in calls
                    if z in (Zygosity.HOMOZYGOUS_ALT, Zygosity.HOMOZYGOUS_REF)
                ),
                unknown=sum(1 for z in calls if z is Zygosity.UNKNOWN),
            )
        )

    report.windows_total = len(windows)
    informative = [w for w in windows if w.informative >= min_markers]
    report.windows_informative = len(informative)

    if len(informative) < min_windows:
        report.refusal = (
            f"only {len(informative)} window(s) have at least {min_markers} "
            f"informative variants, below the {min_windows} needed for a "
            f"genome-wide baseline. LOH needs genome-wide variants; a VCF "
            f"restricted to resistance genes cannot support it"
        )
        return report

    fractions = [w.het_fraction for w in informative if w.het_fraction is not None]
    baseline = median(fractions)
    report.genome_median_het_fraction = baseline

    if baseline == 0.0:
        report.refusal = (
            "the genome-wide median heterozygous fraction is zero. Either "
            "this is not a heterozygous diploid, or the VCF was produced in "
            "haploid mode and its genotypes were collapsed"
        )
        return report

    cutoff = baseline * depletion_ratio
    report.candidates = [
        LOHCandidate(
            window=w,
            genome_median_het_fraction=baseline,
            depletion_ratio=depletion_ratio,
        )
        for w in informative
        if (w.het_fraction or 0.0) <= cutoff
    ]
    report.usable = True
    return report


class LOHMap:
    """Tracts a position can be tested against.

    The point of carrying LOH through to individual calls: a **homozygous**
    resistance variant inside an LOH tract most likely became homozygous by
    losing the other haplotype, not by mutating twice independently. In
    *C. albicans* that is a documented route to azole resistance, and it is
    mechanistically different from two independent hits — which matters,
    because LOH removes the buffering that made the heterozygous state
    survivable in the first place.

    An empty map answers ``False`` to everything, so code can hold one
    unconditionally without special-casing "LOH was not assessed". Callers
    that need to tell those apart should check :attr:`assessed`.
    """

    def __init__(
        self,
        tracts: list[tuple[str, int, int]] | None = None,
        assessed: bool = True,
    ) -> None:
        self._by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for chrom, start, end in tracts or []:
            self._by_chrom[chrom].append((start, end))
        for spans in self._by_chrom.values():
            spans.sort()
        self.assessed = assessed

    @classmethod
    def from_report(cls, report: LOHReport) -> LOHMap:
        """Build from a scan, preserving whether the scan was usable."""
        if not report.usable:
            return cls([], assessed=False)
        return cls(merge_adjacent(report.candidates, report.window_size))

    @classmethod
    def unassessed(cls) -> LOHMap:
        """A map that answers False and knows it was never assessed."""
        return cls([], assessed=False)

    def __len__(self) -> int:
        return sum(len(v) for v in self._by_chrom.values())

    def __bool__(self) -> bool:
        return len(self) > 0

    def contains(self, chrom: str, pos: int) -> bool:
        """Whether a position falls inside a tract."""
        for start, end in self._by_chrom.get(chrom, ()):
            if start <= pos < end:
                return True
            if start > pos:
                break
        return False

    def tract_for(self, chrom: str, pos: int) -> tuple[str, int, int] | None:
        for start, end in self._by_chrom.get(chrom, ()):
            if start <= pos < end:
                return (chrom, start, end)
        return None

    def tracts(self) -> list[tuple[str, int, int]]:
        return [
            (chrom, start, end)
            for chrom, spans in sorted(self._by_chrom.items())
            for start, end in spans
        ]


def merge_adjacent(
    candidates: list[LOHCandidate], window_size: int = DEFAULT_WINDOW
) -> list[tuple[str, int, int]]:
    """Join touching candidate windows into tracts.

    LOH occurs as tracts, not isolated windows, so contiguous candidates are
    more informative merged. Returns ``(chrom, start, end)``.
    """
    if not candidates:
        return []
    ordered = sorted(
        candidates, key=lambda c: (c.window.chrom, c.window.start)
    )
    tracts: list[tuple[str, int, int]] = []
    chrom = ordered[0].window.chrom
    start = ordered[0].window.start
    end = ordered[0].window.end
    for cand in ordered[1:]:
        w = cand.window
        if w.chrom == chrom and w.start <= end:
            end = max(end, w.end)
        else:
            tracts.append((chrom, start, end))
            chrom, start, end = w.chrom, w.start, w.end
    tracts.append((chrom, start, end))
    return tracts
