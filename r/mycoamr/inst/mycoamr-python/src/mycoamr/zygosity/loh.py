"""Loss of heterozygosity from a sample's own variants.

LOH matters here because it converts a buffered heterozygous variant into an
unbuffered homozygous one. The literature makes the mechanism explicit: in a
diploid, a recessive mutation is initially buffered by the other homologue,
which is why haploid species adapt faster under the same substitution. LOH
removes that buffer, so the same allele can mean something different before
and after.

**The statistic, and why the obvious one is wrong.** A first implementation
here compared the *fraction* of variant sites in a window that were
heterozygous. Real data showed that cannot work. A VCF contains only variant
sites: homozygous-reference positions are absent from the file. In a real
*C. albicans* VCF 97.9% of variant sites were heterozygous, so that fraction
sat at 1.0 in almost every window and no window was ever depleted.

An LOH tract does not appear as homozygous calls. It appears as the **absence
of heterozygous calls**. So the statistic is heterozygous sites *per window of
genome*, compared against the genome-wide median — and the windows that matter
most are the ones containing no variants at all, which a variant-driven
implementation never even constructs. On the same real sample this found 14
depleted tracts of 50 kb or more, the largest 530 kb.

That also means :func:`scan` needs contig lengths, to enumerate windows that
hold no variants. :class:`mycoamr.variants.vcf.ReadReport` collects them from
the VCF's own ``##contig`` header lines.

**What this cannot do.** From a VCF alone, a window with no heterozygous calls
is indistinguishable from a window with no read coverage: an unmappable
region, a deletion, and a genuine LOH tract all look the same. This module
flags the uncertainty on every candidate rather than resolving it, because a
VCF does not contain the information needed to resolve it. Supply
``covered_regions`` to rule the ambiguity out.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from statistics import median
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mycoamr.variants.vcf import Variant

from mycoamr.model import Zygosity
from mycoamr.zygosity.thresholds import SCOTT_2025_COUNTING, ZygosityThresholds

#: Default window size in bases. On a real *C. albicans* sample this gave a
#: median of 57 heterozygous sites per window — enough for a density estimate
#: without smoothing away short tracts.
DEFAULT_WINDOW = 10_000

#: A window is depleted when its heterozygous count falls to this fraction of
#: the genome-wide median or below. Explicit and overridable, for the same
#: reason the zygosity windows are: an analytical choice, not a constant.
DEFAULT_DEPLETION_RATIO = 0.2

#: Depleted windows must come in runs of at least this many to be reported.
#: LOH occurs as tracts, so an isolated depleted window is far more likely to
#: be noise or a coverage gap. On real data this took 317 depleted windows
#: down to 14 tracts.
DEFAULT_MIN_CONSECUTIVE = 3

#: Minimum windows in the genome before a median is trusted.
DEFAULT_MIN_WINDOWS = 20

#: The genome-wide median heterozygous count must reach this for depletion to
#: mean anything. Below it, the sample is not measurably heterozygous and
#: "depleted" would be indistinguishable from "sparse".
DEFAULT_MIN_MEDIAN_HET = 5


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
    def variants(self) -> int:
        return self.heterozygous + self.homozygous + self.unknown

    @property
    def informative(self) -> int:
        """Variants whose zygosity is known."""
        return self.heterozygous + self.homozygous

    @property
    def is_empty(self) -> bool:
        """No variants at all.

        Not evidence of LOH on its own: it is equally consistent with no read
        coverage. See the module docstring.
        """
        return self.variants == 0

    @property
    def het_fraction(self) -> float | None:
        """Heterozygous share of informative variants.

        Reported because it is sometimes informative, but **not** used for
        calling: in a variant-only file it is near 1.0 almost everywhere. See
        the module docstring.
        """
        if self.informative == 0:
            return None
        return self.heterozygous / self.informative


@dataclass(frozen=True)
class LOHCandidate:
    """A window whose heterozygous density is depleted relative to the genome."""

    window: Window
    genome_median_het: float
    depletion_ratio: float
    coverage_uncertain: bool = False

    @property
    def observed(self) -> int:
        return self.window.heterozygous

    def __str__(self) -> str:
        note = " (coverage unconfirmed)" if self.coverage_uncertain else ""
        return (
            f"{self.window.chrom}:{self.window.start}-{self.window.end} "
            f"{self.observed} het vs genome median "
            f"{self.genome_median_het:.0f}{note}"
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
    caveat: str = ""
    variants_considered: int = 0
    windows_total: int = 0
    windows_empty: int = 0
    genome_median_het: float | None = None
    candidates: list[LOHCandidate] = field(default_factory=list)
    coverage_checked: bool = False

    @property
    def uncertain_candidates(self) -> int:
        return sum(1 for c in self.candidates if c.coverage_uncertain)

    @property
    def summary(self) -> str:
        if not self.usable:
            return f"LOH not assessed: {self.refusal}"
        out = (
            f"{len(self.candidates)} depleted window(s) of "
            f"{self.windows_total}, genome median "
            f"{self.genome_median_het:.0f} heterozygous sites per "
            f"{self.window_size} bp"
        )
        if not self.coverage_checked and self.uncertain_candidates:
            out += (
                f"; {self.uncertain_candidates} hold no variants at all, so "
                f"LOH and absent coverage cannot be told apart"
            )
        return out


def _window_key(pos: int, window_size: int) -> int:
    return (pos // window_size) * window_size


def _is_covered(
    covered: dict[str, list[tuple[int, int]]] | None,
    chrom: str,
    start: int,
    end: int,
) -> bool:
    if covered is None:
        return False
    for c_start, c_end in covered.get(chrom, ()):
        if c_start <= start and c_end >= end:
            return True
    return False


def _runs_of_at_least(flags: list[bool], chroms: list[str], n: int) -> list[bool]:
    """Keep only flags that sit in a run of ``n`` or more, within a contig."""
    keep = [False] * len(flags)
    i = 0
    while i < len(flags):
        if not flags[i]:
            i += 1
            continue
        j = i
        while (
            j + 1 < len(flags)
            and flags[j + 1]
            and chroms[j + 1] == chroms[i]
        ):
            j += 1
        if j - i + 1 >= n:
            for k in range(i, j + 1):
                keep[k] = True
        i = j + 1
    return keep


def scan(
    variants: list[Variant],
    species: str,
    contig_lengths: dict[str, int] | None = None,
    ploidy: int = 2,
    window_size: int = DEFAULT_WINDOW,
    thresholds: ZygosityThresholds = SCOTT_2025_COUNTING,
    depletion_ratio: float = DEFAULT_DEPLETION_RATIO,
    min_consecutive: int = DEFAULT_MIN_CONSECUTIVE,
    min_windows: int = DEFAULT_MIN_WINDOWS,
    min_median_het: float = DEFAULT_MIN_MEDIAN_HET,
    covered_regions: dict[str, list[tuple[int, int]]] | None = None,
) -> LOHReport:
    """Scan for loss-of-heterozygosity tracts.

    Args:
        variants: :class:`mycoamr.variants.vcf.Variant` objects, **genome-wide**.
        species: for the report.
        contig_lengths: chromosome lengths, from
            :attr:`mycoamr.variants.vcf.ReadReport.contig_lengths`. Needed in
            practice: without them the windows holding no variants — the ones
            an LOH tract actually produces — cannot be enumerated. Omitting
            them falls back to the last variant seen per contig, which
            truncates each chromosome, so the report says so in ``caveat``.
        ploidy: LOH is only meaningful above 1.
        window_size: bases per window.
        thresholds: zygosity windows. Defaults to
            :data:`SCOTT_2025_COUNTING`, the narrower pair that paper used for
            counting heterozygous positions rather than calling variants.
        depletion_ratio: depleted at or below this fraction of the median.
        min_consecutive: depleted windows must run at least this long.
        min_windows: minimum windows before a median is trusted.
        min_median_het: minimum genome-wide median for depletion to mean
            anything.
        covered_regions: per-contig ``(start, end)`` spans known to have read
            coverage. Supplying them resolves the LOH-versus-no-coverage
            ambiguity; omitting them leaves it flagged.

    Returns:
        An :class:`LOHReport`. Check ``usable`` before reading ``candidates``.
    """
    report = LOHReport(
        species=species,
        ploidy=ploidy,
        window_size=window_size,
        variants_considered=len(variants),
        coverage_checked=covered_regions is not None,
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
    counts: dict[tuple[str, int], list[int]] = defaultdict(lambda: [0, 0, 0])
    seen_max: dict[str, int] = {}
    for variant in variants:
        if variant.af_source.is_measured:
            zygosity = thresholds.classify(variant.allele_fraction)
        else:
            zygosity = variant.zygosity
        key = (variant.chrom, _window_key(variant.pos, window_size))
        if zygosity is Zygosity.HETEROZYGOUS:
            counts[key][0] += 1
        elif zygosity in (Zygosity.HOMOZYGOUS_ALT, Zygosity.HOMOZYGOUS_REF):
            counts[key][1] += 1
        else:
            counts[key][2] += 1
        seen_max[variant.chrom] = max(
            seen_max.get(variant.chrom, 0), variant.pos
        )

    truncated = contig_lengths is None
    lengths = dict(contig_lengths) if contig_lengths else seen_max

    # Enumerate EVERY window, including those holding no variants. Those are
    # exactly what an LOH tract looks like in a variant-only file.
    windows: list[Window] = []
    for chrom in sorted(lengths):
        length = lengths[chrom]
        for start in range(0, max(length, 1), window_size):
            het, hom, unk = counts.get((chrom, start), (0, 0, 0))
            windows.append(
                Window(
                    chrom=chrom,
                    start=start,
                    end=min(start + window_size, length),
                    heterozygous=het,
                    homozygous=hom,
                    unknown=unk,
                )
            )

    report.windows_total = len(windows)
    report.windows_empty = sum(1 for w in windows if w.is_empty)

    if len(windows) < min_windows:
        report.refusal = (
            f"only {len(windows)} window(s) of {window_size} bp, below the "
            f"{min_windows} needed for a genome-wide baseline. LOH needs "
            f"genome-wide variants; a VCF restricted to resistance genes "
            f"cannot support it"
        )
        return report

    baseline = median(w.heterozygous for w in windows)
    report.genome_median_het = baseline

    if baseline < min_median_het:
        report.refusal = (
            f"the genome-wide median is {baseline:.0f} heterozygous site(s) "
            f"per {window_size} bp, below the {min_median_het:.0f} needed. "
            f"Either this is not a heterozygous diploid, the VCF was produced "
            f"in haploid mode, or it is not genome-wide"
        )
        return report

    cutoff = baseline * depletion_ratio

    # LOH occurs as tracts, so require a run. An isolated depleted window is
    # far more likely noise or a coverage gap.
    depleted = [w.heterozygous <= cutoff for w in windows]
    keep = _runs_of_at_least(
        depleted, [w.chrom for w in windows], min_consecutive
    )

    report.candidates = [
        LOHCandidate(
            window=w,
            genome_median_het=baseline,
            depletion_ratio=depletion_ratio,
            coverage_uncertain=(
                w.is_empty
                and not _is_covered(covered_regions, w.chrom, w.start, w.end)
            ),
        )
        # strict: keep holds one flag per window, so a length mismatch
            # would mean candidates silently going missing.
        for w, k in zip(windows, keep, strict=True)
        if k
    ]
    report.usable = True
    if truncated:
        report.caveat = (
            "contig lengths were not supplied, so each chromosome was "
            "truncated at its last variant and trailing windows were not "
            "examined"
        )
    return report


class LOHMap:
    """Tracts a position can be tested against.

    The point of carrying LOH through to individual calls: a **homozygous**
    resistance variant inside an LOH tract most likely became homozygous by
    losing the other haplotype, not by mutating twice independently. In
    *C. albicans* that is a documented route to azole resistance — hyperactive
    TAC1 alleles arise through LOH at the TAC1 locus — and it is
    mechanistically different from two independent hits, because LOH removes
    the buffering that made the heterozygous state survivable.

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
    ordered = sorted(candidates, key=lambda c: (c.window.chrom, c.window.start))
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
