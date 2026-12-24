"""How exposed a locus is to loss of its remaining wild-type copy.

The rest of the zygosity package asks what a sample's genotypes *are*:
heterozygous or homozygous, inside a tract or out, cis or trans. This module
asks the forward-looking question the buffering thesis implies, and no
existing tool reports:

    a heterozygous resistance mutation is currently buffered by its wild-type
    homologue. Given the LOH tracts this isolate already carries, how close is
    that buffer to being removed by a tract boundary moving over the locus?

Three quantities answer it, all computable from what :func:`scan` already
produces:

1. **Inside or outside.** A locus inside a tract has already lost the region;
   a heterozygous call there is inconsistent with the tract and usually marks
   its edge.
2. **Distance to the nearest tract edge**, on the same chromosome. Zero inside
   the tract; otherwise the bases between the locus and the closest boundary.
3. **Local LOH density**, the fraction of a flanking window covered by tracts,
   and its ratio to the same genome's overall LOH density. A locus that sits
   in a generally LOH-prone neighbourhood is more exposed than one in a quiet
   region even if both are the same distance from an edge.

**What this is not.** The distance is not a probability of unbuffering. A tract
boundary can be stable, can retreat, or can extend for reasons this data does
not contain. The score orders loci by exposure so the order can be tested
against serial isolates; treating it as a prediction would claim more than a
VCF establishes. For that reason the function reports the components rather
than collapsing them into one invented number.

The intended use is comparative and within one patient series: rank the
resistance-gene calls in one isolate, then ask in the next isolate which of the
ranked loci actually changed zygosity. That ordering is what prediction 1 in
``STRATEGY.md`` §4a can be tested against; the module reports the order, not
the prediction.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from mycoamr.zygosity.loh import LOHMap

#: Half-width of the flanking window used for the local LOH density. A
#: megabase-scale window spans a chromosome arm and is long relative to the
#: median tract in real *C. albicans* samples, so a single short tract does
#: not dominate the estimate.
DEFAULT_FLANK = 500_000


@dataclass(frozen=True)
class LocusProximity:
    """One locus's position relative to an isolate's LOH tracts.

    ``assessed`` is false when LOH was never scanned, which is different from
    "no tract was near": an unassessed map cannot support any statement about
    exposure. Check it before reading the other fields.
    """

    chrom: str
    pos: int
    assessed: bool
    inside_tract: bool = False
    tract: tuple[str, int, int] | None = None
    distance_bp: int | None = None
    flank_bp: int = DEFAULT_FLANK
    local_loh_bp: int = 0
    local_rate: float | None = None
    genome_rate: float | None = None
    enrichment: float | None = None

    @property
    def state(self) -> str:
        """A short human-readable description."""
        if not self.assessed:
            return "LOH not assessed"
        if self.inside_tract:
            if self.tract is None:
                return "inside an LOH tract"
            _, start, end = self.tract
            return (
                f"inside LOH tract {self.chrom}:{start}-{end} "
                f"({end - start:,} bp)"
            )
        if self.distance_bp is None:
            return "no LOH tract on this chromosome"
        return f"{self.distance_bp:,} bp from the nearest tract edge"

    def summary(self) -> str:
        """State plus the local rate, for logs and reports."""
        out = self.state
        if self.assessed and self.local_rate is not None:
            out += f"; local LOH {self.local_rate:.2%} within ±{self.flank_bp:,} bp"
            if self.enrichment is not None:
                out += f" ({self.enrichment:.1f}x genome)"
        return out


def _merged(spans: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    """Sort and join overlapping or touching spans, so bp is not double-counted."""
    out: list[tuple[int, int]] = []
    for start, end in sorted(spans):
        if out and start <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], end))
        else:
            out.append((start, end))
    return out


def _overlap(start: int, end: int, spans: list[tuple[int, int]]) -> int:
    total = 0
    for s_start, s_end in spans:
        if s_end <= start:
            continue
        if s_start >= end:
            break
        total += min(end, s_end) - max(start, s_start)
    return total


def locus_proximity(
    chrom: str,
    pos: int,
    loh: LOHMap,
    flank_bp: int = DEFAULT_FLANK,
    genome_bp: int | None = None,
) -> LocusProximity:
    """Measure one locus's exposure to the LOH tracts an isolate carries.

    Args:
        chrom: chromosome / contig name, as in the VCF.
        pos: 1-based position.
        loh: an :class:`~mycoamr.zygosity.loh.LOHMap`. An unassessed map
            yields ``assessed=False`` rather than an empty result that could
            be mistaken for "no tracts near".
        flank_bp: half-width of the window used for local LOH density.
        genome_bp: genome size, used to express the local rate as a fold
            enrichment over the genome's own rate. Omit it and ``genome_rate``
            and ``enrichment`` stay ``None``.

    Returns:
        A :class:`LocusProximity`. Read ``assessed`` first.
    """
    if pos < 1:
        raise ValueError(f"position must be 1-based and positive, got {pos}")
    if flank_bp < 0:
        raise ValueError(f"flank_bp must be non-negative, got {flank_bp}")

    if not loh.assessed:
        return LocusProximity(
            chrom=chrom, pos=pos, assessed=False, flank_bp=flank_bp
        )

    spans = _merged(
        (start, end) for c, start, end in loh.tracts() if c == chrom
    )
    genome_rate = _genome_rate(loh, genome_bp)
    if not spans:
        # A locus on a tract-free chromosome is not enriched: it has no local
        # LOH, but the genome still has some, so the fold change is zero.
        enrichment = 0.0 if genome_rate else None
        return LocusProximity(
            chrom=chrom,
            pos=pos,
            assessed=True,
            flank_bp=flank_bp,
            local_rate=0.0,
            genome_rate=genome_rate,
            enrichment=enrichment,
        )

    inside = next(
        ((start, end) for start, end in spans if start <= pos < end), None
    )
    if inside is not None:
        distance = 0
        tract: tuple[str, int, int] | None = (chrom, inside[0], inside[1])
    else:
        distance = min(
            start - pos if pos < start else pos - end
            for start, end in spans
        )
        tract = None

    window_start = max(1, pos - flank_bp)
    window_end = pos + flank_bp + 1
    local_bp = _overlap(window_start, window_end, spans)
    local_rate = local_bp / (window_end - window_start)
    enrichment = (
        local_rate / genome_rate
        if genome_rate is not None and genome_rate > 0
        else None
    )

    return LocusProximity(
        chrom=chrom,
        pos=pos,
        assessed=True,
        inside_tract=inside is not None,
        tract=tract,
        distance_bp=distance,
        flank_bp=flank_bp,
        local_loh_bp=local_bp,
        local_rate=local_rate,
        genome_rate=genome_rate,
        enrichment=enrichment,
    )


def _genome_rate(loh: LOHMap, genome_bp: int | None) -> float | None:
    if genome_bp is None or genome_bp <= 0:
        return None
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in loh.tracts():
        by_chrom.setdefault(chrom, []).append((start, end))
    total = sum(
        end - start
        for spans in by_chrom.values()
        for start, end in _merged(spans)
    )
    return total / genome_bp


def rank_proximities(
    items: Iterable[LocusProximity],
) -> list[LocusProximity]:
    """Order loci from most to least exposed.

    Assessed loci come first, then those inside a tract, then those nearest
    an edge; ties break on the local LOH rate, then position. An unassessed
    locus sorts last by construction: it has no exposure to compare.
    """
    def key(p: LocusProximity) -> tuple[bool, bool, float, float, str, int]:
        return (
            not p.assessed,
            not p.inside_tract,
            p.distance_bp if p.distance_bp is not None else float("inf"),
            -(p.local_rate or 0.0),
            p.chrom,
            p.pos,
        )

    return sorted(items, key=key)


__all__ = [
    "DEFAULT_FLANK",
    "LocusProximity",
    "locus_proximity",
    "rank_proximities",
]
