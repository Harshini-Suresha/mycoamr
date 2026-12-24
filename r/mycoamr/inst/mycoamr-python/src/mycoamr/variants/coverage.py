"""Which parts of the genome were actually sequenced.

This exists to settle a question a VCF cannot answer. A window with no
heterozygous calls is consistent with three different things: a genuine
loss-of-heterozygosity tract, a region no read mapped to, and a homozygous
deletion. On a real *C. albicans* sample, 98 of 272 LOH candidate windows
held no variants at all, so better than a third of the candidates were
ambiguous — and the ambiguity is not resolvable from the variant file,
because a VCF records only what varied, never what was looked at.

Coverage is the missing input. Given it,
:func:`mycoamr.zygosity.loh.scan` can say that a window was sequenced and
still had no heterozygous sites, which is evidence of LOH, rather than
reporting a gap it cannot interpret.

Nothing here runs an external program. These functions parse output that
``samtools depth``, ``mosdepth`` or ``GATK CallableLoci`` already produce, so
the library keeps no dependency on a toolchain. ``examples/`` shows the
samtools invocation.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from itertools import pairwise

#: Minimum depth for a base to count as sequenced. Ten reads is the point at
#: which a heterozygous site can be called with reasonable confidence; below
#: it, absence of heterozygosity is not informative.
DEFAULT_MIN_DEPTH = 10

#: Fraction of a window's bases that must reach ``min_depth`` before the
#: window counts as covered. Not 1.0: real alignments have isolated low spots
#: inside perfectly usable regions.
DEFAULT_MIN_FRACTION = 0.8


def merge_spans(
    spans: Iterable[tuple[int, int]], tolerance: int = 0
) -> list[tuple[int, int]]:
    """Merge overlapping or adjacent ``(start, end)`` spans.

    ``tolerance`` joins spans separated by at most that many bases, which
    keeps a single uncovered base from splitting one region in two.

    >>> merge_spans([(0, 10), (10, 20), (30, 40)])
    [(0, 20), (30, 40)]
    >>> merge_spans([(0, 10), (12, 20)], tolerance=5)
    [(0, 20)]
    """
    ordered = sorted(spans)
    if not ordered:
        return []
    out = [ordered[0]]
    for start, end in ordered[1:]:
        last_start, last_end = out[-1]
        if start <= last_end + tolerance:
            out[-1] = (last_start, max(last_end, end))
        else:
            out.append((start, end))
    return out


def from_depth(
    lines: Iterable[str],
    window_size: int = 10_000,
    min_depth: int = DEFAULT_MIN_DEPTH,
    min_fraction: float = DEFAULT_MIN_FRACTION,
    contig_lengths: dict[str, int] | None = None,
) -> dict[str, list[tuple[int, int]]]:
    """Build covered regions from ``samtools depth`` output.

    Expects the three-column form, ``chrom<TAB>pos<TAB>depth``, as produced
    by ``samtools depth -a``. The ``-a`` matters: without it, zero-depth
    positions are omitted, and this function cannot distinguish a position
    that was absent from one that was never reported.

    Whole windows are emitted rather than per-base spans, because the LOH
    scan asks about windows and a window-granular answer is what it can use.

    Args:
        lines: ``samtools depth -a`` output.
        window_size: must match the LOH scan's window size.
        min_depth: depth at which a base counts as sequenced.
        min_fraction: share of a window's bases that must reach ``min_depth``.
        contig_lengths: needed only so a contig's final, short window is
            judged against its real length rather than ``window_size``.
            Without it that window can never pass.

    Returns:
        ``{chrom: [(start, end), ...]}``, suitable for ``scan``'s
        ``covered_regions``.
    """
    # Count, per window, the bases that reached min_depth. A window absent
    # from the file simply never appears here, which is correct: it is not a
    # covered window.
    deep: dict[tuple[str, int], int] = {}
    for line in lines:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        try:
            pos, depth = int(parts[1]), int(parts[2])
        except ValueError:
            continue
        if depth >= min_depth:
            key = (parts[0], ((pos - 1) // window_size) * window_size)
            deep[key] = deep.get(key, 0) + 1

    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for (chrom, start), n_deep in deep.items():
        # Judge against the window's own span, not against the bases present
        # in the file, so a window half missing from it cannot pass on the
        # strength of the half that is there. The final window of a contig is
        # shorter than window_size, so use the real length when it is known;
        # otherwise that window could never reach the threshold.
        end = start + window_size
        if contig_lengths is not None and chrom in contig_lengths:
            end = min(end, contig_lengths[chrom])
        span = end - start
        if span > 0 and n_deep >= span * min_fraction:
            by_chrom.setdefault(chrom, []).append((start, end))

    return {c: merge_spans(s) for c, s in by_chrom.items()}


def from_bed(lines: Iterable[str]) -> dict[str, list[tuple[int, int]]]:
    """Build covered regions from a BED file.

    BED is half-open and zero-based, which is what
    :func:`mycoamr.zygosity.loh.scan` expects, so coordinates pass through
    unchanged. Track lines and comments are ignored.
    """
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for line in lines:
        line = line.strip()
        if not line or line.startswith(("#", "track", "browser")):
            continue
        parts = line.split("\t") if "\t" in line else line.split()
        if len(parts) < 3:
            continue
        try:
            start, end = int(parts[1]), int(parts[2])
        except ValueError:
            continue
        if end > start:
            by_chrom.setdefault(parts[0], []).append((start, end))
    return {c: merge_spans(s) for c, s in by_chrom.items()}


def total_covered(regions: dict[str, list[tuple[int, int]]]) -> int:
    """Total bases marked covered."""
    return sum(e - s for spans in regions.values() for s, e in spans)


def iter_uncovered(
    regions: dict[str, list[tuple[int, int]]],
    contig_lengths: dict[str, int],
) -> Iterator[tuple[str, int, int]]:
    """Yield the gaps, so a caller can see what was not sequenced."""
    for chrom in sorted(contig_lengths):
        length = contig_lengths[chrom]
        cursor = 0
        for start, end in regions.get(chrom, []):
            if start > cursor:
                yield (chrom, cursor, min(start, length))
            cursor = max(cursor, end)
        if cursor < length:
            yield (chrom, cursor, length)


def detect_format(lines: Iterable[str], sample: int = 200) -> str:
    """Guess whether ``lines`` are ``samtools depth`` output or BED.

    Returns ``"depth"``, ``"bed"``, or ``"unknown"``.

    The obvious test -- that BED's third column exceeds its second, while a
    depth file's third column is a read count that usually does not -- is not
    sound on its own. A depth file covering the start of a contig at good
    depth reads ``chr1 1 30``, and 30 > 1, so those lines look exactly like a
    BED interval.

    The reliable signal is that ``samtools depth`` reports one row per base,
    so positions on a contig advance by exactly one. BED rows are intervals
    and do not. A single row of either kind is genuinely ambiguous, and this
    says so rather than guessing.
    """
    rows: list[tuple[str, int, int]] = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith(("#", "track", "browser")):
            continue
        parts = line.split("\t") if "\t" in line else line.split()
        if len(parts) < 3:
            continue
        try:
            rows.append((parts[0], int(parts[1]), int(parts[2])))
        except ValueError:
            continue
        if len(rows) >= sample:
            break

    if len(rows) < 2:
        return "unknown"

    # Any row whose third column is at or below its second cannot be a BED
    # interval, which is decisive on its own.
    if any(end <= start for _, start, end in rows):
        return "depth"

    steps = sum(
        1
        for (c1, p1, _), (c2, p2, _) in pairwise(rows)
        if c1 == c2 and p2 - p1 == 1
    )
    return "depth" if steps > (len(rows) - 1) * 0.9 else "bed"


def load_coverage(
    lines: Iterable[str],
    fmt: str = "auto",
    window_size: int = 10_000,
    min_depth: int = DEFAULT_MIN_DEPTH,
    min_fraction: float = DEFAULT_MIN_FRACTION,
    contig_lengths: dict[str, int] | None = None,
) -> tuple[dict[str, list[tuple[int, int]]], str]:
    """Read coverage from either format, returning the regions and the format.

    With ``fmt="auto"`` the format is detected; an undetectable file is read
    as BED, which is the more common thing to hand a tool by name.
    """
    rows = list(lines)
    chosen = detect_format(rows) if fmt == "auto" else fmt
    if chosen == "depth":
        return (
            from_depth(
                rows,
                window_size=window_size,
                min_depth=min_depth,
                min_fraction=min_fraction,
                contig_lengths=contig_lengths,
            ),
            "depth",
        )
    return from_bed(rows), "bed" if chosen != "unknown" else "bed (undetected)"
