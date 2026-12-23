"""Do concentrated LOH windows sit on identifiable genomic features?

The atlas concentration finding -- far fewer recurrently polymorphic windows
than a within-run label permutation predicts -- is descriptive: it says LOH
clusters, not where or why. The registered repeat-aware null
(``atlas_negative_controls.py --gc-matched``) asks whether the *count* survives
conditioning on the merged repeat annotation; it does (observed/expected
0.596). That is a different question from coincidence: a concentration can
survive a repeat-matched null and still sit mostly off annotated repeats.

This script measures coincidence directly, per feature class, on the same
partition-A atlas and the same reference annotation:

- ``centromere`` -- the eight CEN regions;
- ``major_repeat_sequence`` -- the GFF ``repeat_region`` features, which
  carry the MRS that Todd et al. 2019 (eLife, doi:10.7554/eLife.45954)
  report as an interhomolog recombination hotspot;
- ``ltr`` -- ``long_terminal_repeat`` features;
- ``mge`` -- ``mobile_genetic_element`` features.

Two statistics are tested for each class:

1. coincidence: how many *polymorphic* (concentrated) windows overlap the
   class, against the contig-preserving expectation;
2. LOH burden: the assessed-weighted LOH rate inside the class minus outside
   it.

Each is run under two nulls. The primary null rotates, within each contig and
by one independent offset per contig, the vector of (polymorphic label, LOH
count, assessed count) over the windows in coordinate order: it preserves
each contig's label pattern, LOH-count distribution, their joint relationship
and their spatial autocorrelation exactly, and breaks only the alignment with
the features. The second null permutes the same vector within strata of
(unique-20-mer tercile x GC tercile) per contig, which asks whether a feature
result survives matching on the mappability and base-composition confound --
the MRS is repeat-rich, and reads that multi-map there can produce
heterozygous-looking calls that mask LOH. Matching on mappability is the test
that separates "LOH avoids the MRS" from "the MRS cannot be called".

Two derived classes extend the annotation. ``any_annotated_feature`` is the
union of the four GFF classes -- one number for "is the concentration on the
annotated landscape at all". ``subtelomere_50kb`` is the first and last 50 kb
of every FASTA contig; the assembly is chromosome-level, so those are the
telomere-proximal regions, where subtelomeric instability is a known driver
of CNV and LOH. It is derived, not annotated, and labelled as such.

Each coincidence statistic is computed twice: as a count of overlapping
windows and weighted by the overlap fraction, because a 300-bp LTR inside a
10-kb window is one window in the count but 3% of it in the weight. A
leave-one-contig-out jackknife shows whether any class result depends on a
single chromosome. The script also reports, descriptively: the association of
per-window LOH rate with unique-20-mer fraction and GC under the rotation
null; het-call density inside versus outside each class (the paralog-artefact
diagnostic); and LOH by distance band (overlap, <= 10 kb, <= 50 kb, beyond)
so a hotspot acting at range is not missed by a strict-overlap test.

This is a post hoc mechanism check, not a registered test: the classes and
the direction were chosen after the concentration result was seen, and the
p-values carry that status. Windows are not independent and a 10-kb window
can overlap a short feature by a few base pairs, so overlap fractions and
distances are reported alongside the binary overlap.

Run from the repository root:

    python examples/atlas_feature_coincidence.py \
      --atlas data/atlas_merged/atlas_A.windows.tsv.gz \
      --gff data/reference/calb.gff \
      --fasta data/reference/calb.fa
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import random
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from examples.atlas_negative_controls import (  # noqa: E402
    MIN_RECURRENT_RUNS,
    Window,
    _holm,
    _merged,
    _open_text,
    _sha256,
    _summarise_null,
    quantile_bin_edges,
    read_fasta,
    read_per_run,
    repeat_overlap_and_distance,
    unique_kmer_fractions,
    window_counts,
)

# Class name -> GFF feature types. ``repeat_region`` includes the MRS and its
# nested HOK/RPS/RB2/Ca3 components, merged per contig before overlap so the
# hotspot is not counted several times over.
FEATURE_CLASSES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("centromere", ("centromere",)),
    ("major_repeat_sequence", ("repeat_region",)),
    ("ltr", ("long_terminal_repeat",)),
    ("mge", ("mobile_genetic_element",)),
)
DEFAULT_PERMUTATIONS = 10000
DEFAULT_SEED = 20261221
DISTANCE_BINS = (10_000, 50_000)
DISTANCE_BANDS: tuple[tuple[str, int, int | None], ...] = (
    ("overlap", 0, 0),
    ("1-10 kb", 1, 10_000),
    ("10-50 kb", 10_001, 50_000),
    ("beyond 50 kb", 50_001, None),
)
COVARIATE_BINS = 3
SUBTELOMERE_FLANK_BP = 50_000


def read_feature_intervals(
    gff_path: Path,
) -> dict[str, dict[str, list[dict[str, Any]]]]:
    """Feature-class intervals, merged per contig with their GFF names kept.

    Coordinates are converted to 0-based half-open. Overlapping features of
    one class (the MRS and its parts) are merged, and the names of every
    merged part are retained on the merged span. Classes absent from the
    annotation are omitted.
    """
    type_to_class = {
        feature_type: name
        for name, feature_types in FEATURE_CLASSES
        for feature_type in feature_types
    }
    raw: dict[str, dict[str, list[tuple[int, int, str]]]] = {
        name: defaultdict(list) for name, _ in FEATURE_CLASSES
    }
    with _open_text(gff_path) as source:
        for line in source:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            feature_class = type_to_class.get(fields[2])
            if feature_class is None:
                continue
            attributes: dict[str, str] = {}
            for item in fields[8].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attributes[key] = value
            note = attributes.get("Note", "")
            if note.startswith("(") and ")" in note:
                name = note[1 : note.index(")")]
            else:
                name = attributes.get("ID", "")
            raw[feature_class][fields[0]].append(
                (int(fields[3]) - 1, int(fields[4]), name)
            )
    out: dict[str, dict[str, list[dict[str, Any]]]] = {}
    for feature_class, by_contig in raw.items():
        merged: dict[str, list[dict[str, Any]]] = {}
        for contig, spans in by_contig.items():
            groups: list[dict[str, Any]] = []
            for start, end, name in sorted(spans):
                if groups and start <= groups[-1]["end"]:
                    groups[-1]["end"] = max(groups[-1]["end"], end)
                    if name and name not in groups[-1]["names"]:
                        groups[-1]["names"].append(name)
                else:
                    groups.append(
                        {"start": start, "end": end, "names": [name] if name else []}
                    )
            merged[contig] = groups
        if merged:
            out[feature_class] = merged
    return out


def window_class_masks(
    windows: list[Window],
    intervals: dict[str, dict[str, list[dict[str, Any]]]],
) -> dict[str, dict[Window, tuple[float, int | None]]]:
    """Per class, per window: overlap fraction and distance to nearest span."""
    masks: dict[str, dict[Window, tuple[float, int | None]]] = {}
    for feature_class, by_contig in intervals.items():
        merged = {
            contig: [(span["start"], span["end"]) for span in spans]
            for contig, spans in by_contig.items()
        }
        masks[feature_class] = {
            window: repeat_overlap_and_distance(window, merged) for window in windows
        }
    return masks


def union_mask(
    masks: dict[str, dict[Window, tuple[float, int | None]]],
) -> dict[Window, tuple[float, int | None]]:
    """Union of the class masks: maximum overlap fraction, nearest distance."""
    classes = sorted(masks)
    # An assembly can annotate none of these classes. The C. tropicalis
    # reference (ASM633v3) carries only gene/mRNA/CDS/exon/tRNA/region, with
    # no centromere, repeat_region, long_terminal_repeat or
    # mobile_genetic_element, so this was handed an empty dict and died on
    # classes[0]. The union of no classes is empty, which is the honest
    # answer: there is no annotated landscape here to sit on.
    if not classes:
        return {}
    union: dict[Window, tuple[float, int | None]] = {}
    for window in masks[classes[0]]:
        fraction = max(masks[name][window][0] for name in classes)
        distances: list[int] = []
        for name in classes:
            distance = masks[name][window][1]
            if distance is not None:
                distances.append(distance)
        union[window] = (fraction, min(distances) if distances else None)
    return union


def contig_end_intervals(
    fasta_path: Path,
    flank: int,
    terminal_ends: dict[str, set[str]] | None = None,
) -> dict[str, list[tuple[int, int]]]:
    """First and last ``flank`` bp of each contig as merged half-open spans.

    The C. albicans assembly is chromosome-level, so a contig end is a
    telomere and these are the subtelomeric regions. When ``terminal_ends``
    is given (contig -> {"left", "right"} sides known to be chromosome-
    terminal), only those ends are returned and unmapped ends are excluded:
    a scaffold end that is an assembly break is not subtelomeric.
    """
    seqs = read_fasta(fasta_path)
    out: dict[str, list[tuple[int, int]]] = {}
    for contig, sequence in seqs.items():
        if terminal_ends is None:
            spans = [
                (0, min(flank, len(sequence))),
                (max(len(sequence) - flank, 0), len(sequence)),
            ]
        else:
            allowed = terminal_ends.get(contig, set())
            spans = []
            if "left" in allowed:
                spans.append((0, min(flank, len(sequence))))
            if "right" in allowed:
                spans.append((max(len(sequence) - flank, 0), len(sequence)))
        if spans:
            out[contig] = _merged(spans)
    return out


def read_terminal_ends(path: Path) -> dict[str, set[str]]:
    """Contig -> sides classified ``terminal`` in the scaffold-end table."""
    ends: dict[str, set[str]] = defaultdict(set)
    with _open_text(path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"scaffold", "side", "class"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        for row in reader:
            if row["class"].strip() == "terminal":
                ends[row["scaffold"].strip()].add(row["side"].strip())
    return dict(ends)


def fasta_covariates(
    fasta_path: Path, windows: list[Window]
) -> tuple[dict[Window, float | None], dict[Window, float | None]]:
    """GC fraction and unique-k-mer (mappability proxy) fraction per window."""
    seqs = read_fasta(fasta_path)
    kmer = unique_kmer_fractions(seqs, windows)
    gc: dict[Window, float | None] = {}
    for window in windows:
        contig, start, end = window
        fragment = seqs[contig][start:end]
        n_acgt = sum(fragment.count(base) for base in "ACGTacgt")
        n_gc = sum(fragment.count(base) for base in "GCgc")
        gc[window] = n_gc / n_acgt if n_acgt else None
    return gc, kmer


def read_window_sites(atlas_path: Path) -> dict[Window, dict[str, int]]:
    """Per-window het-call and covered-base totals summed over runs.

    A supplementary pass over the same table ``read_per_run`` reads, used for
    the paralog-artefact diagnostic: repeat-rich windows that cannot be called
    cleanly show het calls piling up, which would make their LOH look low for
    a reason that is not biology.
    """
    totals: dict[Window, dict[str, int]] = defaultdict(
        lambda: {"het_sites": 0, "hom_sites": 0, "covered_bp": 0, "runs": 0}
    )
    with _open_text(atlas_path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"contig", "start", "end", "het", "hom", "covered_bp"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{atlas_path} is missing columns: {sorted(missing)}")
        for row in reader:
            window = (row["contig"].strip(), int(row["start"]), int(row["end"]))
            totals[window]["het_sites"] += int(row["het"])
            totals[window]["hom_sites"] += int(row["hom"])
            totals[window]["covered_bp"] += int(row["covered_bp"])
            totals[window]["runs"] += 1
    return dict(totals)


def read_suspect_windows(path: Path) -> list[Window]:
    """Mappability-suspect windows (contig/start/end) from the atlas QC table."""
    out: list[Window] = []
    with _open_text(path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"contig", "start", "end"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        for row in reader:
            out.append((row["contig"].strip(), int(row["start"]), int(row["end"])))
    return out


def _groups_by_contig(windows: list[Window]) -> dict[str, list[Window]]:
    groups: dict[str, list[Window]] = defaultdict(list)
    for window in sorted(windows):
        groups[window[0]].append(window)
    return dict(groups)


def covariate_strata(
    values: dict[Window, float | None],
    windows: list[Window],
    *,
    n_bins: int = COVARIATE_BINS,
) -> dict[Window, tuple[str, int]]:
    """(contig, covariate bin) stratum per window; undefined values get -1."""
    defined = [float(value) for w in windows if (value := values[w]) is not None]
    edges = quantile_bin_edges(defined, n_bins)
    out: dict[Window, tuple[str, int]] = {}
    for window in windows:
        value = values[window]
        out[window] = (
            window[0],
            -1 if value is None else bisect.bisect_right(edges, value),
        )
    return out


def joint_strata(
    *mappings: dict[Window, tuple[str, int]],
) -> dict[Window, tuple[Any, ...]]:
    """Combine (contig, bin) mappings into (contig, bin, ...) strata."""
    if not mappings:
        raise ValueError("at least one mapping is required")
    first = mappings[0]
    return {
        window: (first[window][0], *(mapping[window][1] for mapping in mappings))
        for window in first
    }


def _donors(
    groups: dict[Any, list[Window]], rng: random.Random, *, rotate: bool
) -> dict[Window, Window]:
    """Assign every window a donor window from its own group."""
    donors: dict[Window, Window] = {}
    for members in groups.values():
        if rotate:
            offset = rng.randrange(len(members))
            for position, window in enumerate(members):
                donors[window] = members[(position + offset) % len(members)]
        else:
            shuffled = members[:]
            rng.shuffle(shuffled)
            for window, donor in zip(members, shuffled, strict=True):
                donors[window] = donor
    return donors


def coincidence_tests(
    counts: dict[Window, Any],
    windows: list[Window],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
    *,
    permutations: int,
    seed: int,
    strata: dict[Window, tuple[Any, ...]] | None = None,
) -> dict[str, Any]:
    """Coincidence, overlap-weighted coincidence and LOH burden vs a null.

    With ``strata`` absent the null rotates the window vector within each
    contig (coordinate order, one offset per contig). With ``strata`` it
    shuffles within each stratum instead, holding each stratum's label and
    LOH counts fixed. Both permute (polymorphic label, LOH count, assessed
    count) together, so the joint relationship between them is preserved.

    The coincidence statistic is the number of polymorphic windows
    overlapping a class; the weighted version sums the overlap fraction
    instead, so a short feature inside a 10-kb window counts proportionally.
    """
    classes = sorted(masks)
    if strata is None:
        groups: dict[Any, list[Window]] = _groups_by_contig(windows)
        rotate = True
    else:
        grouped: dict[Any, list[Window]] = defaultdict(list)
        for window in windows:
            grouped[strata[window]].append(window)
        groups = dict(grouped)
        rotate = False

    expected_coincidence: dict[str, float] = {}
    expected_weighted: dict[str, float] = {}
    for feature_class in classes:
        expected = 0.0
        expected_fraction = 0.0
        for members in groups.values():
            n = len(members)
            poly = sum(1 for window in members if counts[window].polymorphic)
            expected += (
                poly
                * sum(1 for window in members if masks[feature_class][window][0] > 0)
                / n
            )
            expected_fraction += (
                poly
                * sum(masks[feature_class][window][0] for window in members)
                / n
            )
        expected_coincidence[feature_class] = expected
        expected_weighted[feature_class] = expected_fraction

    observed_coincidence = {
        feature_class: sum(
            1
            for window in windows
            if counts[window].polymorphic and masks[feature_class][window][0] > 0
        )
        for feature_class in classes
    }
    observed_weighted = {
        feature_class: sum(
            masks[feature_class][window][0]
            for window in windows
            if counts[window].polymorphic
        )
        for feature_class in classes
    }

    def _burden(
        feature_class: str,
    ) -> tuple[float | None, float | None, float | None, float | None]:
        loh_in = assessed_in = loh_out = assessed_out = 0
        for window in windows:
            counts_window = counts[window]
            if masks[feature_class][window][0] > 0:
                loh_in += counts_window.loh
                assessed_in += counts_window.assessed
            else:
                loh_out += counts_window.loh
                assessed_out += counts_window.assessed
        rate_in = loh_in / assessed_in if assessed_in else None
        rate_out = loh_out / assessed_out if assessed_out else None
        delta = (
            rate_in - rate_out
            if rate_in is not None and rate_out is not None
            else None
        )
        loh_share = loh_in / (loh_in + loh_out) if (loh_in + loh_out) else None
        return rate_in, rate_out, delta, loh_share

    observed_burden = {feature_class: _burden(feature_class) for feature_class in classes}

    rng = random.Random(seed)
    null_coincidence: dict[str, list[int]] = {c: [] for c in classes}
    null_weighted: dict[str, list[float]] = {c: [] for c in classes}
    null_burden: dict[str, list[float]] = {c: [] for c in classes}
    for _ in range(permutations):
        donors = _donors(groups, rng, rotate=rotate)
        for feature_class in classes:
            coincidence_count = 0
            weighted = 0.0
            loh_in = assessed_in = loh_out = assessed_out = 0
            for window in windows:
                fraction = masks[feature_class][window][0]
                donor = counts[donors[window]]
                if donor.polymorphic:
                    if fraction > 0:
                        coincidence_count += 1
                    weighted += fraction
                if fraction > 0:
                    loh_in += donor.loh
                    assessed_in += donor.assessed
                else:
                    loh_out += donor.loh
                    assessed_out += donor.assessed
            null_coincidence[feature_class].append(coincidence_count)
            null_weighted[feature_class].append(weighted)
            if assessed_in and assessed_out:
                null_burden[feature_class].append(
                    loh_in / assessed_in - loh_out / assessed_out
                )

    out: dict[str, Any] = {}
    for feature_class in classes:
        coincidence = _summarise_null(
            null_coincidence[feature_class],
            observed_coincidence[feature_class],
            permutations=permutations,
            seed=seed,
        )
        coincidence["expected_contig_preserving"] = expected_coincidence[feature_class]
        coincidence["observed_over_expected"] = (
            observed_coincidence[feature_class] / expected_coincidence[feature_class]
            if expected_coincidence[feature_class]
            else None
        )
        coincidence["windows_overlapping"] = sum(
            1 for window in windows if masks[feature_class][window][0] > 0
        )
        weighted_summary = _summarise_null(
            null_weighted[feature_class],
            observed_weighted[feature_class],
            permutations=permutations,
            seed=seed,
        )
        weighted_summary["expected"] = expected_weighted[feature_class]
        weighted_summary["observed_over_expected"] = (
            observed_weighted[feature_class] / expected_weighted[feature_class]
            if expected_weighted[feature_class]
            else None
        )
        rate_in, rate_out, delta, loh_share = observed_burden[feature_class]
        if delta is None:
            burden: dict[str, Any] = {
                "observed": None,
                "null_mean": None,
                "p": 1.0,
                "not_testable": "class has no windows on one side",
            }
        else:
            burden = _summarise_null(
                null_burden[feature_class],
                delta,
                permutations=permutations,
                seed=seed,
            )
        burden["rate_in"] = rate_in
        burden["rate_out"] = rate_out
        burden["loh_share"] = loh_share
        burden["window_share"] = (
            coincidence["windows_overlapping"] / len(windows) if windows else None
        )
        out[feature_class] = {
            "coincidence": coincidence,
            "coincidence_weighted": weighted_summary,
            "loh_burden": burden,
        }
    statistics_tested = ("coincidence", "coincidence_weighted", "loh_burden")
    raw = [
        out[feature_class][statistic]["p"]
        for feature_class in classes
        for statistic in statistics_tested
    ]
    adjusted = _holm(raw)
    position = 0
    for feature_class in classes:
        for statistic in statistics_tested:
            out[feature_class][statistic]["p_holm"] = adjusted[position]
            position += 1
    return out


def covariate_association(
    counts: dict[Window, Any],
    windows: list[Window],
    values: dict[Window, float | None],
    *,
    permutations: int,
    seed: int,
) -> dict[str, Any]:
    """Spearman rho between per-window LOH rate and a covariate.

    The null rotates (LOH count, assessed count) within contig exactly as the
    primary coincidence null, so the LOH burden per contig and its spatial
    pattern are held fixed and only the alignment with the covariate changes.
    """
    groups = _groups_by_contig(windows)

    def _rate_vector(donors: dict[Window, Window] | None) -> list[float]:
        rates = []
        for window in windows:
            source = counts[donors[window]] if donors is not None else counts[window]
            rates.append(source.loh / source.assessed if source.assessed else 0.0)
        return rates

    usable: list[int] = []
    cov_usable: list[float] = []
    for index, window in enumerate(windows):
        value = values[window]
        if value is not None:
            usable.append(index)
            cov_usable.append(value)

    def _rho(rates: list[float]) -> float:
        rate_usable = [rates[index] for index in usable]
        return _spearman(rate_usable, cov_usable)

    observed = _rho(_rate_vector(None))
    rng = random.Random(seed)
    null: list[float] = []
    for _ in range(permutations):
        null.append(_rho(_rate_vector(_donors(groups, rng, rotate=True))))
    summary = _summarise_null(null, observed, permutations=permutations, seed=seed)
    summary["windows_used"] = len(usable)
    return summary


def _spearman(left: list[float], right: list[float]) -> float:
    """Spearman rank correlation with average ranks for ties."""

    def _ranks(values: list[float]) -> list[float]:
        order = sorted(range(len(values)), key=lambda index: values[index])
        ranks = [0.0] * len(values)
        position = 0
        while position < len(order):
            end = position
            while end + 1 < len(order) and values[order[end + 1]] == values[order[position]]:
                end += 1
            average = (position + end) / 2 + 1
            for index in order[position : end + 1]:
                ranks[index] = average
            position = end + 1
        return ranks

    left_ranks = _ranks(left)
    right_ranks = _ranks(right)
    n = len(left)
    mean_left = sum(left_ranks) / n
    mean_right = sum(right_ranks) / n
    cov = sum(
        (a - mean_left) * (b - mean_right)
        for a, b in zip(left_ranks, right_ranks, strict=True)
    )
    var_left = sum((a - mean_left) ** 2 for a in left_ranks)
    var_right = sum((b - mean_right) ** 2 for b in right_ranks)
    if var_left == 0 or var_right == 0:
        return 0.0
    return cov / math.sqrt(var_left * var_right)


def _in_band(distance: int, low: int, high: int | None) -> bool:
    return distance >= low and (high is None or distance <= high)


def distance_bands(
    counts: dict[Window, Any],
    windows: list[Window],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
) -> dict[str, Any]:
    """Windows, polymorphic windows and LOH rate by distance band per class."""
    out: dict[str, Any] = {}
    for feature_class in sorted(masks):
        bands: dict[str, Any] = {}
        for label, low, high in DISTANCE_BANDS:
            members = []
            for window in windows:
                distance = masks[feature_class][window][1]
                if distance is not None and _in_band(distance, low, high):
                    members.append(window)
            assessed = sum(counts[w].assessed for w in members)
            loh = sum(counts[w].loh for w in members)
            bands[label] = {
                "windows": len(members),
                "polymorphic": sum(1 for w in members if counts[w].polymorphic),
                "loh_rate": loh / assessed if assessed else None,
            }
        out[feature_class] = bands
    return out


def read_contig_lengths(fasta_path: Path) -> dict[str, int]:
    """Contig lengths from the reference FASTA."""
    return {contig: len(seq) for contig, seq in read_fasta(fasta_path).items()}


def contig_end_distances(
    windows: list[Window], lengths: dict[str, int]
) -> dict[Window, int]:
    """Distance in bp from a window to the nearest contig end."""
    return {
        window: min(window[1], max(lengths[window[0]] - window[2], 0))
        for window in windows
        if window[0] in lengths
    }


def _decay_bands(
    max_bin: int = 100_000, width: int = 10_000
) -> list[tuple[str, int, int | None]]:
    bands: list[tuple[str, int, int | None]] = []
    for low in range(0, max_bin, width):
        high = low + width
        bands.append(
            (
                f"{low // 1000}-{high // 1000} kb",
                low if low == 0 else low + 1,
                high,
            )
        )
    bands.append((f"{max_bin // 1000}-200 kb", max_bin + 1, 200_000))
    bands.append(("beyond 200 kb", 200_001, None))
    return bands


def telomere_decay(
    counts: dict[Window, Any],
    windows: list[Window],
    distances: dict[Window, int],
) -> dict[str, Any]:
    """LOH rate by distance to the nearest contig end (the scale, not a cutoff)."""
    out: dict[str, Any] = {}
    for label, low, high in _decay_bands():
        members = [
            window
            for window in windows
            if window in distances and _in_band(distances[window], low, high)
        ]
        assessed = sum(counts[w].assessed for w in members)
        loh = sum(counts[w].loh for w in members)
        out[label] = {
            "windows": len(members),
            "polymorphic": sum(1 for w in members if counts[w].polymorphic),
            "loh_rate": loh / assessed if assessed else None,
        }
    return out


def per_run_burden(
    per_run: dict[str, dict[Window, bool]],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
) -> dict[str, Any]:
    """Per run, LOH rate inside a class minus outside; summarised across runs.

    The across-run burden pools observations, so one deep isolate could carry
    it. This counts runs instead: how many isolates LOH more at the class.
    """
    out: dict[str, Any] = {}
    for feature_class in sorted(masks):
        deltas: list[float] = []
        for run in sorted(per_run):
            loh_in = assessed_in = loh_out = assessed_out = 0
            for window, is_loh in per_run[run].items():
                # The masks are keyed on the recurrent window set (assessed
                # >= MIN_RECURRENT_RUNS); a run can assess a window that does
                # not clear that bar. Such a window is outside the universe
                # this statistic is defined over, so it is skipped. It must
                # NOT fall through to the "outside" arm: that would pad the
                # comparison set with windows never assessed for class
                # membership and bias the burden downward.
                entry = masks[feature_class].get(window)
                if entry is None:
                    continue
                if entry[0] > 0:
                    assessed_in += 1
                    loh_in += int(is_loh)
                else:
                    assessed_out += 1
                    loh_out += int(is_loh)
            if assessed_in and assessed_out:
                deltas.append(loh_in / assessed_in - loh_out / assessed_out)
        out[feature_class] = {
            "runs": len(deltas),
            "median_delta": statistics.median(deltas) if deltas else None,
            "fraction_positive": (
                sum(1 for delta in deltas if delta > 0) / len(deltas)
                if deltas
                else None
            ),
        }
    return out


def distance_summary(
    counts: dict[Window, Any],
    windows: list[Window],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
) -> dict[str, Any]:
    """Distance to nearest feature, polymorphic versus other recurrent windows."""
    out: dict[str, Any] = {}
    for feature_class in sorted(masks):
        groups: dict[str, list[int]] = {"polymorphic": [], "other": []}
        for window in windows:
            distance = masks[feature_class][window][1]
            if distance is None:
                continue
            groups["polymorphic" if counts[window].polymorphic else "other"].append(
                distance
            )
        entry: dict[str, Any] = {}
        for name, values in groups.items():
            ordered = sorted(values)
            entry[name] = {
                "windows": len(values),
                "median": statistics.median(ordered) if ordered else None,
                "q1": ordered[len(ordered) // 4] if ordered else None,
                "q3": ordered[(3 * len(ordered)) // 4] if ordered else None,
                "within": {
                    str(bin_bp): sum(1 for value in values if value < bin_bp)
                    for bin_bp in DISTANCE_BINS
                },
            }
        out[feature_class] = entry
    return out


def class_covariates(
    counts: dict[Window, Any],
    windows: list[Window],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
    gc: dict[Window, float | None],
    kmer: dict[Window, float | None],
    sites: dict[Window, dict[str, int]],
) -> dict[str, Any]:
    """Inside versus outside each class: GC, mappability proxy, het density.

    All descriptive. Het calls per kb of covered sequence is the
    paralog-artefact diagnostic: a class with both low LOH and high het
    density may be unmappable rather than heterozygous.
    """
    out: dict[str, Any] = {}
    for feature_class in sorted(masks):
        inside = [w for w in windows if masks[feature_class][w][0] > 0]
        outside = [w for w in windows if masks[feature_class][w][0] == 0]

        def _means(group: list[Window]) -> dict[str, float | None]:
            gc_values = [value for w in group if (value := gc[w]) is not None]
            kmer_values = [value for w in group if (value := kmer[w]) is not None]
            het = sum(sites[w]["het_sites"] for w in group if w in sites)
            hom = sum(sites[w]["hom_sites"] for w in group if w in sites)
            covered = sum(sites[w]["covered_bp"] for w in group if w in sites)
            fractions = [
                sites[w]["covered_bp"] / (sites[w]["runs"] * (w[2] - w[1]))
                for w in group
                if w in sites and w[2] > w[1] and sites[w]["runs"]
            ]
            return {
                "gc_fraction": statistics.fmean(gc_values) if gc_values else None,
                "unique_kmer_fraction": (
                    statistics.fmean(kmer_values) if kmer_values else None
                ),
                "het_per_kb_covered": 1000 * het / covered if covered else None,
                "hom_per_kb_covered": 1000 * hom / covered if covered else None,
                "mean_covered_fraction": (
                    statistics.fmean(fractions) if fractions else None
                ),
            }

        out[feature_class] = {
            "inside": _means(inside),
            "outside": _means(outside),
            "windows_inside": len(inside),
            "windows_outside": len(outside),
        }
    return out


def leave_one_contig_out(
    counts: dict[Window, Any],
    windows: list[Window],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
) -> dict[str, Any]:
    """Obs/exp coincidence after dropping each contig in turn (descriptive).

    A class result carried by one chromosome shows up as a wide ratio range;
    one spread over the genome does not.
    """
    by_contig = _groups_by_contig(windows)
    out: dict[str, Any] = {}
    for feature_class in sorted(masks):
        per_contig: dict[str, dict[str, float]] = {}
        for contig, members in by_contig.items():
            n = len(members)
            poly = sum(1 for w in members if counts[w].polymorphic)
            overlap = sum(1 for w in members if masks[feature_class][w][0] > 0)
            per_contig[contig] = {
                "observed": float(
                    sum(
                        1
                        for w in members
                        if counts[w].polymorphic and masks[feature_class][w][0] > 0
                    )
                ),
                "expected": poly * overlap / n,
            }
        observed = sum(entry["observed"] for entry in per_contig.values())
        expected = sum(entry["expected"] for entry in per_contig.values())
        ratios: dict[str, float | None] = {}
        for contig in per_contig:
            remaining_observed = observed - per_contig[contig]["observed"]
            remaining_expected = expected - per_contig[contig]["expected"]
            ratios[contig] = (
                remaining_observed / remaining_expected
                if remaining_expected > 0
                else None
            )
        defined = [ratio for ratio in ratios.values() if ratio is not None]
        out[feature_class] = {
            "by_dropped_contig": ratios,
            "min": min(defined) if defined else None,
            "max": max(defined) if defined else None,
        }
    return out


def per_instance_summary(
    intervals: dict[str, dict[str, list[dict[str, Any]]]],
    counts: dict[Window, Any],
    windows: list[Window],
) -> dict[str, Any]:
    """Per annotated feature instance: windows, polymorphic windows, LOH rate.

    Shows whether a class result is one locus or all of them.
    """
    by_contig: dict[str, list[Window]] = _groups_by_contig(windows)
    out: dict[str, Any] = {}
    for feature_class, contig_spans in intervals.items():
        instances = []
        for contig, spans in sorted(contig_spans.items()):
            contig_windows = by_contig.get(contig, [])
            for span in spans:
                members = [
                    w
                    for w in contig_windows
                    if w[1] < span["end"] and w[2] > span["start"]
                ]
                assessed = sum(counts[w].assessed for w in members)
                loh = sum(counts[w].loh for w in members)
                instances.append(
                    {
                        "contig": contig,
                        "start": span["start"],
                        "end": span["end"],
                        "names": span["names"],
                        "windows": len(members),
                        "polymorphic": sum(
                            1 for w in members if counts[w].polymorphic
                        ),
                        "assessed": assessed,
                        "loh": loh,
                        "loh_rate": loh / assessed if assessed else None,
                    }
                )
        out[feature_class] = instances
    return out


def loh_modes(
    counts: dict[Window, Any],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
    windows: list[Window],
) -> dict[str, Any]:
    """Split each class's LOH observations into universal and mixed windows.

    A *universal* LOH window is LOH in every run that assessed it (zero
    heterozygous runs): no isolate retains heterozygosity there. A *mixed*
    window is LOH in some runs and heterozygous in others. Universal LOH can
    be fixed homozygosity -- including divergence from a haploid reference
    of a diploid genome -- rather than recurrent rearrangement, and the two
    readings carry different weight. ``polymorphic`` windows are the subset
    of mixed ones meeting the atlas recurrence rule.
    """
    out: dict[str, Any] = {}
    for feature_class in sorted(masks):
        inside = [w for w in windows if masks[feature_class][w][0] > 0]
        universal = [w for w in inside if counts[w].loh > 0 and counts[w].het == 0]
        mixed = [w for w in inside if counts[w].loh > 0 and counts[w].het > 0]
        loh_total = sum(counts[w].loh for w in inside)
        universal_loh = sum(counts[w].loh for w in universal)
        out[feature_class] = {
            "windows": len(inside),
            "universal_loh_windows": len(universal),
            "mixed_loh_windows": len(mixed),
            "loh_observations": loh_total,
            "loh_share_universal": (
                universal_loh / loh_total if loh_total else None
            ),
        }
    return out


def _loh_tract_runs(
    ordered: list[Window], observations: dict[Window, bool]
) -> list[tuple[int, int, bool, bool]]:
    """(start, end, anchored_left, anchored_right) for each LOH run.

    Anchored means the run includes the first (or last) *assessed* window of
    the run on that contig, so a terminal gap in coverage does not hide an
    end-anchored tract.
    """
    if not ordered:
        return []
    first_start = ordered[0][1]
    last_end = ordered[-1][2]
    runs: list[tuple[int, int]] = []
    current: tuple[int, int] | None = None
    for window in ordered:
        if observations[window]:
            if current is not None and window[1] == current[1]:
                current = (current[0], window[2])
            else:
                if current is not None:
                    runs.append(current)
                current = (window[1], window[2])
        elif current is not None:
            runs.append(current)
            current = None
    if current is not None:
        runs.append(current)
    return [
        (start, end, start == first_start, end == last_end)
        for start, end in runs
    ]


def loh_tracts(
    per_run: dict[str, dict[Window, bool]],
    windows: list[Window],
    *,
    near_bp: int = 200_000,
) -> dict[str, Any]:
    """LOH tract lengths near contig ends versus the interior.

    A tract is a run of coordinate-adjacent LOH windows within one run and
    contig. Long tracts at the ends would point to whole-arm loss or
    break-induced replication; isolated 10-kb windows would point to local
    LOH. Distance is from the tract to the nearest contig end, using the
    window grid's own extent as the contig length. Tracts that include the
    terminal assessed window are *anchored*: they run to the chromosome end
    rather than stopping short of it, which is the signature a break-induced
    event predicts and a local conversion does not.
    """
    by_contig = _groups_by_contig(windows)
    lengths = {contig: max(w[2] for w in ws) for contig, ws in by_contig.items()}
    near: list[int] = []
    interior: list[int] = []
    anchored: list[int] = []
    unanchored: list[int] = []
    for observations in per_run.values():
        for contig, contig_windows in by_contig.items():
            ordered = [w for w in contig_windows if w in observations]
            for start, end, anchored_left, anchored_right in _loh_tract_runs(
                ordered, observations
            ):
                length = end - start
                distance = min(start, max(lengths[contig] - end, 0))
                if distance > near_bp:
                    interior.append(length)
                    continue
                near.append(length)
                if anchored_left or anchored_right:
                    anchored.append(length)
                else:
                    unanchored.append(length)

    def _summarise(values: list[int]) -> dict[str, Any]:
        ordered = sorted(values)
        return {
            "tracts": len(values),
            "median_bp": statistics.median(ordered) if ordered else None,
            "total_loh_bp": sum(values),
            "fraction_ge_100kb": (
                sum(1 for value in values if value >= 100_000) / len(values)
                if values
                else None
            ),
            "max_bp": max(values) if values else None,
        }

    return {
        "near_bp": near_bp,
        "near_contig_end": _summarise(near),
        "interior": _summarise(interior),
        "terminal_anchored_near_end": _summarise(anchored),
        "not_anchored_near_end": _summarise(unanchored),
        "anchored_share_of_near_loh_bp": (
            sum(anchored) / sum(near) if near else None
        ),
    }


def leave_one_instance_out_burden(
    counts: dict[Window, Any],
    instances: list[dict[str, Any]],
) -> dict[str, Any]:
    """LOH-burden difference with each feature instance omitted in turn.

    Uses the per-instance assessed and LOH totals, so it answers whether a
    class's burden survives dropping any single locus (for the subtelomere
    class, any one chromosome end).
    """
    inside_loh = sum(entry["loh"] for entry in instances)
    inside_assessed = sum(entry["assessed"] for entry in instances)
    total_loh = sum(value.loh for value in counts.values())
    total_assessed = sum(value.assessed for value in counts.values())
    outside_loh = total_loh - inside_loh
    outside_assessed = total_assessed - inside_assessed
    if not inside_assessed or not outside_assessed:
        return {"observed": None, "by_omitted_instance": {}, "min": None, "max": None}
    outside_rate = outside_loh / outside_assessed
    observed = inside_loh / inside_assessed - outside_rate
    by_omitted: dict[str, float | None] = {}
    for entry in instances:
        remaining = inside_assessed - entry["assessed"]
        key = f"{entry['contig']}:{entry['start']}-{entry['end']}"
        by_omitted[key] = (
            (inside_loh - entry["loh"]) / remaining - outside_rate
            if remaining
            else None
        )
    defined = [value for value in by_omitted.values() if value is not None]
    return {
        "observed": observed,
        "by_omitted_instance": by_omitted,
        "min": min(defined) if defined else None,
        "max": max(defined) if defined else None,
    }


def contig_summary(
    counts: dict[Window, Any],
    windows: list[Window],
    masks: dict[str, dict[Window, tuple[float, int | None]]],
) -> dict[str, Any]:
    """Per-contig window counts, LOH rate and feature-window counts.

    Cheap context for a negative feature result: it shows whether the
    concentration is chromosome-specific even when no annotated class
    carries it.
    """
    by_contig: dict[str, list[Window]] = defaultdict(list)
    for window in windows:
        by_contig[window[0]].append(window)
    out: dict[str, Any] = {}
    for contig, contig_windows in sorted(by_contig.items()):
        assessed = sum(counts[w].assessed for w in contig_windows)
        loh = sum(counts[w].loh for w in contig_windows)
        out[contig] = {
            "windows": len(contig_windows),
            "polymorphic": sum(1 for w in contig_windows if counts[w].polymorphic),
            "loh_rate": loh / assessed if assessed else None,
            **{
                f"{feature_class}_windows": sum(
                    1
                    for w in contig_windows
                    if masks[feature_class][w][0] > 0
                )
                for feature_class in masks
            },
        }
    return out


def _strata_diagnostics(
    strata: dict[Window, tuple[Any, ...]], windows: list[Window]
) -> dict[str, Any]:
    sizes = sorted(
        sum(1 for window in windows if strata[window] == key)
        for key in {strata[window] for window in windows}
    )
    return {
        "strata": len(sizes),
        "median_size": statistics.median(sizes),
        "min_size": sizes[0],
        "movable_fraction": sum(size for size in sizes if size > 1) / sum(sizes),
    }


def run(
    atlas_path: Path,
    gff_path: Path,
    *,
    fasta_path: Path | None = None,
    suspects_path: Path | None = None,
    terminal_ends_path: Path | None = None,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    per_run, windows_index = read_per_run(atlas_path)
    counts = window_counts(per_run)
    recurrent = sorted(
        window
        for window, value in counts.items()
        if value.assessed >= MIN_RECURRENT_RUNS
    )
    intervals = read_feature_intervals(gff_path)
    masks = window_class_masks(recurrent, intervals)
    derived_classes: dict[str, str] = {}
    annotated = union_mask({name: mask for name, mask in masks.items()})
    if annotated:
        derived_classes["any_annotated_feature"] = (
            "union of the annotated GFF classes"
        )
        masks["any_annotated_feature"] = annotated
    if suspects_path is not None and suspects_path.exists():
        suspects = read_suspect_windows(suspects_path)
        suspect_spans: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for contig, start, end in suspects:
            suspect_spans[contig].append((start, end))
        merged_suspects = {
            contig: _merged(spans) for contig, spans in suspect_spans.items()
        }
        masks["mappability_suspect"] = {
            window: repeat_overlap_and_distance(window, merged_suspects)
            for window in recurrent
        }
        derived_classes["mappability_suspect"] = (
            f"{len(suspects)} windows withheld as mappability-suspect in "
            f"`{suspects_path}` (unmappable repeat array, not biology)"
        )

    inputs: dict[str, Any] = {
        "atlas": str(atlas_path),
        "atlas_sha256": _sha256(atlas_path),
        "gff": str(gff_path),
        "gff_sha256": _sha256(gff_path),
    }
    matched: dict[str, Any] | None = None
    matched_coverage: dict[str, Any] | None = None
    covariates: dict[str, Any] | None = None
    associations: dict[str, Any] | None = None
    decay: dict[str, Any] | None = None
    strata_diagnostics: dict[str, Any] = {}
    derived_intervals: dict[str, dict[str, list[dict[str, Any]]]] = {}
    if fasta_path is not None:
        inputs["fasta"] = str(fasta_path)
        inputs["fasta_sha256"] = _sha256(fasta_path)
        gc, kmer = fasta_covariates(fasta_path, recurrent)
        terminal_ends = None
        if terminal_ends_path is not None:
            terminal_ends = read_terminal_ends(terminal_ends_path)
            inputs["terminal_ends"] = str(terminal_ends_path)
            inputs["terminal_ends_sha256"] = _sha256(terminal_ends_path)
        ends = contig_end_intervals(
            fasta_path, SUBTELOMERE_FLANK_BP, terminal_ends
        )
        subtelomere_class = f"subtelomere_{SUBTELOMERE_FLANK_BP // 1000}kb"
        masks[subtelomere_class] = {
            window: repeat_overlap_and_distance(window, ends)
            for window in recurrent
        }
        derived_classes[subtelomere_class] = (
            f"first and last {SUBTELOMERE_FLANK_BP:,} bp of each FASTA contig "
            "(telomere-proximal; derived, not annotated)"
            if terminal_ends is None
            else (
                f"first and last {SUBTELOMERE_FLANK_BP:,} bp of contig ends "
                "classified chromosome-terminal in `"
                f"{terminal_ends_path}`"
            )
        )
        derived_intervals[subtelomere_class] = {
            contig: [
                {
                    "start": start,
                    "end": end,
                    "names": ["left" if start == 0 else "right"],
                }
                for start, end in spans
            ]
            for contig, spans in ends.items()
        }
        sites = read_window_sites(atlas_path)
        covariates = class_covariates(counts, recurrent, masks, gc, kmer, sites)
        covered: dict[Window, float | None] = {
            window: sites[window]["covered_bp"]
            / (sites[window]["runs"] * (window[2] - window[1]))
            for window in recurrent
            if window in sites and sites[window]["runs"] and window[2] > window[1]
        }
        kmer_strata = covariate_strata(kmer, recurrent)
        gc_strata = covariate_strata(gc, recurrent)
        strata = joint_strata(kmer_strata, gc_strata)
        matched = coincidence_tests(
            counts,
            recurrent,
            masks,
            permutations=permutations,
            seed=seed + 1,
            strata=strata,
        )
        strata_diagnostics["mappability_gc"] = _strata_diagnostics(
            strata, recurrent
        )
        strata_coverage = joint_strata(
            kmer_strata, gc_strata, covariate_strata(covered, recurrent)
        )
        matched_coverage = coincidence_tests(
            counts,
            recurrent,
            masks,
            permutations=permutations,
            seed=seed + 4,
            strata=strata_coverage,
        )
        strata_diagnostics["mappability_gc_coverage"] = _strata_diagnostics(
            strata_coverage, recurrent
        )
        lengths = read_contig_lengths(fasta_path)
        end_distances = contig_end_distances(recurrent, lengths)
        decay = telomere_decay(counts, recurrent, end_distances)
        associations = {
            "unique_kmer_fraction": covariate_association(
                counts, recurrent, kmer, permutations=permutations, seed=seed + 2
            ),
            "gc_fraction": covariate_association(
                counts, recurrent, gc, permutations=permutations, seed=seed + 3
            ),
            "distance_to_contig_end_bp": covariate_association(
                counts,
                recurrent,
                {window: float(value) for window, value in end_distances.items()},
                permutations=permutations,
                seed=seed + 5,
            ),
        }
        association_p = _holm([entry["p"] for entry in associations.values()])
        for entry, adjusted in zip(associations.values(), association_p, strict=True):
            entry["p_holm"] = adjusted
    primary = coincidence_tests(
        counts, recurrent, masks, permutations=permutations, seed=seed
    )
    jackknife = leave_one_contig_out(counts, recurrent, masks)
    instances = per_instance_summary(
        {**intervals, **derived_intervals}, counts, recurrent
    )
    run_burden = per_run_burden(per_run, masks)
    modes = loh_modes(counts, masks, recurrent)
    tracts = loh_tracts(per_run, recurrent)
    instance_sensitivity = {
        name: leave_one_instance_out_burden(counts, entries)
        for name, entries in instances.items()
        if len(entries) > 1
    }

    feature_summary = {}
    for feature_class, by_contig in intervals.items():
        spans = [span for contig in by_contig.values() for span in contig]
        overlapping = sum(1 for w in recurrent if masks[feature_class][w][0] > 0)
        feature_summary[feature_class] = {
            "gff_types": [
                feature_type
                for name, feature_types in FEATURE_CLASSES
                if name == feature_class
                for feature_type in feature_types
            ],
            "intervals": len(spans),
            "annotated_bp": sum(span["end"] - span["start"] for span in spans),
            "windows_overlapping": overlapping,
            "windows_total": len(recurrent),
            "names": [
                f"{contig}:{span['start']}-{span['end']}"
                + (f"({'/'.join(span['names'])})" if span["names"] else "")
                for contig, contig_spans in sorted(by_contig.items())
                for span in contig_spans
            ],
        }

    return {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "inputs": inputs,
        "parameters": {
            "min_recurrent_runs": MIN_RECURRENT_RUNS,
            "permutations": permutations,
            "seed": seed,
            "null": (
                "within-contig circular shift of (polymorphic label, LOH count, "
                "assessed count), one independent offset per contig"
            ),
            "matched_null": (
                "shuffle of the same vector within (contig, unique-20-mer "
                f"tercile, GC tercile) strata ({COVARIATE_BINS} bins each)"
            ),
            "matched_null_coverage": (
                "shuffle within (contig, unique-20-mer tercile, GC tercile, "
                "covered-fraction tercile) strata"
            ),
            "post_hoc": True,
        },
        "window_universe": {
            "runs": len(per_run),
            "windows": len(recurrent),
            "polymorphic_windows": sum(
                1 for window in recurrent if counts[window].polymorphic
            ),
        },
        "matched_strata": strata_diagnostics or None,
        "feature_classes": feature_summary,
        "derived_classes": derived_classes,
        "coincidence": primary,
        "coincidence_matched": matched,
        "coincidence_matched_coverage": matched_coverage,
        "covariate_association": associations,
        "distance": distance_summary(counts, recurrent, masks),
        "distance_bands": distance_bands(counts, recurrent, masks),
        "telomere_decay": decay,
        "per_run_burden": run_burden,
        "loh_modes": modes,
        "loh_tracts": tracts,
        "instance_burden_sensitivity": instance_sensitivity,
        "jackknife": jackknife,
        "feature_instances": instances,
        "covariates": covariates,
        "by_contig": contig_summary(counts, recurrent, masks),
    }


def _fmt(value: Any, digits: int = 2) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return f"{value:,}"


def _pct(value: float | None) -> str:
    return "n/a" if value is None else f"{100 * value:.2f}%"


def _coincidence_table(entries: dict[str, Any], note: str) -> list[str]:
    lines = [
        note,
        "",
        (
            "| class | windows | obs | exp | obs/exp | p | Holm | "
            "bp-weighted obs/exp | p | Holm | direction |"
        ),
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for name, entry in entries.items():
        coin = entry["coincidence"]
        weighted = entry["coincidence_weighted"]
        direction = (
            "enriched"
            if coin["observed"] > coin["null_mean"]
            else "depleted"
            if coin["observed"] < coin["null_mean"]
            else "at null"
        )
        lines.append(
            f"| {name} | {coin['windows_overlapping']:,} | "
            f"{coin['observed']:,} | "
            f"{_fmt(coin['expected_contig_preserving'], 1)} | "
            f"{_fmt(coin['observed_over_expected'], 2)} | {coin['p']:.4f} | "
            f"{coin['p_holm']:.4f} | "
            f"{_fmt(weighted['observed_over_expected'], 2)} | "
            f"{weighted['p']:.4f} | {weighted['p_holm']:.4f} | {direction} |"
        )
    return lines


def _burden_table(entries: dict[str, Any], *, with_shares: bool = False) -> list[str]:
    shares_header = " LOH share | window share |" if with_shares else ""
    shares_rule = "---:|---:|" if with_shares else ""
    lines = [
        (
            "Assessed-weighted LOH rate inside the class minus outside it. A "
            "positive delta means LOH is heavier on the feature."
        ),
        "",
        "| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |"
        + shares_header,
        "|---|---:|---:|---:|---:|---:|---:|" + shares_rule,
    ]
    for name, entry in entries.items():
        burden = entry["loh_burden"]
        shares = (
            f" {_pct(burden['loh_share'])} | {_pct(burden['window_share'])} |"
            if with_shares
            else ""
        )
        lines.append(
            f"| {name} | {_pct(burden['rate_in'])} | {_pct(burden['rate_out'])} | "
            f"{_fmt(burden['observed'], 4)} | {_fmt(burden['null_mean'], 4)} | "
            f"{burden['p']:.4f} | {burden['p_holm']:.4f} |" + shares
        )
    return lines


def render_markdown(report: dict[str, Any]) -> str:
    universe = report["window_universe"]
    lines = [
        "# Feature coincidence of concentrated LOH windows",
        "",
        (
            "Post hoc and descriptive: the classes and the direction were chosen "
            "after the concentration result was seen. Not a registered test."
        ),
        "",
        (
            f"- Input atlas: `{report['inputs']['atlas']}` "
            f"(SHA-256 `{report['inputs']['atlas_sha256']}`)"
        ),
        (
            f"- Annotation: `{report['inputs']['gff']}` "
            f"(SHA-256 `{report['inputs']['gff_sha256']}`)"
        ),
    ]
    if "fasta" in report["inputs"]:
        lines.append(
            f"- Reference FASTA: `{report['inputs']['fasta']}` "
            f"(SHA-256 `{report['inputs']['fasta_sha256']}`)"
        )
    lines += [
        (
            f"- Runs: {universe['runs']:,}; recurrent windows: "
            f"{universe['windows']:,}; polymorphic (concentrated) windows: "
            f"{universe['polymorphic_windows']:,}"
        ),
        (
            f"- Primary null: {report['parameters']['null']}; "
            f"{report['parameters']['permutations']:,} permutations, "
            f"seed {report['parameters']['seed']}"
        ),
    ]
    if report.get("matched_strata"):
        for label, strata_key, parameter_key in (
            ("Matched null", "mappability_gc", "matched_null"),
            ("Coverage-matched null", "mappability_gc_coverage", "matched_null_coverage"),
        ):
            if strata_key not in report["matched_strata"]:
                continue
            entry = report["matched_strata"][strata_key]
            lines.append(
                f"- {label}: {report['parameters'][parameter_key]}; "
                f"{entry['strata']} strata, median size "
                f"{_fmt(entry['median_size'], 0)}, min {_fmt(entry['min_size'], 0)}, "
                f"movable fraction {_fmt(entry['movable_fraction'], 2)}"
            )
    lines += [
        "",
        "## Feature classes",
        "",
        "| class | intervals | annotated bp | windows overlapping | of universe |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, summary in report["feature_classes"].items():
        lines.append(
            f"| {name} | {summary['intervals']:,} | {summary['annotated_bp']:,} | "
            f"{summary['windows_overlapping']:,} | "
            f"{100 * summary['windows_overlapping'] / summary['windows_total']:.1f}% |"
        )
    if report.get("derived_classes"):
        lines += ["", "Derived classes (not GFF annotation):", ""]
        for name, description in report["derived_classes"].items():
            overlapping = report["coincidence"][name]["coincidence"][
                "windows_overlapping"
            ]
            lines.append(
                f"- `{name}`: {description}; {overlapping:,} of "
                f"{universe['windows']:,} recurrent windows overlap it."
            )
    lines += ["", "## Coincidence with concentrated windows, primary null", ""]
    lines += _coincidence_table(
        report["coincidence"],
        (
            "Observed: polymorphic windows overlapping the class. Expected: "
            "the contig-preserving expectation. p is two-sided; the direction "
            "column reads the tail."
        ),
    )
    if report.get("coincidence_matched"):
        lines += ["", "## Coincidence, mappability- and GC-matched null", ""]
        lines += _coincidence_table(
            report["coincidence_matched"],
            (
                "Same statistics, with the window vector shuffled within "
                "(contig, unique-20-mer tercile, GC tercile) strata. This asks "
                "whether a feature result survives matching on the confound "
                "that repeat-rich windows cannot be called cleanly."
            ),
        )
    lines += ["", "## LOH burden at features", ""]
    lines += _burden_table(report["coincidence"], with_shares=True)
    if report.get("coincidence_matched"):
        lines += ["", "### LOH burden, matched null", ""]
        lines += _burden_table(report["coincidence_matched"])
    if report.get("coincidence_matched_coverage"):
        lines += [
            "",
            "## Coincidence, coverage-inclusive matched null",
            "",
        ]
        lines += _coincidence_table(
            report["coincidence_matched_coverage"],
            (
                "Same statistics, with covered-fraction tercile added to the "
                "matching. Depth and mappability are different things, and this "
                "is the null that holds both fixed."
            ),
        )
        lines += ["", "### LOH burden, coverage-inclusive matched null", ""]
        lines += _burden_table(report["coincidence_matched_coverage"])
    if report.get("covariate_association"):
        lines += [
            "",
            "## LOH rate vs sequence covariates (descriptive)",
            "",
            (
                "Spearman rho between per-window LOH rate and the covariate, "
                "under the same within-contig rotation null."
            ),
            "",
            "| covariate | rho | null mean | p (two-sided) | Holm | windows |",
            "|---|---:|---:|---:|---:|---:|",
        ]
        for name, entry in report["covariate_association"].items():
            lines.append(
                f"| {name} | {_fmt(entry['observed'], 3)} | "
                f"{_fmt(entry['null_mean'], 3)} | {entry['p']:.4f} | "
                f"{entry['p_holm']:.4f} | {entry['windows_used']:,} |"
            )
    lines += [
        "",
        "## Distance to nearest feature (bp)",
        "",
        "| class | polymorphic median | other median | polymorphic < 10 kb | other < 10 kb |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, entry in report["distance"].items():
        poly = entry["polymorphic"]
        other = entry["other"]
        lines.append(
            f"| {name} | {_fmt(poly['median'], 0)} | {_fmt(other['median'], 0)} | "
            f"{poly['within']['10000']:,}/{poly['windows']:,} | "
            f"{other['within']['10000']:,}/{other['windows']:,} |"
        )
    lines += [
        "",
        "## LOH by distance band (descriptive)",
        "",
        (
            "Strict overlap can miss a hotspot that acts at range, and coarse "
            "windows dilute short features. Rates are assessed-weighted."
        ),
        "",
        "| class | band | windows | polymorphic | LOH rate |",
        "|---|---|---:|---:|---:|",
    ]
    for name, bands in report["distance_bands"].items():
        for label, entry in bands.items():
            lines.append(
                f"| {name} | {label} | {entry['windows']:,} | "
                f"{entry['polymorphic']:,} | {_pct(entry['loh_rate'])} |"
            )
    if report.get("covariates"):
        lines += [
            "",
            "## Class covariates (descriptive)",
            "",
            (
                "Het calls per kb of covered sequence is the paralog-artefact "
                "diagnostic: low LOH with high het density may mean the class "
                "cannot be mapped cleanly, not that it is heterozygous."
            ),
            "",
            (
                "| class | GC in | GC out | unique 20-mers in | out | "
                "het/kb in | out | hom/kb in | out | covered in | out |"
            ),
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for name, entry in report["covariates"].items():
            inside = entry["inside"]
            outside = entry["outside"]
            lines.append(
                f"| {name} | {_fmt(inside['gc_fraction'], 4)} | "
                f"{_fmt(outside['gc_fraction'], 4)} | "
                f"{_fmt(inside['unique_kmer_fraction'], 4)} | "
                f"{_fmt(outside['unique_kmer_fraction'], 4)} | "
                f"{_fmt(inside['het_per_kb_covered'], 1)} | "
                f"{_fmt(outside['het_per_kb_covered'], 1)} | "
                f"{_fmt(inside['hom_per_kb_covered'], 1)} | "
                f"{_fmt(outside['hom_per_kb_covered'], 1)} | "
                f"{_fmt(inside['mean_covered_fraction'], 4)} | "
                f"{_fmt(outside['mean_covered_fraction'], 4)} |"
            )
    if report.get("telomere_decay"):
        lines += [
            "",
            "## Telomere distance decay (descriptive)",
            "",
            (
                "LOH rate by distance from the window to the nearest contig end, "
                "so the scale is measured rather than assumed by a 50-kb cutoff. "
                "The C. albicans assembly is chromosome-level, so contig ends "
                "are telomeres."
            ),
            "",
            "| distance to end | windows | polymorphic | LOH rate |",
            "|---|---:|---:|---:|",
        ]
        for label, entry in report["telomere_decay"].items():
            lines.append(
                f"| {label} | {entry['windows']:,} | {entry['polymorphic']:,} | "
                f"{_pct(entry['loh_rate'])} |"
            )
    if report.get("instance_burden_sensitivity", {}).get("subtelomere_50kb"):
        entry = report["instance_burden_sensitivity"]["subtelomere_50kb"]
        lines += [
            "",
            (
                f"Omitting any single chromosome end leaves the subtelomeric "
                f"LOH-burden difference between {_fmt(entry['min'], 4)} and "
                f"{_fmt(entry['max'], 4)} (observed {_fmt(entry['observed'], 4)})."
            ),
        ]
    if report.get("loh_modes"):
        lines += [
            "",
            "## LOH mode: universal versus mixed (descriptive)",
            "",
            (
                "A *universal* LOH window is LOH in every run that assessed it "
                "(zero heterozygous runs); a *mixed* window is LOH in some runs "
                "and heterozygous in others. Universal LOH can be fixed "
                "homozygosity -- including divergence from a haploid reference "
                "of a diploid genome -- rather than recurrent rearrangement, so "
                "the split says which reading a class's LOH supports."
            ),
            "",
            (
                "| class | windows | universal LOH | mixed LOH | LOH obs | "
                "share from universal |"
            ),
            "|---|---:|---:|---:|---:|---:|",
        ]
        for name, entry in report["loh_modes"].items():
            lines.append(
                f"| {name} | {entry['windows']:,} | "
                f"{entry['universal_loh_windows']:,} | "
                f"{entry['mixed_loh_windows']:,} | "
                f"{entry['loh_observations']:,} | "
                f"{_pct(entry['loh_share_universal'])} |"
            )
    if report.get("loh_tracts"):
        tracts = report["loh_tracts"]
        lines += [
            "",
            "## LOH tract lengths near chromosome ends versus interior",
            "",
            (
                "A tract is a run of coordinate-adjacent LOH windows within one "
                f"run and contig; near is within {tracts['near_bp']:,} bp of a "
                "contig end. Long end tracts would point to whole-arm loss or "
                "break-induced replication, isolated windows to local LOH."
            ),
            "",
            (
                "| region | tracts | median bp | total LOH bp | "
                "fraction >= 100 kb | max bp |"
            ),
            "|---|---:|---:|---:|---:|---:|",
        ]
        for label, key in (
            ("near contig end", "near_contig_end"),
            ("terminal-anchored, near end", "terminal_anchored_near_end"),
            ("not anchored, near end", "not_anchored_near_end"),
            ("interior", "interior"),
        ):
            entry = tracts[key]
            lines.append(
                f"| {label} | {entry['tracts']:,} | {_fmt(entry['median_bp'], 0)} | "
                f"{entry['total_loh_bp']:,} | "
                f"{_pct(entry['fraction_ge_100kb'])} | {_fmt(entry['max_bp'], 0)} |"
            )
        lines.append(
            f"\nTerminal-anchored tracts carry "
            f"{_pct(tracts['anchored_share_of_near_loh_bp'])} of near-end LOH bp."
        )
    lines += [
        "",
        "## Per-run consistency (descriptive)",
        "",
        (
            "For each class, the LOH-rate difference (inside minus outside) is "
            "recomputed per isolate and then summarised across isolates. The "
            "pooled burden could be carried by a few isolates; this counts "
            "them instead."
        ),
        "",
        "| class | runs | median delta | fraction of runs positive |",
        "|---|---:|---:|---:|",
    ]
    for name, entry in report["per_run_burden"].items():
        lines.append(
            f"| {name} | {entry['runs']:,} | {_fmt(entry['median_delta'], 4)} | "
            f"{_pct(entry['fraction_positive'])} |"
        )
    lines += [
        "",
        "## Leave-one-contig-out (descriptive)",
        "",
        (
            "Obs/exp coincidence recomputed with each contig dropped. A wide "
            "range means one chromosome carries the class result."
        ),
        "",
        "| class | min obs/exp | max obs/exp | widest drop |",
        "|---|---:|---:|---|",
    ]
    for name, entry in report["jackknife"].items():
        defined = {
            contig: ratio
            for contig, ratio in entry["by_dropped_contig"].items()
            if ratio is not None
        }
        widest = (
            min(defined, key=lambda contig: defined[contig]) if defined else "-"
        )
        lines.append(
            f"| {name} | {_fmt(entry['min'], 2)} | {_fmt(entry['max'], 2)} | "
            f"{widest} |"
        )
    classes = list(report["feature_classes"])
    lines += [
        "",
        "## By contig (descriptive)",
        "",
        (
            "Where the concentration sits when no annotated class carries it: "
            "windows, polymorphic windows and assessed-weighted LOH rate per "
            "contig, with the number of windows overlapping each class."
        ),
        "",
        "| contig | windows | polymorphic | LOH rate | "
        + " | ".join(classes)
        + " |",
        "|---|---:|---:|---:|" + "|".join("---:" for _ in classes) + "|",
    ]
    for contig, entry in report["by_contig"].items():
        lines.append(
            f"| {contig} | {entry['windows']:,} | {entry['polymorphic']:,} | "
            f"{_pct(entry['loh_rate'])} | "
            + " | ".join(str(entry[f"{name}_windows"]) for name in classes)
            + " |"
        )
    lines += [
        "",
        "## Limits",
        "",
        (
            "- Windows are not independent and 10-kb windows are coarse: a class "
            "with short intervals is diluted, so a null result is not evidence "
            "that the feature is irrelevant at finer scale. The distance-band "
            "table is the guard against a range-acting effect."
        ),
        (
            "- The rotation null preserves per-contig label patterns and LOH "
            "counts but wraps around contig ends; with eight contigs the seam "
            "cost is small. The matched null preserves counts within strata but "
            "not spatial autocorrelation, so it is a sensitivity, not the "
            "primary test."
        ),
        (
            "- Mappability matching cannot fix a class that is unmappable in "
            "every stratum; it shows whether the result depends on the "
            "confound, not that no confound remains. The unique-20-mer proxy "
            "is measured against the assembly, so a collapsed multi-copy array "
            "can look unique: the mappability-suspect class has a *higher* "
            "unique-k-mer fraction than the rest of the universe."
        ),
        (
            "- The coverage-inclusive matched null may over-control: low "
            "coverage in a repeat array is downstream of the repeat content, "
            "so matching on it can remove part of the effect under test. It is "
            "reported as a sensitivity beside the mappability/GC null, which "
            "remains the primary matched test, as in the registered controls."
        ),
        (
            "- This measures coincidence, not causation. It complements rather "
            "than replaces the registered repeat-aware null, which asks whether "
            "the concentration count survives conditioning on the merged repeat "
            "annotation."
        ),
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--atlas",
        type=Path,
        default=Path("data/atlas_merged/atlas_A.windows.tsv.gz"),
    )
    parser.add_argument("--gff", type=Path, default=Path("data/reference/calb.gff"))
    parser.add_argument("--fasta", type=Path, default=Path("data/reference/calb.fa"))
    parser.add_argument(
        "--terminal-ends",
        type=Path,
        default=None,
        help=(
            "scaffold-end classification TSV; when given, the subtelomere "
            "class is restricted to ends classified terminal"
        ),
    )
    parser.add_argument(
        "--mappability-suspects",
        type=Path,
        default=Path("data/atlas_merged/atlas_mappability_suspect_windows.tsv"),
        help="windows withheld as unmappable; added as a class when the file exists",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/atlas_feature_coincidence.md"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/atlas_feature_coincidence.json"),
    )
    parser.add_argument("--permutations", type=int, default=DEFAULT_PERMUTATIONS)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument(
        "--no-fasta",
        action="store_true",
        help="skip the matched null, covariate association and class covariates",
    )
    args = parser.parse_args()

    report = run(
        args.atlas,
        args.gff,
        fasta_path=None if args.no_fasta else args.fasta,
        suspects_path=args.mappability_suspects,
        terminal_ends_path=args.terminal_ends,
        permutations=args.permutations,
        seed=args.seed,
    )
    markdown = render_markdown(report)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(markdown, encoding="utf-8")
    args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(markdown)
    print(f"wrote {args.out} and {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
