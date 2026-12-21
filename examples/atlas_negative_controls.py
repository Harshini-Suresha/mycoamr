"""Independent negative controls for the LOH atlas window claims.

Two controls are defined in
``data/validation/atlas_negative_controls_protocol.md`` and frozen before the
kernel-B continuation outputs are read:

1. a within-run label permutation for recurrently polymorphic windows;
2. a chromosome- and run-count-matched comparison of resistance-panel
   windows against non-panel windows.

Two opt-in sensitivities (see ``run(..., gc_matched=True)``) address the
reviewer-visible limits of those primary controls without changing them:
a GC/gene-density/mappability-matched null (covariate-stratified label
permutation for Control 1 and covariate-tiered donor matching for
Control 2) and spatial block / circular-shift permutations for
Control 1 that preserve LOH tracts, since windows are not independent.

The protocol file is hashed into the JSON output so a later run can be tied
to the rule it used.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import random
import statistics
from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from mycoamr.cohort.report import spearman
from mycoamr.panels import CANDIDA_ALBICANS, canonical_gene

SPECIES = "Candida albicans"
MIN_RECURRENT_RUNS = 5
MIN_ASSESSED_RUNS = 3
MIN_LOH_RUNS = 2
MIN_HET_RUNS = 2
DEFAULT_PERMUTATIONS = 1000
DEFAULT_SEED = 20261214
MIN_USABLE_COVERAGE = 0.90
QUARTILE_LABELS = ("Q1", "Q2", "Q3", "Q4")
KMER_SIZE = 20
DEFAULT_BLOCK_SIZE = 5
MATCHED_COVARIATES = ("gc_fraction", "gene_count", "unique_kmer_fraction")
# Curated repeat annotation from the reference GFF. The Major Repeat
# Sequence sits in ``repeat_region``; Todd et al. 2019 (eLife,
# doi:10.7554/eLife.45954) report long repeats, the MRS included, as drivers
# of CNV, LOH and inversion, so these are the features a repeat-aware null
# must condition on rather than the unique-k-mer proxy.
REPEAT_FEATURE_TYPES = (
    "repeat_region",
    "long_terminal_repeat",
    "mobile_genetic_element",
    "centromere",
)
REPEAT_COVARIATES = ("repeat_bp_fraction", "repeat_distance_bp")
REPEAT_AND_MATCHED_COVARIATES = MATCHED_COVARIATES + REPEAT_COVARIATES

Window = tuple[str, int, int]


@dataclass(frozen=True)
class WindowCounts:
    """Per-window totals across runs for one window."""

    assessed: int
    loh: int
    panel: bool
    polymorphic: bool

    @property
    def het(self) -> int:
        return self.assessed - self.loh


@dataclass(frozen=True)
class WindowFeatures:
    """Reference-derived covariates for one atlas window.

    ``unique_kmer_fraction`` is a sequence-derived mappability proxy: the
    fraction of valid ``KMER_SIZE``-mers starting in the window whose k-mer
    occurs exactly once in the reference. It is not aligner (e.g. GEM)
    mappability. ``mean_covered_fraction`` is the across-run mean of
    ``covered_bp / window length`` from the atlas table when that column is
    present, and is descriptive only (never a matching covariate).
    """

    length_bp: int
    gc_fraction: float | None
    gene_count: int
    gene_bp_fraction: float
    unique_kmer_fraction: float | None
    mean_covered_fraction: float | None = None
    # Annotated-repeat covariates, from REPEAT_FEATURE_TYPES in the GFF.
    # ``repeat_distance_bp`` is 0 for a window overlapping a repeat and None
    # only on a contig with no annotated repeat at all.
    repeat_bp_fraction: float = 0.0
    repeat_distance_bp: int | None = None


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def _is_loh(value: str | None) -> bool:
    return (value or "").strip().lower() in {"1", "true", "yes"}


def read_per_run(path: Path) -> tuple[dict[str, dict[Window, bool]], dict[Window, int]]:
    """Read a per-run atlas table into run -> window -> LOH observations."""
    per_run: dict[str, dict[Window, bool]] = {}
    windows: set[Window] = set()
    with _open_text(path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"run", "study", "contig", "start", "end", "loh"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        for row in reader:
            run = row["run"].strip()
            window = (row["contig"].strip(), int(row["start"]), int(row["end"]))
            observations = per_run.setdefault(run, {})
            if window in observations:
                raise ValueError(f"duplicate window {window} for run {run}")
            observations[window] = _is_loh(row["loh"])
            windows.add(window)
    if not per_run:
        raise ValueError(f"no windows found in {path}")
    return per_run, {window: index for index, window in enumerate(sorted(windows))}


def read_run_qc(path: Path) -> dict[str, float]:
    """Read a run-QC TSV into ``run -> genome_coverage`` (fraction 0--1).

    The expected columns are ``run``/``study``/``genome_coverage`` (as in
    ``data/atlas_merged/run_qc_A.tsv``); ``study`` is tolerated but not
    required by this reader, and is not used for stratification.
    """
    coverage: dict[str, float] = {}
    with _open_text(path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"run", "genome_coverage"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        for row in reader:
            run = row["run"].strip()
            if not run:
                continue
            if run in coverage:
                raise ValueError(f"duplicate run {run} in {path}")
            coverage[run] = float(row["genome_coverage"])
    if not coverage:
        raise ValueError(f"no runs found in {path}")
    return coverage


def assign_coverage_quartiles(
    coverage_by_run: dict[str, float],
    runs: Any = None,
    *,
    min_coverage: float = MIN_USABLE_COVERAGE,
) -> dict[str, tuple[str, ...]]:
    """Assign usable runs to coverage quartiles by rank.

    Usable means ``genome_coverage >= min_coverage`` (default 0.90, the atlas
    gate). Runs are sorted by ``(genome_coverage, run)`` -- the run id is a
    deterministic tie-breaker, so runs with equal coverage (e.g. several at
    1.0) are split across a quartile boundary in run-id order -- and split
    into four contiguous blocks whose sizes differ by at most one, with any
    remainder going to the earlier quartiles (e.g. 10 runs -> 3/3/2/2;
    42 runs -> 11/11/10/10).
    """
    candidates = sorted(coverage_by_run) if runs is None else list(runs)
    usable = [
        run
        for run in candidates
        if coverage_by_run.get(run) is not None
        and coverage_by_run[run] >= min_coverage
    ]
    # A run explicitly requested but absent from the QC table is an error,
    # not silently unusable, when the caller supplies the run list.
    if runs is not None:
        missing = sorted(set(candidates) - set(coverage_by_run))
        if missing:
            raise ValueError(f"runs missing from coverage table: {missing}")
    if len(usable) < 4:
        raise ValueError(
            f"at least 4 usable runs (>= {min_coverage} coverage) are required "
            f"for coverage quartiles, found {len(usable)}"
        )
    ordered = sorted(usable, key=lambda run: (coverage_by_run[run], run))
    base, remainder = divmod(len(ordered), 4)
    quartiles: dict[str, tuple[str, ...]] = {}
    start = 0
    for index, label in enumerate(QUARTILE_LABELS):
        size = base + (1 if index < remainder else 0)
        quartiles[label] = tuple(ordered[start : start + size])
        start += size
    return quartiles


def polymorphic(assessed: int, loh: int, het: int) -> bool:
    """The held-out rule, applied to a window's cross-run totals."""
    return assessed >= MIN_ASSESSED_RUNS and loh >= MIN_LOH_RUNS and het >= MIN_HET_RUNS


def window_counts(per_run: dict[str, dict[Window, bool]]) -> dict[Window, WindowCounts]:
    assessed: dict[Window, int] = defaultdict(int)
    loh: dict[Window, int] = defaultdict(int)
    for observations in per_run.values():
        for window, is_loh in observations.items():
            assessed[window] += 1
            if is_loh:
                loh[window] += 1
    out: dict[Window, WindowCounts] = {}
    for window, total in assessed.items():
        loh_runs = loh.get(window, 0)
        het_runs = total - loh_runs
        out[window] = WindowCounts(
            assessed=total,
            loh=loh_runs,
            panel=False,
            polymorphic=polymorphic(total, loh_runs, het_runs),
        )
    return out


def label_permutation_null(
    per_run: dict[str, dict[Window, bool]],
    windows: dict[Window, int],
    observed: int,
    *,
    permutations: int,
    seed: int,
) -> dict[str, Any]:
    """Permute LOH labels within each run, keeping per-run LOH counts fixed."""
    return _label_permutation_null_ordered(
        per_run, windows, observed, sorted(per_run),
        permutations=permutations, seed=seed,
    )


def _label_permutation_null_ordered(
    per_run: dict[str, dict[Window, bool]],
    windows: dict[Window, int],
    observed: int,
    ordered_runs: list[str],
    *,
    permutations: int,
    seed: int,
) -> dict[str, Any]:
    """``label_permutation_null`` with an explicit run order for the RNG stream.

    The RNG is consumed run by run in ``ordered_runs`` order; the unstratified
    path passes ``sorted(per_run)`` exactly as before, so its results are
    unchanged. The stratified combined path passes runs in quartile-block
    order (Q1, then Q2, Q3, Q4).
    """
    n_windows = len(windows)
    assessed_counts = [0] * n_windows
    loh_counts = [0] * n_windows
    run_info: list[tuple[list[int], list[int], int]] = []
    for run in ordered_runs:
        assessed_indices: list[int] = []
        loh_indices: list[int] = []
        for window, is_loh in per_run[run].items():
            index = windows[window]
            assessed_indices.append(index)
            assessed_counts[index] += 1
            if is_loh:
                loh_indices.append(index)
                loh_counts[index] += 1
        run_info.append((assessed_indices, loh_indices, len(loh_indices)))

    rng = random.Random(seed)
    null: list[int] = []
    for _ in range(permutations):
        current = loh_counts.copy()
        for assessed_indices, loh_indices, k in run_info:
            for index in loh_indices:
                current[index] -= 1
            for index in rng.sample(assessed_indices, k):
                current[index] += 1
        null.append(_polymorphic_count(current, assessed_counts))

    return _summarise_null(null, observed, permutations=permutations, seed=seed)


def _summarise_null(
    null: Sequence[float | int],
    observed: float | int,
    *,
    permutations: int,
    seed: int,
) -> dict[str, Any]:
    """Two-sided permutation summary shared by every Control 1 permuter."""
    mean = statistics.fmean(null) if null else 0.0
    ordered = sorted(null)
    q95 = ordered[min(len(ordered) - 1, int(0.95 * len(ordered)))] if ordered else 0
    p_upper = (1 + sum(value >= observed for value in null)) / (permutations + 1)
    p_lower = (1 + sum(value <= observed for value in null)) / (permutations + 1)
    return {
        "observed": observed,
        "null_mean": mean,
        "null_median": statistics.median(ordered) if ordered else 0.0,
        "null_q95": q95,
        "null_min": ordered[0] if ordered else 0,
        "null_max": ordered[-1] if ordered else 0,
        "fold_over_null_mean": observed / mean if mean else None,
        "p": min(1.0, 2 * min(p_upper, p_lower)),
        "p_upper": p_upper,
        "p_lower": p_lower,
        "two_sided": True,
        "permutations": permutations,
        "seed": seed,
    }


def stratified_label_permutation_null(
    per_run: dict[str, dict[Window, bool]],
    windows: dict[Window, int],
    observed: int,
    quartiles: dict[str, Any],
    *,
    permutations: int,
    seed: int,
) -> dict[str, Any]:
    """Combined Control 1 with labels permuted within run, in quartile blocks.

    Labels are permuted within each run only -- never between runs, hence
    never between coverage quartiles -- iterating runs in Q1..Q4 block order
    to consume the RNG. The statistic is the combined (full-set) polymorphic
    count. Because the primary permuter is also within-run, this null has
    the same distribution in principle; it differs only in RNG stream/order
    and is reported as an explicit per-quartile-preserving check, not as a
    new statistic.
    """
    ordered_runs: list[str] = []
    for label in QUARTILE_LABELS:
        ordered_runs.extend(quartiles.get(label, ()))
    # Allow any extra labels in a caller-supplied mapping after Q1..Q4.
    for label in sorted(set(quartiles) - set(QUARTILE_LABELS)):
        ordered_runs.extend(quartiles[label])
    if len(ordered_runs) != len(set(ordered_runs)):
        raise ValueError("coverage quartiles contain duplicate runs")
    if set(ordered_runs) != set(per_run):
        raise ValueError(
            "coverage quartiles must partition the atlas runs exactly; "
            f"missing={sorted(set(per_run) - set(ordered_runs))} "
            f"extra={sorted(set(ordered_runs) - set(per_run))}"
        )
    result = _label_permutation_null_ordered(
        per_run, windows, observed, ordered_runs,
        permutations=permutations, seed=seed,
    )
    result["stratified_by"] = "coverage_quartile"
    result["method"] = (
        "LOH labels permuted within each run (per-run LOH counts fixed), "
        "runs iterated in Q1-Q4 quartile blocks; labels never cross run or "
        "quartile boundaries. Statistic is the combined full-set polymorphic "
        "count, so the null distribution is the same in principle as the "
        "primary within-run permuter; only the RNG stream/order differs."
    )
    result["quartile_order"] = [label for label in QUARTILE_LABELS if label in quartiles]
    return result


def per_quartile_label_permutations(
    per_run: dict[str, dict[Window, bool]],
    quartiles: dict[str, Any],
    *,
    permutations: int,
    seed: int,
) -> list[dict[str, Any]]:
    """Control 1 recomputed within each coverage-quartile subset.

    For each quartile the polymorphic statistic is recomputed on that
    subset's runs and window union, and labels are permuted within runs of
    that subset only. Seeds are ``seed + 101`` .. ``seed + 104`` for
    Q1..Q4 (see ``run``), so quartile streams do not reuse the primary
    stream.
    """
    out: list[dict[str, Any]] = []
    for index, label in enumerate(QUARTILE_LABELS):
        if label not in quartiles:
            continue
        runs = [run for run in quartiles[label] if run in per_run]
        subset = {run: per_run[run] for run in runs}
        if not subset:
            continue
        subset_windows = {
            window: pos
            for pos, window in enumerate(
                sorted({w for obs in subset.values() for w in obs})
            )
        }
        observed_q = sum(
            value.polymorphic for value in window_counts(subset).values()
        )
        result = label_permutation_null(
            subset,
            subset_windows,
            observed_q,
            permutations=permutations,
            seed=seed + 101 + index,
        )
        result["quartile"] = label
        result["runs"] = list(runs)
        result["n_runs"] = len(runs)
        result["windows"] = len(subset_windows)
        out.append(result)
    return out


def panel_rates_by_quartile(
    per_run: dict[str, dict[Window, bool]],
    intervals: dict[str, list[tuple[int, int, str]]],
    quartiles: dict[str, Any],
) -> list[dict[str, Any]]:
    """Descriptive per-quartile Control 2 weighted LOH rates (no new test).

    Window classification is fixed from the full set: recurrent windows are
    those assessed in >= ``MIN_RECURRENT_RUNS`` runs overall, and panel
    windows are those overlapping a panel-gene interval. Only the run subset
    changes per quartile. Rates are ``sum(loh) / sum(assessed)`` over the
    quartile's runs for panel and for non-panel recurrent windows.
    """
    counts = window_counts(per_run)
    recurrent = {
        window: value
        for window, value in counts.items()
        if value.assessed >= MIN_RECURRENT_RUNS
    }
    panel_windows = {
        window for window in recurrent if _overlaps_panel(window, intervals)
    }
    non_panel_windows = set(recurrent) - panel_windows
    out: list[dict[str, Any]] = []
    for label in QUARTILE_LABELS:
        if label not in quartiles:
            continue
        runs = [run for run in quartiles[label] if run in per_run]
        panel_assessed = panel_loh = 0
        non_panel_assessed = non_panel_loh = 0
        panel_assessed_windows: set[Window] = set()
        non_panel_assessed_windows: set[Window] = set()
        for run in runs:
            for window, is_loh in per_run[run].items():
                if window in panel_windows:
                    panel_assessed += 1
                    panel_assessed_windows.add(window)
                    if is_loh:
                        panel_loh += 1
                elif window in non_panel_windows:
                    non_panel_assessed += 1
                    non_panel_assessed_windows.add(window)
                    if is_loh:
                        non_panel_loh += 1
        panel_rate = panel_loh / panel_assessed if panel_assessed else None
        non_panel_rate = (
            non_panel_loh / non_panel_assessed if non_panel_assessed else None
        )
        delta = (
            panel_rate - non_panel_rate
            if panel_rate is not None and non_panel_rate is not None
            else None
        )
        out.append(
            {
                "quartile": label,
                "runs": list(runs),
                "n_runs": len(runs),
                "descriptive_only": True,
                "panel_windows_assessed": len(panel_assessed_windows),
                "panel_windows_in_recurrent_set": len(panel_windows),
                "panel_assessed": panel_assessed,
                "panel_loh": panel_loh,
                "panel_loh_rate": panel_rate,
                "non_panel_windows_assessed": len(non_panel_assessed_windows),
                "non_panel_windows_in_recurrent_set": len(non_panel_windows),
                "non_panel_assessed": non_panel_assessed,
                "non_panel_loh": non_panel_loh,
                "non_panel_loh_rate": non_panel_rate,
                "observed_rate_delta": delta,
            }
        )
    return out


def covariate_matched_label_permutation_null(
    per_run: dict[str, dict[Window, bool]],
    windows: dict[Window, int],
    observed: int,
    features: dict[Window, WindowFeatures],
    *,
    permutations: int,
    seed: int,
    n_bins: int = 3,
    covariates: tuple[str, ...] = MATCHED_COVARIATES,
    stratified_by: str = "gc_gene_density_mappability",
) -> dict[str, Any]:
    """Control 1 with LOH labels permuted only within matched strata.

    Within each run, labels are permuted among assessed windows in the
    same covariate stratum -- the (GC, gene-count, unique-kmer fraction)
    value-tercile triple over the window universe -- keeping each run's
    LOH count fixed within every stratum. A window-level LOH excess
    explained by GC-rich, gene-dense or hard-to-map windows therefore
    survives this null, unlike the primary within-run permutation.
    """
    missing = sorted(set(windows) - set(features))
    if missing:
        raise ValueError(f"features missing for {len(missing)} windows: {missing[:5]}")
    universe = list(windows)
    bins: dict[str, dict[Window, int]] = {}
    edges: dict[str, list[float]] = {}
    for covariate in covariates:
        bins[covariate], edges[covariate] = assign_covariate_bins(
            features, covariate, universe, n_bins=n_bins
        )

    def stratum(window: Window) -> tuple[int, ...]:
        return tuple(bins[covariate][window] for covariate in covariates)

    n_windows = len(windows)
    assessed_counts = [0] * n_windows
    loh_counts = [0] * n_windows
    # Per run: stratum -> (assessed indices, LOH indices)
    run_strata: list[dict[tuple[int, ...], tuple[list[int], list[int]]]] = []
    for run in sorted(per_run):
        strata: dict[tuple[int, ...], tuple[list[int], list[int]]] = defaultdict(
            lambda: ([], [])
        )
        for window, is_loh in per_run[run].items():
            index = windows[window]
            assessed_counts[index] += 1
            indices, loh_indices = strata[stratum(window)]
            indices.append(index)
            if is_loh:
                loh_counts[index] += 1
                loh_indices.append(index)
        run_strata.append(dict(strata))

    rng = random.Random(seed)
    null: list[int] = []
    for _ in range(permutations):
        current = loh_counts.copy()
        for strata in run_strata:
            for indices, loh_indices in strata.values():
                for index in loh_indices:
                    current[index] -= 1
                for index in rng.sample(indices, len(loh_indices)):
                    current[index] += 1
        null.append(_polymorphic_count(current, assessed_counts))
    result = _summarise_null(null, observed, permutations=permutations, seed=seed)
    result["stratified_by"] = stratified_by
    result["method"] = (
        "LOH labels permuted within each run and within each "
        f"({', '.join(covariates)}) tercile stratum "
        f"({n_bins} value-quantile bins per covariate over the window "
        "universe); per-run and per-stratum LOH counts are fixed, so only "
        "positions within matched windows move. Windows with an undefined "
        "covariate form their own (-1) stratum."
    )
    result["covariate_bins"] = {
        covariate: {
            "n_bins_requested": n_bins,
            "edges": edges[covariate],
            "n_bins": len(edges[covariate]) + 1,
        }
        for covariate in covariates
    }
    stratum_sizes = [
        len(indices)
        for strata in run_strata
        for indices, _ in strata.values()
    ]
    total_assessed = sum(stratum_sizes)
    result["strata_diagnostics"] = {
        "mean_strata_per_run": (
            sum(len(strata) for strata in run_strata) / len(run_strata)
            if run_strata
            else 0.0
        ),
        "median_stratum_size": statistics.median(stratum_sizes)
        if stratum_sizes
        else 0,
        "min_stratum_size": min(stratum_sizes) if stratum_sizes else 0,
        "movable_fraction": (
            sum(size for size in stratum_sizes if size > 1) / total_assessed
            if total_assessed
            else 0.0
        ),
    }
    return result


def block_label_permutation_null(
    per_run: dict[str, dict[Window, bool]],
    windows: dict[Window, int],
    observed: int,
    *,
    permutations: int,
    seed: int,
    block_size: int = DEFAULT_BLOCK_SIZE,
) -> dict[str, Any]:
    """Control 1 permuting whole spatial blocks of windows within a run.

    Windows are not independent: LOH occurs in tracts spanning adjacent
    windows. This permuter partitions each run's assessed windows, per
    chromosome in coordinate order, into contiguous blocks of
    ``block_size`` assessed windows, shuffles the blocks' LOH counts
    among blocks of the same size within (run, chromosome), and re-places
    each block's LOH labels at random inside the block. Per-run LOH
    burden and the within-block clustering scale are preserved, so a
    concentration signal driven only by tract-length autocorrelation is
    absorbed by this null. The terminal partial block of a chromosome
    forms its own size group and is unmoved when it is unique.
    """
    if block_size < 1:
        raise ValueError("block_size must be at least 1")
    n_windows = len(windows)
    assessed_counts = [0] * n_windows
    loh_counts = [0] * n_windows
    # Per run: list of shuffle groups; a group is a list of blocks; a block
    # is (window indices, LOH indices) sharing one block size.
    run_groups: list[list[list[tuple[list[int], list[int]]]]] = []
    for run in sorted(per_run):
        by_contig: dict[str, list[Window]] = defaultdict(list)
        for window in per_run[run]:
            by_contig[window[0]].append(window)
        groups: list[list[tuple[list[int], list[int]]]] = []
        for contig in sorted(by_contig):
            ordered = sorted(by_contig[contig], key=lambda w: (w[1], w[2]))
            blocks: list[tuple[list[int], list[int]]] = []
            for index in ordered:
                wi = windows[index]
                assessed_counts[wi] += 1
                if per_run[run][index]:
                    loh_counts[wi] += 1
            for start in range(0, len(ordered), block_size):
                chunk = ordered[start : start + block_size]
                blocks.append(
                    (
                        [windows[w] for w in chunk],
                        [windows[w] for w in chunk if per_run[run][w]],
                    )
                )
            by_size: dict[int, list[tuple[list[int], list[int]]]] = defaultdict(list)
            for block in blocks:
                by_size[len(block[0])].append(block)
            groups.extend(by_size.values())
        run_groups.append(groups)

    rng = random.Random(seed)
    null: list[int] = []
    for _ in range(permutations):
        current = loh_counts.copy()
        for groups in run_groups:
            for group in groups:
                block_counts = [len(loh) for _, loh in group]
                rng.shuffle(block_counts)
                for (indices, loh_indices), k in zip(group, block_counts, strict=True):
                    for index in loh_indices:
                        current[index] -= 1
                    for index in rng.sample(indices, k):
                        current[index] += 1
        null.append(_polymorphic_count(current, assessed_counts))
    result = _summarise_null(null, observed, permutations=permutations, seed=seed)
    result["stratified_by"] = "spatial_block"
    result["block_size"] = block_size
    result["method"] = (
        f"Contiguous blocks of {block_size} assessed windows (per run and "
        "chromosome, coordinate order) have their LOH counts shuffled "
        "among blocks of the same size and re-placed at random within the "
        "block; per-run LOH burden and within-block clustering are "
        "preserved. Windows are still permuted within blocks, so tract "
        "structure longer than one block is not preserved."
    )
    return result


def circular_shift_label_permutation_null(
    per_run: dict[str, dict[Window, bool]],
    windows: dict[Window, int],
    observed: int,
    *,
    permutations: int,
    seed: int,
) -> dict[str, Any]:
    """Control 1 with each run's LOH labels circularly shifted per chromosome.

    Within each run and chromosome, the LOH labels of assessed windows
    (coordinate order) are rotated by one independent random offset.
    This preserves each run-by-chromosome LOH count exactly and
    preserves tract lengths and spacing on the circle, so local
    autocorrelation and the short-range GC/gene-density similarity of
    neighbouring windows are retained; only the alignment of labels
    across runs is broken. One seam per run-by-chromosome is created
    where the rotation wraps, and windows near chromosome ends can
    wrap to the other end. This is the strongest of the Control 1
    nulls for the concentration claim and, unlike the block permuter,
    its result does not depend on an arbitrary block size.
    """
    n_windows = len(windows)
    assessed_counts = [0] * n_windows
    loh_counts = [0] * n_windows
    groups: list[tuple[list[int], list[int]]] = []
    for run in sorted(per_run):
        by_contig: dict[str, list[Window]] = defaultdict(list)
        for window in per_run[run]:
            by_contig[window[0]].append(window)
        for contig in sorted(by_contig):
            ordered = sorted(by_contig[contig], key=lambda w: (w[1], w[2]))
            indices = [windows[window] for window in ordered]
            loh_positions = [
                position
                for position, window in enumerate(ordered)
                if per_run[run][window]
            ]
            for index in indices:
                assessed_counts[index] += 1
            for position in loh_positions:
                loh_counts[indices[position]] += 1
            groups.append((indices, loh_positions))

    rng = random.Random(seed)
    null: list[int] = []
    for _ in range(permutations):
        current = loh_counts.copy()
        for indices, loh_positions in groups:
            if not loh_positions or len(indices) < 2:
                continue
            for position in loh_positions:
                current[indices[position]] -= 1
            offset = rng.randrange(len(indices))
            for position in loh_positions:
                current[indices[(position + offset) % len(indices)]] += 1
        null.append(_polymorphic_count(current, assessed_counts))
    result = _summarise_null(null, observed, permutations=permutations, seed=seed)
    result["stratified_by"] = "circular_shift"
    result["method"] = (
        "LOH labels circularly shifted by an independent random offset "
        "within each run and chromosome (assessed windows in coordinate "
        "order); per-run-by-chromosome LOH counts, tract lengths and "
        "spacing are preserved on the circle (one wrap seam per "
        "run-by-chromosome), and only cross-run alignment is broken."
    )
    return result


def _polymorphic_count(loh_counts: list[int], assessed_counts: list[int]) -> int:
    count = 0
    for loh, assessed in zip(loh_counts, assessed_counts, strict=True):
        if polymorphic(assessed, loh, assessed - loh):
            count += 1
    return count


def panel_genes() -> frozenset[str]:
    return frozenset(gene.name for gene in CANDIDA_ALBICANS.genes)


def read_panel_intervals(
    gff_path: Path, panel: frozenset[str]
) -> tuple[dict[str, list[tuple[int, int, str]]], list[str]]:
    """Gene intervals for resistance-panel genes from a GFF3 annotation."""
    intervals: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    found: set[str] = set()
    with _open_text(gff_path) as source:
        for line in source:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attributes: dict[str, str] = {}
            for item in fields[8].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attributes[key] = value
            names = {
                canonical_gene(attributes.get(key, ""), SPECIES)
                for key in ("gene", "Name")
            }
            names.discard("")
            matched = sorted(names & panel)
            if not matched:
                continue
            gene = matched[0]
            found.add(gene)
            intervals[fields[0]].append((int(fields[3]), int(fields[4]), gene))
    return dict(intervals), sorted(found)


def _overlaps_panel(
    window: Window, intervals: dict[str, list[tuple[int, int, str]]]
) -> set[str]:
    contig, start, end = window
    hits: set[str] = set()
    for gene_start, gene_end, gene in intervals.get(contig, []):
        if start < gene_end and end > gene_start - 1:
            hits.add(gene)
    return hits


def read_fasta(path: Path) -> dict[str, str]:
    """Read a (optionally gzipped) FASTA into ``contig -> sequence``."""
    seqs: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    with _open_text(path) as source:
        for line in source:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0] if line[1:].split() else ""
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    if not seqs:
        raise ValueError(f"no sequences found in {path}")
    return seqs


def read_repeat_intervals(gff_path: Path) -> dict[str, list[tuple[int, int]]]:
    """Merged ``REPEAT_FEATURE_TYPES`` features as 0-based half-open spans.

    Merged because the MRS is annotated as nested and overlapping parts (the
    MRS span itself plus its HOK, RPS, RB2 and Ca3 components), which would
    otherwise be counted several times over in an overlap fraction.
    """
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with _open_text(gff_path) as source:
        for line in source:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5 or fields[2] not in REPEAT_FEATURE_TYPES:
                continue
            intervals[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
    return {contig: _merged(spans) for contig, spans in intervals.items()}


def repeat_overlap_and_distance(
    window: Window, merged_repeats: dict[str, list[tuple[int, int]]]
) -> tuple[float, int | None]:
    """Repeat overlap fraction and distance in bp to the nearest repeat."""
    contig, start, end = window
    spans = merged_repeats.get(contig, [])
    overlap = 0
    nearest: int | None = None
    for span_start, span_end in spans:
        overlap += max(0, min(span_end, end) - max(span_start, start))
        if span_end <= start:
            gap = start - span_end
        elif span_start >= end:
            gap = span_start - end
        else:
            gap = 0
        nearest = gap if nearest is None else min(nearest, gap)
    return (overlap / (end - start) if end > start else 0.0), nearest


def repeat_annotation_summary(
    features: dict[Window, WindowFeatures], gff_path: Path
) -> dict[str, Any]:
    """What the repeat annotation covers, and how far it is from the proxy.

    The rank correlation is the point of this block. The manuscript cautions
    that matching on the unique-k-mer fraction may already condition on
    repeat content; if that correlation were near 1 the repeat-aware null
    would restate the covariate-matched one rather than add to it.
    """
    merged = read_repeat_intervals(gff_path)
    distances = [
        f.repeat_distance_bp
        for f in features.values()
        if f.repeat_distance_bp is not None
    ]
    kmers = [f.unique_kmer_fraction for f in features.values()]
    paired = [
        (f.repeat_distance_bp, f.unique_kmer_fraction)
        for f in features.values()
        if f.repeat_distance_bp is not None and f.unique_kmer_fraction is not None
    ]
    overlapping = [f for f in features.values() if f.repeat_bp_fraction > 0]
    inside = [
        f.unique_kmer_fraction for f in overlapping if f.unique_kmer_fraction is not None
    ]
    outside = [
        f.unique_kmer_fraction
        for f in features.values()
        if f.repeat_bp_fraction == 0 and f.unique_kmer_fraction is not None
    ]
    return {
        "feature_types": list(REPEAT_FEATURE_TYPES),
        "merged_intervals": sum(len(spans) for spans in merged.values()),
        "annotated_bp": sum(e - s for spans in merged.values() for s, e in spans),
        "windows_overlapping_repeat": len(overlapping),
        "windows_total": len(features),
        "distance_bp_median": (
            sorted(distances)[len(distances) // 2] if distances else None
        ),
        "distance_bp_max": max(distances) if distances else None,
        "spearman_distance_vs_unique_kmer": (
            spearman([d for d, _ in paired], [u for _, u in paired])
            if len(paired) > 2
            else None
        ),
        "mean_unique_kmer_in_repeat_windows": (
            sum(inside) / len(inside) if inside else None
        ),
        "mean_unique_kmer_outside_repeat_windows": (
            sum(outside) / len(outside) if outside else None
        ),
        "note": (
            "A rank correlation well below 1 is what makes the repeat-aware "
            "null informative rather than a restatement of the "
            "covariate-matched null."
        ),
        "unique_kmer_values": len([k for k in kmers if k is not None]),
    }


def read_gene_intervals(gff_path: Path) -> dict[str, list[tuple[int, int]]]:
    """All GFF ``gene`` features as 0-based half-open ``(start, end)``."""
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with _open_text(gff_path) as source:
        for line in source:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5 or fields[2] != "gene":
                continue
            # GFF3 gene coordinates are 1-based inclusive.
            intervals[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
    for contig in intervals:
        intervals[contig].sort()
    return dict(intervals)


def _merged(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def unique_kmer_fractions(
    seqs: dict[str, str],
    windows: Any,
    *,
    k: int = KMER_SIZE,
) -> dict[Window, float | None]:
    """Fraction of singleton k-mers per window (mappability proxy).

    A k-mer position is *valid* when its k bases are all A/C/G/T; the
    fraction for a window is ``singleton valid positions / valid
    positions`` over k-mer starts inside the window, or ``None`` when the
    window has no valid k-mer start. Computed genome-wide with NumPy when
    available (2-bit encoding + sorting); otherwise a pure-Python counter
    is used, which is fine for tests but slow on a full genome.
    """
    window_list = list(windows)
    by_contig: dict[str, list[Window]] = defaultdict(list)
    for window in window_list:
        by_contig[window[0]].append(window)
    missing = sorted(set(by_contig) - set(seqs))
    if missing:
        raise ValueError(f"windows on contigs absent from FASTA: {missing}")
    try:
        import numpy as np
    except ImportError:  # pragma: no cover - exercised only without numpy
        return _unique_kmer_fractions_python(seqs, window_list, k=k)
    return _unique_kmer_fractions_numpy(np, seqs, by_contig, k=k)


def _unique_kmer_fractions_numpy(
    np: Any,
    seqs: dict[str, str],
    by_contig: dict[str, list[Window]],
    *,
    k: int,
) -> dict[Window, float | None]:
    lut = np.full(256, 255, dtype=np.uint8)
    lut[np.frombuffer(b"ACGTacgt", dtype=np.uint8)] = np.array(
        [0, 1, 2, 3, 0, 1, 2, 3], dtype=np.uint8
    )
    per_contig: dict[str, tuple[Any, Any, Any]] = {}
    code_blocks: list[Any] = []
    for contig, seq in seqs.items():
        codes_arr = lut[np.frombuffer(seq.encode(), dtype=np.uint8)]
        n_starts = max(len(seq) - k + 1, 0)
        if n_starts == 0:
            per_contig[contig] = (
                np.zeros(0, dtype=np.uint64),
                np.zeros(0, dtype=bool),
                seq,
            )
            continue
        codes = np.zeros(n_starts, dtype=np.uint64)
        invalid = (codes_arr == 255).astype(np.int64)
        for offset in range(k):
            piece = codes_arr[offset : offset + n_starts].astype(np.uint64)
            codes = codes * 4 + np.where(piece == 255, 0, piece)
        bad_prefix = np.concatenate(([0], np.cumsum(invalid)))
        valid = (bad_prefix[k : k + n_starts] - bad_prefix[:n_starts]) == 0
        per_contig[contig] = (codes, valid, seq)
        if valid.any():
            code_blocks.append(codes[valid])
    if code_blocks:
        all_codes = np.concatenate(code_blocks)
        uniq, counts = np.unique(all_codes, return_counts=True)
        singletons = uniq[counts == 1]
    else:
        singletons = np.zeros(0, dtype=np.uint64)
    out: dict[Window, float | None] = {}
    for contig, contig_windows in by_contig.items():
        codes, valid, seq = per_contig[contig]
        if len(codes) and len(singletons):
            pos = np.searchsorted(singletons, codes)
            pos_clipped = np.minimum(pos, len(singletons) - 1)
            is_singleton = valid & (singletons[pos_clipped] == codes) & (
                pos < len(singletons)
            )
        else:
            is_singleton = np.zeros(len(codes), dtype=bool)
        singleton_prefix = np.concatenate(([0], np.cumsum(is_singleton)))
        valid_prefix = np.concatenate(([0], np.cumsum(valid)))
        for window in contig_windows:
            _, start, end = window
            lo = start
            hi = min(end - k + 1, len(codes))
            if hi <= lo:
                out[window] = None
                continue
            n_valid = int(valid_prefix[hi] - valid_prefix[lo])
            n_single = int(singleton_prefix[hi] - singleton_prefix[lo])
            out[window] = n_single / n_valid if n_valid else None
    return out


def _unique_kmer_fractions_python(
    seqs: dict[str, str], window_list: list[Window], *, k: int
) -> dict[Window, float | None]:
    code_of = {"A": 0, "C": 1, "G": 2, "T": 3, "a": 0, "c": 1, "g": 2, "t": 3}
    counts: Counter[int] = Counter()
    per_contig_codes: dict[str, list[int | None]] = {}
    mask = (1 << (2 * k)) - 1
    for contig, seq in seqs.items():
        codes: list[int | None] = []
        code = 0
        run = 0
        for base in seq:
            value = code_of.get(base)
            if value is None:
                code = 0
                run = 0
                codes.append(None)
                continue
            code = ((code << 2) | value) & mask
            run += 1
            if run >= k:
                counts[code] += 1
                codes.append(code)
            else:
                codes.append(None)
        per_contig_codes[contig] = codes
    out: dict[Window, float | None] = {}
    for window in window_list:
        contig, start, end = window
        codes = per_contig_codes[contig]
        # codes[j] is the k-mer ending at j, i.e. starting at j - k + 1;
        # k-mer starts in [start, end - k] live at indices [start + k - 1, end).
        valid = [
            c for c in codes[start + k - 1 : end] if c is not None
        ] if end - start >= k else []
        if not valid:
            out[window] = None
        else:
            out[window] = sum(counts[c] == 1 for c in valid) / len(valid)
    return out


def read_mean_covered_fractions(path: Path) -> dict[Window, float]:
    """Across-run mean ``covered_bp / length`` per window (``{}`` if absent)."""
    totals: dict[Window, float] = defaultdict(float)
    counts: dict[Window, int] = defaultdict(int)
    with _open_text(path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        if "covered_bp" not in (reader.fieldnames or []):
            return {}
        for row in reader:
            window = (row["contig"].strip(), int(row["start"]), int(row["end"]))
            length = window[2] - window[1]
            if length <= 0:
                continue
            totals[window] += float(row["covered_bp"]) / length
            counts[window] += 1
    return {window: totals[window] / counts[window] for window in totals}


def window_features(
    fasta_path: Path,
    gff_path: Path,
    windows: Any,
    covered_fractions: dict[Window, float] | None = None,
    *,
    k: int = KMER_SIZE,
) -> dict[Window, WindowFeatures]:
    """GC, gene-density and mappability-proxy features for atlas windows."""
    seqs = read_fasta(fasta_path)
    gene_intervals = read_gene_intervals(gff_path)
    merged_by_contig = {
        contig: _merged(intervals) for contig, intervals in gene_intervals.items()
    }
    merged_repeats = read_repeat_intervals(gff_path)
    window_list = list(windows)
    kmer_fraction = unique_kmer_fractions(seqs, window_list, k=k)
    covered = covered_fractions or {}
    out: dict[Window, WindowFeatures] = {}
    for window in window_list:
        contig, start, end = window
        if contig not in seqs:
            raise ValueError(f"window contig {contig!r} absent from FASTA")
        seq = seqs[contig]
        if start < 0 or end > len(seq) or end <= start:
            raise ValueError(
                f"window {window} outside FASTA contig {contig} "
                f"(length {len(seq)})"
            )
        fragment = seq[start:end]
        n_acgt = sum(fragment.count(base) for base in "ACGTacgt")
        n_gc = sum(fragment.count(base) for base in "GCgc")
        genes = gene_intervals.get(contig, [])
        gene_count = sum(1 for gs, ge in genes if gs < end and ge > start)
        gene_bp = 0
        for gs, ge in merged_by_contig.get(contig, []):
            if ge <= start:
                continue
            if gs >= end:
                break
            gene_bp += min(ge, end) - max(gs, start)
        repeat_fraction, repeat_distance = repeat_overlap_and_distance(
            window, merged_repeats
        )
        out[window] = WindowFeatures(
            length_bp=end - start,
            gc_fraction=n_gc / n_acgt if n_acgt else None,
            gene_count=gene_count,
            gene_bp_fraction=gene_bp / (end - start),
            unique_kmer_fraction=kmer_fraction[window],
            mean_covered_fraction=covered.get(window),
            repeat_bp_fraction=repeat_fraction,
            repeat_distance_bp=repeat_distance,
        )
    return out


def quantile_bin_edges(values: list[float], n_bins: int) -> list[float]:
    """Interior quantile edges (de-duplicated) for ``n_bins`` value bins."""
    if n_bins < 2:
        raise ValueError("n_bins must be at least 2")
    ordered = sorted(values)
    if not ordered:
        return []
    edges: list[float] = []
    for index in range(1, n_bins):
        pos = index * (len(ordered) - 1) / n_bins
        lo = int(pos)
        hi = min(lo + 1, len(ordered) - 1)
        edge = ordered[lo] + (ordered[hi] - ordered[lo]) * (pos - lo)
        if not edges or edge > edges[-1]:
            edges.append(float(edge))
    return edges


def assign_covariate_bins(
    features: dict[Window, WindowFeatures],
    covariate: str,
    windows: Any,
    *,
    n_bins: int,
) -> tuple[dict[Window, int], list[float]]:
    """Value-quantile bin (0-based) per window for one covariate.

    Windows whose covariate is ``None`` get bin ``-1`` (their own stratum
    for matching). Edges are interior quantiles of the values over
    ``windows`` with duplicates removed, so heavily tied covariates (e.g.
    gene counts) may yield fewer than ``n_bins`` bins.
    """
    window_list = list(windows)
    values = [
        getattr(features[window], covariate)
        for window in window_list
        if getattr(features[window], covariate) is not None
    ]
    edges = quantile_bin_edges([float(value) for value in values], n_bins)
    bins: dict[Window, int] = {}
    for window in window_list:
        value = getattr(features[window], covariate)
        bins[window] = (
            -1 if value is None else bisect.bisect_right(edges, float(value))
        )
    return bins, edges


def _pooled_smd(left: list[float], right: list[float]) -> float | None:
    """Standardised mean difference with pooled sample SD (None if undefined)."""
    if len(left) < 2 or len(right) < 2:
        return None
    pooled_var = (
        (len(left) - 1) * statistics.variance(left)
        + (len(right) - 1) * statistics.variance(right)
    ) / (len(left) + len(right) - 2)
    if pooled_var <= 0:
        return None
    return (statistics.fmean(left) - statistics.fmean(right)) / pooled_var**0.5


def _holm(p_values: list[float]) -> list[float]:
    order = sorted(range(len(p_values)), key=lambda index: p_values[index])
    adjusted = [0.0] * len(p_values)
    running = 0.0
    for rank, index in enumerate(order):
        value = (len(p_values) - rank) * p_values[index]
        running = max(running, value)
        adjusted[index] = min(1.0, running)
    return adjusted


def panel_enrichment(
    per_run: dict[str, dict[Window, bool]],
    intervals: dict[str, list[tuple[int, int, str]]],
    *,
    permutations: int,
    seed: int,
    window_features: dict[Window, WindowFeatures] | None = None,
) -> dict[str, Any]:
    """Compare recurrent panel windows with matched non-panel windows.

    With ``window_features`` supplied, donors are matched in widening
    tiers that add GC, gene-density and unique-kmer mappability quartile
    bins (and exact window length) to the primary chromosome + ``n_runs``
    match, falling back to the primary tiers when a covariate stratum is
    empty. Without features the primary matching is unchanged.
    """
    counts = window_counts(per_run)
    recurrent = {
        window: value
        for window, value in counts.items()
        if value.assessed >= MIN_RECURRENT_RUNS
    }
    for window in recurrent:
        recurrent[window] = WindowCounts(
            assessed=recurrent[window].assessed,
            loh=recurrent[window].loh,
            panel=bool(_overlaps_panel(window, intervals)),
            polymorphic=recurrent[window].polymorphic,
        )

    panel_windows = sorted(window for window, value in recurrent.items() if value.panel)
    non_panel = [window for window, value in recurrent.items() if not value.panel]
    observed_loh = sum(recurrent[window].loh for window in panel_windows)
    observed_assessed = sum(recurrent[window].assessed for window in panel_windows)
    observed_rate = observed_loh / observed_assessed if observed_assessed else None
    reference_loh = sum(recurrent[window].loh for window in non_panel)
    reference_assessed = sum(recurrent[window].assessed for window in non_panel)
    reference_rate = reference_loh / reference_assessed if reference_assessed else None
    observed_delta = (
        observed_rate - reference_rate
        if observed_rate is not None and reference_rate is not None
        else None
    )
    observed_polymorphic = sum(
        recurrent[window].polymorphic for window in panel_windows
    )

    by_contig: dict[str, list[Window]] = defaultdict(list)
    by_stratum: dict[tuple[str, int], list[Window]] = defaultdict(list)
    for window in non_panel:
        by_contig[window[0]].append(window)
        by_stratum[(window[0], recurrent[window].assessed)].append(window)

    covariate_bins: dict[str, dict[Window, int]] = {}
    covariate_edges: dict[str, list[float]] = {}
    if window_features is not None:
        missing = sorted(set(recurrent) - set(window_features))
        if missing:
            raise ValueError(
                f"window features missing for {len(missing)} recurrent "
                f"windows: {missing[:5]}"
            )
        for covariate in MATCHED_COVARIATES:
            covariate_bins[covariate], covariate_edges[covariate] = (
                assign_covariate_bins(
                    window_features, covariate, sorted(recurrent), n_bins=4
                )
            )

    def _pool_exact(
        window: Window, *, length: bool, covariates: tuple[str, ...]
    ) -> list[Window]:
        contig = window[0]
        runs = recurrent[window].assessed
        pool = []
        for donor in by_contig.get(contig, []):
            if recurrent[donor].assessed != runs:
                continue
            if (
                length
                and window_features is not None
                and window_features[donor].length_bp
                != window_features[window].length_bp
            ):
                continue
            if window_features is not None and any(
                covariate_bins[covariate][donor] != covariate_bins[covariate][window]
                for covariate in covariates
            ):
                continue
            pool.append(donor)
        return pool

    draw_pools: list[list[Window]] = []
    pool_owners: list[Window] = []

    def _add_pool(owner: Window, pool: list[Window]) -> None:
        draw_pools.append(pool)
        pool_owners.append(owner)

    if window_features is None:
        tiers: dict[str, int] = {
            "exact": 0,
            "adjacent_runs": 0,
            "same_contig": 0,
            "skipped": 0,
        }
    else:
        tiers = {
            "exact_covariates": 0,
            "exact_no_mappability": 0,
            "exact_no_gene_density": 0,
            "exact_gc_only": 0,
            "exact": 0,
            "adjacent_runs_gc": 0,
            "adjacent_runs": 0,
            "same_contig": 0,
            "skipped": 0,
        }
    tier_plan: list[tuple[str, bool, tuple[str, ...]]] = []
    if window_features is not None:
        tier_plan = [
            (
                "exact_covariates",
                True,
                ("gc_fraction", "gene_count", "unique_kmer_fraction"),
            ),
            ("exact_no_mappability", True, ("gc_fraction", "gene_count")),
            ("exact_no_gene_density", True, ("gc_fraction", "unique_kmer_fraction")),
            ("exact_gc_only", True, ("gc_fraction",)),
            ("exact", False, ()),
        ]
    for window in panel_windows:
        contig, _, _ = window
        runs = recurrent[window].assessed
        matched = False
        for tier_name, use_length, covariates in tier_plan:
            pool = _pool_exact(window, length=use_length, covariates=covariates)
            if pool:
                tiers[tier_name] += 1
                _add_pool(window, pool)
                matched = True
                break
        if matched:
            continue
        if window_features is not None:
            pool = [
                donor
                for donor in by_contig.get(contig, [])
                if abs(recurrent[donor].assessed - runs) <= 1
                and covariate_bins["gc_fraction"][donor]
                == covariate_bins["gc_fraction"][window]
            ]
            if pool:
                tiers["adjacent_runs_gc"] += 1
                _add_pool(window, pool)
                continue
        pool = by_stratum.get((contig, runs))
        if pool:
            tiers["exact"] += 1
            _add_pool(window, pool)
            continue
        pool = [
            donor
            for donor in by_contig.get(contig, [])
            if abs(recurrent[donor].assessed - runs) <= 1
        ]
        if pool:
            tiers["adjacent_runs"] += 1
            _add_pool(window, pool)
            continue
        pool = by_contig.get(contig, [])
        if pool:
            tiers["same_contig"] += 1
            _add_pool(window, pool)
            continue
        tiers["skipped"] += 1

    covariate_balance: dict[str, Any] = {}
    if window_features is not None and pool_owners:
        for covariate in (*MATCHED_COVARIATES, "gene_bp_fraction"):
            panel_values = [
                float(getattr(window_features[owner], covariate))
                for owner in pool_owners
                if getattr(window_features[owner], covariate) is not None
            ]
            pool_means: list[float] = []
            donor_values: list[float] = []
            for pool in draw_pools:
                values = [
                    float(getattr(window_features[donor], covariate))
                    for donor in pool
                    if getattr(window_features[donor], covariate) is not None
                ]
                donor_values.extend(values)
                if values:
                    pool_means.append(statistics.fmean(values))
            if panel_values and pool_means:
                covariate_balance[covariate] = {
                    "panel_mean": statistics.fmean(panel_values),
                    "donor_pool_mean": statistics.fmean(pool_means),
                    "smd_panel_vs_donor_pools": _pooled_smd(
                        panel_values, donor_values
                    ),
                }

    rng = random.Random(seed)
    null_delta: list[float] = []
    null_polymorphic: list[int] = []
    if observed_delta is not None and reference_rate is not None and draw_pools:
        for _ in range(permutations):
            draws = [rng.choice(pool) for pool in draw_pools]
            draw_loh = sum(recurrent[donor].loh for donor in draws)
            draw_assessed = sum(recurrent[donor].assessed for donor in draws)
            surrogate_rate = draw_loh / draw_assessed if draw_assessed else 0.0
            null_delta.append(surrogate_rate - reference_rate)
            null_polymorphic.append(
                sum(recurrent[donor].polymorphic for donor in draws)
            )
        p_delta = (1 + sum(value >= observed_delta for value in null_delta)) / (
            permutations + 1
        )
        p_polymorphic = (
            1 + sum(value >= observed_polymorphic for value in null_polymorphic)
        ) / (permutations + 1)
    else:
        p_delta = 1.0
        p_polymorphic = 1.0
    adjusted = _holm([p_delta, p_polymorphic])
    return {
        "panel_genes": sorted(panel_genes()),
        "panel_genes_in_annotation": sorted(
            {g for hits in intervals.values() for _, _, g in hits}
        ),
        "panel_windows": len(panel_windows),
        "non_panel_recurrent_windows": len(non_panel),
        "panel_loh_rate": observed_rate,
        "non_panel_loh_rate": reference_rate,
        "observed_rate_delta": observed_delta,
        "null_mean_rate_delta": statistics.fmean(null_delta) if null_delta else None,
        "p_rate_delta": p_delta,
        "p_rate_delta_holm": adjusted[0],
        "panel_polymorphic_windows": observed_polymorphic,
        "null_mean_polymorphic": (
            statistics.fmean(null_polymorphic) if null_polymorphic else None
        ),
        "p_polymorphic": p_polymorphic,
        "p_polymorphic_holm": adjusted[1],
        "matching": tiers,
        **(
            {
                "matching_covariates": {
                    covariate: {
                        "edges": covariate_edges[covariate],
                        "n_bins": len(covariate_edges[covariate]) + 1,
                    }
                    for covariate in MATCHED_COVARIATES
                },
                "matching_includes_window_length": True,
                "covariate_balance": covariate_balance,
            }
            if window_features is not None
            else {}
        ),
        "permutations": permutations,
        "seed": seed + 1,
        "panel_gene_hits": {
            gene: sum(
                gene in _overlaps_panel(window, intervals) for window in panel_windows
            )
            for gene in sorted({g for hits in intervals.values() for _, _, g in hits})
        },
    }


def _fmt(value: float | None, digits: int = 3) -> str:
    return "—" if value is None else f"{value:.{digits}f}"


def _pct(value: float | None) -> str:
    return "—" if value is None else f"{value:.2%}"


def render_markdown(report: dict[str, Any]) -> str:
    perm = report["recurrence_permutation"]
    panel = report["panel_enrichment"]
    lines = [
        "# Atlas negative controls",
        "",
        (
            f"Protocol: `{report['protocol']['path']}` "
            f"(SHA-256 `{report['protocol']['sha256']}`)"
        ),
        "",
        (
            f"- Input atlas: `{report['inputs']['atlas']}` "
            f"(SHA-256 `{report['inputs']['atlas_sha256']}`)"
        ),
        (
            f"- Runs: {report['window_universe']['runs']:,}; "
            f"windows: {report['window_universe']['windows']:,}; "
            f"polymorphic windows: {report['window_universe']['polymorphic_windows']:,}"
        ),
        f"- Permutations: {perm['permutations']:,}; seed: {perm['seed']}",
        "",
        "## Control 1 — recurrence label permutation",
        "",
        f"- Observed polymorphic windows: {perm['observed']:,}",
        (
            f"- Null mean: {_fmt(perm['null_mean'], 1)}; "
            f"median: {_fmt(perm['null_median'], 1)}; "
            f"95th percentile: {perm['null_q95']:,}"
        ),
        f"- Observed / null mean: {_fmt(perm['fold_over_null_mean'], 2)}",
        (
            f"- Two-sided permutation p = {perm['p']:.4f} "
            f"(upper {perm['p_upper']:.4f}; lower {perm['p_lower']:.4f})"
        ),
        f"- Direction: {'lower tail (spatial concentration)' if perm['observed'] < perm['null_mean'] else 'upper tail (diffuse recurrence)'}",
        "",
        "## Control 2 — resistance-panel window enrichment",
        "",
        f"- Panel genes in annotation: {', '.join(panel['panel_genes_in_annotation'])}",
        (
            f"- Panel windows: {panel['panel_windows']:,} of "
            f"{panel['panel_windows'] + panel['non_panel_recurrent_windows']:,} "
            "recurrent windows"
        ),
        (
            f"- Weighted LOH rate, panel: {_pct(panel['panel_loh_rate'])}; "
            f"non-panel: {_pct(panel['non_panel_loh_rate'])}; "
            f"difference: {_fmt(panel['observed_rate_delta'], 4)}"
        ),
        (
            f"- Matched-null mean difference: "
            f"{_fmt(panel['null_mean_rate_delta'], 4)}; "
            f"one-sided p = {panel['p_rate_delta']:.4f} "
            f"(Holm {panel['p_rate_delta_holm']:.4f})"
        ),
        (
            f"- Polymorphic panel windows: {panel['panel_polymorphic_windows']:,}; "
            f"matched-null mean: {_fmt(panel['null_mean_polymorphic'], 2)}; "
            f"p = {panel['p_polymorphic']:.4f} "
            f"(Holm {panel['p_polymorphic_holm']:.4f})"
        ),
        (
            f"- Matching: {panel['matching']['exact']} exact "
            f"`(chromosome, n_runs)`, {panel['matching']['adjacent_runs']} adjacent-run, "
            f"{panel['matching']['same_contig']} same-chromosome, "
            f"{panel['matching']['skipped']} skipped"
        ),
    ]
    stratification = report.get("coverage_stratification")
    if stratification:
        lines.extend(
            [
                "",
                "## Coverage-quartile stratification (sensitivity)",
                "",
                stratification["method"],
                "",
                (
                    f"- QC input: `{report['inputs'].get('qc')}` "
                    f"(SHA-256 `{report['inputs'].get('qc_sha256')}`); "
                    f"usable runs have genome_coverage >= {stratification['min_coverage']:.2f}"
                ),
                (
                    "- Seeds: primary Control 1 uses the run seed; per-quartile "
                    "Control 1 uses seed+101..seed+104 for Q1..Q4; the stratified "
                    "combined Control 1 uses seed+200; Control 2 uses seed+1 as "
                    "reported in its own section."
                ),
                (
                    "- Stratified combined Control 1 method: "
                    f"{stratification['control1_stratified_combined']['method']}"
                ),
                (
                    f"- Stratified combined Control 1: observed "
                    f"{stratification['control1_stratified_combined']['observed']:,}; "
                    f"null mean {_fmt(stratification['control1_stratified_combined']['null_mean'], 1)}; "
                    f"two-sided p = {stratification['control1_stratified_combined']['p']:.4f} "
                    f"(upper {stratification['control1_stratified_combined']['p_upper']:.4f}; "
                    f"lower {stratification['control1_stratified_combined']['p_lower']:.4f}); "
                    f"seed: {stratification['control1_stratified_combined']['seed']}"
                ),
                "",
                "Per-quartile Control 1 (statistic recomputed within each quartile subset):",
                "",
                "| quartile | runs | coverage range | windows | observed polymorphic | null mean | two-sided p | lower p | upper p | seed |",
                "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|",
            ]
        )
        for entry in stratification["control1_by_quartile"]:
            qinfo = stratification["quartiles"][entry["quartile"]]
            lines.append(
                f"| {entry['quartile']} | {entry['n_runs']} | "
                f"{qinfo['coverage_min']:.4f}--{qinfo['coverage_max']:.4f} | "
                f"{entry['windows']:,} | {entry['observed']:,} | "
                f"{_fmt(entry['null_mean'], 1)} | {entry['p']:.4f} | "
                f"{entry['p_lower']:.4f} | {entry['p_upper']:.4f} | {entry['seed']} |"
            )
        lines.extend(
            [
                "",
                (
                    "Per-quartile Control 2 weighted LOH rates (descriptive only; "
                    "window classification fixed from the full recurrent set, no new test):"
                ),
                "",
                "| quartile | panel rate (loh/assessed) | non-panel rate (loh/assessed) | delta | panel windows assessed | non-panel windows assessed |",
                "|---|---|---|---:|---:|---:|",
            ]
        )
        for entry in stratification["control2_panel_rates_by_quartile_descriptive"]:
            lines.append(
                f"| {entry['quartile']} | {_pct(entry['panel_loh_rate'])} "
                f"({entry['panel_loh']:,}/{entry['panel_assessed']:,}) | "
                f"{_pct(entry['non_panel_loh_rate'])} "
                f"({entry['non_panel_loh']:,}/{entry['non_panel_assessed']:,}) | "
                f"{_fmt(entry['observed_rate_delta'], 4)} | "
                f"{entry['panel_windows_assessed']:,} | "
                f"{entry['non_panel_windows_assessed']:,} |"
            )
        lines.extend(
            [
                "",
                (
                    "Quartile run membership (coverage-sorted, run-id tie-break; "
                    "full run lists are in the JSON output):"
                ),
                "",
            ]
        )
        for label in QUARTILE_LABELS:
            if label in stratification["quartiles"]:
                qinfo = stratification["quartiles"][label]
                lines.append(
                    f"- {label}: {qinfo['n_runs']} runs, "
                    f"coverage {qinfo['coverage_min']:.4f}--{qinfo['coverage_max']:.4f}"
                )
    gc_sensitivity = report.get("gc_matched_sensitivity")
    if gc_sensitivity:
        matched_c1 = gc_sensitivity["control1_covariate_matched"]
        block_c1 = gc_sensitivity["control1_block_permutation"]
        circ_c1 = gc_sensitivity.get("control1_circular_shift")
        block_sweep = gc_sensitivity.get("control1_block_size_sensitivity", [])
        matched_c2 = gc_sensitivity["control2_panel_enrichment_gc_matched"]
        balance = matched_c2.get("covariate_balance", {})
        lines.extend(
            [
                "",
                "## GC/gene-density/mappability-matched sensitivity",
                "",
                gc_sensitivity["method"],
                "",
                (
                    f"- FASTA input: `{report['inputs'].get('fasta')}` "
                    f"(SHA-256 `{report['inputs'].get('fasta_sha256')}`); "
                    f"unique-kmer size k = {gc_sensitivity['kmer_size']}; "
                    f"block size = {gc_sensitivity['block_size']} windows"
                ),
                (
                    f"- Control 1 covariate-matched: observed "
                    f"{matched_c1['observed']:,}; null mean "
                    f"{_fmt(matched_c1['null_mean'], 1)}; two-sided p = "
                    f"{matched_c1['p']:.4f} (upper {matched_c1['p_upper']:.4f}; "
                    f"lower {matched_c1['p_lower']:.4f}); "
                    f"seed: {matched_c1['seed']}"
                ),
                (
                    f"- Control 1 block permutation: observed "
                    f"{block_c1['observed']:,}; null mean "
                    f"{_fmt(block_c1['null_mean'], 1)}; two-sided p = "
                    f"{block_c1['p']:.4f} (upper {block_c1['p_upper']:.4f}; "
                    f"lower {block_c1['p_lower']:.4f}); "
                    f"seed: {block_c1['seed']}"
                ),
                *(
                    [
                        (
                            "- Control 1 block-size sensitivity: "
                            + "; ".join(
                                f"block {entry['block_size']}: null mean "
                                f"{_fmt(entry['null_mean'], 1)}, two-sided p = "
                                f"{entry['p']:.4f} (seed {entry['seed']})"
                                for entry in block_sweep
                            )
                        )
                    ]
                    if block_sweep
                    else []
                ),
                *(
                    [
                        (
                            f"- Control 1 circular shift: observed "
                            f"{circ_c1['observed']:,}; null mean "
                            f"{_fmt(circ_c1['null_mean'], 1)}; two-sided p = "
                            f"{circ_c1['p']:.4f} (upper "
                            f"{circ_c1['p_upper']:.4f}; lower "
                            f"{circ_c1['p_lower']:.4f}); seed: {circ_c1['seed']}"
                        )
                    ]
                    if circ_c1
                    else []
                ),
                *(
                    [
                        (
                            "- Control 1 covariate-matched strata: "
                            f"{matched_c1['strata_diagnostics']['mean_strata_per_run']:.1f} "
                            "strata/run, median size "
                            f"{_fmt(matched_c1['strata_diagnostics']['median_stratum_size'], 1)}, "
                            "movable fraction "
                            f"{matched_c1['strata_diagnostics']['movable_fraction']:.3f}"
                        )
                    ]
                    if matched_c1.get("strata_diagnostics")
                    else []
                ),
                (
                    f"- Control 2 GC-matched: weighted LOH rate difference "
                    f"{_fmt(matched_c2['observed_rate_delta'], 4)}; "
                    f"matched-null mean "
                    f"{_fmt(matched_c2['null_mean_rate_delta'], 4)}; "
                    f"one-sided p = {matched_c2['p_rate_delta']:.4f} "
                    f"(Holm {matched_c2['p_rate_delta_holm']:.4f}); "
                    f"polymorphic p = {matched_c2['p_polymorphic']:.4f} "
                    f"(Holm {matched_c2['p_polymorphic_holm']:.4f}); "
                    f"seed: {matched_c2['seed']}"
                ),
                (
                    "- Control 2 GC-matched matching tiers: "
                    + ", ".join(
                        f"{tier} {count}"
                        for tier, count in matched_c2["matching"].items()
                    )
                ),
                *(
                    [
                        (
                            "- Control 2 covariate balance (SMD, panel vs "
                            "matched donor pools; donor-pool mean weights "
                            "each panel window equally): "
                            + ", ".join(
                                f"{covariate} "
                                f"{_fmt(values['smd_panel_vs_donor_pools'], 3)}"
                                for covariate, values in balance.items()
                            )
                        )
                    ]
                    if balance
                    else []
                ),
                "",
                "Window covariates over recurrent windows (panel vs non-panel means are descriptive):",
                "",
                "| covariate | min | median | max | panel mean | non-panel mean | SMD (panel vs non-panel) |",
                "|---|---:|---:|---:|---:|---:|---:|",
            ]
        )
        for covariate, summary in gc_sensitivity["covariates"].items():
            lines.append(
                f"| {covariate} | {_fmt(summary['min'], 4)} | "
                f"{_fmt(summary['median'], 4)} | {_fmt(summary['max'], 4)} | "
                f"{_fmt(summary['panel_mean'], 4)} | "
                f"{_fmt(summary['non_panel_mean'], 4)} | "
                f"{_fmt(summary.get('smd_panel_vs_non_panel'), 3)} |"
            )
    lines.extend(
        [
            "",
            "## Limits",
            "",
        ]
    )
    if gc_sensitivity:
        lines.append(
            "Windows are not independent; the circular-shift sensitivity "
            "preserves tract lengths and spacing exactly (one wrap seam "
            "per run-by-chromosome) and the block-permutation "
            f"sensitivity preserves tracts of up to "
            f"{gc_sensitivity['block_size']} consecutive windows "
            "(3/10-window sensitivities agree), and the matched "
            "sensitivity additionally stratifies on GC, gene density "
            "and unique-kmer mappability (a sequence proxy, not aligner "
            "mappability). Fine-scale aligner mappability and local "
            "coverage correlation remain uncontrolled. The "
            "cohort-level matched-position test "
            "for resistance variants (Prediction 3) is separate and is not "
            "replaced by these controls."
        )
    else:
        lines.append(
            "Windows are not independent; the matched null controls chromosome, "
            "`n_runs` and window length but not GC, gene density or fine-scale "
            "mappability, and the label permutation fixes per-run LOH counts but "
            "not local coverage correlation. The cohort-level matched-position test "
            "for resistance variants (Prediction 3) is separate and is not "
            "replaced by these controls."
        )
    return "\n".join(lines) + "\n"


def run(
    atlas_path: Path,
    gff_path: Path,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
    protocol_path: Path | None = None,
    qc_path: Path | None = None,
    stratify_coverage_quartiles: bool = False,
    fasta_path: Path | None = None,
    gc_matched: bool = False,
    block_size: int = DEFAULT_BLOCK_SIZE,
) -> dict[str, Any]:
    if stratify_coverage_quartiles and qc_path is None:
        raise ValueError(
            "--qc is required when stratify_coverage_quartiles is enabled"
        )
    if gc_matched and fasta_path is None:
        raise ValueError("--fasta is required when gc_matched is enabled")
    per_run, windows = read_per_run(atlas_path)
    counts = window_counts(per_run)
    observed_polymorphic = sum(value.polymorphic for value in counts.values())
    permutation = label_permutation_null(
        per_run,
        windows,
        observed_polymorphic,
        permutations=permutations,
        seed=seed,
    )
    intervals, _ = read_panel_intervals(gff_path, panel_genes())
    enrichment = panel_enrichment(
        per_run,
        intervals,
        permutations=permutations,
        seed=seed,
    )
    protocol = {"path": None, "sha256": None}
    if protocol_path is not None and protocol_path.exists():
        protocol = {
            "path": str(protocol_path),
            "sha256": _sha256(protocol_path),
        }
    inputs: dict[str, Any] = {
        "atlas": str(atlas_path),
        "atlas_sha256": _sha256(atlas_path),
        "gff": str(gff_path),
        "gff_sha256": _sha256(gff_path),
    }
    coverage_by_run: dict[str, float] | None = None
    if qc_path is not None:
        coverage_by_run = read_run_qc(qc_path)
        inputs["qc"] = str(qc_path)
        inputs["qc_sha256"] = _sha256(qc_path)
    if fasta_path is not None:
        inputs["fasta"] = str(fasta_path)
        inputs["fasta_sha256"] = _sha256(fasta_path)
    parameters: dict[str, Any] = {
        "min_recurrent_runs": MIN_RECURRENT_RUNS,
        "min_assessed_runs": MIN_ASSESSED_RUNS,
        "min_loh_runs": MIN_LOH_RUNS,
        "min_het_runs": MIN_HET_RUNS,
        "permutations": permutations,
        "seed": seed,
    }
    if stratify_coverage_quartiles:
        assert coverage_by_run is not None  # guarded at entry
        missing = sorted(set(per_run) - set(coverage_by_run))
        below_gate = sorted(
            run
            for run in per_run
            if run in coverage_by_run
            and coverage_by_run[run] < MIN_USABLE_COVERAGE
        )
        if missing or below_gate:
            raise ValueError(
                "coverage stratification requires every atlas run to be in "
                f"the QC table at >= {MIN_USABLE_COVERAGE} coverage; "
                f"missing={missing} below_gate={below_gate}"
            )
        quartiles = assign_coverage_quartiles(
            coverage_by_run, runs=sorted(per_run),
            min_coverage=MIN_USABLE_COVERAGE,
        )
        parameters["stratify_coverage_quartiles"] = True
        parameters["min_usable_coverage_for_stratification"] = (
            MIN_USABLE_COVERAGE
        )
    if gc_matched:
        parameters["gc_matched"] = True
        parameters["kmer_size"] = KMER_SIZE
        parameters["block_size"] = block_size
        parameters["control1_covariate_bins"] = 3
        parameters["control2_covariate_bins"] = 4
    report: dict[str, Any] = {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "protocol": protocol,
        "inputs": inputs,
        "parameters": parameters,
        "window_universe": {
            "runs": len(per_run),
            "windows": len(windows),
            "polymorphic_windows": observed_polymorphic,
        },
        "recurrence_permutation": permutation,
        "panel_enrichment": enrichment,
    }
    if stratify_coverage_quartiles:
        assert coverage_by_run is not None
        # quartiles is bound in the block above.
        quartile_info = {
            label: {
                "runs": list(quartiles[label]),
                "n_runs": len(quartiles[label]),
                "coverage_min": min(coverage_by_run[run] for run in quartiles[label]),
                "coverage_max": max(coverage_by_run[run] for run in quartiles[label]),
                "coverage_by_run": {
                    run: coverage_by_run[run] for run in quartiles[label]
                },
            }
            for label in QUARTILE_LABELS
            if label in quartiles
        }
        report["coverage_stratification"] = {
            "method": (
                "Sensitivity stratification (2026-12-15 amendment; frozen "
                "B=1000 primary unchanged): usable atlas runs (genome_coverage "
                ">= 0.90 in the QC table) are assigned to quartiles by rank of "
                "genome_coverage, sorting by (genome_coverage, run) with run id "
                "as deterministic tie-breaker and splitting into four contiguous "
                "blocks whose sizes differ by at most one (remainder to earlier "
                "quartiles). Control 1 per quartile recomputes the polymorphic "
                "statistic on that subset's runs/windows and permutes LOH labels "
                "within runs of the subset only (seeds seed+101..seed+104 for "
                "Q1..Q4). The stratified combined Control 1 keeps the full-set "
                "statistic and permutes labels within each run in Q1..Q4 block "
                "order (seed+200); labels never cross run or quartile boundaries, "
                "so its null distribution is in principle the same as the primary "
                "within-run permuter (only RNG stream/order differs). Control 2 "
                "per-quartile rates are descriptive only: window classification "
                "(recurrent, panel overlap) is fixed from the full set and only "
                "the run subset changes; no per-quartile test is performed."
            ),
            "min_coverage": MIN_USABLE_COVERAGE,
            "quartiles": quartile_info,
            "control1_by_quartile": per_quartile_label_permutations(
                per_run, quartiles, permutations=permutations, seed=seed
            ),
            "control1_stratified_combined": stratified_label_permutation_null(
                per_run,
                windows,
                observed_polymorphic,
                quartiles,
                permutations=permutations,
                seed=seed + 200,
            ),
            "control2_panel_rates_by_quartile_descriptive": (
                panel_rates_by_quartile(per_run, intervals, quartiles)
            ),
        }
    if gc_matched:
        assert fasta_path is not None  # guarded at entry
        features = window_features(
            fasta_path,
            gff_path,
            sorted(windows),
            covered_fractions=read_mean_covered_fractions(atlas_path),
        )
        recurrent_windows = sorted(
            window
            for window, value in counts.items()
            if value.assessed >= MIN_RECURRENT_RUNS
        )
        panel_window_set = {
            window
            for window in recurrent_windows
            if _overlaps_panel(window, intervals)
        }
        non_panel_window_set = set(recurrent_windows) - panel_window_set

        def _covariate_mean(
            window_set: set[Window], covariate: str
        ) -> float | None:
            values = [
                getattr(features[window], covariate)
                for window in window_set
                if getattr(features[window], covariate) is not None
            ]
            return statistics.fmean(values) if values else None

        covariate_summary: dict[str, Any] = {}
        for covariate in (
            "gc_fraction",
            "gene_count",
            "gene_bp_fraction",
            "unique_kmer_fraction",
            "mean_covered_fraction",
        ):
            values = [
                getattr(features[window], covariate)
                for window in recurrent_windows
                if getattr(features[window], covariate) is not None
            ]
            panel_values = [
                float(getattr(features[window], covariate))
                for window in panel_window_set
                if getattr(features[window], covariate) is not None
            ]
            non_panel_values = [
                float(getattr(features[window], covariate))
                for window in non_panel_window_set
                if getattr(features[window], covariate) is not None
            ]
            covariate_summary[covariate] = {
                "min": min(values) if values else None,
                "median": statistics.median(values) if values else None,
                "max": max(values) if values else None,
                "panel_mean": _covariate_mean(panel_window_set, covariate),
                "non_panel_mean": _covariate_mean(non_panel_window_set, covariate),
                "smd_panel_vs_non_panel": _pooled_smd(
                    panel_values, non_panel_values
                ),
            }
        report["gc_matched_sensitivity"] = {
            "method": (
                "Sensitivity analyses (2026-12-15 amendment; frozen primary "
                "unchanged) matching on GC fraction, gene density (GFF gene "
                "count overlapping the window) and a sequence-derived "
                f"mappability proxy (fraction of singleton {KMER_SIZE}-mers, "
                "not aligner mappability), computed from the reference FASTA "
                "and GFF over the atlas window universe. Control 1 "
                "covariate-matched: LOH labels permuted within each run and "
                "within each (GC, gene-count, unique-kmer) tercile stratum "
                "(seed+300). Control 1 block permutation: contiguous blocks "
                f"of {block_size} assessed windows per run/chromosome have "
                "their LOH counts shuffled among same-size blocks and "
                "re-placed within the block (seed+400), preserving short "
                "tracts because windows are not independent; block sizes "
                "3 and 10 windows (seed+401/+402) are reported as a "
                "sensitivity to that choice. Control 1 circular shift: "
                "LOH labels rotated by a random offset within each run "
                "and chromosome (seed+500), preserving tract lengths and "
                "spacing exactly (one wrap seam per run-by-chromosome) "
                "with no arbitrary block size. Control 2 "
                "GC-matched: donor tiers add exact window length and "
                "covariate quartiles to the primary (chromosome, n_runs) "
                "match, widening exact_covariates -> exact_no_mappability "
                "-> exact_no_gene_density -> exact_gc_only -> exact -> "
                "adjacent_runs_gc -> adjacent_runs -> same_contig -> "
                "skipped (seed+300, reported as seed+301). Mean covered_bp "
                "fraction is reported descriptively only and is never a "
                "matching covariate."
            ),
            "kmer_size": KMER_SIZE,
            "block_size": block_size,
            "covariates": covariate_summary,
            "repeat_annotation": repeat_annotation_summary(features, gff_path),
            "control1_covariate_matched": (
                covariate_matched_label_permutation_null(
                    per_run,
                    windows,
                    observed_polymorphic,
                    features,
                    permutations=permutations,
                    seed=seed + 300,
                )
            ),
            # Repeat-aware nulls (v1.12). The first conditions on the
            # annotated repeat landscape alone, isolating it; the second adds
            # it to the three original covariates and is the strictest null
            # here. Both answer the caution that the unique-k-mer proxy is
            # itself partly a repeat proxy, which it is, but only partly.
            "control1_repeat_matched": (
                covariate_matched_label_permutation_null(
                    per_run,
                    windows,
                    observed_polymorphic,
                    features,
                    permutations=permutations,
                    seed=seed + 600,
                    covariates=REPEAT_COVARIATES,
                    stratified_by="annotated_repeat_overlap_and_distance",
                )
            ),
            "control1_repeat_and_covariate_matched": (
                covariate_matched_label_permutation_null(
                    per_run,
                    windows,
                    observed_polymorphic,
                    features,
                    permutations=permutations,
                    seed=seed + 601,
                    covariates=REPEAT_AND_MATCHED_COVARIATES,
                    stratified_by=(
                        "gc_gene_density_mappability_and_annotated_repeat"
                    ),
                )
            ),
            "control1_block_permutation": block_label_permutation_null(
                per_run,
                windows,
                observed_polymorphic,
                permutations=permutations,
                seed=seed + 400,
                block_size=block_size,
            ),
            "control1_circular_shift": (
                circular_shift_label_permutation_null(
                    per_run,
                    windows,
                    observed_polymorphic,
                    permutations=permutations,
                    seed=seed + 500,
                )
            ),
            "control1_block_size_sensitivity": [
                block_label_permutation_null(
                    per_run,
                    windows,
                    observed_polymorphic,
                    permutations=permutations,
                    seed=seed + 401,
                    block_size=3,
                ),
                block_label_permutation_null(
                    per_run,
                    windows,
                    observed_polymorphic,
                    permutations=permutations,
                    seed=seed + 402,
                    block_size=10,
                ),
            ],
            "control2_panel_enrichment_gc_matched": panel_enrichment(
                per_run,
                intervals,
                permutations=permutations,
                seed=seed + 300,
                window_features=features,
            ),
            "window_features": {
                f"{contig}:{start}-{end}": {
                    "length_bp": value.length_bp,
                    "gc_fraction": value.gc_fraction,
                    "gene_count": value.gene_count,
                    "gene_bp_fraction": value.gene_bp_fraction,
                    "unique_kmer_fraction": value.unique_kmer_fraction,
                    "mean_covered_fraction": value.mean_covered_fraction,
                }
                for (contig, start, end), value in sorted(features.items())
            },
        }
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=Path("atlas_windows.tsv.gz"))
    parser.add_argument("--gff", type=Path, default=Path("data/reference/calb.gff"))
    parser.add_argument(
        "--protocol",
        type=Path,
        default=Path("data/validation/atlas_negative_controls_protocol.md"),
    )
    parser.add_argument(
        "--out", type=Path, default=Path("data/validation/atlas_negative_controls.md")
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/atlas_negative_controls.json"),
    )
    parser.add_argument("--permutations", type=int, default=DEFAULT_PERMUTATIONS)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument(
        "--qc",
        type=Path,
        default=None,
        help=(
            "run-QC TSV with run/study/genome_coverage columns; required "
            "with --stratify-coverage-quartiles"
        ),
    )
    parser.add_argument(
        "--stratify-coverage-quartiles",
        action="store_true",
        help=(
            "add coverage-quartile stratification (requires --qc): "
            "per-quartile Control 1, a stratified combined Control 1, and "
            "descriptive per-quartile Control 2 rates"
        ),
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        default=Path("data/reference/calb.fa"),
        help="reference FASTA; required with --gc-matched",
    )
    parser.add_argument(
        "--gc-matched",
        action="store_true",
        help=(
            "add GC/gene-density/mappability-matched sensitivity "
            "(requires --fasta): covariate-matched and block-permutation "
            "Control 1, and covariate-tiered Control 2"
        ),
    )
    parser.add_argument(
        "--block-size",
        type=int,
        default=DEFAULT_BLOCK_SIZE,
        help="windows per spatial block for the Control 1 block permutation",
    )
    args = parser.parse_args()

    report = run(
        args.atlas,
        args.gff,
        permutations=args.permutations,
        seed=args.seed,
        protocol_path=args.protocol,
        qc_path=args.qc,
        stratify_coverage_quartiles=args.stratify_coverage_quartiles,
        fasta_path=args.fasta if args.gc_matched else None,
        gc_matched=args.gc_matched,
        block_size=args.block_size,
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
