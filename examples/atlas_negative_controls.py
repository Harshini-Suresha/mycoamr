"""Independent negative controls for the LOH atlas window claims.

Two controls are defined in
``data/validation/atlas_negative_controls_protocol.md`` and frozen before the
kernel-B continuation outputs are read:

1. a within-run label permutation for recurrently polymorphic windows;
2. a chromosome- and run-count-matched comparison of resistance-panel
   windows against non-panel windows.

The protocol file is hashed into the JSON output so a later run can be tied
to the rule it used.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import random
import statistics
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from mycoamr.panels import CANDIDA_ALBICANS, canonical_gene

SPECIES = "Candida albicans"
MIN_RECURRENT_RUNS = 5
MIN_ASSESSED_RUNS = 3
MIN_LOH_RUNS = 2
MIN_HET_RUNS = 2
DEFAULT_PERMUTATIONS = 1000
DEFAULT_SEED = 20261214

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
    n_windows = len(windows)
    assessed_counts = [0] * n_windows
    loh_counts = [0] * n_windows
    run_info: list[tuple[list[int], list[int], int]] = []
    for run in sorted(per_run):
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
) -> dict[str, Any]:
    """Compare recurrent panel windows with matched non-panel windows."""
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

    draw_pools: list[list[Window]] = []
    tiers = {"exact": 0, "adjacent_runs": 0, "same_contig": 0, "skipped": 0}
    for window in panel_windows:
        contig, _, _ = window
        runs = recurrent[window].assessed
        pool = by_stratum.get((contig, runs))
        if pool:
            tiers["exact"] += 1
            draw_pools.append(pool)
            continue
        pool = [
            donor
            for donor in by_contig.get(contig, [])
            if abs(recurrent[donor].assessed - runs) <= 1
        ]
        if pool:
            tiers["adjacent_runs"] += 1
            draw_pools.append(pool)
            continue
        pool = by_contig.get(contig, [])
        if pool:
            tiers["same_contig"] += 1
            draw_pools.append(pool)
            continue
        tiers["skipped"] += 1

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
        "",
        "## Limits",
        "",
        (
            "Windows are not independent; the matched null controls chromosome, "
            "`n_runs` and window length but not GC, gene density or fine-scale "
            "mappability, and the label permutation fixes per-run LOH counts but "
            "not local coverage correlation. The cohort-level matched-position test "
            "for resistance variants (Prediction 3) is separate and is not "
            "replaced by these controls."
        ),
    ]
    return "\n".join(lines) + "\n"


def run(
    atlas_path: Path,
    gff_path: Path,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
    protocol_path: Path | None = None,
) -> dict[str, Any]:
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
    return {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "protocol": protocol,
        "inputs": {
            "atlas": str(atlas_path),
            "atlas_sha256": _sha256(atlas_path),
            "gff": str(gff_path),
            "gff_sha256": _sha256(gff_path),
        },
        "parameters": {
            "min_recurrent_runs": MIN_RECURRENT_RUNS,
            "min_assessed_runs": MIN_ASSESSED_RUNS,
            "min_loh_runs": MIN_LOH_RUNS,
            "min_het_runs": MIN_HET_RUNS,
            "permutations": permutations,
            "seed": seed,
        },
        "window_universe": {
            "runs": len(per_run),
            "windows": len(windows),
            "polymorphic_windows": observed_polymorphic,
        },
        "recurrence_permutation": permutation,
        "panel_enrichment": enrichment,
    }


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
    args = parser.parse_args()

    report = run(
        args.atlas,
        args.gff,
        permutations=args.permutations,
        seed=args.seed,
        protocol_path=args.protocol,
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
