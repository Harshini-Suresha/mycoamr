"""Manuscript figures in Bioinformatics house style.

    python examples/make_bioinformatics_figures.py [--outdir manuscript/figures]

House conventions, read from two Genome Analysis papers in Volume 42 Issue 12
(see ``docs/bioinformatics_house_style.md``):

- Figure 1 is a pipeline overview schematic.
- Panels are labelled lowercase ``(a)``, ``(b)``, ``(c)``, set bold at the
  top-left of each panel, not as a title prefix.
- Captions carry a short declarative title sentence, then the detail.
- Named competitors appear explicitly.

Writes ``fig1_workflow`` .. ``fig5_loh`` as PNG (350 dpi) and PDF.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 110,
})

INK = "#1b1b1b"
ACCENT = "#1f4e79"
WARN = "#9c2f2f"
MUTED = "#8a8a8a"

# Matplotlib stamps a /CreationDate into every PDF. Two runs over identical
# artifacts therefore produced byte-different PDFs whose only difference was
# the clock, which defeats checking a figure against the one a reader
# regenerates. Suppressing it makes the PDFs reproducible; the PNGs already
# were.
PDF_METADATA = {"CreationDate": None}


def panel(ax, letter: str, dx: float = -0.085, dy: float = 1.06) -> None:
    """House panel label: bold lowercase in parentheses, top-left, outside."""
    ax.text(dx, dy, f"({letter})", transform=ax.transAxes,
            fontsize=10, fontweight="bold", va="top", ha="left", color=INK)


# ---------------------------------------------------------------- Figure 1
def figure1_workflow(outdir: Path) -> None:
    """Pipeline overview, the house opener."""
    fig, ax = plt.subplots(figsize=(7.1, 2.5))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 40)
    ax.axis("off")

    stages = [
        ("(1)", "VCF with\nallelic depth", 10.5),
        ("(2)", "Beta-binomial\ngenotype posterior", 30.0),
        ("(3)", "Genome-wide LOH\nHMM (10 kb)", 49.5),
        ("(4)", "Read-backed phase\n+ measured prior", 69.0),
        ("(5)", "FungAMR match\nby substitution", 88.5),
    ]
    half = 8.6
    for num, label, x in stages:
        ax.add_patch(mpatches.FancyBboxPatch(
            (x - half, 24.5), 2 * half, 11,
            boxstyle="round,pad=0.28,rounding_size=1.1",
            facecolor="#eef3f8", edgecolor=ACCENT, linewidth=1.0))
        ax.text(x, 33.0, num, ha="center", va="center",
                fontsize=7.4, fontweight="bold", color=ACCENT)
        ax.text(x, 28.8, label, ha="center", va="center",
                fontsize=7.2, color=INK, linespacing=1.35)

    for x, _ in zip([19.4, 38.9, 58.4, 77.9], range(4), strict=True):
        ax.annotate("", xy=(x + 2.3, 30), xytext=(x, 30),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.0))

    ax.add_patch(mpatches.FancyBboxPatch(
        (26, 6.5), 48, 9.5,
        boxstyle="round,pad=0.35,rounding_size=1.1",
        facecolor="#fdf2f2", edgecolor=WARN, linewidth=1.3))
    ax.text(50, 13.2, "(6)", ha="center", va="center",
            fontsize=7.4, fontweight="bold", color=WARN)
    ax.text(50, 9.6, "P(no wild-type copy), with calibrated uncertainty",
            ha="center", va="center", fontsize=8.0, color=INK)

    for x in (30.0, 49.5, 69.0):
        ax.annotate("", xy=(50 + (x - 50) * 0.42, 16.4), xytext=(x, 24.1),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.9,
                                    connectionstyle="arc3,rad=0.10"))

    fig.tight_layout()
    fig.savefig(outdir / "fig1_workflow.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    fig.savefig(outdir / "fig1_workflow.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig1_workflow")


# ---------------------------------------------------------------- Figure 3
def figure3_phase(outdir: Path, val: Path) -> None:
    """Measured trans asymptote, and its held-out predictive value."""
    counts = json.loads((val / "phase_law" / "counts.json").read_text())
    held = json.loads((val / "phase_law" / "phase_law_heldout.json").read_text())

    steps = sorted({int(s) for iso in counts.values() for s in iso})
    obs = []
    for s in steps:
        c = sum(counts[i][str(s)][0] for i in counts if str(s) in counts[i])
        t = sum(counts[i][str(s)][1] for i in counts if str(s) in counts[i])
        obs.append(t / (c + t) if (c + t) else math.nan)

    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.8),
                             gridspec_kw={"width_ratios": [3, 2]})

    ax = axes[0]
    ax.plot(steps, obs, "o", ms=3.4, color=INK, label="observed", zorder=3)
    A, tau = 0.097, 2.26
    ax.plot(steps, [A * (1 - math.exp(-s / tau)) for s in steps], "-",
            color=ACCENT, lw=1.6, label=f"measured asymptote ({A})")
    flat = held["per_isolate"][0]["flat_rate"]
    ax.axhline(flat, color="#2e7d32", lw=1.3, ls="--",
               label=f"fitted constant ({flat:.3f})")
    ax.axhline(0.5, color=WARN, lw=1.3, ls=":",
               label="published model (0.5)")
    ax.set_xlabel("separation (heterozygous-site steps)")
    ax.set_ylabel("P(trans)")
    ax.set_ylim(0, 0.56)
    ax.legend(frameon=False, loc="upper left", handlelength=1.7)
    panel(ax, "a")

    ax = axes[1]
    pooled = held["pooled_negll_per_pair"]
    names = ["published\n(0.5)", "fitted\nconstant", "measured\nasymptote"]
    vals = [pooled["assumed"], pooled["flat_fitted"], pooled["measured"]]
    bars = ax.bar(names, vals, color=[WARN, "#2e7d32", ACCENT], width=0.62)
    for b, v in zip(bars, vals, strict=True):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.012, f"{v:.4f}",
                ha="center", fontsize=7.4, color=INK)
    ax.set_ylabel("held-out negative log-likelihood\nper pair (lower better)")
    ax.set_ylim(0, 0.80)
    panel(ax, "b", dx=-0.13)

    fig.tight_layout()
    fig.savefig(outdir / "fig3_phase.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    fig.savefig(outdir / "fig3_phase.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig3_phase")


# ---------------------------------------------------------------- Figure 4
def figure4_disagreement(outdir: Path, val: Path) -> None:
    """Scale of disagreement between the two representations."""
    scaled = json.loads((val / "missed_calls_benchmark_scaled.json").read_text())
    rows = scaled["per_isolate"]

    # Single-column float: panels stack, so each keeps the full column width.
    fig, axes = plt.subplots(2, 1, figsize=(3.35, 3.35))

    ax = axes[0]
    rates = sorted(r["gt_vs_map_disagreements"] / r["n_measured"]
                   for r in rows if r["n_measured"])
    ax.hist(rates, bins=18, color=ACCENT, edgecolor="white", linewidth=0.6)
    med = rates[len(rates) // 2]
    ax.axvline(med, color=WARN, lw=1.4, ls="--", label=f"median {med:.4f}")
    ax.set_xlabel("per-isolate GT vs posterior-MAP disagreement rate")
    ax.set_ylabel("isolates")
    ax.legend(frameon=False, loc="upper right")
    # Narrow stacked panels: the default offset puts the letter on the ticks.
    panel(ax, "a", dx=-0.2, dy=1.12)

    ax = axes[1]
    # Thousands: six-digit ticks do not fit a single column.
    xs = [r["n_measured"] / 1000 for r in rows]
    ys = [r["gt_vs_map_disagreements"] / r["n_measured"] for r in rows]
    ax.scatter(xs, ys, s=15, color=ACCENT, alpha=0.75, edgecolor="none")
    ax.axhline(scaled["totals"]["gt_vs_map_disagreements"]
               / scaled["totals"]["n_measured"],
               color=WARN, lw=1.3, ls="--", label="pooled 0.0422")
    ax.set_xlabel("measured sites per isolate (thousands)")
    ax.set_ylabel("disagreement rate")
    ax.legend(frameon=False, loc="upper right")
    panel(ax, "b", dx=-0.2, dy=1.12)

    fig.tight_layout()
    fig.savefig(outdir / "fig4_disagreement.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    fig.savefig(outdir / "fig4_disagreement.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig4_disagreement")



# ---------------------------------------------------------------- Figure 2
def figure2_calibration(outdir: Path, val: Path) -> None:
    """Calibration of the genotype posterior and of the LOH model."""
    cal = json.loads((val / "zygosity_posterior_calibration.json").read_text())
    sbc = json.loads((val / "hmm_sbc.json").read_text())
    ws = cal["synthetic"]["well_specified"]

    fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.5))

    ax = axes[0]
    rel = [b for b in ws["reliability_beta_binomial"] if b["n"] >= 3]
    ax.plot([0.5, 1], [0.5, 1], ls="--", lw=0.9, color=MUTED, zorder=1)
    # Wilson intervals: most bins hold a handful of points and would otherwise
    # read as miscalibration when they carry almost no weight.
    xs, ys, lo, hi, sizes = [], [], [], [], []
    for b in rel:
        n, acc = b["n"], b["accuracy"]
        z = 1.96
        den = 1 + z * z / n
        centre = (acc + z * z / (2 * n)) / den
        half = z * math.sqrt(acc * (1 - acc) / n + z * z / (4 * n * n)) / den
        xs.append(b["mean_confidence"])
        ys.append(acc)
        lo.append(max(0.0, centre - half - (centre - acc)))
        hi.append(min(1.0, centre + half - (centre - acc)))
        sizes.append(min(70, 6 + n / 60))
    ax.errorbar(xs, ys,
                yerr=[[y - a for y, a in zip(ys, lo, strict=True)],
                      [b - y for y, b in zip(ys, hi, strict=True)]],
                fmt="none", ecolor=MUTED, elinewidth=0.8, capsize=1.6, zorder=2)
    ax.scatter(xs, ys, s=sizes, color=ACCENT, alpha=0.85,
               edgecolor="none", zorder=3)
    ax.set_xlabel("mean predicted confidence")
    ax.set_ylabel("observed accuracy")
    ax.set_xlim(0.45, 1.02)
    ax.set_ylim(0, 1.05)
    panel(ax, "a")

    ax = axes[1]
    depths = [d for d in ("10", "30", "60", "100", "200") if d in ws]
    eces = [ws[d]["beta_binomial"]["ece"] for d in depths]
    ax.plot([int(d) for d in depths], eces, "o-", color=ACCENT, ms=4, lw=1.3)
    ax.set_xlabel("sequencing depth")
    ax.set_ylabel("expected calibration error")
    ax.set_xscale("log")
    ax.set_xticks([10, 30, 60, 100, 200])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_ylim(0, max(eces) * 1.25)
    panel(ax, "b")

    ax = axes[2]
    bins = sbc["pit_histogram_10_bins"]
    xs = [i + 0.5 for i in range(len(bins))]
    ax.bar(xs, bins, width=0.85, color=ACCENT, edgecolor="white", linewidth=0.6)
    ax.axhline(sum(bins) / len(bins), color=WARN, lw=1.3, ls="--",
               label="uniform expectation")
    ax.set_xlabel("randomized PIT decile")
    ax.set_ylabel("windows")
    ax.set_ylim(0, max(bins) * 1.22)
    ax.set_xticks([0.5, 5, 9.5])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.legend(frameon=False, loc="upper center", fontsize=7)
    panel(ax, "c")

    fig.tight_layout()
    fig.savefig(outdir / "fig2_calibration.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    fig.savefig(outdir / "fig2_calibration.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig2_calibration")


# ---------------------------------------------------------------- Figure 5
def figure5_loh(outdir: Path, val: Path) -> None:
    """LOH concentration, and its robustness to window size."""
    win = json.loads(
        (val / "window_sensitivity" / "window_size_sensitivity.json").read_text()
    )
    # Single-column float: panels stack, so each keeps the full column width.
    fig, axes = plt.subplots(2, 1, figsize=(3.35, 3.35))

    # The 10 kb scale is the native one; its primary lives in the artifact the
    # sensitivity record names, and is read from there rather than restated.
    native = json.loads((val / "atlas_negative_controls_A10k.json").read_text())

    def primary_of(scale: str) -> dict:
        if scale == "10000":
            return native["recurrence_permutation"]
        return win["scales"][scale]["primary"]

    scales = sorted(win["scales"], key=int)
    labels, obs, nulls = [], [], []
    for s in scales:
        pr = primary_of(s)
        labels.append(f"{int(s) // 1000} kb")
        obs.append(pr["observed"])
        nulls.append(pr["null_mean"])

    ax = axes[0]
    x = range(len(labels))
    ax.bar([i - 0.19 for i in x], nulls, width=0.36, color=MUTED,
           label="permutation null (mean)")
    ax.bar([i + 0.19 for i in x], obs, width=0.36, color=ACCENT,
           label="observed")
    ax.set_xticks(list(x))
    ax.set_xticklabels(labels)
    ax.set_ylabel("polymorphic windows")
    ax.set_xlabel("window size")
    ax.legend(frameon=False, loc="upper right", fontsize=7.5)
    # Narrow stacked panels: the default offset puts the letter on the ticks.
    panel(ax, "a", dx=-0.2, dy=1.12)

    ax = axes[1]
    folds = [o / n for o, n in zip(obs, nulls, strict=True)]
    ax.plot(list(x), folds, "o-", color=ACCENT, ms=5, lw=1.4)
    ax.axhline(1.0, color=MUTED, ls="--", lw=0.9)
    # The P value is identical at all three scales, so it is stated once
    # rather than repeated over every point, which does not fit one column.
    for i, f in enumerate(folds):
        align = "left" if i == 0 else "right" if i == len(folds) - 1 else "center"
        ax.annotate(f"{f:.3f}", (i, f), textcoords="offset points",
                    xytext=(0, 9), ha=align, fontsize=7.2, color=INK)
    ax.text(0.5, 0.06, "P = 0.0002 at every scale", transform=ax.transAxes,
            ha="center", fontsize=7.2, color=INK)
    ax.set_xticks(list(x))
    ax.set_xticklabels(labels)
    ax.set_ylabel("observed / null (fold)")
    ax.set_xlabel("window size")
    ax.set_ylim(0, 1.25)
    panel(ax, "b", dx=-0.2, dy=1.12)

    fig.tight_layout()
    fig.savefig(outdir / "fig5_loh.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    fig.savefig(outdir / "fig5_loh.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig5_loh")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=Path("manuscript/figures"))
    ap.add_argument("--validation", type=Path, default=Path("data/validation"))
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    figure1_workflow(a.outdir)
    figure2_calibration(a.outdir, a.validation)
    figure3_phase(a.outdir, a.validation)
    figure4_disagreement(a.outdir, a.validation)
    figure5_loh(a.outdir, a.validation)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
