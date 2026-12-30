r"""Manuscript figures in Bioinformatics house style.

    python examples/make_bioinformatics_figures.py [--outdir manuscript/figures]

House conventions, read from two Genome Analysis papers in Volume 42 Issue 12
(see ``docs/bioinformatics_house_style.md``):

- Figure 1 is a pipeline overview schematic.
- Panels are labelled **uppercase** ``(A)``, ``(B)``, ``(C)``, set bold above
  the top-left of each panel, not as a title prefix. An earlier version of
  this file claimed lowercase was read from the published papers. It was not:
  the house-style notes carry no figure section, and the one paper whose
  captions could actually be read (ABAQS, btag832) labels its panels "(A-D)"
  and is cited in text as "Fig. 2A-D". The convention is corrected here to
  what was verified.
- Captions carry a short declarative title sentence, then the detail.
- Named competitors appear explicitly.

Figure widths are the template's own, measured by compiling the real
documentclass and reading back ``\the\columnwidth`` and ``\the\textwidth``
rather than guessing: 244.6937 pt and 506.45905 pt, which at TeX's 72.27 pt to
the inch are 3.386 in and 7.008 in. Building at any other width makes
``width=\textwidth`` rescale the figure, and a rescaled figure's 9 pt text no
longer arrives at 9 pt -- which is the real reason figures built at different
widths do not look like each other on the page.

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

#: The template's own widths, in inches. See the module docstring: these were
#: measured from the compiled documentclass, not taken from the guidelines.
COL_W = 244.6937 / 72.27
FULL_W = 506.45905 / 72.27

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


#: Gap between the top of an axes and its panel letter, in figure fractions.
PANEL_PAD = 0.012


def label_panels(fig, axes, letters: str) -> None:
    """Place bold ``(A)``, ``(B)`` ... above the top-left of each axes.

    Two earlier attempts got this wrong, so it is worth saying what works.
    The original placed the letter at a fixed negative offset in *axes*
    coordinates, hand-tuned per call site; because that offset is a fraction
    of each panel's own width, the same number meant different distances in a
    7-inch two-panel figure and a 3.4-inch stacked one, and in both
    single-column figures the letter was printed on top of the y-axis label.
    The second attempt measured each axes' tight bounding box and placed the
    letter just above it, which still collided.

    This uses a left-aligned axes title, which matplotlib lays out above the
    axes as part of the normal layout pass, so it cannot overlap the y-axis
    label whatever that label says. ``check_no_overlap`` below verifies it
    rather than trusting it.
    """
    for ax, letter in zip(axes, letters, strict=True):
        ax.set_title(f"({letter})", loc="left", fontsize=10,
                     fontweight="bold", color=INK, pad=6.0)


def check_png_margins(path) -> None:
    """Fail if ink touches the edge of the saved PNG, i.e. something was cut.

    Figure 4's x-axis label was 45 characters at 9 pt in a 3.386-inch column
    and reached the reader as "...disagreement r", clipped at the right edge
    of the committed PNG and PDF.

    An earlier version of this guard tested whether an artist fell outside the
    figure canvas. That was the wrong model and it raised on a figure that was
    fine: ``bbox_inches="tight"`` expands the saved image to include artists
    that sit outside the canvas, so being outside it is normal and is not the
    same as being cut. This instead reads the file that will actually ship and
    asks whether any ink touches its border, which is what clipping looks like.
    """
    from PIL import Image

    im = Image.open(path).convert("L")
    w, h = im.size
    px = im.load()
    edges = (
        [(x, 0) for x in range(w)] + [(x, h - 1) for x in range(w)]
        + [(0, y) for y in range(h)] + [(w - 1, y) for y in range(h)]
    )
    ink = [(x, y) for x, y in edges if px[x, y] < 250]
    if ink:
        raise AssertionError(
            f"{Path(path).name}: {len(ink)} non-white pixels on the "
            f"border, so something is clipped (first at {ink[0]})")


def check_no_overlap(fig) -> None:
    """Fail loudly if a panel letter overlaps the y-axis label beneath it.

    Two committed figures shipped with the letter printed over the label, and
    nothing caught it because nobody looked at the corner of a PNG. This makes
    the geometry an assertion instead of an assumption.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        title = ax.title
        label = ax.yaxis.label
        if not title.get_text() or not label.get_text():
            continue
        a = title.get_window_extent(renderer)
        b = label.get_window_extent(renderer)
        overlap = (a.x0 < b.x1 and b.x0 < a.x1
                   and a.y0 < b.y1 and b.y0 < a.y1)
        if overlap:
            raise AssertionError(
                f"panel letter {title.get_text()!r} overlaps y-axis label "
                f"{label.get_text()!r}: letter {a.bounds}, label {b.bounds}")


# ---------------------------------------------------------------- Figure 1
def figure1_workflow(outdir: Path) -> None:
    """Pipeline overview, the house opener."""
    fig, ax = plt.subplots(figsize=(FULL_W, 2.35))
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
    check_no_overlap(fig)
    fig.savefig(outdir / "fig1_workflow.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig1_workflow.png")
    check_no_overlap(fig)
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

    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 2.6),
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

    fig.tight_layout()
    label_panels(fig, axes.ravel(), "AB")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig3_phase.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig3_phase.png")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig3_phase.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig3_phase")


# ---------------------------------------------------------------- Figure 4
def figure4_disagreement(outdir: Path, val: Path) -> None:
    """Scale of disagreement between the two representations."""
    scaled = json.loads((val / "missed_calls_benchmark_scaled.json").read_text())
    rows = scaled["per_isolate"]

    # Single-column float: panels stack, so each keeps the full column width.
    fig, axes = plt.subplots(2, 1, figsize=(COL_W, 3.0))

    ax = axes[0]
    rates = sorted(r["gt_vs_map_disagreements"] / r["n_measured"]
                   for r in rows if r["n_measured"])
    ax.hist(rates, bins=18, color=ACCENT, edgecolor="white", linewidth=0.6)
    med = rates[len(rates) // 2]
    ax.axvline(med, color=WARN, lw=1.4, ls="--", label=f"median {med:.4f}")
    ax.set_xlabel("per-isolate GT vs posterior-MAP\ndisagreement rate")
    ax.set_ylabel("isolates")
    ax.legend(frameon=False, loc="upper right")
    # Narrow stacked panels: the default offset puts the letter on the ticks.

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

    fig.tight_layout()
    label_panels(fig, axes.ravel(), "AB")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig4_disagreement.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig4_disagreement.png")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig4_disagreement.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig4_disagreement")



# ---------------------------------------------------------------- Figure 2
def figure2_calibration(outdir: Path, val: Path) -> None:
    """Calibration of the genotype posterior and of the LOH model."""
    cal = json.loads((val / "zygosity_posterior_calibration.json").read_text())
    sbc = json.loads((val / "hmm_sbc.json").read_text())
    ws = cal["synthetic"]["well_specified"]

    fig, axes = plt.subplots(1, 3, figsize=(FULL_W, 2.35))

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

    fig.tight_layout()
    label_panels(fig, axes.ravel(), "ABC")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig2_calibration.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig2_calibration.png")
    check_no_overlap(fig)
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
    fig, axes = plt.subplots(2, 1, figsize=(COL_W, 3.0))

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

    fig.tight_layout()
    label_panels(fig, axes.ravel(), "AB")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig5_loh.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig5_loh.png")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig5_loh.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig5_loh")


# ---------------------------------------------------------------- Figure 6
def figure6_architecture(outdir: Path) -> None:
    """Software architecture: the package's modules and what flows between.

    Drawn in the idiom of the workflow schematics this journal publishes, as
    observed in a rendered figure rather than assumed: numbered stages with a
    small sentence-case description above each, pale filled boxes for
    components, thin arrows for flow, no heavy borders, and the whole thing
    laid out across the full text width in two rows.

    The module names are the real ones under ``src/mycoamr``; nothing here is
    an idealised architecture that the code does not have.
    """
    fig, ax = plt.subplots(figsize=(FULL_W, 3.05))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 46)
    ax.axis("off")

    def stage(x, y, label):
        ax.text(x, y, label, fontsize=6.4, color=MUTED, va="bottom",
                ha="left", linespacing=1.3)

    def box(x, y, w, h, title, body, *, face="#eef3f8", edge=ACCENT, lw=0.9):
        ax.add_patch(mpatches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.0",
            facecolor=face, edgecolor=edge, linewidth=lw))
        ax.text(x + w / 2, y + h - 1.6, title, ha="center", va="top",
                fontsize=6.6, fontweight="bold", color=edge)
        ax.text(x + w / 2, y + h - 4.2, body, ha="center", va="top",
                fontsize=6.0, color=INK, linespacing=1.3)

    def arrow(x1, y1, x2, y2, rad=0.0):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.9,
                                    connectionstyle=f"arc3,rad={rad}"))

    # --- top row: evidence in, variants resolved, resistance matched
    stage(1, 41.5, "(1) evidence in")
    box(1, 27, 20, 13, "inputs",
        "VCF with AD\nBAM (optional)\ncoverage BED\ndeclared ploidy",
        face="#f7f7f7", edge=MUTED)

    stage(26, 41.5, "(2) parse and place variants")
    box(26, 27, 20, 13, "variants/",
        "vcf  ·  consequence\ncoverage", face="#eef3f8")

    stage(51, 41.5, "(3) match to catalogued resistance")
    box(51, 27, 22, 13, "databases/  ·  annotate/",
        "fungamr  ·  cgd\nnotation  ·  match\npanels/", face="#eef3f8")

    box(78, 27, 21, 13, "signed confidence",
        "resistance vs\nsensitivity, per\nsubstitution",
        face="#f7f7f7", edge=MUTED)

    arrow(21.5, 33.5, 25.5, 33.5)
    arrow(46.5, 33.5, 50.5, 33.5)
    arrow(73.5, 33.5, 77.5, 33.5)

    # --- the contribution, emphasised: zygosity
    stage(14, 22.3,
          "(4) the quantity this paper adds: is any wild-type copy left?")
    ax.add_patch(mpatches.FancyBboxPatch(
        (1, 2.5), 62, 17.0, boxstyle="round,pad=0.3,rounding_size=1.2",
        facecolor="#fdf7f2", edgecolor=WARN, linewidth=1.2))
    ax.text(2.6, 17.6, "zygosity/", fontsize=6.8, fontweight="bold",
            color=WARN, va="top")

    inner = [
        ("posterior", "genotype from\nallelic depth"),
        ("hmm  ·  loh", "tracts of lost\nheterozygosity"),
        ("phase", "read-backed,\nwhere a BAM is"),
        ("calibrate", "measured trans\nprior, per genome"),
    ]
    for i, (name, body) in enumerate(inner):
        x = 3.2 + i * 14.6
        box(x, 4.2, 13.2, 10.2, name, body, face="white", edge=ACCENT, lw=0.8)
        if i:
            arrow(x - 1.4, 9.3, x - 0.2, 9.3)

    arrow(6.5, 26.5, 6.5, 19.9)

    arrow(88.5, 26.5, 76.0, 16.8, rad=0.18)
    box(66, 4.2, 15, 12, "buffering",
        "P(no wild-type\ncopy), with\ncalibrated\nuncertainty",
        face="#fdf2f2", edge=WARN, lw=1.2)
    arrow(63.5, 10.2, 65.5, 10.2)

    stage(84, 17.2, "(5) aggregate\nand report")
    box(84, 4.2, 15, 12, "cohort/  ·  report/",
        "metrics  ·  stats\nenrichment\nrender\n\nCLI · Python · R",
        face="#eef3f8")
    arrow(81.5, 10.2, 83.5, 10.2)

    fig.tight_layout()
    check_no_overlap(fig)
    fig.savefig(outdir / "fig6_architecture.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig6_architecture.png")
    fig.savefig(outdir / "fig6_architecture.pdf", bbox_inches="tight",
                metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig6_architecture")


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
    figure6_architecture(a.outdir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
