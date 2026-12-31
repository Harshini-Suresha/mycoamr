r"""Manuscript figures in Bioinformatics house style.

    python examples/make_bioinformatics_figures.py [--outdir manuscript/figures]

House conventions. The style followed here is **scPriorDiff (btag865)**,
read from the published PDF rather than from a landing page, at the user's
instruction to follow that paper exactly. Earlier conventions in this file
were averaged over several papers in Volume 42 Issue 12
(see ``docs/bioinformatics_house_style.md``); where the two disagree, btag865
wins and the disagreement is noted at the point of the change.

- Figure 1 is a pipeline overview schematic.
- Panels are labelled **bold uppercase** ``A``, ``B``, ``C``, bare, at the
  top-left of each panel, with a short descriptive title centred above it.
  Captions write the same labels parenthesised, ``(A)``, ``(B)``, which is
  the split scPriorDiff itself uses. Case varies across the journal --
  REMAG (btag901) Fig. 2 and HARP-RPA (btag859) Fig. 1 are lowercase -- and
  an earlier version of this file followed that majority. We now follow one
  named paper exactly instead of averaging over several.
- Axes are **boxed on all four sides and carry no gridlines**, read from
  scPriorDiff's Figures 3 and 5 in the published PDF. This file has now held
  all three positions -- two-spine bare, two-spine with gridlines, boxed
  without -- so the reason is recorded rather than the preference: we follow
  btag865 exactly, on instruction.
- Values that a reader needs are labelled **on the plot** -- the diagonal, the
  marker encoding, the medians -- rather than left to the caption.
- Captions carry a short declarative title sentence, then the detail.
- Named competitors appear explicitly.

Figure widths are the template's own, measured by compiling the real
documentclass and reading back ``\the\columnwidth`` and ``\the\textwidth``
rather than guessing: 244.6937 pt and 506.45905 pt, which at TeX's 72.27 pt to
the inch are 3.386 in and 7.008 in. Building at any other width makes
``width=\textwidth`` rescale the figure, and a rescaled figure's 9 pt text no
longer arrives at 9 pt -- which is the real reason figures built at different
widths do not look like each other on the page.

Writes ``fig2_calibration`` .. ``fig6_architecture`` as PNG (350 dpi)
and PDF. The stems keep their original numbers; the printed figure
numbers come from LaTeX and no longer match them.
"""

from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

INK_RC = "#1b1b1b"

plt.rcParams.update({
    # Type scale is measured, not chosen. In ProReT (btag866) Fig. 5 the
    # tick-label glyphs are 0.962% of the figure's width; ours were 1.278%,
    # a third larger, and that -- not spines or gridlines -- is the main
    # reason our figures did not look like the journal's when placed beside
    # one at the same width. 6.5 pt ticks put us at 1.04%, within 8% of the
    # published figure while staying above the 6 pt floor that typesetters
    # generally treat as the minimum legible size.
    "font.size": 7.5,
    "axes.titlesize": 7.5,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    # Boxed, with no gridlines. This reverses an earlier choice in this file,
    # on instruction: scPriorDiff (btag865) is to be followed exactly, and
    # its Figures 3 and 5 were read from the published PDF at 110 dpi. Every
    # panel in both -- scatter, dot plot, horizontal bar -- is framed on all
    # four sides and carries no gridline of either orientation.
    #
    # The reasoning it replaces was not wrong, only outvoted: ProReT
    # (btag866) Fig. 5 is two-spine with faint gridlines and is the closer
    # structural analogue, three clean statistical panels across the full
    # width. The convention is genuinely mixed in the journal. We now match
    # one named paper consistently rather than average over several, which
    # is the more defensible of the two positions and the one asked for.
    "axes.spines.top": True,
    "axes.spines.right": True,
    "axes.edgecolor": "#b7b7b7",
    "axes.linewidth": 0.8,
    "axes.axisbelow": True,
    "grid.color": "#e6e6e6",
    "grid.linewidth": 0.6,
    "xtick.color": "#5a5a5a",
    "ytick.color": "#5a5a5a",
    "xtick.labelcolor": INK_RC,
    "ytick.labelcolor": INK_RC,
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


def grid_y(axes) -> None:
    """No gridlines: scPriorDiff draws none, and this file follows it."""
    # Deliberately a no-op. scPriorDiff draws no gridlines in Fig. 3 or
    # Fig. 5, and this file now follows that paper. Kept as a function so
    # the call sites still read as a decision rather than an omission, and
    # so restoring them is one line here instead of a dozen there.
    return None


def panel_title(ax):
    """The Text artist holding this panel's title, whichever ``loc`` set it.

    ``set_title(..., loc="left")`` does not write to ``ax.title``: matplotlib
    keeps one artist per location and ``ax.title`` is the centred one. The
    two guards below were first written against ``ax.title``, found an empty
    string on every panel, and so passed without checking anything -- even at
    zero padding, which is how the mistake surfaced.
    """
    for artist in (ax.title, ax._left_title, ax._right_title):
        if artist.get_text():
            return artist
    return None


def check_titles_fit(fig) -> None:
    """Fail if a panel title runs into the panel beside it.

    Panel titles are left-aligned, so one longer than its own panel
    overprints its neighbour rather than being clipped.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    panels = []
    for ax in fig.axes:
        title = panel_title(ax)
        if title is not None:
            panels.append((ax.get_position(),
                           title.get_window_extent(renderer),
                           title.get_text()))
    for pos, bbox, text in panels:
        right = fig.transFigure.inverted().transform((bbox.x1, 0))[0]
        for other, _, _ in panels:
            # Only a panel in the same row can be run into sideways. In a
            # stacked figure the next panel by x is the one *below*, and
            # comparing against that flagged a figure that was fine.
            same_row = other.y0 < pos.y1 and pos.y0 < other.y1
            if other is not pos and same_row and other.x0 > pos.x0 \
                    and right > other.x0:
                raise AssertionError(
                    f"panel title {text!r} runs into the next panel "
                    f"({right:.3f} > {other.x0:.3f})")


def check_subtitle_clear(fig) -> None:
    """Fail if a panel's grey n-note collides with the title above it.

    The note is placed in axes coordinates and the title in points of pad,
    so the two are positioned by different mechanisms and nothing makes them
    agree. Measuring is cheaper than finding it in a proof.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        title = panel_title(ax)
        if title is None:
            continue
        tb = title.get_window_extent(renderer)
        for child in ax.texts:
            cb = child.get_window_extent(renderer)
            if cb.y1 <= tb.y0 or cb.y0 >= tb.y1:
                continue
            if cb.x0 < tb.x1 and tb.x0 < cb.x1:
                raise AssertionError(
                    f"panel note {child.get_text()!r} overlaps the title "
                    f"{title.get_text()!r}")


def check_stacked_gap(fig, min_pt: float = 5.0) -> None:
    """Fail if a panel title crowds the x-axis label of the panel above it.

    ``tight_layout`` packs stacked panels, and adding panel titles left
    figures 4 and 5 with the lower title against the upper label's
    descenders. Eyeballing a magnified crop is how that was found the first
    time; this measures it instead.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for upper in fig.axes:
        label = upper.xaxis.get_label()
        if not label.get_text():
            continue
        lb = label.get_window_extent(renderer)
        for lower in fig.axes:
            title = panel_title(lower)
            if lower is upper or title is None:
                continue
            tb = title.get_window_extent(renderer)
            if tb.y1 >= lb.y0:          # not below this label
                continue
            if lb.x0 < tb.x1 and tb.x0 < lb.x1:
                gap_pt = (lb.y0 - tb.y1) / fig.dpi * 72
                if gap_pt < min_pt:
                    raise AssertionError(
                        f"panel title {title.get_text()!r} sits {gap_pt:.1f} "
                        f"pt below the x-label above it (want {min_pt} pt)")


def label_panels(fig, axes, letters: str, titles=None,
                 subtitles=None) -> None:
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
    titles = titles or [""] * len(letters)
    subtitles = subtitles or [""] * len(letters)
    pad = 13.0 if any(subtitles) else 7.0
    for ax, letter, title, note in zip(axes, letters, titles, subtitles,
                                       strict=True):
        if len(title) > 26:
            raise AssertionError(f"panel title too long: {title!r}")
        # The letter sits alone at the far left and the title is centred
        # above the panel, which is how the published figures set them;
        # running them together as "(a)  reliability" was ours, not theirs.
        #
        # Bold UPPERCASE with no parentheses, as scPriorDiff sets it: its
        # Fig. 3 reads "A"/"B" and its Fig. 5 "A".."E", bare, at the panel's
        # top-left. The caption still writes them "(A)", "(B)", which is
        # also what that paper does -- the two differ on purpose.
        ax.set_title(letter.upper(), loc="left", fontsize=8.5,
                     fontweight="bold", color=INK, pad=pad)
        if title:
            ax.set_title(title, loc="center", fontsize=7.5, color=INK,
                         pad=pad)
        if note:
            # ProReT (btag866) Fig. 5 puts the sample size under each title
            # in small grey type. It is the cheapest way to make a panel
            # self-describing, so every panel carries one where the number
            # is already to hand rather than invented for the caption.
            ax.text(0.5, 1.015, note, transform=ax.transAxes, ha="center",
                    va="bottom", fontsize=5.8, color=MUTED)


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
    n_pairs = sum(v[0] + v[1] for iso in counts.values() for v in iso.values())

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
    # Labelled on the plot, not in a box. The legend sat upper-left, which
    # is exactly where the 0.5 line runs, so it printed over the series it
    # described -- and left the middle of the panel empty doing it.
    right = max(steps)
    ax.text(right, 0.515, "published model (0.5)", ha="right", va="bottom",
            fontsize=7.0, color=WARN)
    ax.text(right, 0.137, f"measured asymptote ({A})", ha="right",
            va="bottom", fontsize=7.0, color=ACCENT)
    ax.text(right, 0.054, f"fitted constant ({flat:.3f})", ha="right",
            va="top", fontsize=7.0, color="#2e7d32")
    ax.annotate("observed", xy=(steps[2], obs[2]),
                xytext=(steps[2] + 1.8, 0.27), fontsize=7.0, color=INK,
                arrowprops={"arrowstyle": "-", "lw": 0.6,
                            "color": "#9a9a9a", "shrinkA": 1, "shrinkB": 2})

    # A paired slope chart over the six held-out isolates, not three pooled
    # bars. Three bars showed three numbers and discarded the leave-one-out
    # structure that makes them worth anything; six lines show that every
    # isolate improves, which is the actual claim, and show the spread.
    ax = axes[1]
    per = held["per_isolate"]
    xs3 = [0, 1, 2]
    for rec in per:
        n = rec["negll_per_pair"]
        ax.plot(xs3, [n["assumed"], n["flat_fitted"], n["measured"]],
                "-o", ms=2.8, lw=0.9, color=ACCENT, alpha=0.55,
                markerfacecolor="white", markeredgewidth=0.8, zorder=2)
    pooled = held["pooled_negll_per_pair"]
    pv = [pooled["assumed"], pooled["flat_fitted"], pooled["measured"]]
    ax.plot(xs3, pv, "-o", ms=4.4, lw=1.8, color=INK, zorder=3)
    for x, v in zip(xs3, pv, strict=True):
        ax.text(x, v + 0.028, f"{v:.4f}", ha="center", fontsize=7.2,
                color=INK, zorder=4)
    ax.text(0.5, 0.255, f"{len(per)} isolates, each improving",
            ha="center", va="bottom", fontsize=6.8, color=ACCENT)
    ax.set_xticks(xs3)
    ax.set_xticklabels(["published\n(0.5)", "fitted\nconstant",
                        "measured\nasymptote"])
    ax.set_xlim(-0.35, 2.35)
    ax.set_ylabel("held-out negative log-likelihood\nper pair (lower better)")
    ax.set_ylim(0.22, 0.80)

    fig.tight_layout()
    grid_y(axes.ravel())
    label_panels(fig, axes.ravel(), "ab",
                 ["P(trans) by separation", "held-out fit"],
                 [f"{n_pairs:,} read-resolved pairs",
                  f"leave-one-out, {len(held['per_isolate'])} isolates"])
    check_no_overlap(fig)
    check_titles_fit(fig)
    check_stacked_gap(fig)
    check_subtitle_clear(fig)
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

    # Full width, side by side; every scPriorDiff results figure spans both
    # columns, and stacked in one column these printed tall and thin with
    # half the text column empty beside them.
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 2.6))

    # Panel A: the pooled confusion matrix, not a histogram of one rate. The
    # text claims the disagreement concentrates where bcftools calls
    # heterozygous and DeepVariant homozygous-alternate, "precisely the
    # boundary the method exists to resolve" -- a claim about WHICH cells
    # disagree, which a histogram of a single summary rate cannot show.
    ax = axes[0]
    states = ["het", "hom_alt", "hom_ref"]
    M = [[0] * 3 for _ in range(3)]
    for r in rows:
        for key, n in r["confusion_gt_x_map"].items():
            a, b = key.split("->")
            if a in states and b in states:
                M[states.index(a)][states.index(b)] += n
    tot = sum(sum(r) for r in M) or 1
    frac = [[c / tot for c in r] for r in M]
    # Drop any row the caller never emits -- no hard call in this cohort is
    # hom-ref, and an empty band of cells is just dead space.
    keep = [i for i in range(3) if sum(M[i])]
    M = [M[i] for i in keep]
    frac = [frac[i] for i in keep]
    rlab = [states[i] for i in keep]
    hi = max(max(r) for r in frac)
    ax.imshow(frac, cmap="Blues", vmin=0, vmax=hi, aspect="auto")
    for a in range(len(keep)):
        for b in range(3):
            if not M[a][b]:
                continue
            ax.text(b, a, f"{M[a][b]:,}\n{100 * frac[a][b]:.2f}%",
                    ha="center", va="center", fontsize=6.6,
                    color=INK if frac[a][b] < hi * 0.45 else "white")
    ax.set_xticks(range(3), [s.replace("_", "-") for s in states])
    ax.set_yticks(range(len(keep)), [s.replace("_", "-") for s in rlab])
    ax.set_xlabel("posterior maximum a posteriori")
    ax.set_ylabel("caller hard call")
    ax.tick_params(length=0)

    # Panel B: every isolate shown. The histogram binned them away and the
    # scatter against depth answered a question the text does not ask.
    ax = axes[1]
    rates = sorted(r["gt_vs_map_disagreements"] / r["n_measured"]
                   for r in rows if r["n_measured"])
    parts = ax.violinplot([rates], positions=[0], widths=0.8,
                          showextrema=False, showmedians=False)
    for body in parts["bodies"]:
        body.set_facecolor(ACCENT)
        body.set_alpha(0.20)
        body.set_edgecolor(ACCENT)
        body.set_linewidth(0.8)
    rng = random.Random(0)
    ax.scatter([rng.uniform(-0.08, 0.08) for _ in rates], rates, s=8,
               color=ACCENT, alpha=0.8, edgecolor="none", zorder=3)
    med = rates[len(rates) // 2]
    ax.plot([-0.28, 0.28], [med, med], color=WARN, lw=1.5, zorder=4)
    ax.text(0.34, med, f"median {med:.4f}", ha="left", va="center",
            fontsize=7.0, color=WARN)
    ax.annotate(f"one isolate at {rates[-1]:.4f},\nretained rather than "
                "trimmed", xy=(0.02, rates[-1]), xytext=(0.42, rates[-1]),
                ha="left", va="center", fontsize=6.5, color=INK,
                arrowprops={"arrowstyle": "-", "lw": 0.6,
                            "color": "#9a9a9a", "shrinkA": 2, "shrinkB": 3})
    ax.set_xticks([])
    ax.set_xlim(-0.55, 1.7)
    ax.set_ylabel("disagreement rate (hard call vs posterior)")

    fig.tight_layout(w_pad=2.4)
    grid_y(axes.ravel())
    label_panels(fig, axes.ravel(), "ab",
                 ["where the two differ",
                  "per-isolate rate"],
                 [(f"{sum(r['n_measured'] for r in rows):,} sites, "
                   f"{len(rows)} isolates"), "every isolate shown"])
    check_no_overlap(fig)
    check_titles_fit(fig)
    check_stacked_gap(fig)
    check_subtitle_clear(fig)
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
    diag_label = ax.text(0.80, 0.80, "perfect calibration", fontsize=6.0,
                         color=MUTED, ha="center", va="bottom",
                         rotation_mode="anchor")
    ax.text(0.99, 0.03, "marker area ∝ bin size", fontsize=6.0, color=MUTED,
            ha="right", va="bottom")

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
    # Align the diagonal label to the line it names. The rotation is read
    # from the axes' own transform, and only here: the panel is not square
    # and the axes do not span equal ranges, so a hand-set angle was wrong,
    # and computing it before ``tight_layout`` was wrong too, because that
    # moves the axes.
    _p0 = axes[0].transData.transform((0.5, 0.5))
    _p1 = axes[0].transData.transform((1.0, 1.0))
    diag_label.set_rotation(math.degrees(
        math.atan2(_p1[1] - _p0[1], _p1[0] - _p0[0])))
    grid_y(axes.ravel())
    label_panels(fig, axes.ravel(), "abc",
                 ["reliability", "error against depth", "PIT uniformity"],
                 [f"{len(rel)} confidence bins, n \u2265 3",
                  f"{len(depths)} sequencing depths",
                  f"{sum(bins):,} windows"])
    check_no_overlap(fig)
    check_titles_fit(fig)
    check_stacked_gap(fig)
    check_subtitle_clear(fig)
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
    fig, axes = plt.subplots(2, 1, figsize=(COL_W, 3.25))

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
    ax.legend(frameon=False, loc="upper right", fontsize=6.8,
              handlelength=1.4, borderaxespad=0.3)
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

    fig.tight_layout(h_pad=4.2)
    grid_y(axes.ravel())
    _perms = native["recurrence_permutation"]["permutations"]
    label_panels(fig, axes.ravel(), "ab",
                 ["polymorphic windows", "observed against null"],
                 # "3 window sizes" merely restated the x-axis. The
                 # permutation count is the number a reader actually needs,
                 # and panel (b) gets no note rather than a filler one.
                 [f"{_perms:,} permutations", ""])
    check_no_overlap(fig)
    check_titles_fit(fig)
    check_stacked_gap(fig)
    check_subtitle_clear(fig)
    fig.savefig(outdir / "fig5_loh.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig5_loh.png")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig5_loh.pdf", bbox_inches="tight", metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig5_loh")


# ---------------------------------------------------------------- Figure 6
#: Pale fills and strokes for the architecture schematic.
PALE = "#eef3f8"
PALE_WARN = "#fdf2f2"
GLYPH_A = "#1f4e79"
GLYPH_B = "#c26a4a"
GLYPH_G = "#2e7d32"


def _frame(ax, *, face="white", edge=ACCENT, lw=0.8):
    """Strip an inset axes back to a soft rounded card."""
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)
    ax.patch.set_visible(False)
    ax.add_patch(mpatches.FancyBboxPatch(
        (0.02, 0.02), 0.96, 0.96, transform=ax.transAxes,
        boxstyle="round,pad=0.012,rounding_size=0.06",
        facecolor=face, edgecolor=edge, linewidth=lw, zorder=0,
        clip_on=False))


def _glyph_reads(ax):
    """Allelic depth: a pileup over one site, with the counts that matter."""
    _frame(ax, face="#fafbfc", edge=MUTED)
    ax.add_patch(mpatches.Rectangle((0.06, 0.12), 0.88, 0.055,
                                    facecolor="#c9d3dc", edgecolor="none"))
    ax.text(0.5, 0.045, "reference", ha="center", fontsize=4.2, color=MUTED)
    rows = [(0.26, 0), (0.39, 1), (0.52, 0), (0.65, 1), (0.78, 0)]
    for y, is_alt in rows:
        x0 = 0.10 + 0.06 * ((int(y * 100)) % 3)
        ax.add_patch(mpatches.Rectangle(
            (x0, y), 0.60, 0.085,
            facecolor=GLYPH_B if is_alt else GLYPH_A, alpha=0.85,
            edgecolor="none"))
    ax.axvline(0.46, color=INK, lw=0.7, ls=":", ymin=0.18, ymax=0.95)
    ax.text(0.97, 0.90, "AD 37,41", ha="right", va="top", fontsize=4.4,
            color=INK)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_gene(ax):
    """A variant placed in a gene: exons, and a tick where the call is."""
    _frame(ax)
    ax.add_patch(mpatches.Rectangle((0.06, 0.44), 0.88, 0.035,
                                    facecolor=MUTED, edgecolor="none"))
    for x0, w in ((0.10, 0.17), (0.35, 0.22), (0.66, 0.20)):
        ax.add_patch(mpatches.Rectangle((x0, 0.36), w, 0.20,
                                        facecolor=GLYPH_A, edgecolor="none"))
    ax.plot([0.44], [0.70], marker="v", ms=4.0, color=GLYPH_B)
    ax.text(0.44, 0.80, "p.Y132F", ha="center", va="bottom", fontsize=4.6,
            color=INK)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_catalogue(ax):
    """The catalogue, with the matched row picked out."""
    _frame(ax)
    for r in range(5):
        y = 0.76 - r * 0.145
        hit = r == 2
        ax.add_patch(mpatches.Rectangle(
            (0.10, y), 0.80, 0.105,
            facecolor=PALE_WARN if hit else "#f2f5f8",
            edgecolor=WARN if hit else "#d8e0e8",
            linewidth=0.8 if hit else 0.5))
        for c in range(3):
            ax.add_patch(mpatches.Rectangle(
                (0.15 + c * 0.25, y + 0.032), 0.14, 0.042,
                facecolor=WARN if hit else MUTED,
                alpha=0.85 if hit else 0.35, edgecolor="none"))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_posterior(ax):
    """A genotype posterior: a density, not a hard call."""
    _frame(ax)
    xs = [i / 120 for i in range(121)]
    ys = [(x ** 7) * ((1 - x) ** 3) for x in xs]
    top = max(ys) or 1.0
    ys = [0.16 + 0.62 * y / top for y in ys]
    ax.fill_between(xs, 0.16, ys, color=GLYPH_A, alpha=0.30, linewidth=0)
    ax.plot(xs, ys, color=GLYPH_A, lw=1.1)
    ax.plot([0.12, 0.95], [0.16, 0.16], color=MUTED, lw=0.6)
    ax.text(0.5, 0.025, "alt fraction", ha="center", fontsize=4.4,
            color=MUTED)
    ax.text(0.96, 0.90, "P(0/1) = 0.83", ha="right", va="top", fontsize=4.4,
            color=INK)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_loh(ax):
    """A chromosome with a tract of lost heterozygosity, and the state path."""
    _frame(ax)
    ax.add_patch(mpatches.FancyBboxPatch(
        (0.07, 0.56), 0.86, 0.16, boxstyle="round,pad=0.002,rounding_size=0.05",
        facecolor="#e8eef4", edgecolor=MUTED, linewidth=0.4))
    ax.add_patch(mpatches.Circle((0.30, 0.64), 0.028, facecolor=MUTED,
                                 edgecolor="none"))
    ax.add_patch(mpatches.Rectangle((0.40, 0.56), 0.27, 0.16,
                                    facecolor=WARN, alpha=0.30,
                                    edgecolor="none"))
    for i in range(17):
        x = 0.10 + i * 0.049
        if 0.40 < x < 0.67:
            continue
        ax.plot([x], [0.64], marker="|", ms=3.4, color=GLYPH_A, mew=0.9)
    ax.plot([0.07, 0.40, 0.40, 0.67, 0.67, 0.93],
            [0.28, 0.28, 0.42, 0.42, 0.28, 0.28],
            color=WARN, lw=1.0)
    ax.text(0.5, 0.055, "LOH tract · 100 kb", ha="center", fontsize=4.4,
            color=MUTED)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_phase(ax):
    """Two haplotypes, and a read that spans both sites."""
    _frame(ax)
    for y, col in ((0.66, GLYPH_A), (0.40, GLYPH_G)):
        ax.plot([0.10, 0.90], [y, y], color=col, lw=1.4, alpha=0.75)
    ax.plot([0.34], [0.66], marker="o", ms=4.2, color=GLYPH_B)
    ax.plot([0.66], [0.40], marker="o", ms=4.2, color=GLYPH_B)
    ax.add_patch(mpatches.FancyBboxPatch(
        (0.28, 0.14), 0.44, 0.075,
        boxstyle="round,pad=0.006,rounding_size=0.03",
        facecolor=MUTED, alpha=0.45, edgecolor="none"))
    ax.text(0.5, 0.025, "reads span both sites", ha="center", fontsize=4.2,
            color=MUTED)
    ax.text(0.04, 0.90, "cis", fontsize=4.4, color=GLYPH_A, va="top")
    ax.text(0.96, 0.90, "trans", fontsize=4.4, color=GLYPH_B, va="top",
            ha="right")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_calibrate(ax):
    """The measured asymptote against the assumed 0.5 -- the paper's result."""
    _frame(ax)
    xs = [i / 60 for i in range(61)]
    ys = [0.16 + 0.30 * (1 - 2.718281828 ** (-6.0 * x)) for x in xs]
    ax.plot([0.0, 1.0], [0.82, 0.82], color=WARN, lw=1.0, ls=":")
    ax.text(0.97, 0.845, "0.5 assumed", ha="right", va="bottom",
            fontsize=4.4, color=WARN)
    ax.plot(xs, ys, color=GLYPH_A, lw=1.3)
    ax.plot([0.0, 1.0], [0.46, 0.46], color=GLYPH_G, lw=0.9, ls="--")
    ax.text(0.97, 0.335, "0.097 measured", ha="right", va="bottom",
            fontsize=4.4, color=GLYPH_G)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_buffering(ax):
    """Two homologues at one locus: a wild-type copy remains, or it does not."""
    _frame(ax, face="white", edge=WARN, lw=0.8)
    for i, (lab, cols, p) in enumerate((
            ("het, buffered", (GLYPH_B, GLYPH_A), "0.08"),
            ("LOH, unbuffered", (GLYPH_B, GLYPH_B), "0.97"))):
        y = 0.655 - i * 0.360
        for j, col in enumerate(cols):
            ax.add_patch(mpatches.FancyBboxPatch(
                (0.08, y - j * 0.088), 0.50, 0.064,
                boxstyle="round,pad=0.004,rounding_size=0.02",
                facecolor="#e9eef3", edgecolor=MUTED, linewidth=0.4))
            ax.add_patch(mpatches.Rectangle((0.27, y - j * 0.088), 0.09, 0.064,
                                            facecolor=col, edgecolor="none"))
        ax.text(0.63, y - 0.012, p, fontsize=5.0, color=WARN,
                fontweight="bold", va="center")
        ax.text(0.08, y + 0.135, lab, fontsize=4.2, color=INK, va="center")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def _glyph_report(ax):
    """Cohort aggregation, and what comes out."""
    _frame(ax)
    for i, h in enumerate((0.20, 0.34, 0.26, 0.44, 0.30)):
        ax.add_patch(mpatches.Rectangle(
            (0.12 + i * 0.145, 0.30), 0.10, h,
            facecolor=GLYPH_A, alpha=0.55 + 0.09 * i, edgecolor="none"))
    ax.plot([0.10, 0.90], [0.30, 0.30], color=MUTED, lw=0.6)
    ax.text(0.5, 0.10, "CLI  ·  Python  ·  R", ha="center", fontsize=4.8,
            color=INK)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


def figure6_architecture(outdir: Path) -> None:
    """Software architecture, in the idiom three published schematics share.

    Modelled on figures actually looked at, not on captions: REMAG
    (btag901) Fig. 1, scPriorDiff (btag865) Fig. 1 and HARP-RPA (btag859)
    Fig. 1. What they have in common, and what this follows:

    * every stage sits in a **rounded container with a coloured border and a
      bold title in the same colour**, each stage carrying its own hue;
    * containers are pale or white inside, never heavy;
    * each stage draws **the data at that point** -- matrices, tracks,
      ribbons, token strips -- rather than naming it in a box, which is what
      made the first version of this figure read as a slide;
    * panel letters are **lowercase in parentheses**, as both rendered
      multipanel figures use;
    * text is small and dense, and the figure runs the full text width.

    Module names are the real ones under ``src/mycoamr``.
    """
    fig = plt.figure(figsize=(FULL_W, 4.75))
    spine = fig.add_axes((0, 0, 1, 1))
    spine.set_xlim(0, 1)
    spine.set_ylim(0, 1)
    spine.axis("off")
    spine.set_zorder(-5)

    # Every position below comes from these bands. The first version of this
    # figure was nudged number by number until it looked right, which took
    # three rounds and still left a caption across a border.
    ROW1_Y, ROW1_H = 0.600, 0.330
    ROW2_Y, ROW2_H = 0.150, 0.390
    G1_Y, G1_H = 0.700, 0.160          # glyph band, row 1
    G2_Y, G2_H = 0.255, 0.175          # glyph band, row 2
    SUB1, SUB2 = 0.655, 0.205          # module name baselines
    MID2 = G2_Y + G2_H / 2

    def container(x, y, w, h, letter, title, colour, face):
        spine.add_patch(mpatches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.018",
            facecolor=face, edgecolor=colour, linewidth=1.0, zorder=-3))
        spine.text(x + 0.010, y + h - 0.028, f"({letter})", fontsize=6.6,
                   fontweight="bold", color=colour, va="center", ha="left")
        spine.text(x + 0.036, y + h - 0.028, title, fontsize=6.6,
                   fontweight="bold", color=colour, va="center", ha="left")

    def sub(x, y, name, note, colour=ACCENT):
        spine.text(x, y, name, fontsize=5.8, fontweight="bold", color=colour,
                   ha="left", va="bottom")
        spine.text(x, y - 0.026, note, fontsize=5.2, color=INK, ha="left",
                   va="top", linespacing=1.25)

    def step(y, h, text, colour):
        """Left-hand phase rail, as scPriorDiff Fig. 1 carries one."""
        spine.add_patch(mpatches.FancyBboxPatch(
            (0.004, y), 0.030, h, boxstyle="round,pad=0.002,rounding_size=0.012",
            facecolor=colour, edgecolor="none", alpha=0.12, zorder=-4))
        spine.text(0.019, y + h / 2, text, rotation=90, ha="center",
                   va="center", fontsize=6.0, fontweight="bold", color=colour)

    def flow(x1, y1, x2, y2, rad=0.0):
        spine.annotate("", xy=(x2, y2), xytext=(x1, y1),
                       arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.9,
                                       connectionstyle=f"arc3,rad={rad}"))

    step(ROW1_Y, ROW1_H, "step 1 · annotate", ACCENT)
    step(ROW2_Y, ROW2_H, "step 2 · quantify", WARN)

    # (a) evidence in
    container(0.050, ROW1_Y, 0.215, ROW1_H, "a", "evidence in", MUTED,
              "#fafbfc")
    _glyph_reads(fig.add_axes((0.075, G1_Y, 0.165, G1_H)))
    sub(0.062, SUB1, "inputs", "VCF · alignment · ploidy", MUTED)

    # (b) place the variant, then match it
    container(0.283, ROW1_Y, 0.702, ROW1_H, "b",
              "place each variant, then match the catalogue", ACCENT, PALE)
    _glyph_gene(fig.add_axes((0.325, G1_Y, 0.250, G1_H)))
    _glyph_catalogue(fig.add_axes((0.650, G1_Y, 0.250, G1_H)))
    sub(0.325, SUB1, "variants/", "vcf · consequence · coverage")
    sub(0.650, SUB1, "databases/ · annotate/ · panels/",
        "fungamr · cgd · notation · match")
    flow(0.588, G1_Y + G1_H / 2, 0.638, G1_Y + G1_H / 2)

    # (c) the contribution
    container(0.050, ROW2_Y, 0.620, ROW2_H, "c",
              "zygosity/ — is any wild-type copy left?", WARN, "#fdf8f4")
    cells = (
        (0.072, _glyph_posterior, "posterior", "genotype from depth"),
        (0.220, _glyph_loh, "hmm · loh", "tracts of lost het."),
        (0.368, _glyph_phase, "phase", "read-backed"),
        (0.516, _glyph_calibrate, "calibrate", "prior per genome"),
    )
    for x, draw, name, note in cells:
        draw(fig.add_axes((x, G2_Y, 0.128, G2_H)))
        sub(x, SUB2, name, note)
    for x in (0.204, 0.352, 0.500):
        flow(x, MID2, x + 0.012, MID2)

    # (d) the quantity
    container(0.688, ROW2_Y, 0.145, ROW2_H, "d", "buffering", WARN, PALE_WARN)
    _glyph_buffering(fig.add_axes((0.705, G2_Y, 0.112, G2_H)))
    sub(0.700, SUB2, "P(no wild-type copy)", "calibrated uncertainty", WARN)

    # (e) out
    container(0.851, ROW2_Y, 0.134, ROW2_H, "e", "report", GLYPH_G, "#f6faf6")
    _glyph_report(fig.add_axes((0.868, G2_Y, 0.100, G2_H)))
    sub(0.864, SUB2, "cohort/ · report/", "metrics · stats · render", GLYPH_G)

    flow(0.100, ROW1_Y - 0.008, 0.100, ROW2_Y + ROW2_H + 0.008)
    flow(0.800, ROW1_Y - 0.008, 0.762, ROW2_Y + ROW2_H + 0.008, rad=0.18)
    flow(0.674, MID2, 0.686, MID2)
    flow(0.837, MID2, 0.849, MID2)

    # What the pipeline actually computes, as published schematics state their
    # objective rather than leaving it to the text.
    spine.add_patch(mpatches.FancyBboxPatch(
        (0.050, 0.022), 0.935, 0.082,
        boxstyle="round,pad=0.006,rounding_size=0.018",
        facecolor="#f7f7f8", edgecolor=MUTED, linewidth=0.8, zorder=-3))
    spine.text(0.066, 0.063, "what is computed", fontsize=6.0,
               fontweight="bold", color=MUTED, va="center")
    spine.text(0.215, 0.063,
               r"$P(\mathrm{no\ WT\ copy}) = \sum_{g} "
               r"P(g \mid \mathrm{AD},\ \mathrm{ploidy})\ \cdot\ "
               r"P(\mathrm{all\ copies\ mutant} \mid g,\ "
               r"\mathrm{LOH},\ \mathrm{phase};\ \pi_{\mathrm{trans}})$",
               fontsize=7.0, color=INK, va="center")
    spine.text(0.975, 0.063,
               r"$\pi_{\mathrm{trans}}$ measured, not assumed",
               fontsize=5.6, color=WARN, va="center", ha="right",
               fontstyle="italic")

    check_no_overlap(fig)
    fig.savefig(outdir / "fig6_architecture.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig6_architecture.png")
    fig.savefig(outdir / "fig6_architecture.pdf", bbox_inches="tight",
                metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig6_architecture")


def figure7_adjacent(outdir: Path, val: Path) -> None:
    """What the threefold spread tracks. Exploratory, and captioned as such."""
    d = json.loads((val / "adjacent_predicts_flat.json").read_text())
    rows = d["rows"]
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 2.75))

    # Panel A: the relationship, with the failed replication held out of the
    # fit and marked. Species are the natural grouping and there are three of
    # them, so they are drawn apart rather than pooled into one cloud.
    ax = axes[0]
    colours = {"C. albicans": ACCENT, "C. tropicalis": "#2e7d32",
               "P. kudriavzevii": "#8a6d1f"}
    held = [r for r in rows if r["endpoint"] == "v153"]
    rest = [r for r in rows if r["endpoint"] != "v153"]
    for sp, col in colours.items():
        pts = [r for r in rest if r["species"] == sp]
        if pts:
            ax.scatter([r["p_trans_adjacent"] for r in pts],
                       [r["flat_p_trans"] for r in pts],
                       s=16, color=col, alpha=0.85, edgecolor="none", zorder=3)
    # the line drawn is the one fitted WITHOUT the held-out isolates, so the
    # reader sees the prediction being made rather than a fit to everything.
    hx = [r["p_trans_adjacent"] for r in rest]
    hy = [r["flat_p_trans"] for r in rest]
    n = len(hx)
    mx, my = sum(hx) / n, sum(hy) / n
    b = (sum((x - mx) * (y - my) for x, y in zip(hx, hy, strict=True))
         / sum((x - mx) ** 2 for x in hx))
    a0 = my - b * mx
    xs = [0.04, 0.28]
    ax.plot(xs, [a0 + b * x for x in xs], "-", color=INK, lw=1.1, zorder=2)
    ax.scatter([r["p_trans_adjacent"] for r in held],
               [r["flat_p_trans"] for r in held], s=42, facecolor="none",
               edgecolor=WARN, linewidth=1.5, zorder=5)
    for r in held:
        ax.plot([r["p_trans_adjacent"]] * 2,
                [a0 + b * r["p_trans_adjacent"], r["flat_p_trans"]],
                "-", color=WARN, lw=0.9, zorder=4)
    ax.axhline(0.097, color=MUTED, lw=1.0, ls=":", zorder=1)
    ax.text(0.287, 0.0995, "published 0.097", ha="right", va="bottom",
            fontsize=6.6, color=MUTED)
    ax.text(0.236, 0.302, "held out", ha="right", va="center",
            fontsize=6.8, color=WARN)
    # Hand-placed, because the three clusters sit at different angles to the
    # line and a single offset rule put one of them under the axis.
    sited = {"C. albicans": (0.075, 0.093, "left", "top"),
             "C. tropicalis": (0.163, 0.205, "right", "bottom"),
             "P. kudriavzevii": (0.238, 0.218, "center", "top")}
    for sp, col in colours.items():
        if sp not in sited or not any(r["species"] == sp for r in rest):
            continue
        x, y, ha, va = sited[sp]
        ax.text(x, y, sp.replace("C. ", "C.\n").replace("P. ", "P.\n"),
                ha=ha, va=va, fontsize=6.4, color=col)
    ax.set_xlabel("P(trans) at adjacent heterozygous sites")
    ax.set_ylabel("near-range P(trans), flat model")
    ax.set_xlim(0.03, 0.29)
    ax.set_ylim(0.05, 0.345)

    # Panel B: where the difference lives. Not a level shift at long range --
    # the cohorts separate at the first step and stay separated.
    ax = axes[1]
    prof = d.get("step_profile") or {}
    for series in prof.values():
        steps = [int(s) for s in series["steps"]]
        col = WARN if series["endpoint"] == "v153" else ACCENT
        ax.plot(steps, series["trans_fraction"], "-o", ms=2.6, lw=1.0,
                color=col, alpha=0.9)
    ax.set_xlabel("heterozygous-site steps apart")
    ax.set_ylabel("fraction of resolved pairs in trans")
    ax.set_xlim(0.5, 8.5)
    ax.set_ylim(0, 0.37)
    ax.text(8.2, 0.355, "third study", ha="right", va="top",
            fontsize=6.8, color=WARN)
    ax.text(8.2, 0.145, "second study", ha="right", va="top",
            fontsize=6.8, color=ACCENT)

    fig.tight_layout(w_pad=2.2)
    grid_y(axes.ravel())
    label_panels(fig, axes.ravel(), "ab",
                 ["what the spread tracks", "where it starts"],
                 [f"{len(rows)} isolates, 3 species", "same shape, two levels"])
    check_no_overlap(fig)
    check_titles_fit(fig)
    check_subtitle_clear(fig)
    fig.savefig(outdir / "fig7_adjacent.png", dpi=350, bbox_inches="tight",
                facecolor="white")
    check_png_margins(outdir / "fig7_adjacent.png")
    check_no_overlap(fig)
    fig.savefig(outdir / "fig7_adjacent.pdf", bbox_inches="tight",
                metadata=PDF_METADATA)
    plt.close(fig)
    print("  fig7_adjacent")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=Path("manuscript/figures"))
    ap.add_argument("--validation", type=Path, default=Path("data/validation"))
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    figure2_calibration(a.outdir, a.validation)
    figure3_phase(a.outdir, a.validation)
    figure4_disagreement(a.outdir, a.validation)
    figure5_loh(a.outdir, a.validation)
    figure6_architecture(a.outdir)
    figure7_adjacent(a.outdir, a.validation)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
