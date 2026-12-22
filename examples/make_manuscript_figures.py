"""Generate manuscript figures from the committed validation artifacts.

    .venv/bin/python examples/make_manuscript_figures.py

Requires matplotlib (dev-only; not a package dependency). Reads:
  data/validation/zygosity_posterior_calibration.json  (Fig. 1A)
  data/validation/buffering_calibration.json           (Fig. 1B)
  data/validation/missed_calls_benchmark.json          (Fig. 2A-B)
  data/validation/comparative_benchmark.json           (Fig. 2C)
  data/validation/cohort_combined_v16.json             (Fig. 3, 12 series)
  data/validation/atlas_holdout_ab.json                (Fig. 4)
  data/validation/atlas_negative_controls_{A10k,B10k_...}.json
                                                    (concentration figure)
  data/validation/atlas_feature_coincidence.json    (feature figure)
Writes manuscript/figures/fig{1,2,3,4}_*.png at 350 dpi and .pdf
(vector, for the LaTeX manuscript), plus fig_concentration.* and
fig_features.*.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
    except ImportError as exc:
        raise SystemExit(
            "matplotlib is required for manuscript figures "
            "(pip install matplotlib in the dev environment)"
        ) from exc

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validation", type=Path, default=Path("data/validation"))
    parser.add_argument(
        "--outdir", type=Path, default=Path("manuscript/figures")
    )
    args = parser.parse_args(argv)
    args.outdir.mkdir(parents=True, exist_ok=True)

    # --- Graphical abstract: the mirror-image failure ---------------------
    # One message: the two existing approaches are each exactly wrong in the
    # case the other gets right, and only the joint quantity is right in
    # both. Numbers are read from the committed benchmark, never typed in.
    from matplotlib.patches import FancyBboxPatch, Rectangle

    bench = json.loads(
        (args.validation / "comparative_benchmark.json").read_text()
    )["synthetic"]["pairs"]
    METHODS = [
        ("presence_only", "presence\nonly", "#9AA5B1"),
        ("hard_threshold", "hard\nthreshold", "#C0392B"),
        ("posterior_map", "posterior\nMAP", "#E08E45"),
        ("p_no_wild_type_copy", "P(no WT\ncopy)", "#1F7A6D"),
    ]
    NAVY, SUB = "#14365E", "#555555"

    fig = plt.figure(figsize=(12, 4.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.0], wspace=0.17)
    axl, axr = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])

    axl.set_xlim(0, 10)
    axl.set_ylim(0, 4.0)
    axl.axis("off")
    axl.text(5.0, 3.78, "Two resistance variants, one diploid gene",
             fontsize=10, fontweight="bold", color=NAVY, ha="center")
    for i, (name, note, dots, verdict, vcol) in enumerate([
        ("in cis", "both on one homolog",
         ([0.9, 1.9], []), "a wild-type copy survives\nBUFFERED", "#1F7A6D"),
        ("in trans", "one on each homolog",
         ([0.9], [1.9]), "no wild-type copy left\nUNBUFFERED", "#C0392B"),
    ]):
        y = 2.74 - i * 1.58
        axl.text(0.12, y + 0.62, name, fontsize=11, fontweight="bold",
                 color=NAVY)
        axl.text(0.12, y + 0.33, note, fontsize=8, color=SUB)
        for j in (0, 1):
            yy = y - j * 0.34
            axl.add_patch(Rectangle((0.12, yy - 0.12), 2.9, 0.24,
                                    facecolor="#E9ECEF", edgecolor="#333333",
                                    linewidth=0.9))
            for xd in dots[j]:
                axl.plot(xd, yy, "o", color="#C0392B", markersize=7,
                         markeredgecolor="white", markeredgewidth=1.0)
        axl.annotate("", xy=(4.08, y - 0.17), xytext=(3.38, y - 0.17),
                     arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.5))
        axl.add_patch(FancyBboxPatch((4.24, y - 0.56), 5.62, 0.80,
                                     boxstyle="round,pad=0.05",
                                     facecolor="white", edgecolor=vcol,
                                     linewidth=1.7))
        axl.text(7.05, y - 0.16, verdict, fontsize=9.4, fontweight="bold",
                 color=vcol, ha="center", va="center", linespacing=1.5)
    axl.plot(0.28, 0.18, "o", color="#C0392B", markersize=6.5,
             markeredgecolor="white", markeredgewidth=1.0)
    axl.text(0.50, 0.18, "resistance variant", fontsize=7.8, color=SUB,
             va="center")
    axl.add_patch(Rectangle((3.46, 0.10), 0.34, 0.16, facecolor="#E9ECEF",
                            edgecolor="#333333", linewidth=0.8))
    axl.text(3.90, 0.18, "one homolog", fontsize=7.8, color=SUB,
             va="center")

    groups = [("depth60_cis_truth", "truth: in cis\n(buffered)"),
              ("depth60_trans_truth", "truth: in trans\n(unbuffered)")]
    width = 0.19
    STUB = 0.022  # shortest bar that is still visible at this figure size
    for gi, (key, _glabel) in enumerate(groups):
        for mi, (mkey, _mlabel, colour) in enumerate(METHODS):
            acc = bench[key][mkey]["accuracy"]
            x = gi + (mi - 1.5) * width
            axr.bar(x, acc, width * 0.92, color=colour,
                    edgecolor="#333333", linewidth=0.6)
            if acc < STUB:
                # A bar this short renders as nothing, so the "0.00" above
                # it could not be attributed to a method: three of the eight
                # cells vanished. The test is on height, not on == 0:
                # posterior MAP scores 0.001 in the trans cell, prints as
                # "0.00" and was just as invisible as a true zero.
                axr.bar(x, STUB, width * 0.92, color=colour, alpha=0.45,
                        edgecolor="#333333", linewidth=0.6, hatch="////")
            axr.text(x, acc + 0.028, f"{acc:.2f}", fontsize=7.6,
                     ha="center", color="#333333", fontweight="bold")
    axr.set_xticks(range(len(groups)))
    axr.set_xticklabels([g[1] for g in groups], fontsize=9.2, color=NAVY,
                        fontweight="bold")
    axr.set_ylim(0, 1.16)
    axr.set_yticks([0, 0.5, 1.0])
    axr.set_ylabel("accuracy recovering the true state", fontsize=8.6)
    axr.set_title("Each existing approach is exactly wrong\nin the case the "
                  "other gets right", fontsize=10, fontweight="bold",
                  color=NAVY, pad=8)
    axr.axhline(0.5, color="#999999", linestyle=":", linewidth=0.9)
    axr.tick_params(labelsize=8)
    for spine in ("top", "right"):
        axr.spines[spine].set_visible(False)
    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="#333333",
                      linewidth=0.6)
        for _, _, c in METHODS
    ]
    axr.legend(handles, [m[1].replace("\n", " ") for m in METHODS],
               fontsize=7.6, ncol=2, loc="upper center",
               bbox_to_anchor=(0.5, -0.30), frameon=False,
               columnspacing=1.6, handlelength=1.3)
    axl.text(
        0.12, -0.30,
        "Synthetic truth, depth 60, n = 1,000 per cell.\n"
        "When phase cannot be resolved, every method\n"
        "including this one sits at chance (0.50).",
        fontsize=7.8, color=SUB, style="italic", va="top",
        linespacing=1.6, clip_on=False,
    )
    fig.savefig(args.outdir / "graphical_abstract.png", dpi=350,
                bbox_inches="tight")
    fig.savefig(args.outdir / "graphical_abstract.pdf", bbox_inches="tight")
    plt.close(fig)

    # --- Architecture: what the library computes, and in what order ------
    # Drawn from annotate_vcf's own imports rather than from a prose
    # description, so every box corresponds to a module that exists.
    NAVY, TEAL, SUB = "#14365E", "#1F7A6D", "#555555"
    TITLE_STEP, BODY_STEP = 0.30, 0.265
    fig, ax = plt.subplots(figsize=(13, 4.4))
    ax.set_xlim(0, 13)
    ax.set_ylim(0, 4.4)
    ax.axis("off")

    def stage(x, y, w, h, title, lines, edge=NAVY, face="white", lw=1.3,
              tsize=9.2):
        """Box whose body starts below however many lines the title takes."""
        ax.add_patch(
            FancyBboxPatch(
                (x, y), w, h,
                boxstyle="round,pad=0.05",
                facecolor=face, edgecolor=edge, linewidth=lw,
            )
        )
        n_title = title.count("\n") + 1
        top = y + h - 0.27
        ax.text(x + w / 2, top - (n_title - 1) * TITLE_STEP / 2, title,
                fontsize=tsize, fontweight="bold", color=edge,
                ha="center", va="center", linespacing=1.45)
        body = top - (n_title - 1) * TITLE_STEP - 0.36
        for k, line in enumerate(lines):
            ax.text(x + w / 2, body - k * BODY_STEP, line, fontsize=7.4,
                    color=SUB, ha="center", va="center")

    def arrow(x0, y0, x1, y1):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.4))

    MID = 2.15
    stage(0.08, 1.30, 1.74, 1.70, "Input", [
        "called VCF (any caller)", "coverage BED",
        "reference GFF, panel",
    ])
    arrow(1.86, MID, 2.16, MID)
    stage(2.20, 1.30, 1.78, 1.70, "Per-site evidence", [
        "allele fraction, traced", "to its source field",
        "(AD / AO / DP), depth",
    ])
    arrow(4.02, MID, 4.32, MID)

    ax.add_patch(
        FancyBboxPatch(
            (4.36, 0.46), 3.86, 3.48,
            boxstyle="round,pad=0.06",
            facecolor="#F4F7FA", edgecolor=NAVY, linewidth=1.7,
        )
    )
    ax.text(6.29, 3.70, "Probabilistic layer", fontsize=9.6,
            fontweight="bold", color=NAVY, ha="center", va="center")
    stage(4.50, 2.52, 3.58, 0.96, "Zygosity posterior", [
        "beta-binomial over allele fraction;",
        "het, hom-alt, dosage, subclonal",
    ], lw=1.0)
    stage(4.50, 1.54, 3.58, 0.84, "LOH posterior", [
        "coverage-aware two-state Poisson HMM",
    ], lw=1.0)
    stage(4.50, 0.60, 3.58, 0.80, "Phase", [
        "cis / trans compound heterozygosity",
    ], lw=1.0)
    arrow(8.26, MID, 8.56, MID)

    stage(8.60, 1.18, 1.86, 1.94, "P(no wild-type\ncopy)", [
        "the joint quantity that",
        "presence-only tools",
        "cannot represent",
    ], edge=TEAL, lw=1.9)

    arrow(10.50, 2.50, 10.80, 2.92)
    stage(10.84, 2.26, 2.08, 1.68, "Knowledge join", [
        "FungAMR records, canonical",
        "genes, full provenance",
    ])
    arrow(11.88, 2.22, 11.88, 1.90)
    stage(10.84, 0.40, 2.08, 1.46, "Outputs", [
        "per-variant report",
        "cohort endpoints",
        "calibration scores",
    ])

    ax.text(6.3, 0.12, "one Python library; the same results reachable from "
            "the command line and, via reticulate, from R",
            fontsize=7.8, color=SUB, ha="center", va="center", style="italic")
    fig.savefig(args.outdir / "fig_architecture.png", dpi=350,
                bbox_inches="tight")
    fig.savefig(args.outdir / "fig_architecture.pdf", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 1: calibration reliability -------------------------------
    zyg = json.loads(
        (args.validation / "zygosity_posterior_calibration.json").read_text()
    )
    buf = json.loads(
        (args.validation / "buffering_calibration.json").read_text()
    )
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ws = zyg["synthetic"]["well_specified"]["reliability_beta_binomial"]
    axes[0].plot([0, 1], [0, 1], "--", color="#999999", label="perfect")
    axes[0].plot(
        [r["mean_confidence"] for r in ws],
        [r["accuracy"] for r in ws],
        "-",
        color="#0969da",
        linewidth=1.0,
        alpha=0.55,
        zorder=2,
    )
    # Marker area tracks bin size. Panel B already drops bins under n=20;
    # panel A kept them at equal visual weight, so bins of n=1, 3 and 11
    # (accuracy 0.000, 0.667, 0.455) read as strongly as the n=9,618 bin at
    # 0.998. Nothing is removed -- hiding them would be cherry-picking --
    # but the eye now weights them as the data does.
    axes[0].scatter(
        [r["mean_confidence"] for r in ws],
        [r["accuracy"] for r in ws],
        s=[max(14.0, min(190.0, 14.0 + 26.0 * math.log10(r["n"] + 1) ** 2))
           for r in ws],
        color="#0969da",
        edgecolor="white",
        linewidth=0.6,
        zorder=3,
        label="synthetic (known truth), area \u221d bin n",
    )
    proxy = zyg["concordance"]["SRR1544621"]["primary_to_freebayes"][
        "reliability_vs_other_gt"
    ]
    axes[0].plot(
        [r["mean_confidence"] for r in proxy],
        [r["accuracy"] for r in proxy],
        "s-",
        color="#cf222e",
        label="real sites vs other caller GT (proxy)",
    )
    axes[0].set_xlabel("mean predicted confidence")
    axes[0].set_ylabel("observed accuracy")
    axes[0].set_title("A. Zygosity posterior (synthetic)")
    # Upper left: above the diagonal and left of where any data starts.
    # "best" put the box over the synthetic curve at ~(0.72, 0.85), and
    # lower right covers the line's descent to the n=1 bin.
    axes[0].legend(loc="upper left", fontsize=8, framealpha=0.95)
    axes[0].grid(alpha=0.3)
    colors = ["#888888", "#1a7f37", "#0969da", "#cf222e"]
    # eps_true 0.0, 0.02 and 0.08 each have only their two extreme bins at
    # n>=20, so they are collinear and coincide at (0,0) and (1,1): drawn
    # identically, only the last one painted is visible and the others look
    # like missing data. Distinct markers and dash patterns keep them
    # legible where they overlap.
    styles = [("o", (0, (1, 1.6))), ("^", (0, (5, 2))), ("s", (0, (3, 1.4))),
              ("D", "solid")]
    axes[1].plot([0, 1], [0, 1], "--", color="#999999", label="perfect")
    for color, (scenario, metrics) in zip(colors, buf["synthetic_loh"].items(), strict=False):
        rows = [r for r in metrics["reliability"] if r["n"] >= 20]
        if rows:
            marker, dash = styles[list(buf["synthetic_loh"]).index(scenario)]
            axes[1].plot(
                [r["mean_predicted"] for r in rows],
                [r["observed_frequency"] for r in rows],
                marker=marker,
                linestyle=dash,
                linewidth=1.6,
                markersize=6,
                markeredgecolor="white",
                markeredgewidth=0.5,
                color=color,
                label=f"{scenario} ({len(rows)} bins)",
            )
    axes[1].set_xlabel("mean predicted P(no wild-type copy)")
    axes[1].set_ylabel("observed frequency (aa)")
    axes[1].set_title("B. Buffering joint (synthetic LOH sites)")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.outdir / "fig1_calibration.png", dpi=350)
    fig.savefig(args.outdir / "fig1_calibration.pdf")
    plt.close(fig)

    # --- Figure 2: missed calls ------------------------------------------
    missed = json.loads(
        (args.validation / "missed_calls_benchmark.json").read_text()
    )
    rows = missed["per_isolate"]
    labels = [r["isolate"] for r in rows]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), gridspec_kw={"width_ratios": [3, 2, 2]})
    x = range(len(rows))
    width = 0.35
    axes[0].bar(
        [i - width / 2 for i in x],
        [r["gt_vs_map_disagreements"] / r["n_measured"] * 100 for r in rows],
        width=width,
        label="GT vs posterior MAP disagreement (%)",
    )
    axes[0].bar(
        [i + width / 2 for i in x],
        [r["uncertain_het_gt"] / r["n_measured"] * 100 for r in rows],
        width=width,
        label="het GT with max posterior < 0.9 (%)",
    )
    axes[0].set_xticks(list(x))
    axes[0].set_xticklabels(labels, rotation=30, ha="right")
    axes[0].set_title("A. Hard-call collapses per isolate")
    # Headroom so the legend does not sit on the tallest bar.
    axes[0].set_ylim(0, max(
        max(r["gt_vs_map_disagreements"] / r["n_measured"] * 100 for r in rows),
        max(r["uncertain_het_gt"] / r["n_measured"] * 100 for r in rows),
    ) * 1.32)
    axes[0].legend(fontsize=8, loc="upper left")
    axes[0].grid(axis="y", alpha=0.3)
    axes[1].bar(labels, [r["invisible_unbuffered_candidates"] for r in rows], color="#cf222e")
    axes[1].set_title("B. Invisible unbuffered candidates")
    axes[1].set_ylabel("panel het variants, P(no WT) >= 0.5")
    axes[1].grid(axis="y", alpha=0.3)
    plt.setp(axes[1].get_xticklabels(), rotation=30, ha="right")

    # Panel C: derived-state accuracy on synthetic truth (depth 60).
    comparative = json.loads(
        (args.validation / "comparative_benchmark.json").read_text()
    )
    single60 = comparative["synthetic"]["single_sites"]["well_specified"]["60"]
    pair_trans = comparative["synthetic"]["pairs"]["depth60_trans_truth"]
    labels_c = ["presence\n(single)", "hard GT\n(single)", "posterior\n(single)", "P(no WT)\n(single)", "hard GT\n(trans pair)", "P(no WT)\n(trans, phased)"]
    values_c = [
        single60["presence_only"]["accuracy"] * 100,
        single60["hard_threshold"]["accuracy"] * 100,
        single60["posterior_map"]["accuracy"] * 100,
        single60["p_no_wild_type_copy"]["accuracy"] * 100,
        pair_trans["hard_threshold"]["accuracy"] * 100,
        pair_trans["p_no_wild_type_copy"]["accuracy"] * 100,
    ]
    bars_c = axes[2].bar(
        labels_c,
        values_c,
        color=["#999999", "#4a6fa5", "#2a9d8f", "#2a9d8f", "#cf222e", "#2a9d8f"],
    )
    axes[2].set_ylim(0, 112)
    axes[2].set_ylabel("derived-state accuracy (%)")
    axes[2].set_title("C. Synthetic truth: any WT copy left?")
    axes[2].grid(axis="y", alpha=0.3)
    # The trans-pair hard-call bar is 0.000, so it renders as nothing at all:
    # the one number a reader must not miss was the one with no mark on the
    # page. Every bar carries its value, and the zero gets an explicit tick.
    for bar, value in zip(bars_c, values_c, strict=True):
        axes[2].text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 2,
            f"{value:.1f}",
            ha="center",
            va="bottom",
            fontsize=7,
        )
    axes[2].axhline(0, color="k", lw=0.8)
    plt.setp(axes[2].get_xticklabels(), rotation=30, ha="right", fontsize=7)
    fig.tight_layout()
    fig.savefig(args.outdir / "fig2_missed_calls.png", dpi=350)
    fig.savefig(args.outdir / "fig2_missed_calls.pdf")
    plt.close(fig)

    # --- Figure 3: cohort transitions (combined Ford + McTaggart) -------
    cohort = json.loads((args.validation / "cohort_combined_v16.json").read_text())
    series = cohort["series"]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    folds = [math.log2(s["mic_fold_change"]) for s in series]
    hard = [s["unbuffered_delta"] for s in series]
    expected = [
        cohort["sensitivity"]["buffering_probabilistic"]["series"].get(str(s["patient"]))
        for s in series
    ]
    ford = [str(s["patient"]).isdigit() for s in series]
    # Open circles, drawn over the filled squares. Both series share an x
    # and both are 0 for most series, so filled markers hid 11 of the 12
    # primary points behind the probabilistic ones -- the primary endpoint
    # was the least visible thing in its own figure.
    ax.scatter(
        [f for f, keep in zip(folds, ford, strict=True) if keep],
        [h for h, keep in zip(hard, ford, strict=True) if keep],
        s=130,
        facecolors="none",
        edgecolors="#0969da",
        linewidths=1.8,
        label="Ford hard Δunbuffered (primary)",
        zorder=5,
    )
    ax.scatter(
        [f for f, keep in zip(folds, ford, strict=True) if keep],
        [e for e, keep in zip(expected, ford, strict=True) if keep],
        marker="s",
        s=42,
        color="#e8912d",
        label="Ford expected Δunbuffered (probabilistic)",
        zorder=3,
    )
    ax.scatter(
        [f for f, keep in zip(folds, ford, strict=True) if not keep],
        [h for h, keep in zip(hard, ford, strict=True) if not keep],
        marker="X",
        s=110,
        color="#cf222e",
        label="McTaggart hard Δunbuffered",
        zorder=4,
    )
    ax.scatter(
        [f for f, keep in zip(folds, ford, strict=True) if not keep],
        [e for e, keep in zip(expected, ford, strict=True) if not keep],
        marker="s",
        color="#cf222e",
        label="McTaggart expected Δunbuffered",
        zorder=4,
    )
    label_offsets = {"59": (-24, 6), "14": (8, -14), "15": (8, 4), "30": (8, 4), "PA0188": (8, 8), "PA2062": (8, -14)}
    for s, fold, hard_value in zip(series, folds, hard, strict=True):
        ax.annotate(
            str(s["patient"]),
            (fold, hard_value),
            textcoords="offset points",
            xytext=label_offsets.get(str(s["patient"]), (5, 5)),
            fontsize=9,
        )
    ax.set_xlabel("log2 MIC fold-change (endpoint/baseline)")
    ax.set_ylabel("Δunbuffered (hard count / expected)")
    ax.set_title("Serial cohorts: zygosity transitions vs MIC change (n=12 series)")
    # The figure plotted the primary endpoint's data without ever stating
    # the endpoint's result. This paper's whole position is that the null is
    # reported rather than buried, so the figure should say so on its face.
    primary = cohort["primary"]
    ax.text(
        0.015, 0.975,
        "Pre-registered primary: NULL\n"
        f"Spearman ρ = {primary['rho']:.3f}, p = {primary['p']:.3f}, "
        f"n = {primary['n']}\n"
        f"95% CI {primary['ci'][0]:.3f} to {primary['ci'][1]:.3f}",
        transform=ax.transAxes, va="top", ha="left", fontsize=8.4,
        color="#333333", linespacing=1.5,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#f6f8fa",
              "edgecolor": "#aaaaaa", "linewidth": 0.8},
    )
    ax.legend(fontsize=8, loc="lower left", framealpha=0.95)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.outdir / "fig3_cohort.png", dpi=350)
    fig.savefig(args.outdir / "fig3_cohort.pdf")
    plt.close(fig)

    # --- Figure 4: atlas held-out replication ---------------------------
    atlas = json.loads((args.validation / "atlas_holdout_ab.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2))
    axes[0].bar(
        ["A-discovery\ncandidates", "Replicated\nin held-out B"],
        [atlas["candidate_count"], atlas["replicated_count"]],
        color=["#4a6fa5", "#2a9d8f"],
    )
    axes[0].set_ylabel("10 kb windows")
    axes[0].set_title(
        f"A. Held-out replication ({atlas['replication_fraction'] * 100:.1f}%)"
    )
    axes[0].grid(axis="y", alpha=0.3)
    axes[1].bar(
        ["Partition A\nusable / logged", "Partition B\nusable / logged"],
        [atlas["discovery_usable_runs"], atlas["validation_usable_runs"]],
        color=["#4a6fa5", "#2a9d8f"],
    )
    axes[1].set_ylabel("runs at >=90% coverage")
    axes[1].set_title("B. Atlas partitions (45 logged each)")
    axes[1].grid(axis="y", alpha=0.3)
    for ax in axes:
        for patch in ax.patches:
            ax.annotate(
                f"{patch.get_height():.0f}",
                (patch.get_x() + patch.get_width() / 2, patch.get_height()),
                ha="center",
                va="bottom",
                fontsize=10,
            )
    fig.tight_layout()
    fig.savefig(args.outdir / "fig4_atlas.png", dpi=350)
    fig.savefig(args.outdir / "fig4_atlas.pdf")
    plt.close(fig)

    # --- Concentration figure: observed vs the null range, both partitions
    # on shared axes, so the lead result reads without a single number.
    # The per-permutation null distribution is not stored; the committed
    # JSONs carry its mean/min/max, which is what is drawn (band = full
    # range of 10,000 permutations, line = mean, point = observed).
    partitions = [
        ("A. Partition A (discovery, 42 runs)", "atlas_negative_controls_A10k.json"),
        (
            "B. Partition B (held-out replication, 39 runs)",
            "atlas_negative_controls_B10k_stratified_gc_matched_v3_repeat.json",
        ),
    ]
    fig, axes = plt.subplots(
        1, 2, figsize=(9, 3.4), sharex=True, sharey=True
    )
    for ax, (title, fname) in zip(axes, partitions, strict=True):
        payload = json.loads((args.validation / fname).read_text())
        perm = payload["recurrence_permutation"]
        ax.axvspan(perm["null_min"], perm["null_max"], color="tab:blue", alpha=0.18)
        ax.axvline(perm["null_mean"], color="tab:blue", lw=2)
        ax.plot(
            perm["observed"],
            0.5,
            marker="o",
            ms=10,
            color="tab:red",
            zorder=5,
        )
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("Recurrently polymorphic windows")
        ax.annotate(
            f"observed {perm['observed']:,}\nnull mean {perm['null_mean']:,.0f} "
            f"(fold {perm['fold_over_null_mean']:.3f})\n"
            f"below all 10,000 permutations",
            xy=(perm["observed"], 0.5),
            xytext=(0.04, 0.72),
            textcoords="axes fraction",
            fontsize=10,
            color="tab:red",
        )
        ax.grid(axis="x", alpha=0.3)
    fig.suptitle(
        "LOH concentration: observed polymorphic windows vs label-permutation null",
        fontsize=12,
    )
    fig.tight_layout()
    fig.savefig(args.outdir / "fig_concentration.png", dpi=350)
    fig.savefig(args.outdir / "fig_concentration.pdf")
    plt.close(fig)

    # --- Feature figure: where the concentration is, and is not ---------
    # Panel A: the LOH burden (rate inside a class minus outside) per class,
    # partition A against the pooled A+expansion atlas, with the pooled
    # primary-null mean tick. Panel B: the telomere decay for both, so the
    # scale is visible rather than assumed by a 50-kb cutoff and the shape is
    # seen to repeat.
    features = json.loads(
        (args.validation / "atlas_feature_coincidence.json").read_text()
    )
    pooled = json.loads(
        (args.validation / "atlas_feature_coincidence_pooled.json").read_text()
    )
    entries = features["coincidence"]
    pooled_entries = pooled["coincidence"]
    names = sorted(
        entries, key=lambda name: pooled_entries[name]["loh_burden"]["observed"]
    )
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.2))
    rows = list(range(len(names)))
    height = 0.38
    lower = [row - height / 2 for row in rows]
    upper = [row + height / 2 for row in rows]
    axes[0].barh(
        lower,
        [entries[name]["loh_burden"]["observed"] for name in names],
        height=height,
        color="#9fb3c8",
        label="partition A (42 runs)",
    )
    pooled_deltas = [pooled_entries[name]["loh_burden"]["observed"] for name in names]
    axes[0].barh(
        upper,
        pooled_deltas,
        height=height,
        color=["#2a9d8f" if delta > 0 else "#c0392b" for delta in pooled_deltas],
    )
    # One barh call with a list of colours legends only its FIRST colour, so
    # the teal (higher-inside) bars had no legend entry at all and the swatch
    # claimed the whole pooled series was red. Two proxy handles instead.
    pooled_handles = [
        Patch(facecolor="#2a9d8f", label="pooled (130 runs), higher inside"),
        Patch(facecolor="#c0392b", label="pooled (130 runs), lower inside"),
    ]
    axes[0].plot(
        [pooled_entries[name]["loh_burden"]["null_mean"] for name in names],
        upper,
        "k|",
        ms=12,
        mew=1.6,
        label="pooled null mean",
    )
    axes[0].set_yticks(rows, [name.replace("_", " ") for name in names], fontsize=9)
    axes[0].axvline(0, color="k", lw=0.8)
    axes[0].set_xlabel("LOH rate inside class minus outside")
    axes[0].set_title("A. LOH burden at feature classes")
    handles, _ = axes[0].get_legend_handles_labels()
    # Four entries cover a row's p-value wherever they sit inside the axes
    # (bottom-right hid the major repeat sequence, centre-right hid "any
    # annotated feature"), so the legend goes below the panel instead.
    axes[0].legend(
        handles=handles + pooled_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
        ncol=2,
        fontsize=7,
        framealpha=0.95,
    )
    axes[0].grid(axis="x", alpha=0.3)
    for row, name in enumerate(names):
        holm = pooled_entries[name]["loh_burden"]["p_holm"]
        # Pinned to the right edge these collided with the legend, which
        # hid "Holm 0.004" on the bottom row completely. Placing each label
        # just past its own bar also stops a short bar's p-value sitting an
        # axis-width away from the bar it describes.
        ends = [
            pooled_entries[name]["loh_burden"]["observed"],
            entries[name]["loh_burden"]["observed"],
        ]
        # Always to the RIGHT of zero, left-aligned. Placing a negative
        # bar's label past its own (leftward) end ran it straight into the
        # category name on the y-axis.
        axes[0].text(
            max(0.0, max(ends)) + 0.012,
            row,
            f"pooled Holm {holm:.3f}" if holm < 1 else "pooled ns",
            ha="left",
            va="center",
            fontsize=8,
            color="#555555",
        )

    def _midpoint(label: str) -> float:
        if label.startswith("beyond"):
            return 250_000.0
        low, high = label.replace(" kb", "").split("-")
        return (float(low) + float(high)) / 2 * 1000

    for label, payload, color in (
        ("A (42 runs)", features, "#9fb3c8"),
        ("pooled (130 runs)", pooled, "#14365e"),
    ):
        decay = payload["telomere_decay"]
        axes[1].plot(
            [_midpoint(band) for band in decay],
            [decay[band]["loh_rate"] * 100 for band in decay],
            marker="o",
            color=color,
            label=label,
        )
    axes[1].set_xscale("log")
    axes[1].set_xlabel("distance to nearest chromosome end (bp)")
    axes[1].set_ylabel("assessed-weighted LOH rate (%)")
    # Not "decay": the manuscript was corrected to say this rises to a peak
    # about 40-50 kb in and falls at the tips, 13.8% within 10 kb against
    # 29.7% at 40-50 kb. A panel titled "decay" invites a reviewer to plot
    # it and find the shape contradicts the caption.
    axes[1].set_title("B. Telomere-proximal gradient (peak 40-50 kb)",
                      fontsize=10)
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    fig.suptitle(
        "Where the LOH concentration is, and is not (post hoc)", fontsize=12
    )
    fig.tight_layout()
    fig.savefig(args.outdir / "fig_features.png", dpi=350)
    fig.savefig(args.outdir / "fig_features.pdf")
    plt.close(fig)

    for name in (
        "fig1_calibration.png",
        "fig2_missed_calls.png",
        "fig3_cohort.png",
        "fig4_atlas.png",
        "fig_concentration.png",
        "fig_features.png",
    ):
        print(f"wrote {args.outdir / name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
