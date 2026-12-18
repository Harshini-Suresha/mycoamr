"""Generate manuscript figures from the committed validation artifacts.

    .venv/bin/python examples/make_manuscript_figures.py

Requires matplotlib (dev-only; not a package dependency). Reads:
  data/validation/zygosity_posterior_calibration.json  (Fig. 1A)
  data/validation/buffering_calibration.json           (Fig. 1B)
  data/validation/missed_calls_benchmark.json          (Fig. 2A-B)
  data/validation/comparative_benchmark.json           (Fig. 2C)
  data/validation/cohort_combined_v16.json             (Fig. 3, 12 series)
  data/validation/atlas_holdout_ab.json                (Fig. 4)
Writes manuscript/figures/fig{1,2,3,4}_*.png at 350 dpi and .pdf
(vector, for the LaTeX manuscript).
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

    # --- Graphical abstract: buffered vs unbuffered states ---------------
    from matplotlib.patches import FancyBboxPatch, Rectangle

    fig, ax = plt.subplots(figsize=(10, 3.1))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.25)
    ax.axis("off")
    ax.text(3.7, 3.08, "diploid locus — two homologs", fontsize=8,
            color="#555555", ha="center", va="center")
    rows = [
        ("Heterozygous", "one mutated allele", [False, True], "WT kept",
         "Buffered\nP(no WT) $\\approx$ 0", "#1F7A6D"),
        ("Homozygous alt", "both copies mutant (e.g. by LOH)",
         [True, True], "no WT",
         "Unbuffered\nP(no WT) $\\approx$ 1", "#C0392B"),
        ("Trans pair", "opposite homologs", [True, True], "both hit",
         "Unbuffered in trans\nP(no WT) $\\approx$ 1", "#C0392B"),
    ]
    for i, (label, sub, mutated, mid, outcome, color) in enumerate(rows):
        y = 2.45 - i * 0.85
        ax.text(0.1, y, label, fontsize=11, fontweight="bold", color="#14365E", va="center")
        ax.text(0.1, y - 0.28, sub, fontsize=8, color="#555555", va="center")
        for j, is_mut in enumerate(mutated):
            yy = y + 0.16 - j * 0.34
            ax.add_patch(Rectangle((2.2, yy - 0.11), 3.0, 0.22,
                                   facecolor="#D64541" if is_mut else "#CCCCCC",
                                   edgecolor="#333333", linewidth=0.8))
            if is_mut:
                if i == 2:  # trans: different variants per homolog
                    ax.plot(2.7 if j == 0 else 4.4, yy, "o", color="white", markersize=5)
                else:
                    ax.plot(3.7, yy, "o", color="white", markersize=5)
        ax.text(5.45, y, mid, fontsize=9, va="center")
        ax.annotate("", xy=(6.55, y), xytext=(6.15, y),
                    arrowprops=dict(arrowstyle="-|>", color="#14365E", lw=1.4))
        ax.add_patch(FancyBboxPatch((6.7, y - 0.27), 3.1, 0.54,
                                    boxstyle="round,pad=0.04",
                                    facecolor="white", edgecolor=color, linewidth=1.4))
        ax.text(8.25, y, outcome, fontsize=10, fontweight="bold",
                color=color, ha="center", va="center")
    ax.add_patch(Rectangle((2.2, 0.13), 0.3, 0.18,
                           facecolor="#D64541", edgecolor="#333333",
                           linewidth=0.8))
    ax.plot(2.35, 0.22, "o", color="white", markersize=5)
    ax.text(2.58, 0.22, "homolog carrying a variant allele (dot)",
            fontsize=8, color="#555555", va="center")
    fig.tight_layout()
    fig.savefig(args.outdir / "graphical_abstract.png", dpi=350)
    fig.savefig(args.outdir / "graphical_abstract.pdf")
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
        "o-",
        label="synthetic (known truth)",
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
    axes[0].legend()
    axes[0].grid(alpha=0.3)
    colors = ["#888888", "#1a7f37", "#0969da", "#cf222e"]
    axes[1].plot([0, 1], [0, 1], "--", color="#999999", label="perfect")
    for color, (scenario, metrics) in zip(colors, buf["synthetic_loh"].items(), strict=False):
        rows = [r for r in metrics["reliability"] if r["n"] >= 20]
        if rows:
            axes[1].plot(
                [r["mean_predicted"] for r in rows],
                [r["observed_frequency"] for r in rows],
                "o-",
                color=color,
                label=scenario,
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
    labels = [r["isolate"].replace("SRR", "") for r in rows]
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
    axes[0].legend(fontsize=8)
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
    axes[2].bar(labels_c, values_c, color=["#999999", "#4a6fa5", "#2a9d8f", "#2a9d8f", "#cf222e", "#2a9d8f"])
    axes[2].set_ylim(0, 105)
    axes[2].set_ylabel("derived-state accuracy (%)")
    axes[2].set_title("C. Synthetic truth: any WT copy left?")
    axes[2].grid(axis="y", alpha=0.3)
    plt.setp(axes[2].get_xticklabels(), rotation=20, ha="right", fontsize=8)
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
    ax.scatter(
        [f for f, keep in zip(folds, ford, strict=True) if keep],
        [h for h, keep in zip(hard, ford, strict=True) if keep],
        label="Ford hard Δunbuffered (primary)",
        zorder=3,
    )
    ax.scatter(
        [f for f, keep in zip(folds, ford, strict=True) if keep],
        [e for e, keep in zip(expected, ford, strict=True) if keep],
        marker="s",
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
    ax.legend(fontsize=8)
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

    for name in (
        "fig1_calibration.png",
        "fig2_missed_calls.png",
        "fig3_cohort.png",
        "fig4_atlas.png",
    ):
        print(f"wrote {args.outdir / name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
