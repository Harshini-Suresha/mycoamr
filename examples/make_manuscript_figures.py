"""Generate manuscript figures from the committed validation artifacts.

    .venv/bin/python examples/make_manuscript_figures.py

Requires matplotlib (dev-only; not a package dependency). Reads:
  data/validation/zygosity_posterior_calibration.json  (Fig. 1A)
  data/validation/buffering_calibration.json           (Fig. 1B)
  data/validation/missed_calls_benchmark.json          (Fig. 2)
  data/validation/cohort_buffering.json                (Fig. 3)
Writes manuscript/figures/fig{1,2,3}_*.png at 300 dpi.
Fig. 4 (atlas held-out replication) is generated separately once the
90-run atlas completes; see manuscript/bioinformatics_draft.md.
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
    fig.savefig(args.outdir / "fig1_calibration.png", dpi=300)
    plt.close(fig)

    # --- Figure 2: missed calls ------------------------------------------
    missed = json.loads(
        (args.validation / "missed_calls_benchmark.json").read_text()
    )
    rows = missed["per_isolate"]
    labels = [r["isolate"].replace("SRR", "") for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [3, 2]})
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
    fig.tight_layout()
    fig.savefig(args.outdir / "fig2_missed_calls.png", dpi=300)
    plt.close(fig)

    # --- Figure 3: cohort transitions -------------------------------------
    cohort = json.loads((args.validation / "cohort_buffering.json").read_text())
    series = cohort["series"]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    folds = [math.log2(s["mic_fold_change"]) for s in series]
    hard = [s["unbuffered_delta"] for s in series]
    expected = [
        cohort["sensitivity"]["buffering_probabilistic"]["series"].get(str(s["patient"]))
        for s in series
    ]
    ax.scatter(folds, hard, label="hard Δunbuffered (primary)", zorder=3)
    ax.scatter(
        folds,
        expected,
        marker="s",
        label="expected Δunbuffered (probabilistic)",
        zorder=3,
    )
    label_offsets = {"59": (-24, 6), "14": (8, -14), "15": (8, 4), "30": (8, 4)}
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
    ax.set_title("Ford cohort: zygosity transitions vs MIC change")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.outdir / "fig3_cohort.png", dpi=300)
    plt.close(fig)

    for name in ("fig1_calibration.png", "fig2_missed_calls.png", "fig3_cohort.png"):
        print(f"wrote {args.outdir / name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
