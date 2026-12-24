"""Step 5: the figure."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from phaselaw import MODELS, NAMES, arrays, fit, load_counts

PUBLISHED_Q = 0.0271
OUT = "fig_phase_law.png"
LOO = {
    "floor+switch\n(3p)": 0.304445,
    "saturating\nexp (2p)": 0.304509,
    "power law\n(2p)": 0.304586,
    "block-switch\nA=0.5 (1p)": 0.316836,
}


def main() -> None:
    counts = load_counts()
    model, x0, bounds = MODELS["saturating exponential"]
    steps, cis, trans = arrays(counts, NAMES)
    a, tau = fit(model, x0, bounds, steps, cis, trans).x

    fig, (ax, ax2) = plt.subplots(
        1, 2, figsize=(11, 4.3), gridspec_kw={"width_ratios": [1.35, 1]}
    )
    colours = plt.cm.viridis(np.linspace(0.08, 0.82, len(NAMES)))
    grid = np.arange(1, 33)
    for name, colour in zip(NAMES, colours, strict=True):
        observed = [
            counts[name][s][1] / (counts[name][s][0] + counts[name][s][1])
            for s in grid
        ]
        label = "SC5314" if name == "SC5314" else name[-3:]
        ax.plot(grid, observed, "o", ms=3.4, color=colour, alpha=0.85, label=label)
    smooth = np.linspace(1, 32, 200)
    ax.plot(
        smooth, model((a, tau), smooth), "-", color="#c0392b", lw=2.4,
        label=f"fitted  A={a:.3f}, $\\tau$={tau:.2f}", zorder=5,
    )
    ax.plot(
        smooth, 0.5 * (1 - (1 - 2 * PUBLISHED_Q) ** smooth), "--",
        color="#7f8c8d", lw=2.2, label="published block-switch (A=0.5)", zorder=4,
    )
    ax.set_xlabel("intervening heterozygous sites (steps)")
    ax.set_ylabel("fraction of resolved pairs in trans")
    ax.set_title("Phase decays to ~0.10, not 0.5", fontsize=11, loc="left")
    ax.legend(fontsize=7.4, frameon=False, loc="upper left")
    ax.set_ylim(0, 0.46)
    ax.grid(alpha=0.18, lw=0.6)
    ax.spines[["top", "right"]].set_visible(False)

    best = min(LOO.values())
    excess = [v - best for v in LOO.values()]
    bars = ax2.bar(
        range(len(LOO)), excess, width=0.62,
        color=["#27ae60", "#27ae60", "#95a5a6", "#c0392b"],
    )
    ax2.set_xticks(range(len(LOO)))
    ax2.set_xticklabels(LOO, fontsize=7.6)
    ax2.set_ylabel("excess held-out negLL per pair")
    ax2.set_title("Leave-one-isolate-out, all 6 agree", fontsize=11, loc="left")
    ax2.grid(alpha=0.18, axis="y", lw=0.6)
    ax2.spines[["top", "right"]].set_visible(False)
    for bar, value in zip(bars, excess, strict=True):
        ax2.text(
            bar.get_x() + bar.get_width() / 2, value + 0.0003,
            f"{value:.5f}" if value else "best", ha="center", fontsize=7,
        )
    plt.tight_layout()
    plt.savefig(OUT, dpi=200, bbox_inches="tight")
    plt.savefig(OUT.replace(".png", ".pdf"), bbox_inches="tight")
    print(f"  pooled fit: A={a:.4f}  tau={tau:.3f}")
    print(f"  wrote {OUT} and its pdf")


if __name__ == "__main__":
    main()
