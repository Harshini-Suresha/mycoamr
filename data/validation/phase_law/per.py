"""Step 4: per-isolate parameters of the recommended two-parameter model."""

import numpy as np
from phaselaw import MODELS, NAMES, arrays, fit, load_counts
from scipy import stats


def main() -> None:
    counts = load_counts()
    model, x0, bounds = MODELS["saturating exponential"]
    print("  Per-isolate fit of  p(s) = A * (1 - exp(-s / tau))\n")
    print(f"  {'isolate':16}{'A (asymptote)':>16}{'tau (steps)':>14}{'pairs':>14}")
    a_values, tau_values = [], []
    for name in NAMES:
        steps, cis, trans = arrays(counts, [name])
        got = fit(model, x0, bounds, steps, cis, trans)
        a, tau = got.x
        a_values.append(a)
        tau_values.append(tau)
        pairs = int((cis + trans).sum())
        print(f"  {name:16}{a:>16.4f}{tau:>14.3f}{pairs:>14,}")
    a_values = np.array(a_values)
    tau_values = np.array(tau_values)
    print(
        f"\n  A   : mean {a_values.mean():.4f}  sd {a_values.std(ddof=1):.4f}  "
        f"range {a_values.min():.4f}-{a_values.max():.4f}"
    )
    print(
        f"  tau : mean {tau_values.mean():.3f}  sd {tau_values.std(ddof=1):.3f}  "
        f"range {tau_values.min():.3f}-{tau_values.max():.3f}"
    )
    low, high = stats.t.interval(
        0.95, len(a_values) - 1, loc=a_values.mean(), scale=stats.sem(a_values)
    )
    print(f"  95% CI for A across isolates: {low:.4f} to {high:.4f}")
    print(
        f"\n  the published model assumes A = 0.5, i.e. "
        f"{0.5 / a_values.mean():.1f}x the measured asymptote"
    )


if __name__ == "__main__":
    main()
