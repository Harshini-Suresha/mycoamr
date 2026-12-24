"""Step 2: fit every model to the pooled data and compare by AIC."""

import numpy as np
from phaselaw import MODELS, NAMES, arrays, fit, load_counts


def main() -> None:
    counts = load_counts()
    steps, cis, trans = arrays(counts, NAMES)
    total = int((cis + trans).sum())
    print(
        f"  pooled over {len(NAMES)} isolates: {len(steps)} step bins, "
        f"{total:,} resolved pairs\n"
    )
    results = {}
    for name, (model, x0, bounds) in MODELS.items():
        got = fit(model, x0, bounds, steps, cis, trans)
        k = len(x0)
        results[name] = (got, 2 * got.fun + 2 * k)
        print(f"  {name:38} k={k}  negLL {got.fun:>14.1f}  AIC {2 * got.fun + 2 * k:>14.1f}")
    best = min(aic for _, aic in results.values())
    print()
    for name, (got, aic) in sorted(results.items(), key=lambda kv: kv[1][1]):
        params = np.round(got.x, 5).tolist()
        print(f"  {name:38} dAIC {aic - best:>12.1f}   params {params}")


if __name__ == "__main__":
    main()
