"""Step 3: leave-one-isolate-out cross-validation.

AIC over-selects on twelve million observations, so the model actually
recommended is the one that generalises to an isolate it never saw.
"""

from phaselaw import MODELS, NAMES, arrays, fit, load_counts, negative_log_likelihood


def main() -> None:
    counts = load_counts()
    print("  Leave-one-isolate-out: fit on 5, score the held-out isolate")
    print("  (lower held-out negLL per resolved pair is better)\n")
    header = f"  {'held out':15}" + "".join(
        f"{name.split(' (')[0][:16]:>18}" for name in MODELS
    )
    print(header)
    totals = dict.fromkeys(MODELS, 0.0)
    n_pairs = 0.0
    for held in NAMES:
        train = [n for n in NAMES if n != held]
        s_tr, c_tr, t_tr = arrays(counts, train)
        s_te, c_te, t_te = arrays(counts, [held])
        pairs_te = float((c_te + t_te).sum())
        n_pairs += pairs_te
        row = f"  {held[-6:]:15}"
        for name, (model, x0, bounds) in MODELS.items():
            got = fit(model, x0, bounds, s_tr, c_tr, t_tr)
            held_out = negative_log_likelihood(model, got.x, s_te, c_te, t_te)
            totals[name] += held_out
            row += f"{held_out / pairs_te:>18.6f}"
        print(row)
    print("\n  pooled held-out negLL per resolved pair:")
    best = min(totals.values())
    for name, value in sorted(totals.items(), key=lambda kv: kv[1]):
        print(
            f"    {name:38} {value / n_pairs:.6f}   "
            f"(excess {(value - best) / n_pairs:+.6f})"
        )


if __name__ == "__main__":
    main()
