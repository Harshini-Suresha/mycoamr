#!/usr/bin/env python3
"""v1.26: a learned baseline against the analytic posterior, on simulated reads.

Registered in ANALYSIS_PLAN.md as "A learned baseline against the analytic
posterior, v1.26 -- registered before any model is trained", with the
generators, feature list, splits, architecture grid, metric and thresholds
fixed there before this file existed. This script implements that registration
and nothing else. It makes no biological claim: truth here is generated, and a
model trained on the package's own likelihood measures self-consistency under
misspecification rather than anything about real isolates.

The question: in the regimes where the analytic posterior is measurably weak --
high copy number under overdispersion, and a misspecified copy number -- does a
network given exactly the same inputs recover "does any wild-type copy remain?"
more accurately?

Primary metric: balanced accuracy on the beta-binomial test rows with non-zero
offset. Positive requires the network to exceed the analytic posterior by >=
0.05 absolute with a bootstrap 95% CI on the paired difference excluding zero.
The test set is scored once, after the architecture is chosen on validation.

Usage:
    python examples/compare_learned_baseline.py
    python examples/compare_learned_baseline.py --json out.json
"""

from __future__ import annotations

import argparse
import json
import pathlib
import random
import sys
import time

import numpy as np

sys.path.insert(0, "src")

from mycoamr.zygosity import posterior_from_counts_extended
from mycoamr.zygosity.buffering import _dosage_components

CONCENTRATION = 20.0
ERROR_RATE = 0.01
OFFSETS = (-2, -1, 0, 1, 2)
TRUE_COPY_NUMBERS = tuple(range(2, 9))      # 2..8, as registered
OOD_COPY_NUMBERS = (10, 12)                 # never trained on
DEPTH_LO, DEPTH_HI = 10, 400
ARCHITECTURES = ((64, 64), (128, 128), (256, 256))
LEARNING_RATE = 1e-3
BATCH_SIZE = 4096
EPOCHS = 30
N_TRAIN, N_VAL, N_TEST, N_OOD = 2_000_000, 250_000, 250_000, 100_000
POSITIVE_MARGIN = 0.05
LOSS_FLOOR_RATIO = 0.60
HARNESS_TOLERANCE = 0.02


def _true_fraction(alt_copies: int, cn: int) -> float:
    raw = alt_copies / cn
    return raw * (1.0 - ERROR_RATE) + (1.0 - raw) * ERROR_RATE


def generate(n_rows: int, seed_tag: str, copy_numbers: tuple[int, ...]):
    """Simulate rows exactly as registered. Returns features, labels, metadata."""
    rng = random.Random(seed_tag)
    ref = np.empty(n_rows, dtype=np.int64)
    alt = np.empty(n_rows, dtype=np.int64)
    assumed = np.empty(n_rows, dtype=np.int64)
    y = np.empty(n_rows, dtype=np.int64)
    gen_id = np.empty(n_rows, dtype=np.int64)     # 0 beta_binomial, 1 binomial
    offset = np.empty(n_rows, dtype=np.int64)
    for i in range(n_rows):
        cn = rng.choice(copy_numbers)
        alt_copies = rng.randint(1, cn)
        # log-uniform depth, as registered
        depth = round(DEPTH_LO * (DEPTH_HI / DEPTH_LO) ** rng.random())
        p = _true_fraction(alt_copies, cn)
        g = rng.randint(0, 1)
        if g == 0:
            a = max(p * CONCENTRATION, 1e-6)
            b = max((1.0 - p) * CONCENTRATION, 1e-6)
            q = rng.betavariate(a, b)
            n_alt = sum(1 for _ in range(depth) if rng.random() < q)
        else:
            n_alt = sum(1 for _ in range(depth) if rng.random() < p)
        off = rng.choice(OFFSETS)
        n_assumed = max(2, cn + off)
        ref[i], alt[i], assumed[i] = depth - n_alt, n_alt, n_assumed
        y[i] = int(alt_copies == cn)
        gen_id[i], offset[i] = g, n_assumed - cn
    total = ref + alt
    feats = np.column_stack([
        ref.astype(np.float64),
        alt.astype(np.float64),
        assumed.astype(np.float64),
        alt / np.maximum(total, 1),
        np.log(np.maximum(total, 1)),
    ])
    return feats, y, {"ref": ref, "alt": alt, "assumed": assumed,
                      "gen": gen_id, "offset": offset, "depth": total}


def analytic_calls(meta) -> np.ndarray:
    """P(no wild-type copy) >= 0.5 from the shipped path, same inputs."""
    ref, alt, assumed = meta["ref"], meta["alt"], meta["assumed"]
    out = np.empty(len(ref), dtype=np.int64)
    for i in range(len(ref)):
        post = posterior_from_counts_extended(
            int(ref[i]), int(alt[i]), copy_numbers=(int(assumed[i]),),
            include_subclonal=False, concentration=CONCENTRATION,
            error_rate=ERROR_RATE)
        no_wt, _, _, _, _ = _dosage_components(post)
        out[i] = int(no_wt >= 0.5)
    return out


def balanced_accuracy(y: np.ndarray, pred: np.ndarray) -> float:
    pos, neg = y == 1, y == 0
    if not pos.any() or not neg.any():
        return float("nan")
    return 0.5 * ((pred[pos] == 1).mean() + (pred[neg] == 0).mean())


def paired_bootstrap(y, net, ana, reps=10_000, seed=20261225):
    """95% CI on (net - analytic) balanced accuracy, resampling rows."""
    rng = np.random.default_rng(seed)
    n = len(y)
    diffs = np.empty(reps)
    for r in range(reps):
        idx = rng.integers(0, n, n)
        diffs[r] = (balanced_accuracy(y[idx], net[idx])
                    - balanced_accuracy(y[idx], ana[idx]))
    return float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", type=pathlib.Path)
    ap.add_argument("--scale", type=float, default=1.0,
                    help="scale every split size, for a smoke run; 1.0 is as registered")
    args = ap.parse_args(argv)
    s = args.scale
    if s != 1.0:
        print(f"  !! SMOKE RUN at scale {s}: not the registered run")

    from sklearn.neural_network import MLPClassifier
    from sklearn.preprocessing import StandardScaler

    t0 = time.time()
    print("  generating (seed-disjoint splits, as registered)")
    Xtr, ytr, _ = generate(int(N_TRAIN * s), "20261225:train", TRUE_COPY_NUMBERS)
    Xva, yva, mva = generate(int(N_VAL * s), "20261225:val", TRUE_COPY_NUMBERS)
    Xte, yte, mte = generate(int(N_TEST * s), "20261225:test", TRUE_COPY_NUMBERS)
    Xoo, yoo, moo = generate(int(N_OOD * s), "20261225:ood", OOD_COPY_NUMBERS)
    print(f"    train {len(ytr):,}  val {len(yva):,}  test {len(yte):,}  ood {len(yoo):,}"
          f"   ({time.time()-t0:.0f}s)")
    print(f"    all-mutant prevalence: train {ytr.mean():.3f}  test {yte.mean():.3f}")

    # Input standardisation, fit on train only. Deterministic preprocessing of
    # the registered features, not an additional feature.
    scaler = StandardScaler().fit(Xtr)
    Xtr_s, Xva_s, Xte_s, Xoo_s = (scaler.transform(X) for X in (Xtr, Xva, Xte, Xoo))

    print("  training the three registered architectures")
    fits = {}
    for hidden in ARCHITECTURES:
        t = time.time()
        clf = MLPClassifier(hidden_layer_sizes=hidden, activation="relu",
                            solver="adam", learning_rate_init=LEARNING_RATE,
                            batch_size=BATCH_SIZE, max_iter=EPOCHS,
                            random_state=20261225, shuffle=True, verbose=False)
        clf.fit(Xtr_s, ytr)
        va = balanced_accuracy(yva, clf.predict(Xva_s))
        curve = list(clf.loss_curve_)
        fits[hidden] = {"clf": clf, "val_balanced_accuracy": va,
                        "loss_first": curve[0], "loss_last": curve[-1]}
        print(f"    {hidden}: val balanced acc {va:.4f}   "
              f"loss {curve[0]:.4f} -> {curve[-1]:.4f}   ({time.time()-t:.0f}s)")

    best = max(ARCHITECTURES, key=lambda h: fits[h]["val_balanced_accuracy"])
    print(f"  selected on VALIDATION only: {best}")
    clf = fits[best]["clf"]

    # --- not-evaluable branch 1: did it fit at all?
    ratio = fits[best]["loss_last"] / fits[best]["loss_first"]
    fit_ok = ratio < LOSS_FLOOR_RATIO
    print(f"  training loss ratio {ratio:.3f} (floor {LOSS_FLOOR_RATIO}): "
          f"{'fitted' if fit_ok else 'DID NOT FIT -> not evaluable'}")

    print("  scoring the test set ONCE")
    net_te = clf.predict(Xte_s)
    ana_te = analytic_calls(mte)

    bb_off = (mte["gen"] == 0) & (mte["offset"] != 0)      # primary cells
    off0 = mte["offset"] == 0                               # control cells
    prim = {
        "n": int(bb_off.sum()),
        "net": balanced_accuracy(yte[bb_off], net_te[bb_off]),
        "analytic": balanced_accuracy(yte[bb_off], ana_te[bb_off]),
    }
    prim["difference"] = prim["net"] - prim["analytic"]
    lo, hi = paired_bootstrap(yte[bb_off], net_te[bb_off], ana_te[bb_off])
    prim["ci95"] = [lo, hi]

    ctrl = {
        "n": int(off0.sum()),
        "net": balanced_accuracy(yte[off0], net_te[off0]),
        "analytic": balanced_accuracy(yte[off0], ana_te[off0]),
    }
    ctrl["difference"] = ctrl["net"] - ctrl["analytic"]

    net_oo = clf.predict(Xoo_s)
    ana_oo = analytic_calls(moo)
    ood = {
        "n": len(yoo),
        "net": balanced_accuracy(yoo, net_oo),
        "analytic": balanced_accuracy(yoo, ana_oo),
    }
    ood["difference"] = ood["net"] - ood["analytic"]

    # --- not-evaluable branch 2: does the analytic baseline reproduce the
    # already-published cells? Checked at the exact recorded conditions.
    checks = []
    for cn, off, depth, recorded in ((4, -2, 50, 0.188), (4, -2, 400, 0.210),
                                     (8, 0, 50, 0.968), (8, 0, 400, 0.980)):
        rng = random.Random(f"harness:{cn}:{off}:{depth}")
        hit = tot = 0
        for _ in range(2000):
            alt_copies = cn - 1 if off == -2 else rng.randint(1, cn)
            p = _true_fraction(alt_copies, cn)
            a = max(p * CONCENTRATION, 1e-6)
            b = max((1 - p) * CONCENTRATION, 1e-6)
            q = rng.betavariate(a, b)
            n_alt = sum(1 for _ in range(depth) if rng.random() < q)
            post = posterior_from_counts_extended(
                depth - n_alt, n_alt, copy_numbers=(max(2, cn + off),),
                include_subclonal=False, concentration=CONCENTRATION,
                error_rate=ERROR_RATE)
            no_wt, _, _, _, _ = _dosage_components(post)
            called = no_wt >= 0.5
            hit += called if off == -2 else (called == (alt_copies == cn))
            tot += 1
        got = hit / tot
        checks.append({"cn": cn, "offset": off, "depth": depth,
                       "recorded": recorded, "reproduced": round(got, 4),
                       "within_tolerance": abs(got - recorded) <= HARNESS_TOLERANCE})
    harness_ok = all(c["within_tolerance"] for c in checks)

    # --- verdict, by the rule fixed in the registration
    if not fit_ok or not harness_ok:
        verdict = "NOT EVALUABLE"
    elif prim["difference"] >= POSITIVE_MARGIN and lo > 0:
        verdict = "POSITIVE: learned model better"
    elif prim["difference"] < POSITIVE_MARGIN and max(prim["net"], prim["analytic"]) < 0.75:
        verdict = "NEITHER RECOVERS THE STATE"
    else:
        verdict = "NEGATIVE: analytic model holds"
    if ctrl["difference"] >= POSITIVE_MARGIN:
        verdict += "; CONTROL FAILED (net wins at offset 0) -> primary VOID"

    print()
    print(f"  primary (beta-binomial, offset != 0, n={prim['n']:,})")
    print(f"    analytic  {prim['analytic']:.4f}")
    print(f"    network   {prim['net']:.4f}")
    print(f"    diff      {prim['difference']:+.4f}   95% CI [{lo:+.4f}, {hi:+.4f}]")
    print(f"  control (offset == 0, n={ctrl['n']:,}): analytic {ctrl['analytic']:.4f}, "
          f"net {ctrl['net']:.4f}, diff {ctrl['difference']:+.4f}")
    print(f"  out-of-distribution (CN 10,12): analytic {ood['analytic']:.4f}, "
          f"net {ood['net']:.4f}, diff {ood['difference']:+.4f}")
    print(f"  harness check vs published cells: {'OK' if harness_ok else 'FAILED'}")
    for c in checks:
        print(f"    CN{c['cn']} off{c['offset']:+d} d{c['depth']}: recorded "
              f"{c['recorded']:.3f}, reproduced {c['reproduced']:.3f} "
              f"{'ok' if c['within_tolerance'] else 'OUT OF TOLERANCE'}")
    print()
    print(f"  VERDICT: {verdict}")

    report = {
        "registration": "ANALYSIS_PLAN.md v1.26",
        "scale": s,
        "selected_architecture": list(best),
        "validation_by_architecture": {
            str(h): fits[h]["val_balanced_accuracy"] for h in ARCHITECTURES},
        "loss_ratio": ratio,
        "primary": prim, "control": ctrl, "out_of_distribution": ood,
        "harness_checks": checks,
        "verdict": verdict,
        "note": ("synthetic; no biological claim; not a substitute for v1.24"),
    }
    if args.json:
        args.json.write_text(json.dumps(report, indent=1, sort_keys=True, default=float)
                             + "\n", encoding="utf-8")
        print(f"  wrote {args.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
