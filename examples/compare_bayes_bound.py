"""The analytic posterior against the Bayes-optimal bound.

Implements ANALYSIS_PLAN.md v1.30, registered before anything was run.

v1.29 failed a guard that required training loss to fall to 0.60 of its start.
Computing the Bayes-optimal cross-entropy afterwards showed the network had
reached it: the model was optimal, not undertrained. This arm replaces that
guard with one referenced to the computable oracle, and ONLY that guard -- the
primary margin is unchanged at 0.02 absolute ECE with a CI excluding zero.

**Read the registration before the numbers.** v1.26 already asked whether a
learned model beats the analytic posterior on accuracy with copy number supplied,
and returned NEGATIVE. This arm asks a different question about a different
object: it estimates the joint posterior over (copy number, alt copies) from read
counts alone and marginalises copy number out, then compares the **calibration**
of P(no wild-type copy). Rescoring this on balanced accuracy against a supplied
copy number would turn it back into v1.26 and is not permitted afterwards.

The expected outcome, recorded in advance, is NEGATIVE.

Usage:
    python examples/compare_amortized_posterior.py --out <json> [--scale 1.0]
"""

from __future__ import annotations

import argparse
import itertools
import json
import pathlib
import random
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

from mycoamr.benchmark.calibration import expected_calibration_error
from mycoamr.zygosity import posterior_from_counts_extended
from mycoamr.zygosity.buffering import _dosage_components

# Every constant below is fixed by the registration.
COPY_NUMBERS = (2, 3, 4, 5, 6, 7, 8)
CONCENTRATION = 20.0
ERROR_RATE = 0.01
DEPTH_LO, DEPTH_HI = 10, 400
N_TRAIN, N_VAL, N_TEST = 1_500_000, 200_000, 200_000
ECE_MARGIN = 0.02            # absolute improvement required
ORACLE_TOLERANCE = 0.02   # val CE must come within this of the computed oracle
ARCHITECTURES = ((128, 128), (256, 256), (256, 256, 256))
BOOTSTRAP_REPS = 10_000
N_BINS = 10
# disjoint from v1.26's "20261225:*" and v1.29's "20261226:npe:*" tags
SEED_TRAIN, SEED_VAL, SEED_TEST = "20261227:bound:train", "20261227:bound:val", "20261227:bound:test"

# joint state space: (n, k) for n in COPY_NUMBERS, k in 0..n
STATES = [(n, k) for n in COPY_NUMBERS for k in range(n + 1)]
STATE_INDEX = {s: i for i, s in enumerate(STATES)}
NO_WT_STATES = np.array([i for i, (n, k) in enumerate(STATES) if k == n])
# the generator draws n uniformly from COPY_NUMBERS then k uniformly on 0..n
LOG_PRIOR = np.array([-np.log(len(COPY_NUMBERS)) - np.log(n + 1) for n, k in STATES])


def generate(n_rows: int, seed_tag: str):
    """Read counts from the package's own generative model."""
    rng = random.Random(seed_tag)
    X = np.empty((n_rows, 4), dtype=np.float32)
    y = np.empty(n_rows, dtype=np.int64)
    counts = np.empty((n_rows, 2), dtype=np.int64)
    for i in range(n_rows):
        n = rng.choice(COPY_NUMBERS)
        k = rng.randint(0, n)
        depth = round(10 ** rng.uniform(np.log10(DEPTH_LO), np.log10(DEPTH_HI)))
        depth = max(1, depth)
        # expected alt fraction with sequencing error folded in
        p = k / n
        p = p * (1 - ERROR_RATE) + (1 - p) * ERROR_RATE
        # beta-binomial via a beta draw then a binomial draw
        a, b = max(p * CONCENTRATION, 1e-6), max((1 - p) * CONCENTRATION, 1e-6)
        q = rng.betavariate(a, b)
        alt = sum(1 for _ in range(depth) if rng.random() < q)
        ref = depth - alt
        X[i] = (ref, alt, np.log10(depth), alt / depth if depth else 0.0)
        y[i] = STATE_INDEX[(n, k)]
        counts[i] = (ref, alt)
    return X, y, counts


def _oracle_posterior(ref: int, alt: int) -> np.ndarray:
    """The true posterior over states, from the generator's own beta-binomial."""
    from scipy.stats import betabinom
    ll = np.empty(len(STATES))
    for i, (n, k) in enumerate(STATES):
        p = k / n
        p = p * (1 - ERROR_RATE) + (1 - p) * ERROR_RATE
        ll[i] = betabinom.logpmf(alt, ref + alt,
                                 p * CONCENTRATION, (1 - p) * CONCENTRATION)
    ll = ll + LOG_PRIOR
    ll -= ll.max()
    post = np.exp(ll)
    return post / post.sum()


def oracle_arrays(counts: np.ndarray, y: np.ndarray):
    """(cross-entropy of the oracle, its P(no wild-type copy) per row)."""
    ce, pnw = 0.0, np.empty(len(counts))
    for i, (ref, alt) in enumerate(counts):
        post = _oracle_posterior(int(ref), int(alt))
        ce += -np.log(max(post[y[i]], 1e-12))
        pnw[i] = post[NO_WT_STATES].sum()
    return ce / len(counts), pnw


def analytic_p_no_wt(counts: np.ndarray) -> np.ndarray:
    """The library's own answer when copy number is unknown: marginalise 2..8."""
    out = np.empty(len(counts), dtype=np.float64)
    for i, (ref, alt) in enumerate(counts):
        post = posterior_from_counts_extended(
            int(ref), int(alt), copy_numbers=COPY_NUMBERS,
            include_subclonal=False, error_rate=ERROR_RATE,
            concentration=CONCENTRATION,
        )
        out[i] = _dosage_components(post)[0]
    return out


def ece(probs: np.ndarray, truth: np.ndarray) -> float:
    """ECE via the package's own implementation, so the two are comparable."""
    table = []
    edges = np.linspace(0.0, 1.0, N_BINS + 1)
    for lo, hi in itertools.pairwise(edges):
        m = (probs >= lo) & (probs < hi if hi < 1.0 else probs <= hi)
        if not m.any():
            continue
        table.append({
            "mean_confidence": float(probs[m].mean()),
            "accuracy": float(truth[m].mean()),
            "n": int(m.sum()),
        })
    return float(expected_calibration_error(table))


def paired_bootstrap_ece(probs_a, probs_b, truth, reps=BOOTSTRAP_REPS, seed=20261226):
    """95% CI on ECE(analytic) - ECE(network); positive means the network is better."""
    rng = np.random.default_rng(seed)
    n = len(truth)
    diffs = np.empty(reps)
    for r in range(reps):
        idx = rng.integers(0, n, n)
        diffs[r] = ece(probs_a[idx], truth[idx]) - ece(probs_b[idx], truth[idx])
    return float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    ap.add_argument("--scale", type=float, default=1.0,
                    help="fraction of the registered row counts, for smoke runs")
    ap.add_argument("--bootstrap-reps", type=int, default=BOOTSTRAP_REPS)
    args = ap.parse_args()

    report: dict[str, object] = {
        "plan_section": "v1.30",
        "question": "calibration of P(no wild-type copy) with copy number unknown",
        "not_a_rerun_of": "v1.26 scored accuracy with copy number supplied",
        "ece_margin": ECE_MARGIN,
        "seed_tags": [SEED_TRAIN, SEED_VAL, SEED_TEST],
        "expected_outcome_recorded_in_advance": "NEGATIVE",
    }

    try:
        import torch
        import torch.nn as nn
    except ImportError:
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = "torch is unavailable on this runner"
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print("NOT EVALUABLE: torch unavailable")
        return 0

    device = "cuda" if torch.cuda.is_available() else "cpu"
    report["device"] = device
    report["gpu_name"] = (torch.cuda.get_device_name(0)
                          if device == "cuda" else None)
    print(f"  device: {device}"
          + (f" ({report['gpu_name']})" if report["gpu_name"] else ""))

    s = args.scale
    t0 = time.time()
    print("  generating (seed tags disjoint from v1.26)")
    Xtr, ytr, _ = generate(int(N_TRAIN * s), SEED_TRAIN)
    Xva, yva, cva = generate(int(N_VAL * s), SEED_VAL)
    Xte, yte, cte = generate(int(N_TEST * s), SEED_TEST)
    print(f"    train {len(ytr):,}  val {len(yva):,}  test {len(yte):,}"
          f"   ({time.time() - t0:.0f}s)")

    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9
    def prep(X):
        return torch.tensor((X - mu) / sd, dtype=torch.float32, device=device)

    Ttr, Tva, Tte = prep(Xtr), prep(Xva), prep(Xte)
    Ytr = torch.tensor(ytr, device=device)
    Yva = torch.tensor(yva, device=device)

    print("  computing the Bayes-optimal bound on validation (closed form)")
    t1 = time.time()
    oracle_ce_val, _ = oracle_arrays(cva, yva)
    report["oracle_cross_entropy_val"] = round(oracle_ce_val, 6)
    print(f"    oracle cross-entropy: {oracle_ce_val:.4f}   ({time.time()-t1:.0f}s)")

    lossfn = nn.CrossEntropyLoss()
    batch, epochs = 8192, 14
    trials = []
    for arch in ARCHITECTURES:
        torch.manual_seed(20261227)
        layers, prev = [], 4
        for width in arch:
            layers += [nn.Linear(prev, width), nn.ReLU()]
            prev = width
        layers.append(nn.Linear(prev, len(STATES)))
        net = nn.Sequential(*layers).to(device)
        opt = torch.optim.Adam(net.parameters(), lr=1e-3)
        for _ in range(epochs):
            net.train()
            perm = torch.randperm(len(Ytr), device=device)
            for i in range(0, len(perm), batch):
                idx = perm[i:i + batch]
                opt.zero_grad()
                lossfn(net(Ttr[idx]), Ytr[idx]).backward()
                opt.step()
        net.eval()
        with torch.no_grad():
            vl = lossfn(net(Tva), Yva).item()
        gap = vl - oracle_ce_val
        trials.append({"arch": list(arch), "val_ce": round(vl, 6), "gap_to_oracle": round(gap, 6)})
        print(f"    {arch!s:<18} val CE {vl:.4f}   gap to oracle {gap:+.4f}")
    report["architectures"] = trials

    # selection on VALIDATION only, as registered
    best = min(trials, key=lambda t: t["val_ce"])
    report["selected"] = best["arch"]
    print(f"    selected on validation only: {tuple(best['arch'])}")

    if best["gap_to_oracle"] > ORACLE_TOLERANCE:
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = (f"best validation cross-entropy {best['val_ce']:.4f} is "
                            f"{best['gap_to_oracle']:.4f} above the oracle "
                            f"{oracle_ce_val:.4f}, outside the registered {ORACLE_TOLERANCE}")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print(f"NOT EVALUABLE: {report['reason']}")
        return 0

    # retrain the selected architecture and score the test set ONCE
    torch.manual_seed(20261227)
    layers, prev = [], 4
    for width in best["arch"]:
        layers += [nn.Linear(prev, width), nn.ReLU()]
        prev = width
    layers.append(nn.Linear(prev, len(STATES)))
    net = nn.Sequential(*layers).to(device)
    opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    for _ in range(epochs):
        net.train()
        perm = torch.randperm(len(Ytr), device=device)
        for i in range(0, len(perm), batch):
            idx = perm[i:i + batch]
            opt.zero_grad()
            lossfn(net(Ttr[idx]), Ytr[idx]).backward()
            opt.step()
    net.eval()
    with torch.no_grad():
        probs = torch.softmax(net(Tte), dim=1).cpu().numpy()
    net_p = probs[:, NO_WT_STATES].sum(axis=1)

    print("  analytic comparator: marginalising copy number over 2..8")
    ana_p = analytic_p_no_wt(cte)
    print("  oracle posterior on the test rows")
    _, ora_p = oracle_arrays(cte, yte)

    truth = np.isin(yte, NO_WT_STATES).astype(float)
    ece_ana, ece_net, ece_ora = ece(ana_p, truth), ece(net_p, truth), ece(ora_p, truth)
    improvement = ece_ana - ece_net
    lo, hi = paired_bootstrap_ece(ana_p, net_p, truth, reps=args.bootstrap_reps)

    report["primary"] = {
        "n_test": len(truth),
        "all_mutant_prevalence": round(float(truth.mean()), 4),
        "ece_analytic": round(ece_ana, 6),
        "ece_network": round(ece_net, 6),
        "improvement": round(improvement, 6),
        "ci95": [round(lo, 6), round(hi, 6)],
    }
    report["secondary_oracle"] = {
        "ece_oracle": round(ece_ora, 6),
        "analytic_minus_oracle": round(ece_ana - ece_ora, 6),
        "network_minus_oracle": round(ece_net - ece_ora, 6),
        "misspecification_flag": bool(abs(ece_ana - ece_ora) > ECE_MARGIN),
    }

    cn2 = np.array([STATES[i][0] == 2 for i in yte])
    ctrl = ece(ana_p[cn2], truth[cn2]) - ece(net_p[cn2], truth[cn2])
    report["control_cn2"] = {
        "n": int(cn2.sum()),
        "improvement": round(ctrl, 6),
        "voids_primary": bool(ctrl > ECE_MARGIN),
    }

    if report["control_cn2"]["voids_primary"]:
        report["verdict"] = "VOID: network beat the exact analytic posterior at copy number 2"
    elif improvement >= ECE_MARGIN and lo > 0.0:
        report["verdict"] = ("POSITIVE: the amortized posterior is better calibrated; "
                             "licenses a copy-number prior in the analytic model")
    else:
        report["verdict"] = "NEGATIVE: the analytic posterior holds"

    print(f"\n  primary (copy number unknown, n={len(truth):,})")
    print(f"    ECE analytic {ece_ana:.4f} | network {ece_net:.4f} | oracle {ece_ora:.4f}")
    print(f"    improvement {improvement:+.4f}  95% CI [{lo:+.4f}, {hi:+.4f}]"
          f"   margin {ECE_MARGIN} AND CI excluding zero")
    print(f"  analytic vs oracle: {ece_ana - ece_ora:+.4f}"
          f"  {'MISSPECIFIED' if report['secondary_oracle']['misspecification_flag'] else '(within margin)'}")
    print(f"  control at CN 2 (n={int(cn2.sum()):,}): {ctrl:+.4f}"
          f" {'VOIDS PRIMARY' if report['control_cn2']['voids_primary'] else 'ok'}")
    print(f"\n  VERDICT: {report['verdict']}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"  written: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
