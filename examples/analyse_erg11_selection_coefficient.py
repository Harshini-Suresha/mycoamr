"""ESM-2 against the continuous DMS selection coefficient. ANALYSIS_PLAN.md v1.31.

Reuses the GPU-computed log-likelihood ratios from v1.28 unchanged. Only the
response variable differs: the selection coefficient itself rather than its sign.

The primary is position-controlled, because v1.30 showed position carries nearly
all of the binarised signal. Per-position means are removed from both variables
and the residuals correlated, per drug.
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import random
import re
import statistics
from collections import defaultdict

# Fixed by the registration.
RHO_MARGIN = 0.20
DRUGS_REQUIRED = 4
SHUFFLE_TOL = 0.03
MIN_POSITIONS = 30
MIN_PER_POSITION = 3
BOOTSTRAP_REPS = 10_000
BOOTSTRAP_DIFF_REPS = 2_000
SEED = 20261225
SUB = re.compile(r"^([A-Z])(\d+)([A-Z])$")
NUM = re.compile(r"(-?\d+\.?\d*(?:[eE][-+]?\d+)?)")
GENES = ("ERG11", "CYP51", "ERG11/CYP51")


def _ranks(xs: list[float]) -> list[float]:
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    out = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def spearman(xs: list[float], ys: list[float]) -> float:
    if len(xs) < 3:
        return float("nan")
    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry, strict=True))
    dx = sum((a - mx) ** 2 for a in rx) ** 0.5
    dy = sum((b - my) ** 2 for b in ry) ** 0.5
    return num / (dx * dy) if dx and dy else float("nan")


def within_position(rows: list[tuple[int, float, float]]) -> tuple[list[float], list[float]]:
    """Remove each position's mean from both variables, keeping usable positions."""
    bypos: dict[int, list[tuple[float, float]]] = defaultdict(list)
    for pos, x, y in rows:
        bypos[pos].append((x, y))
    xs: list[float] = []
    ys: list[float] = []
    for vals in bypos.values():
        if len(vals) < MIN_PER_POSITION:
            continue
        mx = statistics.fmean(v[0] for v in vals)
        my = statistics.fmean(v[1] for v in vals)
        for x, y in vals:
            xs.append(x - mx)
            ys.append(y - my)
    return xs, ys


def _usable_positions(rows: list[tuple[int, float, float]]) -> int:
    counts: dict[int, int] = defaultdict(int)
    for pos, _, _ in rows:
        counts[pos] += 1
    return sum(1 for n in counts.values() if n >= MIN_PER_POSITION)


def boot_ci(xs: list[float], ys: list[float], rng: random.Random) -> tuple[float, float]:
    n = len(xs)
    vals = []
    for _ in range(BOOTSTRAP_REPS):
        idx = [rng.randrange(n) for _ in range(n)]
        r = spearman([xs[i] for i in idx], [ys[i] for i in idx])
        if r == r:
            vals.append(r)
    vals.sort()
    return vals[int(0.025 * (len(vals) - 1))], vals[int(0.975 * (len(vals) - 1))]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--llr", type=pathlib.Path, required=True)
    ap.add_argument("--fungamr", type=pathlib.Path,
                    default=pathlib.Path.home() / "Library/Caches/mycoamr/FungAMR_070425.tsv")
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    report: dict[str, object] = {
        "plan_section": "v1.31",
        "rho_margin": RHO_MARGIN, "drugs_required": DRUGS_REQUIRED,
        "scores": "ESM-2 650M masked-marginal LLR, reused from v1.28 unchanged",
        "response": "DMS selection coefficient (continuous)",
        "primary_is": "within-position Spearman, per drug",
    }

    with args.llr.open() as fh:
        llr = {(int(r["position"]), r["wild_type"], r["mutant"]): float(r["llr"])
               for r in csv.DictReader(fh, delimiter="\t")}

    with args.fungamr.open(encoding="utf-8", errors="replace") as fh:
        bydrug: dict[str, list[tuple[int, float, float, str, str]]] = defaultdict(list)
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["gene or protein name"].strip().upper() not in GENES:
                continue
            if "albicans" not in r["species"].lower():
                continue
            if r["confidence score"].strip() not in ("3.0", "-3.0"):
                continue
            m = SUB.match(r["mutation"].strip())
            n = NUM.search(r["MIC"].strip())
            if not m or not n:
                continue
            key = (int(m.group(2)), m.group(1), m.group(3))
            if key not in llr:
                continue
            bydrug[r["drug"].strip()].append(
                (key[0], llr[key], float(n.group(1)), m.group(1), m.group(3)))

    print(f"  drugs: {len(bydrug)}   joined rows: {sum(len(v) for v in bydrug.values()):,}")
    if not bydrug:
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = "LLR and coefficient tables could not be joined"
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print("NOT EVALUABLE: join failed")
        return 0

    rng = random.Random(SEED)
    per_drug: dict[str, dict[str, object]] = {}
    passing = 0
    for drug in sorted(bydrug):
        recs = bydrug[drug]
        rows = [(p, x, y) for p, x, y, _, _ in recs]
        if _usable_positions(rows) < MIN_POSITIONS:
            per_drug[drug] = {"not_evaluable": "too few usable positions"}
            continue
        raw = spearman([x for _, x, _ in rows], [y for _, _, y in rows])
        wx, wy = within_position(rows)
        wr = spearman(wx, wy)
        lo, hi = boot_ci(wx, wy, rng)
        ok = abs(wr) >= RHO_MARGIN and (lo > 0 or hi < 0)
        passing += ok
        per_drug[drug] = {
            "n": len(rows), "usable_positions": _usable_positions(rows),
            "raw_spearman": round(raw, 4),
            "within_position_spearman": round(wr, 4),
            "ci95": [round(lo, 4), round(hi, 4)],
            "meets_margin": bool(ok),
        }
        print(f"  {drug:<15} n={len(rows):>5}  raw rho {raw:+.4f}   "
              f"within-position rho {wr:+.4f}  CI [{lo:+.4f}, {hi:+.4f}]"
              f"{'  <- meets margin' if ok else ''}")

    # Controls, per drug, paired against ESM on identical rows.
    #
    # The first version computed the identity baseline on one drug and compared
    # it against ESM's BEST drug, which is the comparison most favourable to
    # ESM, and never tested whether the gap exceeded noise. Both are fixed here:
    # each drug is compared against itself, and the difference is bootstrapped by
    # resampling POSITIONS, which keeps the two predictors paired on the same
    # rows and respects the within-position construction.
    controls: dict[str, object] = {}
    beats_identity = 0
    for drug in sorted(bydrug):
        recs = bydrug[drug]
        acc2: dict[tuple[str, str], list[float]] = defaultdict(list)
        for _, _, y, wt, mu in recs:
            acc2[(wt, mu)].append(y)
        totals = {k: (sum(v), len(v)) for k, v in acc2.items()}
        pairs = []
        for p_, x, y, wt, mu in recs:
            total, count = totals[(wt, mu)]
            if count > 1:
                pairs.append((p_, x, (total - y) / (count - 1), y))
        if not pairs:
            continue
        ex, ey = within_position([(p_, x, y) for p_, x, _, y in pairs])
        ix, iy = within_position([(p_, i, y) for p_, _, i, y in pairs])
        r_esm, r_id = spearman(ex, ey), spearman(ix, iy)

        shuf_rows = []
        bypos2: dict[int, list[tuple[float, float]]] = defaultdict(list)
        for p_, x, _, y in pairs:
            bypos2[p_].append((x, y))
        for p_, vals in bypos2.items():
            ys = [v[1] for v in vals]
            rng.shuffle(ys)
            for (x, _), y in zip(vals, ys, strict=True):
                shuf_rows.append((p_, x, y))
        sx, sy = within_position(shuf_rows)
        r_shuf = spearman(sx, sy)

        grouped: dict[int, list[tuple[float, float, float]]] = defaultdict(list)
        for p_, x, i, y in pairs:
            grouped[p_].append((x, i, y))
        keys = list(grouped)
        diffs = []
        for _ in range(BOOTSTRAP_DIFF_REPS):
            samp = [grouped[keys[rng.randrange(len(keys))]] for _ in range(len(keys))]
            er = within_position([(j, v[0], v[2]) for j, g in enumerate(samp) for v in g])
            ir = within_position([(j, v[1], v[2]) for j, g in enumerate(samp) for v in g])
            a, b = spearman(*er), spearman(*ir)
            if a == a and b == b:
                diffs.append(a - b)
        diffs.sort()
        dlo = diffs[int(0.025 * (len(diffs) - 1))]
        dhi = diffs[int(0.975 * (len(diffs) - 1))]
        wins = dlo > 0
        beats_identity += wins
        controls[drug] = {
            "esm_rho": round(r_esm, 4),
            "identity_loo_rho": round(r_id, 4),
            "difference": round(r_esm - r_id, 4),
            "difference_ci95": [round(dlo, 4), round(dhi, 4)],
            "esm_beats_identity": bool(wins),
            "shuffled_rho": round(r_shuf, 4),
            "shuffled_within_tolerance": bool(abs(r_shuf) <= SHUFFLE_TOL),
        }
        print(f"  {drug:<15} ESM {r_esm:+.4f}  identity {r_id:+.4f}  "
              f"diff {r_esm - r_id:+.4f} CI [{dlo:+.4f}, {dhi:+.4f}]"
              f"{'  <- ESM ahead' if wins else '  <- not separable'}")

    shuffle_ok = all(bool(v["shuffled_within_tolerance"]) for v in controls.values())

    report["per_drug"] = per_drug
    report["controls"] = controls
    report["drugs_esm_beats_identity"] = beats_identity
    report["drugs_meeting_margin"] = passing

    evaluable = [d for d, v in per_drug.items() if "within_position_spearman" in v]
    if not shuffle_ok:
        verdict = "NOT EVALUABLE: a shuffled control fell outside tolerance; harness suspect"
    elif beats_identity < len(controls):
        verdict = (f"UNINFORMATIVE: ESM is not separable from residue identity in "
                   f"{len(controls) - beats_identity} of {len(controls)} drugs")
    elif passing >= DRUGS_REQUIRED:
        verdict = (f"POSITIVE: within-position correlation at or above {RHO_MARGIN} "
                   f"in {passing} of {len(evaluable)} drugs, and ahead of residue "
                   f"identity in {beats_identity} of {len(controls)}")
    else:
        verdict = (f"NEGATIVE: margin met in only {passing} of {len(evaluable)} drugs, "
                   f"below the required {DRUGS_REQUIRED}")
    report["verdict"] = verdict

    print(f"\n  shuffled controls within tolerance: {shuffle_ok}")
    print(f"  drugs where ESM is ahead of residue identity: "
          f"{beats_identity} of {len(controls)}")
    print(f"\n  VERDICT: {verdict}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"  written: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
