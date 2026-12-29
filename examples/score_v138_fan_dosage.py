"""Run plan v1.38: allele dosage at *ERG11* in the Fan 2023 global cohort.

    python examples/score_v138_fan_dosage.py --vcf-dir <dir> --out-dir <dir>
    python examples/score_v138_fan_dosage.py --self-test

Implements `ANALYSIS_PLAN.md` section "Allele dosage at *ERG11* in the Fan
2023 global cohort, v1.38" and makes no choice the plan leaves open. The
statistical machinery -- OLS, Freedman-Lane, isolate bootstrap, delta-AIC --
is copied from `examples/gong_allele_dosage.py` unchanged, because v1.38
registers "identical machinery to v1.24" and reimplementing it would silently
allow a different answer.

Written before any read was fetched and before the zygosity-by-MIC
cross-tab was opened, so the thresholds below cannot have been chosen to suit
a result. ``--self-test`` exercises it on synthetic cohorts whose answers are
known by construction and touches no cohort data.

Two things this deliberately does not do. It never reads Fan's
``ERG11 Heterozygosity`` column -- zygosity is re-derived from the reads via
the package's published path, and the cohort file carries their column under a
name that says it is not a predictor. And it does not drop censored MICs from
the primary: they enter at their boundary value, with the exclusion run as the
registered sensitivity.

*C. tropicalis* *ERG11* is identified by gene symbol in the ``BCSQ``
consequence field rather than by hardcoded coordinates, because the calling
path annotates with ``bcftools csq`` against the MYA-3404 reference and the
symbol is stable where contig coordinates are not.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import pathlib
import random
import re
import sys
from typing import Any

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mycoamr import p_no_wild_type_copy, posterior_from_counts

SEED = 20261228
PERMUTATIONS = 10_000
BOOTSTRAPS = 10_000
GENE = "ERG11"

# Registered not-evaluable floors, identical to v1.24. Never move these.
MIN_CALLED = 30
MIN_HET_CALLS = 5
MIN_PER_STRATUM = 3
P_NO_WT_CUT = 0.95

# Registered decision thresholds, identical to v1.24.
ALPHA = 0.05
MAX_DELTA_AIC = -2.0

# CLSI breakpoint for fluconazole against C. tropicalis, used only to form the
# resistant/susceptible strata the not-evaluable floor counts.
RESISTANT_MIC = 8.0

SUB_RE = re.compile(r"^(\d+)([A-Z*])>(\d+)([A-Z*])$")


# ---------------------------------------------------------------- parsing


def parse_mic(raw: str) -> tuple[float | None, bool]:
    """Fan's MIC cell to (value, censored). Boundary value kept, per the plan."""
    if raw is None:
        return None, False
    text = raw.split("/")[0].strip()
    if not text:
        return None, False
    censored = text[0] in "<>" or text.startswith((">=", "<="))
    number = text.lstrip("<>=\u2264\u2265").strip()
    try:
        return float(number), censored
    except ValueError:
        return None, False


def erg11_missense(vcf: pathlib.Path) -> list[dict[str, Any]]:
    """Every ERG11 missense call in one VCF, with its (ref, alt) depths."""
    out: list[dict[str, Any]] = []
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10 or "BCSQ=" not in parts[7]:
                continue
            for field in parts[7].split(";"):
                if not field.startswith("BCSQ="):
                    continue
                for csq in field[5:].split(","):
                    bits = csq.split("|")
                    if len(bits) < 6 or bits[1] != GENE or "missense" not in bits[0]:
                        continue
                    m = SUB_RE.match(bits[5]) if len(bits) > 5 else None
                    if not m:
                        continue
                    ad = _ad(parts[8], parts[9])
                    if ad is None:
                        continue
                    ref_n, alt_n = ad
                    out.append(
                        {
                            "substitution": f"{m.group(2)}{m.group(1)}{m.group(4)}",
                            "residue": int(m.group(1)),
                            "ref_depth": ref_n,
                            "alt_depth": alt_n,
                        }
                    )
    return out


def _ad(fmt: str, sample: str) -> tuple[int, int] | None:
    keys = fmt.split(":")
    vals = sample.split(":")
    if "AD" not in keys or len(vals) < len(keys):
        return None
    ad = vals[keys.index("AD")].split(",")
    if len(ad) < 2:
        return None
    try:
        return int(ad[0]), int(ad[1])
    except ValueError:
        return None


def p_no_wt(ref_depth: int, alt_depth: int) -> float:
    """The package's published path, so this is what a library user would get.

    `p_no_wild_type_copy` returns a `BufferingEstimate`, not a number; the
    headline metric is its `.probability` field. The first real-data run of
    this script died here on `float(BufferingEstimate)`, because the self-test
    injects `p_no_wt` values directly and so never called this function. The
    self-test now covers it.
    """
    posterior = posterior_from_counts(ref_depth, alt_depth)
    return float(p_no_wild_type_copy(posterior).probability)


# ------------------------------------------------------------- statistics
# Copied verbatim from examples/gong_allele_dosage.py: v1.38 registers
# identical machinery to v1.24, so these must not be reimplemented.


def ols(X: list[list[float]], y: list[float]) -> list[float] | None:
    k = len(X[0])
    A = [
        [sum(X[i][a] * X[i][b] for i in range(len(X))) for b in range(k)]
        + [sum(X[i][a] * y[i] for i in range(len(X)))]
        for a in range(k)
    ]
    for c in range(k):
        piv = max(range(c, k), key=lambda r: abs(A[r][c]))
        if abs(A[piv][c]) < 1e-10:
            return None
        A[c], A[piv] = A[piv], A[c]
        d = A[c][c]
        A[c] = [v / d for v in A[c]]
        for r in range(k):
            if r != c and A[r][c]:
                f = A[r][c]
                A[r] = [v - f * w for v, w in zip(A[r], A[c], strict=True)]
    return [A[i][k] for i in range(k)]


def rss(X: list[list[float]], y: list[float], beta: list[float]) -> float:
    return sum(
        (y[i] - sum(b * x for b, x in zip(beta, X[i], strict=True))) ** 2
        for i in range(len(y))
    )


def aic(n: int, r: float, k: int) -> float:
    return n * math.log(r / n) + 2 * (k + 1)


def freedman_lane(
    Xr: list[list[float]], Xf: list[list[float]], y: list[float], n_perm: int, seed: int
) -> tuple[float, float]:
    br = ols(Xr, y)
    bf = ols(Xf, y)
    if br is None or bf is None:
        return float("nan"), float("nan")
    rss_r, rss_f = rss(Xr, y, br), rss(Xf, y, bf)
    k_extra = len(Xf[0]) - len(Xr[0])
    df = len(y) - len(Xf[0])
    f_obs = ((rss_r - rss_f) / k_extra) / (rss_f / df) if rss_f > 0 and df > 0 else float("nan")
    resid = [y[i] - sum(b * x for b, x in zip(br, Xr[i], strict=True)) for i in range(len(y))]
    fitted = [y[i] - resid[i] for i in range(len(y))]
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perm):
        perm = resid[:]
        rng.shuffle(perm)
        ystar = [fitted[i] + perm[i] for i in range(len(y))]
        b1, b2 = ols(Xr, ystar), ols(Xf, ystar)
        if b1 is None or b2 is None:
            continue
        r1, r2 = rss(Xr, ystar, b1), rss(Xf, ystar, b2)
        f = ((r1 - r2) / k_extra) / (r2 / df) if r2 > 0 else float("nan")
        if not math.isnan(f) and f >= f_obs:
            ge += 1
    return (ge + 1) / (n_perm + 1), f_obs


def bootstrap_ci(
    X: list[list[float]], y: list[float], col: int, n_boot: int, seed: int
) -> tuple[float, float]:
    rng = random.Random(seed + 1)
    n = len(y)
    vals = []
    for _ in range(n_boot):
        idx = [rng.randrange(n) for _ in range(n)]
        b = ols([X[i] for i in idx], [y[i] for i in idx])
        if b is not None:
            vals.append(b[col])
    if len(vals) < 100:
        return float("nan"), float("nan")
    vals.sort()
    return vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))]


# ---------------------------------------------------------------- verdict


def fit(rows: list[dict[str, Any]], n_perm: int, n_boot: int) -> dict[str, Any]:
    """The two registered models and the three registered conditions."""
    y = [math.log2(r["mic"]) for r in rows]
    Xr = [[1.0, r["n_erg11_subs"], r["erg11_cn"], r["aneuploidy"]] for r in rows]
    Xf = [[*row, rows[i]["p_no_wt"]] for i, row in enumerate(Xr)]

    br, bf = ols(Xr, y), ols(Xf, y)
    if br is None or bf is None:
        return {"verdict": "NOT EVALUABLE", "reason": "design matrix singular"}

    n = len(y)
    rss_r, rss_f = rss(Xr, y, br), rss(Xf, y, bf)
    delta_aic = aic(n, rss_f, len(Xf[0])) - aic(n, rss_r, len(Xr[0]))
    p, f_obs = freedman_lane(Xr, Xf, y, n_perm, SEED)
    lo, hi = bootstrap_ci(Xf, y, len(Xf[0]) - 1, n_boot, SEED)

    ci_excludes_zero = not (math.isnan(lo) or math.isnan(hi)) and (lo > 0 or hi < 0)
    positive = p < ALPHA and ci_excludes_zero and delta_aic < MAX_DELTA_AIC
    # The registered rule is direction-agnostic: all three conditions can be
    # met by an effect that runs BACKWARDS, which the plan names as failure
    # mode 3 and calls a result to report. The verdict stays exactly as
    # registered; these two fields exist so a backwards effect cannot be
    # written up as support for buffering by reading "POSITIVE" alone.
    direction = "none"
    if positive:
        direction = "supports_buffering" if bf[-1] > 0 else "contradicts_buffering"
    return {
        "direction": direction,
        "contradicts_buffering": direction == "contradicts_buffering",
        "n": n,
        "beta_p_no_wt": bf[-1],
        "ci95": [lo, hi],
        "freedman_lane_p": p,
        "f_obs": f_obs,
        "delta_aic": delta_aic,
        "condition_p": p < ALPHA,
        "condition_ci": ci_excludes_zero,
        "condition_aic": delta_aic < MAX_DELTA_AIC,
        "verdict": "POSITIVE" if positive else "NEGATIVE",
    }


def evaluable(rows: list[dict[str, Any]]) -> str | None:
    """The registered not-evaluable branch. Returns a reason, or None."""
    if len(rows) < MIN_CALLED:
        return f"only {len(rows)} isolates called, floor is {MIN_CALLED}"
    het = sum(1 for r in rows if r["p_no_wt"] < P_NO_WT_CUT)
    if het < MIN_HET_CALLS:
        return (
            f"only {het} calls with P(no WT) < {P_NO_WT_CUT}, floor is {MIN_HET_CALLS}"
        )
    res = sum(1 for r in rows if r["mic"] >= RESISTANT_MIC)
    sus = len(rows) - res
    if res < MIN_PER_STRATUM or sus < MIN_PER_STRATUM:
        return (
            f"strata too small: {res} resistant, {sus} susceptible, "
            f"floor is {MIN_PER_STRATUM} each"
        )
    return None


def score(rows: list[dict[str, Any]], n_perm: int, n_boot: int) -> dict[str, Any]:
    """Primary (censored included at boundary) plus the registered sensitivity."""
    reason = evaluable(rows)
    if reason:
        return {"verdict": "NOT EVALUABLE", "reason": reason, "n": len(rows)}

    primary = fit(rows, n_perm, n_boot)
    uncensored = [r for r in rows if not r["censored"]]
    sens: dict[str, Any]
    sens_reason = evaluable(uncensored)
    if sens_reason:
        sens = {"verdict": "NOT EVALUABLE", "reason": sens_reason, "n": len(uncensored)}
    else:
        sens = fit(uncensored, n_perm, n_boot)

    return {
        "primary": primary,
        "sensitivity_excluding_censored": sens,
        # The plan: "If the two disagree in verdict, both are reported and the
        # primary stands."
        "verdict": primary["verdict"],
        "direction": primary.get("direction", "none"),
        "contradicts_buffering": primary.get("contradicts_buffering", False),
        "sensitivity_agrees": sens.get("verdict") == primary["verdict"],
    }


# -------------------------------------------------------------- self-test


def _synthetic(kind: str, n: int, seed: int) -> list[dict[str, Any]]:
    rng = random.Random(seed)
    rows = []
    for _ in range(n):
        p = rng.choice([0.05, 0.3, 0.6, 0.97, 0.999])
        subs = rng.choice([1, 1, 2])
        cn = rng.choice([2.0, 2.0, 3.0])
        ane = float(rng.random() < 0.2)
        base = 1.0 + 0.8 * subs + 0.5 * (cn - 2.0) + rng.gauss(0, 0.4)
        if kind == "null":
            mic = 2.0**base
        elif kind == "dosage":
            mic = 2.0 ** (base + 3.0 * p)
        elif kind == "backwards":
            mic = 2.0 ** (base - 3.0 * p)
        else:
            raise ValueError(kind)
        rows.append(
            {
                "mic": max(mic, 0.015),
                "censored": False,
                "n_erg11_subs": float(subs),
                "erg11_cn": cn,
                "aneuploidy": ane,
                "p_no_wt": p,
            }
        )
    return rows


def self_test() -> int:
    """Synthetic cohorts whose verdicts are known by construction."""
    ok = True
    cases = [
        ("null, no dosage effect", "null", 60, "NEGATIVE"),
        ("true dosage effect", "dosage", 60, "POSITIVE"),
        # Registered rule is direction-agnostic, so this is POSITIVE --
        # the direction field is what stops it reading as support.
        ("effect runs backwards", "backwards", 60, "POSITIVE"),
    ]
    for label, kind, n, want in cases:
        rows = _synthetic(kind, n, 11)
        got = score(rows, 2000, 2000)
        mark = "ok " if got["verdict"] == want else "FAIL"
        if got["verdict"] != want:
            ok = False
        p = got["primary"]
        print(
            f"  {mark} {label:28s} -> {got['verdict']:13s} "
            f"(p={p['freedman_lane_p']:.4f}, beta={p['beta_p_no_wt']:+.3f}, "
            f"dAIC={p['delta_aic']:+.2f}, {got.get('direction')})"
        )

    too_few = _synthetic("dosage", 20, 3)
    got = score(too_few, 500, 500)
    mark = "ok " if got["verdict"] == "NOT EVALUABLE" else "FAIL"
    ok = ok and got["verdict"] == "NOT EVALUABLE"
    print(f"  {mark} below the 30-isolate floor    -> {got['verdict']} ({got.get('reason')})")

    saturated = _synthetic("dosage", 60, 5)
    for r in saturated:
        r["p_no_wt"] = 0.999
    got = score(saturated, 500, 500)
    mark = "ok " if got["verdict"] == "NOT EVALUABLE" else "FAIL"
    ok = ok and got["verdict"] == "NOT EVALUABLE"
    print(f"  {mark} all homozygous, v1.24's fate  -> {got['verdict']} ({got.get('reason')})")

    # The package call itself. The statistics cases above inject p_no_wt
    # values directly, so without this the real-data path is untested and a
    # change in what `p_no_wild_type_copy` returns passes the self-test and
    # then crashes on the cohort -- which is exactly what happened on the
    # first real run.
    try:
        clean = p_no_wt(0, 40)          # no reference reads at all
        mixed = p_no_wt(20, 20)         # balanced heterozygote
        wt = p_no_wt(40, 0)             # no alternate reads
        plumbing = (isinstance(clean, float) and isinstance(mixed, float)
                    and clean > mixed > wt and wt >= 0.0 and clean <= 1.0)
        detail = f"hom-alt {clean:.3f} > het {mixed:.3e} > hom-ref {wt:.3e}"
    except Exception as exc:
        plumbing, detail = False, f"{type(exc).__name__}: {exc}"
    print(f"  {'ok ' if plumbing else 'FAIL'} p_no_wild_type_copy plumbing  "
          f"-> {detail}")
    ok = ok and plumbing

    a = score(_synthetic("dosage", 60, 11), 2000, 2000)
    b = score(_synthetic("dosage", 60, 11), 2000, 2000)
    same = json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)
    print(f"  {'ok ' if same else 'FAIL'} reproducible across two runs")
    ok = ok and same

    print("\nself-test:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--vcf-dir", type=pathlib.Path)
    ap.add_argument("--cohort", type=pathlib.Path,
                    default=pathlib.Path("data/fan2023/v138_cohort_resolved.tsv"))
    ap.add_argument("--out-dir", type=pathlib.Path)
    args = ap.parse_args()

    if args.self_test:
        return self_test()
    if not args.vcf_dir or not args.out_dir:
        ap.error("--vcf-dir and --out-dir are required unless --self-test")

    with args.cohort.open(encoding="utf-8") as fh:
        cohort = list(csv.DictReader(fh, delimiter="\t"))

    rows: list[dict[str, Any]] = []
    failures: list[dict[str, str]] = []
    for entry in cohort:
        run = entry["resolved_run"]
        vcf = args.vcf_dir / f"{run}.csq.vcf.gz"
        if not vcf.exists():
            failures.append({"run": run, "reason": "no VCF produced"})
            continue
        mic, censored = parse_mic(entry.get("fluconazole_mic_reported", ""))
        if mic is None or mic <= 0:
            failures.append({"run": run, "reason": "no usable MIC"})
            continue
        calls = erg11_missense(vcf)
        if not calls:
            failures.append({"run": run, "reason": "no ERG11 missense call"})
            continue
        # Plan: maximum across substitutions where an isolate carries more
        # than one, exactly as in v1.24.
        best = max(p_no_wt(c["ref_depth"], c["alt_depth"]) for c in calls)
        try:
            cn = float(entry.get("erg11_copy_number") or 2.0)
        except ValueError:
            cn = 2.0
        aneu = 0.0 if (entry.get("aneuploidy") or "").strip() in {"", "-", "\uff0d"} else 1.0
        rows.append(
            {
                "run": run,
                "mic": mic,
                "censored": censored,
                "n_erg11_subs": float(len(calls)),
                "erg11_cn": cn,
                "aneuploidy": aneu,
                "p_no_wt": best,
            }
        )

    result = score(rows, PERMUTATIONS, BOOTSTRAPS)
    result["failures"] = failures
    result["n_called"] = len(rows)
    result["n_registered"] = len(cohort)
    result["seed"] = SEED

    args.out_dir.mkdir(parents=True, exist_ok=True)
    # The per-isolate rows the verdict was computed from, written so that a
    # power analysis can reuse the real design rather than a reconstruction of
    # it. Emitting them cannot change `result`, which is already computed.
    if rows:
        fields = list(rows[0])
        with (args.out_dir / "v138_rows.tsv").open("w", encoding="utf-8",
                                                   newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader()
            for r in sorted(rows, key=lambda r: str(r["run"])):
                w.writerow(r)
    (args.out_dir / "v138_fan_dosage.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
