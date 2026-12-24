"""Run plan v1.24: allele dosage in the CHIF-NET cohort.

    python examples/gong_allele_dosage.py --out-dir <dir> [--check]

Implements `ANALYSIS_PLAN.md` section "Allele dosage in the CHIF-NET
cohort, v1.24" exactly and makes no choice the plan leaves open.

Per isolate the caller (``call_one.sh``) has already produced an all-sites
``bcftools`` pileup across *ERG11* (NC_032093.1:148115-149701) carrying AD
and DP, plus ``samtools coverage`` output. This script turns those into the
two registered quantities -- P(no wild-type copy) at the *ERG11* resistance
call, and normalised chromosome 5 depth -- and fits the two registered
models.

P(no wild-type copy) is taken from the package's own published path, so the
number this reports is the number a user of the library would get:
``posterior_from_counts`` on the call's (ref, alt) depths, then
``p_no_wild_type_copy`` on that posterior. No private helper is used.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import random
import subprocess
from typing import Any

from mycoamr import p_no_wild_type_copy, posterior_from_counts

ERG11_CONTIG = "NC_032093.1"
ERG11_START, ERG11_END = 148115, 149701
CHR5 = "NC_032093.1"
SEED = 20261224

# Codon 1 of ERG11 begins at the gene's 3' end in reference coordinates
# because the gene is on the minus strand: CDS 148115-149701, strand -.
# Residue r occupies reference positions END-3r+1 .. END-3r+3.
def codon_positions(residue: int) -> tuple[int, int, int]:
    last = ERG11_END - 3 * (residue - 1)
    return (last - 2, last - 1, last)


def ad_at(vcf: pathlib.Path, positions: tuple[int, int, int]) -> list[tuple[int, int, int]]:
    """(pos, ref_depth, alt_depth) for each requested position."""
    lo, hi = min(positions), max(positions)
    proc = subprocess.run(
        ["bcftools", "query", "-r", f"{ERG11_CONTIG}:{lo}-{hi}",
         "-f", "%POS\t%REF\t%ALT[\t%AD\t%DP]\n", str(vcf)],
        capture_output=True, text=True, check=True,
    )
    out = []
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 5:
            continue
        pos = int(f[0])
        if pos not in positions:
            continue
        ad = f[3].split(",")
        try:
            ref_d = int(ad[0])
            alt_d = sum(int(x) for x in ad[1:]) if len(ad) > 1 else 0
        except ValueError:
            continue
        out.append((pos, ref_d, alt_d))
    return out


def p_no_wt_for_call(vcf: pathlib.Path, residue: int) -> tuple[float | None, int, int]:
    """P(no wild-type copy) at one residue, from the deepest varying position."""
    rows = ad_at(vcf, codon_positions(residue))
    if not rows:
        return None, 0, 0
    # the substituted base is the position carrying alt support; if several
    # do, take the one with most alt reads, which is the substituted codon base
    rows.sort(key=lambda r: (-r[2], -(r[1] + r[2])))
    _, ref_d, alt_d = rows[0]
    if ref_d + alt_d == 0:
        return None, ref_d, alt_d
    post = posterior_from_counts(ref_d, alt_d)
    est = p_no_wild_type_copy(post, None)
    prob = getattr(est, "probability", est)
    if prob is None:
        return None, ref_d, alt_d
    return float(prob), ref_d, alt_d  # type: ignore[arg-type]


def chr5_normalised(coverage_tsv: pathlib.Path) -> float | None:
    rows = list(csv.DictReader(coverage_tsv.open(encoding="utf-8"), delimiter="\t"))
    depths = {}
    for r in rows:
        name = r.get("#rname") or r.get("rname")
        try:
            depths[name] = float(r["meandepth"])
        except (KeyError, TypeError, ValueError):
            continue
    if CHR5 not in depths or len(depths) < 4:
        return None
    others = sorted(v for k, v in depths.items() if k != CHR5)
    median = others[len(others) // 2]
    return depths[CHR5] / median if median else None


def ols(X: list[list[float]], y: list[float]) -> list[float] | None:
    """Least squares by normal equations with Gauss-Jordan; None if singular."""
    k = len(X[0])
    A = [[sum(X[i][a] * X[i][b] for i in range(len(X))) for b in range(k)] + [
        sum(X[i][a] * y[i] for i in range(len(X)))] for a in range(k)]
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
    return sum((y[i] - sum(b * x for b, x in zip(beta, X[i], strict=True))) ** 2 for i in range(len(y)))


def aic(n: int, r: float, k: int) -> float:
    return n * math.log(r / n) + 2 * (k + 1)


def freedman_lane(
    Xr: list[list[float]], Xf: list[list[float]], y: list[float], n_perm: int, seed: int
) -> tuple[float, float]:
    """Freedman-Lane permutation p for the extra column of Xf, and its t."""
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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True, type=pathlib.Path)
    ap.add_argument("--cohort", type=pathlib.Path,
                    default=pathlib.Path("data/gong2023/gong2023_erg11_cohort.tsv"))
    ap.add_argument("--result", type=pathlib.Path,
                    default=pathlib.Path("data/validation/gong_allele_dosage.json"))
    ap.add_argument("--n-perm", type=int, default=10000)
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()

    FUNCTIONAL = {"Y132H", "T123I", "K143R", "K143E", "F145L", "A114V", "A114S",
                  "Y257H", "G448E", "G465S", "S405F", "L301S"}
    cohort = list(csv.DictReader(args.cohort.open(encoding="utf-8"), delimiter="\t"))

    rows: list[dict[str, Any]] = []
    missing: list[str] = []
    for c in cohort:
        run = c["run_accession"]
        vcf = args.out_dir / f"{run}.erg11.vcf.gz"
        cov = args.out_dir / f"{run}.coverage.tsv"
        if not vcf.exists() or not cov.exists():
            missing.append(run)
            continue
        subs = [s.strip() for s in c["erg11_functional"].split(",") if s.strip()]
        best = None
        for s in subs:
            if s not in FUNCTIONAL:
                continue
            try:
                residue = int(s[1:-1])
            except ValueError:
                continue
            p, ref_d, alt_d = p_no_wt_for_call(vcf, residue)
            if p is None:
                continue
            # the plan says: take the maximum across substitutions
            if best is None or p > float(best[0]):
                best = (p, s, ref_d, alt_d)
        if best is None:
            missing.append(run)
            continue
        rows.append({
            "strain_id": c["strain_id"], "run_accession": run,
            "flc_mic": float(c["flc_mic"]), "log2_mic": math.log2(float(c["flc_mic"])),
            "flc_interp": c["flc_interp"],
            "n_functional_subs": len(subs),
            "tac1_gof": 1.0 if c["tac1_status"] == "GOF" else 0.0,
            "chr5_cn": chr5_normalised(cov),
            "p_no_wt": best[0], "call_used": best[1],
            "ref_depth": best[2], "alt_depth": best[3],
            "erg11_functional": c["erg11_functional"],
        })

    usable = [r for r in rows if r["chr5_cn"] is not None]
    result: dict[str, Any] = {
        "plan": "ANALYSIS_PLAN.md -- Allele dosage in the CHIF-NET cohort, v1.24",
        "registered": True, "post_hoc": False, "seed": SEED,
        "cohort_size_registered": len(cohort),
        "isolates_called": len(rows), "isolates_usable": len(usable),
        "isolates_missing": sorted(missing),
        "per_isolate": sorted(usable, key=lambda r: r["strain_id"]),
    }

    het = [r for r in usable if float(r["p_no_wt"]) < 0.95]
    strata = {k: sum(1 for r in usable if r["flc_interp"] == k) for k in ("R", "SDD", "S")}
    not_evaluable = []
    if len(usable) < 30:
        not_evaluable.append(f"fewer than 30 isolates called ({len(usable)})")
    if len(het) < 5:
        not_evaluable.append(f"fewer than 5 calls with P(no WT) < 0.95 ({len(het)})")
    if strata.get("R", 0) < 3 or strata.get("S", 0) < 3:
        not_evaluable.append(f"a stratum below 3 (R={strata.get('R')}, S={strata.get('S')})")
    result["strata"] = strata
    result["n_discordant_calls"] = len(het)

    if not_evaluable:
        result["verdict"] = "NOT EVALUABLE"
        result["not_evaluable_because"] = not_evaluable
    else:
        y = [float(r["log2_mic"]) for r in usable]
        Xr = [[1.0, float(r["n_functional_subs"]), float(r["tac1_gof"]),
               float(r["chr5_cn"])] for r in usable]
        Xf = [[*x, float(r["p_no_wt"])] for x, r in zip(Xr, usable, strict=True)]
        br, bf = ols(Xr, y), ols(Xf, y)
        if br is None or bf is None:
            result["verdict"] = "NOT EVALUABLE"
            result["not_evaluable_because"] = ["design matrix singular"]
        else:
            p_perm, f_obs = freedman_lane(Xr, Xf, y, args.n_perm, SEED)
            lo, hi = bootstrap_ci(Xf, y, 4, args.n_boot, SEED)
            d_aic = aic(len(y), rss(Xf, y, bf), len(Xf[0])) - aic(
                len(y), rss(Xr, y, br), len(Xr[0]))
            positive = (p_perm < 0.05 and not (lo <= 0.0 <= hi) and d_aic < -2.0)
            result.update({
                "coef_p_no_wt": bf[4], "ci95": [lo, hi],
                "freedman_lane_p": p_perm, "f_observed": f_obs, "delta_aic": d_aic,
                "reduced_coefs": br, "full_coefs": bf,
                "verdict": "POSITIVE" if positive else "NULL",
            })

    args.result.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.check:
        if not args.result.exists():
            print(f"MISSING {args.result}")
            return 1
        same = args.result.read_text(encoding="utf-8") == text
        print("matches a fresh run" if same else "DIFFERS from a fresh run")
        return 0 if same else 1
    args.result.write_text(text, encoding="utf-8")
    print(f"  isolates called : {len(rows)} of {len(cohort)}")
    print(f"  usable          : {len(usable)}  strata {strata}")
    print(f"  discordant calls: {len(het)}")
    print(f"  verdict         : {result['verdict']}")
    for k in ("coef_p_no_wt", "ci95", "freedman_lane_p", "delta_aic"):
        if k in result:
            print(f"  {k:<16}: {result[k]}")
    print(f"  wrote {args.result}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
