"""Alt-copy dosage at *ERG11* in the Fan 2023 tropicalis cohort (v1.55).

Registered in `data/validation/fan_erg11_alt_dosage_protocol.md` before
this fit was run. Exploratory: it cannot revise v1.38. The question is
whether replacing v1.38's saturating P(no WT copy) with alt-copy dosage
(AF x CN) and WT-copy dosage ((1-AF) x CN) separates the CN=2 stratum
effect (v1.54: +1.70) from the pooled null, or whether dosage is null too.

AFs are re-derived from the same local csq VCFs and the same parser
(`score_v138_fan_dosage.erg11_missense`) that produced v1.38's rows; CN,
MIC and censoring come from `v138_rows.tsv`. Fan's own heterozygosity
column is never read.

Usage:
    python examples/fan_erg11_alt_dosage.py --check
    python examples/fan_erg11_alt_dosage.py
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import sys
from typing import Any

import numpy as np
from scipy import stats

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "examples"))
sys.path.insert(0, str(REPO / "src"))

from carrier_stratified_tobit_run import tobit_fit  # noqa: E402
from score_v138_fan_dosage import erg11_missense  # noqa: E402

SEED = 20270101
BOOTSTRAPS = 1_000
PROTOCOL = REPO / "data/validation/fan_erg11_alt_dosage_protocol.md"
VCF_DIR = REPO / "data/v138/vcf_flat"
ROWS_TSV = REPO / "data/validation/v138_result/v138_rows.tsv"
COHORT_TSV = REPO / "data/fan2023/v138_cohort_resolved.tsv"


def load_dosage_rows() -> tuple[list[dict[str, Any]], list[str]]:
    """One row per carrier with a Y132F call; excluded runs named."""
    base = {
        r["run"]: r
        for r in csv.DictReader(ROWS_TSV.open(), delimiter="\t")
    }
    stratum = {
        r["resolved_run"]: r["erg11_substitution"].strip()
        for r in csv.DictReader(COHORT_TSV.open(), delimiter="\t")
    }
    rows: list[dict[str, Any]] = []
    excluded: list[str] = []
    for run, b in base.items():
        vcf = VCF_DIR / f"{run}.csq.vcf.gz"
        calls = {c["substitution"]: c for c in erg11_missense(vcf)} \
            if vcf.exists() else {}
        cn = float(b["erg11_cn"])
        row: dict[str, Any] = {
            "run": run,
            "stratum": stratum.get(run, ""),
            "log2_mic": math.log2(float(b["mic"])),
            "censored": b["censored"].strip().lower() == "true",
            "cn": cn,
            "aneuploidy": float(b["aneuploidy"]),
            "n_subs": float(b["n_erg11_subs"]),
            "p_no_wt": float(b["p_no_wt"]),
        }
        usable = True
        for sub in ("Y132F", "S154F"):
            call = calls.get(sub)
            if call is None:
                row[f"af_{sub}"] = None
                if sub == "Y132F":
                    usable = False
                continue
            ref_n, alt_n = call["ref_depth"], call["alt_depth"]
            af = alt_n / (ref_n + alt_n) if (ref_n + alt_n) > 0 else None
            row[f"af_{sub}"] = af
        if not usable or row.get("af_Y132F") is None:
            excluded.append(run)
            continue
        af = float(row["af_Y132F"])
        row["alt_dosage"] = af * cn
        row["wt_dosage"] = (1.0 - af) * cn
        if row.get("af_S154F") is not None:
            row["alt_dosage_s154f"] = float(row["af_S154F"]) * cn
            row["wt_dosage_s154f"] = (1.0 - float(row["af_S154F"])) * cn
        rows.append(row)
    return rows, excluded


def fit_tobit(rows: list[dict[str, Any]], cols: list[str], *,
              bootstraps: int, seed: int) -> dict[str, Any]:
    y = np.array([r["log2_mic"] for r in rows])
    cens = np.array([r["censored"] for r in rows], dtype=bool)
    ceiling = float(max(r["log2_mic"] for r in rows if r["censored"])) \
        if cens.any() else math.inf
    X = np.column_stack(
        [np.ones(len(rows))] + [[r[c] for r in rows] for c in cols])
    beta = tobit_fit(X, y, cens, ceiling)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(bootstraps):
        idx = rng.integers(0, len(rows), len(rows))
        cens_b = cens[idx]
        ceil_b = float(max(y[idx][cens_b])) if cens_b.any() else math.inf
        try:
            boots.append(tobit_fit(X[idx], y[idx], cens_b, ceil_b))
        except Exception:
            continue
    out: dict[str, Any] = {
        "n": len(rows), "n_censored": int(cens.sum()),
        "ceiling_log2_mic": ceiling if math.isfinite(ceiling) else None,
    }
    for j, c in enumerate(cols, start=1):
        vals = [float(b[j]) for b in boots]
        lo, hi = (np.percentile(vals, [2.5, 97.5]) if vals
                  else (math.nan, math.nan))
        out[c] = {"beta": float(beta[j]), "ci95": [float(lo), float(hi)]}
    return out


def selftest() -> int:
    rng = np.random.default_rng(5)
    rows = []
    for _ in range(300):
        alt = float(rng.uniform(0, 8))
        wt = float(rng.uniform(0, 2))
        latent = 2.0 + 0.8 * alt - 1.2 * wt + rng.normal(0, 1.0)
        rows.append({
            "log2_mic": min(latent, 8.0), "censored": latent >= 8.0,
            "alt_dosage": alt, "wt_dosage": wt,
        })
    out = fit_tobit(rows, ["alt_dosage", "wt_dosage"],
                    bootstraps=100, seed=1)
    assert abs(out["alt_dosage"]["beta"] - 0.8) < 0.35, out
    assert out["wt_dosage"]["beta"] < 0, out
    print("self-test OK: dosage Tobit recovers alt (+)/WT (-) effects "
          "under censoring")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--out",
                    default="data/validation/fan_erg11_alt_dosage.json")
    args = ap.parse_args(argv)
    if args.check:
        return selftest()
    if selftest():
        return 1

    rows, excluded = load_dosage_rows()
    for r in rows:
        r.setdefault("alt_dosage_s154f", r["alt_dosage"])
        r.setdefault("wt_dosage_s154f", r["wt_dosage"])

    y132_rows = [r for r in rows if r["stratum"] == "Y132F, S154F"]
    result: dict[str, Any] = {
        "protocol": "data/validation/fan_erg11_alt_dosage_protocol.md",
        "protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
        "exploratory": "Cannot revise v1.38. See protocol disclosure.",
        "seed": SEED,
        "n_carriers_in_rows_tsv": 119,
        "n_with_y132f_depths": len(rows),
        "excluded_no_y132f_call": excluded,
        "af_y132f_vs_s154f_corr": float(np.corrcoef(
            [r["af_Y132F"] for r in rows if r.get("af_S154F") is not None],
            [r["af_S154F"] for r in rows
             if r.get("af_S154F") is not None],
        )[0, 1]) if sum(1 for r in rows
                        if r.get("af_S154F") is not None) > 2 else None,
        "primary_alt_wt_dosage": fit_tobit(
            rows, ["alt_dosage", "wt_dosage"],
            bootstraps=BOOTSTRAPS, seed=SEED),
        "sensitivity_alt_dosage_plus_cn": fit_tobit(
            rows, ["alt_dosage", "cn"],
            bootstraps=BOOTSTRAPS, seed=SEED + 7),
        "sensitivity_s154f_dosage": fit_tobit(
            rows, ["alt_dosage_s154f", "wt_dosage_s154f"],
            bootstraps=BOOTSTRAPS, seed=SEED + 13),
        "sensitivity_y132f_s154f_stratum_only": fit_tobit(
            y132_rows, ["alt_dosage", "wt_dosage"],
            bootstraps=BOOTSTRAPS, seed=SEED + 19),
        "comparator_v138_s2_specification": fit_tobit(
            rows, ["n_subs", "cn", "aneuploidy", "p_no_wt"],
            bootstraps=BOOTSTRAPS, seed=SEED + 23),
    }
    for k, v in result.items():
        if isinstance(v, dict) and "n" in v:
            print(k, v, flush=True)

    dest = REPO / args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(result, indent=2) + "\n")

    p = result["primary_alt_wt_dosage"]
    md = REPO / "data/validation/fan_erg11_alt_dosage.md"
    md.write_text("\n".join([
        "# Alt-copy dosage at *ERG11* (exploratory, v1.55)",
        "",
        "Protocol: `fan_erg11_alt_dosage_protocol.md`. Cannot revise v1.38.",
        "",
        f"- **Primary (n={p['n']}, {p['n_censored']} censored):** "
        f"alt_dosage β={p['alt_dosage']['beta']:+.3f}/copy "
        f"[{p['alt_dosage']['ci95'][0]:+.3f}, "
        f"{p['alt_dosage']['ci95'][1]:+.3f}]; "
        f"wt_dosage β={p['wt_dosage']['beta']:+.3f}/copy "
        f"[{p['wt_dosage']['ci95'][0]:+.3f}, "
        f"{p['wt_dosage']['ci95'][1]:+.3f}].",
        "",
        "Full model set, per-isolate dosages and exclusions are in the "
        "JSON. Read the protocol's disclosure before quoting either "
        "coefficient: this is an exploratory reparameterisation on data "
        "whose MICs and aggregate zygosity counts were already seen.",
        "",
    ]))
    print(f"wrote {args.out} and {md.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
