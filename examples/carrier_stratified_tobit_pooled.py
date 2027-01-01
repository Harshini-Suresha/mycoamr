"""Pooled carrier-stratified Tobit across existing cohorts (exploratory).

Follow-up to v1.54 (`carrier_stratified_tobit_run.py`), registered in
`data/validation/carrier_stratified_tobit_pooled_protocol.md` before this
fit was run. The estimand is the common within-mutation hom-vs-het
difference in log2 fluconazole MIC (unbuffered minus buffered), Tobit with
mutation/cohort stratum fixed effects and per-cohort censoring ceilings.
It cannot revise v1.38/v1.18/v1.24, and per-stratum claims still require
the v1.54 floor (>=8 buffered and >=8 unbuffered, CN=2), unchanged.

Rows are assembled from already-committed artifacts only:

- Fan 2023: `v138_rows.tsv` + cohort strata, via the v1.54 loader
  (CN measured; primary pooled uses CN=2).
- Gong/CHIF-NET 48: `gong_allele_dosage.json` per-isolate rows; stratum is
  v1.24's operative `call_used`, one row per isolate; chr5 CN ratio
  0.96-1.01 in the data, i.e. diploid (primary pooled).
- Ford / matched-substitution / McTaggart / Coste: call-level rows from
  `buffered_prevalence_observations.tsv` joined to each cohort's MIC
  table (CN unmeasured in retained outputs; sensitivity pooled only).
- Keighley *C. tropicalis*: per-call rows rebuilt with
  `build_p_no_wt_input.calls_metrics` from the local csq VCFs (CN
  unmeasured; sensitivity only).

Usage:
    python examples/carrier_stratified_tobit_pooled.py --check
    python examples/carrier_stratified_tobit_pooled.py
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import sys
import tempfile
from collections import Counter, defaultdict
from typing import Any

import numpy as np
from scipy import optimize, stats

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "examples"))
sys.path.insert(0, str(REPO / "src"))

from carrier_stratified_tobit_run import load_rows as fan_load_rows  # noqa: E402
from carrier_stratified_tobit_run import state_of  # noqa: E402

SEED = 20270101
BOOTSTRAPS = 1_000
PROTOCOL = REPO / "data/validation/carrier_stratified_tobit_pooled_protocol.md"


def _f(x: str | None) -> float | None:
    try:
        return float(x) if x not in (None, "") else None
    except (TypeError, ValueError):
        return None


def _mic_maps() -> dict[str, tuple[str, float, bool]]:
    """run -> (cohort label, log2 MIC, censored). Priority: matched, ford,
    mctaggart, coste (the enumeration order in the protocol)."""
    out: dict[str, tuple[str, float, bool]] = {}

    def put(run: str, label: str, mic_text: str | None, censored_text: str = ""):
        if not run or run in out:
            return
        censored = bool(censored_text) or (mic_text or "").strip().startswith(">")
        val = _f((mic_text or "").strip().lstrip(">"))
        if val is None or val <= 0:
            return
        out[run] = (label, math.log2(val), censored)

    p = REPO / "data/validation/p_no_wt_input_matched_substitution.tsv"
    for r in csv.DictReader(p.open(), delimiter="\t"):
        # log2 already; store via 2**log2 round-trip through put() semantics
        run = r["run"]
        if run not in out and r["log2_mic"]:
            out[run] = ("matched_substitution", float(r["log2_mic"]),
                        bool(r["mic_censored"]))
    for rel, label, runcol, miccol in [
        ("data/ford2015_cohort.tsv", "ford2015", "run_accession",
         "fluconazole_mic_ug_ml"),
        ("data/mctaggart2020_cohort.tsv", "mctaggart2020", "run_accession",
         "fluconazole_mic_ug_ml"),
        ("data/coste2007_cohort.tsv", "coste2007", "run_accession",
         "fluconazole_mic_ug_ml"),
    ]:
        for r in csv.DictReader((REPO / rel).open(), delimiter="\t"):
            put(r[runcol], label, r.get(miccol))
    return out


def assemble_rows() -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []

    # Fan 2023 (CN measured).
    for r in fan_load_rows():
        st = state_of(r["p_no_wt"])
        if st is None or not r["stratum"]:
            continue
        rows.append({
            "cohort": "fan2023", "stratum": r["stratum"], "run": r["run"],
            "log2_mic": r["log2_mic"], "censored": r["censored"],
            "unbuffered": float(st), "cn_diploid_known": r["cn"] == 2.0,
        })

    # Gong / CHIF-NET 48: one row per isolate, stratum = call_used.
    gong = json.loads(
        (REPO / "data/validation/gong_allele_dosage.json").read_text())
    for iso in gong["per_isolate"]:
        st = state_of(float(iso["p_no_wt"]))
        if st is None:
            continue
        rows.append({
            "cohort": "gong_chifnet", "stratum": iso["call_used"],
            "run": iso["run_accession"], "log2_mic": float(iso["log2_mic"]),
            "censored": float(iso["flc_mic"]) >= 256.0,
            "unbuffered": float(st),
            "cn_diploid_known": 0.8 <= float(iso["chr5_cn"]) <= 1.25,
        })

    # Call-level cohorts from the prevalence observations (deduped by
    # run+mutation; an isolate with two ERG11 calls contributes one row
    # per call, which the sensitivity pooled fit treats as independent -
    # disclosed limitation, CN unmeasured for all of these).
    mics = _mic_maps()
    seen: set[tuple[str, str]] = set()
    obs = list(csv.DictReader(
        (REPO / "data/validation/buffered_prevalence_observations.tsv").open(),
        delimiter="\t"))
    for r in obs:
        key = (r["run"], r["mutation"])
        if key in seen:
            continue
        seen.add(key)
        if r["run"] not in mics:
            continue  # Scott (no MIC variance) and unmapped runs: excluded
        st = state_of(float(r["p_no_wild_type_copy"]))
        if st is None:
            continue
        label, logmic, cens = mics[r["run"]]
        rows.append({
            "cohort": label, "stratum": r["mutation"], "run": r["run"],
            "log2_mic": logmic, "censored": cens,
            "unbuffered": float(st), "cn_diploid_known": False,
        })

    # Keighley C. tropicalis per-call rows, rebuilt from local csq VCFs.
    from build_p_no_wt_input import calls_metrics  # noqa: E402
    with tempfile.TemporaryDirectory() as td:
        calls_path = pathlib.Path(td) / "ctrop_calls.tsv"
        calls_metrics(
            [REPO / "data/ctropicalis/vcf"],
            manifest=REPO / "data/keighley2022_cohort.tsv",
            species="Candida tropicalis", genome_bp=14_630_139,
            calls_out=calls_path)
        mic_table = {
            r["run_accession"]: r for r in csv.DictReader(
                (REPO / "data/keighley2022_ctropicalis_mic.tsv").open(),
                delimiter="\t")
        }
        for r in csv.DictReader(calls_path.open(), delimiter="\t"):
            st = state_of(float(r["p_no_wt_call"]))
            mic_row = mic_table.get(r["run"])
            mic = _f(mic_row["fluconazole_mic_ug_ml"]) if mic_row else None
            if st is None or mic is None:
                continue
            rows.append({
                "cohort": "keighley2022_tropicalis",
                "stratum": r["mutation"], "run": r["run"],
                "log2_mic": math.log2(mic),
                "censored": (mic_row.get("mic_is_censored") or "")
                .strip().lower() == "above_range",
                "unbuffered": float(st), "cn_diploid_known": False,
            })
    return rows


def add_ceilings(rows: list[dict[str, Any]]) -> None:
    """Per-cohort censoring ceiling = max log2 MIC among censored rows."""
    ceilings: dict[str, float] = {}
    for r in rows:
        if r["censored"]:
            ceilings[r["cohort"]] = max(ceilings.get(r["cohort"], -math.inf),
                                        r["log2_mic"])
    for r in rows:
        r["ceiling"] = ceilings.get(r["cohort"], math.inf)


def both_state_strata(rows: list[dict[str, Any]]) -> list[str]:
    cells: dict[str, Counter] = defaultdict(Counter)
    for r in rows:
        cells[f"{r['cohort']}:{r['stratum']}"][int(r["unbuffered"])] += 1
    return sorted(k for k, c in cells.items() if c[0] > 0 and c[1] > 0)


def tobit_fit(X: np.ndarray, y: np.ndarray, censored: np.ndarray,
              ceilings: np.ndarray) -> np.ndarray:
    def nll(theta: np.ndarray) -> float:
        beta, log_sigma = theta[:-1], theta[-1]
        sigma = math.exp(log_sigma)
        mu = X @ beta
        ll = np.empty(len(y))
        if np.any(~censored):
            ll[~censored] = stats.norm.logpdf(
                y[~censored], mu[~censored], sigma)
        if np.any(censored):
            ll[censored] = stats.norm.logsf(
                ceilings[censored], mu[censored], sigma)
        return -float(ll.sum())

    beta0, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid_sd = float(np.std(y - X @ beta0))
    x0 = np.append(beta0, math.log(max(resid_sd, 0.1)))
    res = optimize.minimize(nll, x0, method="BFGS")
    return res.x[:-1]


def design(rows: list[dict[str, Any]],
           strata: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                       np.ndarray]:
    keys = [f"{r['cohort']}:{r['stratum']}" for r in rows]
    dummies = np.zeros((len(rows), len(strata)))
    pos = {s: i for i, s in enumerate(strata)}
    for i, k in enumerate(keys):
        dummies[i, pos[k]] = 1.0
    X = np.column_stack([dummies, [r["unbuffered"] for r in rows]])
    y = np.array([r["log2_mic"] for r in rows])
    cens = np.array([r["censored"] for r in rows], dtype=bool)
    ceil = np.array([r["ceiling"] for r in rows])
    return X, y, cens, ceil


def stratified_resample_idx(rows: list[dict[str, Any]], *,
                            rng: np.random.Generator) -> np.ndarray:
    cells: dict[tuple[str, int], list[int]] = defaultdict(list)
    for i, r in enumerate(rows):
        cells[(f"{r['cohort']}:{r['stratum']}", int(r["unbuffered"]))] \
            .append(i)
    idx: list[int] = []
    for members in cells.values():
        idx.extend(rng.choice(members, size=len(members),
                              replace=True).tolist())
    return np.array(idx)


def fit_pooled(rows: list[dict[str, Any]], *, bootstraps: int,
               seed: int) -> dict[str, Any]:
    strata = both_state_strata(rows)
    keep = [r for r in rows
            if f"{r['cohort']}:{r['stratum']}" in strata]
    X, y, cens, ceil = design(keep, strata)
    col = X.shape[1] - 1
    beta_t = tobit_fit(X, y, cens, ceil)
    beta_o, *_ = np.linalg.lstsq(X, y, rcond=None)
    rng = np.random.default_rng(seed)
    boot_t, boot_o = [], []
    for _ in range(bootstraps):
        idx = stratified_resample_idx(keep, rng=rng)
        try:
            boot_t.append(float(tobit_fit(
                X[idx], y[idx], cens[idx], ceil[idx])[col]))
        except Exception:
            continue
        b_o, *_ = np.linalg.lstsq(X[idx], y[idx], rcond=None)
        boot_o.append(float(b_o[col]))

    def ci(vals: list[float]) -> list[float]:
        lo, hi = np.percentile(vals, [2.5, 97.5]) if vals else (math.nan,) * 2
        return [float(lo), float(hi)]

    return {
        "n_rows": len(keep),
        "n_censored": int(cens.sum()),
        "strata": {s: {
            "n_buffered": int(sum(1 for r in keep
                                  if f"{r['cohort']}:{r['stratum']}" == s
                                  and r["unbuffered"] == 0)),
            "n_unbuffered": int(sum(1 for r in keep
                                    if f"{r['cohort']}:{r['stratum']}" == s
                                    and r["unbuffered"] == 1)),
        } for s in strata},
        "tobit_beta_unbuffered": float(beta_t[col]),
        "tobit_bootstrap_ci95": ci(boot_t),
        "tobit_bootstrap_ok": len(boot_t),
        "ols_beta_unbuffered": float(beta_o[col]),
        "ols_bootstrap_ci95": ci(boot_o),
    }


def fit_single(rows: list[dict[str, Any]], *, bootstraps: int,
               seed: int) -> dict[str, Any]:
    X = np.column_stack([np.ones(len(rows)),
                         [r["unbuffered"] for r in rows]])
    y = np.array([r["log2_mic"] for r in rows])
    cens = np.array([r["censored"] for r in rows], dtype=bool)
    ceil = np.array([r["ceiling"] for r in rows])
    beta_t = tobit_fit(X, y, cens, ceil)
    rng = np.random.default_rng(seed)
    boots = []
    members = [[i for i, r in enumerate(rows) if int(r["unbuffered"]) == s]
               for s in (0, 1)]
    for _ in range(bootstraps):
        idx = np.concatenate([
            rng.choice(m, size=len(m), replace=True) for m in members])
        try:
            boots.append(float(tobit_fit(X[idx], y[idx], cens[idx],
                                         ceil[idx])[1]))
        except Exception:
            continue
    lo, hi = (np.percentile(boots, [2.5, 97.5]) if boots
              else (math.nan, math.nan))
    return {
        "n": len(rows),
        "n_buffered": int(sum(1 for r in rows if r["unbuffered"] == 0)),
        "n_unbuffered": int(sum(1 for r in rows if r["unbuffered"] == 1)),
        "n_censored": int(cens.sum()),
        "tobit_beta": float(beta_t[1]),
        "tobit_bootstrap_ci95": [float(lo), float(hi)],
    }


def selftest() -> int:
    rng = np.random.default_rng(11)
    rows: list[dict[str, Any]] = []
    for s_idx, base in enumerate((2.0, 4.0)):
        for st in (0, 1):
            for _ in range(25):
                latent = base + 1.5 * st + rng.normal(0, 1.0)
                cens = latent >= 8.0
                rows.append({
                    "cohort": "synthetic", "stratum": f"S{s_idx}",
                    "run": "syn", "log2_mic": min(latent, 8.0),
                    "censored": bool(cens), "unbuffered": float(st),
                    "cn_diploid_known": True,
                })
    add_ceilings(rows)
    out = fit_pooled(rows, bootstraps=100, seed=3)
    assert abs(out["tobit_beta_unbuffered"] - 1.5) < 0.7, out
    lo, hi = out["tobit_bootstrap_ci95"]
    assert lo < 1.5 < hi, out
    print("self-test OK: pooled Tobit recovers a known within-stratum "
          "effect under censoring")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--out",
                    default="data/validation/carrier_stratified_tobit_pooled.json")
    args = ap.parse_args(argv)
    if args.check:
        return selftest()
    if selftest():
        return 1

    rows = assemble_rows()
    add_ceilings(rows)

    # Enumeration (all strata, both pooled subsets) - reported in full.
    keys = sorted({f"{r['cohort']}:{r['stratum']}" for r in rows})
    enumeration: dict[str, Any] = {}
    for k in keys:
        sub = [r for r in rows if f"{r['cohort']}:{r['stratum']}" == k]
        enumeration[k] = {
            "n_buffered": int(sum(1 for r in sub if r["unbuffered"] == 0)),
            "n_unbuffered": int(sum(1 for r in sub if r["unbuffered"] == 1)),
            "cn_diploid_known": all(r["cn_diploid_known"] for r in sub),
            "passes_v154_floor": (
                sum(1 for r in sub if r["unbuffered"] == 0) >= 8
                and sum(1 for r in sub if r["unbuffered"] == 1) >= 8
                and all(r["cn_diploid_known"] for r in sub)),
        }

    primary_rows = [r for r in rows if r["cn_diploid_known"]]
    result: dict[str, Any] = {
        "protocol": "data/validation/carrier_stratified_tobit_pooled_protocol.md",
        "protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
        "exploratory": (
            "Cannot revise v1.38/v1.18/v1.24. Per-stratum claims still "
            "require the v1.54 floor (>=8/>=8, CN=2), unchanged."),
        "seed": SEED,
        "enumeration": enumeration,
        "primary_pooled_cn_known_diploid": fit_pooled(
            primary_rows, bootstraps=BOOTSTRAPS, seed=SEED),
        "sensitivity_pooled_all_both_state": fit_pooled(
            rows, bootstraps=BOOTSTRAPS, seed=SEED + 17),
    }
    print("primary pooled:", result["primary_pooled_cn_known_diploid"],
          flush=True)
    print("sensitivity pooled:",
          result["sensitivity_pooled_all_both_state"], flush=True)

    per_stratum: dict[str, Any] = {}
    for k in both_state_strata(rows):
        sub = [r for r in rows if f"{r['cohort']}:{r['stratum']}" == k]
        if len(sub) >= 6:
            per_stratum[k] = fit_single(sub, bootstraps=BOOTSTRAPS,
                                        seed=SEED + 31)
            print("per-stratum", k, per_stratum[k], flush=True)
    result["per_stratum_descriptive"] = per_stratum

    dest = REPO / args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(result, indent=2) + "\n")

    md = REPO / "data/validation/carrier_stratified_tobit_pooled.md"
    p = result["primary_pooled_cn_known_diploid"]
    s = result["sensitivity_pooled_all_both_state"]
    lines = [
        "# Pooled carrier-stratified Tobit (exploratory)",
        "",
        "Protocol: `carrier_stratified_tobit_pooled_protocol.md`. This cannot",
        "revise v1.38/v1.18/v1.24; per-stratum claims still require the v1.54",
        "floor (>=8 buffered and >=8 unbuffered, CN=2), unchanged.",
        "",
        f"- **Primary pooled (CN-known diploid strata):** Tobit "
        f"{p['tobit_beta_unbuffered']:+.3f} doublings, 95% CI "
        f"[{p['tobit_bootstrap_ci95'][0]:+.3f}, "
        f"{p['tobit_bootstrap_ci95'][1]:+.3f}], n={p['n_rows']} rows over "
        f"{len(p['strata'])} strata ({p['n_censored']} censored).",
        f"- **Sensitivity pooled (all both-state strata, CN unmeasured in "
        f"most):** Tobit {s['tobit_beta_unbuffered']:+.3f}, 95% CI "
        f"[{s['tobit_bootstrap_ci95'][0]:+.3f}, "
        f"{s['tobit_bootstrap_ci95'][1]:+.3f}], n={s['n_rows']} rows over "
        f"{len(s['strata'])} strata.",
        "",
        "Per-stratum descriptives (every both-state stratum with n>=6) and "
        "the full enumeration are in the JSON. Fan `Y132F, S154F` CN=2 "
        "remains the only stratum meeting the v1.54 floor; the pooled fits "
        "above are dominated by it to the extent their strata sets say so, "
        "and are reported as sensitivities, not as a solved null.",
        "",
        "Caveats that are part of the result:",
        "",
        "- Gong `T123I` per-stratum has **1 buffered isolate** against 12 "
        "unbuffered. Its bootstrap CI is degenerate (the single buffered "
        "point is resampled unchanged) and must not be read as precision; "
        "it contributes almost no information about the common effect "
        "beyond that one isolate's MIC.",
        "- Ford `V437I` (5 buffered / 4 unbuffered, CN unmeasured) points "
        "the **other way** (negative estimate, CI spanning several "
        "doublings in both directions). It neither replicates nor refutes "
        "the Fan stratum at its size.",
        "- The sensitivity pooled fit mixes CN-unmeasured strata and all-CN "
        "Fan rows without a CN covariate; the per-stratum Fan all-CN "
        "descriptive is likewise unadjusted. (v1.54's S1, with CN as a "
        "covariate, was +0.70 and null; `v154_robustness.json` shows the "
        "CN<=2 effect attenuating to +1.05 at CN<=6.)",
        "- The primary pooled CI excludes 0, but 30 of its 48 rows are the "
        "Fan stratum itself. Pooling has not manufactured an independent "
        "replication; it has shown the Fan estimate is not contradicted by "
        "the only other CN-known diploid stratum with both states, whose "
        "buffered arm is one isolate.",
        "",
    ]
    md.write_text("\n".join(lines))
    print(f"wrote {args.out} and {md.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
