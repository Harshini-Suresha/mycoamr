"""Score v1.55: the carrier-stratified MIC test on the east-China cohort.

Registered in `ANALYSIS_PLAN.md` under "v1.55 -- a new carrier cohort" and
amended there by "v1.55 amendment -- the registered copy-number definition
cannot be computed". This script implements that registration and nothing
else. It was written while the calling batches were still RUNNING and
before any VCF had been retrieved, so its thresholds could not have been
chosen to suit the data.

Three properties are deliberate and load-bearing:

1. **It refuses to run on a partial cohort.** Every accession in the
   cohort table must have either a depths row or an entry in the failures
   file. A scoring run over whatever happens to have finished is the one
   thing the standing instruction forbids, so it is refused in code rather
   than left to discipline.
2. **It reuses v1.54's estimator rather than reimplementing it.** The
   Tobit fit, the bootstrap CI and the OLS triptych are imported from
   `carrier_stratified_tobit_run`, so "the v1.54 design instantiated on
   this cohort" is literally true and cannot drift.
3. **It fits every stratum that passes the floor and reports all of
   them.** There is no argument that selects a stratum.

Usage::

    python examples/score_v155_lancet2026.py --check        # selftest only
    python examples/score_v155_lancet2026.py \
        --calls data/lancet2026/calls.tsv \
        --depths data/lancet2026/depths_all.tsv \
        --vcf-dir data/lancet2026/vcf \
        --out data/validation/v155_lancet2026.json
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import pathlib
import statistics
import sys
import tempfile
from typing import Any

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from carrier_stratified_tobit_run import (
    fit_block,
    state_of,
)

REPO = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_COHORT = REPO / "data/lancet2026/tropicalis_cohort.tsv"

GENE = "ERG11"
CN_WINDOW = (1.5, 2.5)          # registered eligibility window, unchanged
MIN_BUFFERED = 8                # v1.54 floor, unchanged
MIN_UNBUFFERED = 8              # v1.54 floor, unchanged
MIN_CARRIERS = 30               # below this the endpoint is NOT EVALUABLE
MIN_MEAN_DEPTH = 20.0           # amendment: CN untrustworthy below this
CLONAL_SNP_DISTANCE = 10        # registered clonality cluster threshold
BOOTSTRAPS = 2000
SEED = 20270101


def read_cohort(path: pathlib.Path) -> dict[str, dict[str, Any]]:
    """Registered cohort: accession -> MIC and censoring. Never genotype."""
    out: dict[str, dict[str, Any]] = {}
    with path.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            run = row["run_accession"].strip()
            out[run] = {
                "log2_mic": math.log2(float(row["fluconazole_mic_ug_ml"])),
                "censored": row["mic_censored"].strip().lower() == "true",
            }
    return out


def read_tsv(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def require_complete(
    cohort: dict[str, dict[str, Any]],
    depths: list[dict[str, str]],
    failures: set[str],
) -> None:
    """Refuse to score unless every registered isolate is accounted for.

    The standing instruction is that the endpoint is read once, on the
    whole cohort. Partial scoring is not a smaller version of the analysis;
    it is a different analysis with an unregistered membership rule.
    """
    have = {d["run"].strip() for d in depths} | failures
    missing = sorted(set(cohort) - have)
    if missing:
        raise SystemExit(
            f"REFUSING TO SCORE: {len(missing)} of {len(cohort)} registered "
            f"isolates have neither a depths row nor a named failure "
            f"(first few: {', '.join(missing[:5])}). Wait for the calling to "
            f"finish, or record the failures, then run this again."
        )


def erg11_dp_median(vcf_path: pathlib.Path) -> float | None:
    """Median FORMAT/DP over ERG11 called sites (amendment definition).

    Returns None when the isolate has no ERG11 call, which makes it a
    non-carrier rather than a missing measurement.
    """
    dps: list[float] = []
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    with opener(vcf_path, "rt") as fh:  # type: ignore[operator]
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10 or GENE not in fields[7]:
                continue
            keys = fields[8].split(":")
            if "DP" not in keys:
                continue
            value = fields[9].split(":")[keys.index("DP")]
            if value not in (".", ""):
                dps.append(float(value))
    return statistics.median(dps) if dps else None


def copy_number(dp_median: float, mean_depth: float) -> float:
    """2 x local depth / genome-wide mean depth, per the v1.55 amendment."""
    return 2.0 * dp_median / mean_depth


def build_rows(
    cohort: dict[str, dict[str, Any]],
    calls: list[dict[str, str]],
    depths: list[dict[str, str]],
    vcf_dir: pathlib.Path | None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """One row per carrier, with state, stratum and copy number."""
    depth_of = {d["run"].strip(): float(d["mean_depth"]) for d in depths}

    by_run: dict[str, list[dict[str, str]]] = {}
    for c in calls:
        if c["gene"].strip().upper() == GENE:
            by_run.setdefault(c["run"].strip(), []).append(c)

    rows: list[dict[str, Any]] = []
    audit: dict[str, Any] = {
        "n_registered": len(cohort),
        "n_with_erg11_call": 0,
        "n_intermediate_excluded": 0,
        "n_shallow_excluded": 0,
        "n_no_cn": 0,
        "n_outside_cn_window": 0,
    }

    for run, run_calls in sorted(by_run.items()):
        if run not in cohort:
            continue
        audit["n_with_erg11_call"] += 1
        mean_depth = depth_of.get(run)
        if mean_depth is None or mean_depth < MIN_MEAN_DEPTH:
            audit["n_shallow_excluded"] += 1
            continue

        dp_median = None
        if vcf_dir is not None:
            for name in (f"{run}.csq.vcf.gz", f"{run}.csq.vcf", f"{run}.vcf.gz"):
                candidate = vcf_dir / name
                if candidate.exists():
                    dp_median = erg11_dp_median(candidate)
                    break
        if dp_median is None:
            audit["n_no_cn"] += 1
            continue
        cn = copy_number(dp_median, mean_depth)
        if not CN_WINDOW[0] <= cn <= CN_WINDOW[1]:
            audit["n_outside_cn_window"] += 1
            continue

        # The stratum is the isolate's complete ERG11 substitution set, so
        # two isolates are comparable only if they carry the same set.
        stratum = "+".join(sorted({c["mutation"].strip() for c in run_calls}))
        p_values = [float(c["p_no_wt_call"]) for c in run_calls]
        # Worst case over the isolate's calls: the wild-type copy is lost
        # if it is lost at any of them.
        p_no_wt = max(p_values)
        state = state_of(p_no_wt)
        if state is None:
            audit["n_intermediate_excluded"] += 1
            continue

        rows.append({
            "run": run,
            "log2_mic": cohort[run]["log2_mic"],
            "censored": cohort[run]["censored"],
            "p_no_wt": p_no_wt,
            "unbuffered": float(state),
            "cn": cn,
            "stratum": stratum,
        })

    audit["n_eligible_carriers"] = len(rows)
    return rows, audit


def variant_sites(vcf_path: pathlib.Path) -> set[tuple[str, int, str]]:
    """Called sites as (contig, position, alt), for SNP distance."""
    sites: set[tuple[str, int, str]] = set()
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    with opener(vcf_path, "rt") as fh:  # type: ignore[operator]
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or "LOWQUAL" in (f[6] if len(f) > 6 else ""):
                continue
            if len(f[3]) == 1 and len(f[4]) == 1:   # SNVs only
                sites.add((f[0], int(f[1]), f[4]))
    return sites


def clonal_clusters(
    runs: list[str], vcf_dir: pathlib.Path, threshold: int = CLONAL_SNP_DISTANCE
) -> list[list[str]]:
    """Single-linkage clusters at <= `threshold` differing SNV sites.

    Registered as the independence check: the supplement gives no patient
    key, so one isolate per patient cannot be asserted and is not.
    """
    sites: dict[str, set[tuple[str, int, str]]] = {}
    for run in runs:
        for name in (f"{run}.csq.vcf.gz", f"{run}.csq.vcf", f"{run}.vcf.gz"):
            candidate = vcf_dir / name
            if candidate.exists():
                sites[run] = variant_sites(candidate)
                break
    parent = {r: r for r in sites}

    def find(a: str) -> str:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    ordered = sorted(sites)
    for i, a in enumerate(ordered):
        for b in ordered[i + 1:]:
            if len(sites[a] ^ sites[b]) <= threshold:
                parent[find(a)] = find(b)
    groups: dict[str, list[str]] = {}
    for r in ordered:
        groups.setdefault(find(r), []).append(r)
    return [sorted(g) for g in groups.values()]


def verdict(block: dict[str, Any]) -> str:
    """The three registered conditions, all required, direction included."""
    lo, hi = block["tobit_bootstrap_ci95"]
    beta = block["tobit_beta"]
    p_value = block.get("freedman_lane_p")
    d_aic = block.get("delta_aic_full_minus_reduced")
    if p_value is None or d_aic is None:
        return "INCOMPLETE"
    excludes_zero = (lo > 0 and hi > 0) or (lo < 0 and hi < 0)
    all_three = excludes_zero and p_value < 0.05 and d_aic <= -2
    if all_three and beta > 0:
        return "POSITIVE"
    if all_three and beta < 0:
        return "CONTRADICTS BUFFERING"
    return "NULL"


def fit_strata(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Fit every stratum that passes the floor. No stratum is selected."""
    strata: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        strata.setdefault(r["stratum"], []).append(r)

    results: dict[str, Any] = {}
    for name, block_rows in sorted(strata.items()):
        buffered = sum(1 for r in block_rows if r["unbuffered"] == 0.0)
        unbuffered = sum(1 for r in block_rows if r["unbuffered"] == 1.0)
        entry: dict[str, Any] = {
            "n": len(block_rows),
            "n_buffered": buffered,
            "n_unbuffered": unbuffered,
        }
        if buffered < MIN_BUFFERED or unbuffered < MIN_UNBUFFERED:
            entry["fitted"] = False
            entry["reason"] = (
                f"below floor (needs >={MIN_BUFFERED} buffered and "
                f">={MIN_UNBUFFERED} unbuffered)"
            )
        elif not any(r["censored"] for r in block_rows):
            entry["fitted"] = False
            entry["reason"] = "no censored observation, so no ceiling is defined"
        else:
            design = np.column_stack([
                np.ones(len(block_rows)),
                np.array([r["unbuffered"] for r in block_rows]),
            ])
            block = fit_block(
                block_rows, design, extra_col=1,
                bootstraps=BOOTSTRAPS, seed=SEED, general=True,
            )
            entry["fitted"] = True
            entry.update(block)
            entry["verdict"] = verdict(block)
        results[name] = entry
    return results


def selftest() -> int:
    """Prove the decision logic on synthetic input, before any real data.

    Three planted cases: a stratum below the floor is not fitted, a clean
    positive is called POSITIVE, and the same effect with its sign flipped
    is called CONTRADICTS BUFFERING rather than quietly becoming a null.
    """
    rng = np.random.default_rng(7)

    def synth(effect: float, n_each: int) -> list[dict[str, Any]]:
        out = []
        for state in (0.0, 1.0):
            for i in range(n_each):
                mic = 2.0 + effect * state + float(rng.normal(0, 0.35))
                out.append({
                    "run": f"R{state:.0f}{i}",
                    "log2_mic": min(mic, 8.0),
                    "censored": mic >= 8.0,
                    "p_no_wt": 0.99 if state else 0.01,
                    "unbuffered": state,
                    "cn": 2.0,
                    "stratum": "Y132F",
                })
        # Guarantee a ceiling exists so the Tobit has a censoring point.
        out[0]["log2_mic"] = 8.0
        out[0]["censored"] = True
        return out

    below = fit_strata(synth(2.0, 4))
    if below["Y132F"]["fitted"]:
        print("selftest: a stratum below the floor was fitted")
        return 1

    up = fit_strata(synth(2.5, 30))["Y132F"]
    if not up["fitted"] or up["verdict"] != "POSITIVE":
        print(f"selftest: clean positive scored {up.get('verdict')}")
        return 1

    down = fit_strata(synth(-2.5, 30))["Y132F"]
    if down["verdict"] != "CONTRADICTS BUFFERING":
        print(f"selftest: backwards effect scored {down.get('verdict')}")
        return 1

    # The completeness guard must actually refuse.
    with tempfile.TemporaryDirectory() as td:
        path = pathlib.Path(td) / "c.tsv"
        path.write_text(
            "run_accession\tfluconazole_mic_ug_ml\tmic_censored\n"
            "SRR1\t2\tfalse\nSRR2\t4\tfalse\n",
            encoding="utf-8",
        )
        cohort = read_cohort(path)
        try:
            require_complete(cohort, [{"run": "SRR1", "mean_depth": "50"}], set())
        except SystemExit:
            pass
        else:
            print("selftest: partial cohort was not refused")
            return 1

    # Clonality: two identical VCFs must collapse, a distant one must not.
    with tempfile.TemporaryDirectory() as td:
        d = pathlib.Path(td)
        head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        def rec(pos: int) -> str:
            return f"c1\t{pos}\t.\tA\tG\t99\tPASS\tBCSQ=ERG11\tDP\t50\n"
        (d / "A.csq.vcf").write_text(head + "".join(rec(p) for p in range(100, 140)))
        (d / "B.csq.vcf").write_text(head + "".join(rec(p) for p in range(100, 140)))
        (d / "C.csq.vcf").write_text(head + "".join(rec(p) for p in range(500, 540)))
        groups = clonal_clusters(["A", "B", "C"], d)
        sizes = sorted(len(g) for g in groups)
        if sizes != [1, 2]:
            print(f"selftest: clonality clustered as {sizes}, expected [1, 2]")
            return 1

    print("selftest: floor, both directions, completeness and clonality all hold")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="run the selftest and stop")
    ap.add_argument("--cohort", type=pathlib.Path, default=DEFAULT_COHORT)
    ap.add_argument("--calls", type=pathlib.Path)
    ap.add_argument("--depths", type=pathlib.Path)
    ap.add_argument("--vcf-dir", type=pathlib.Path)
    ap.add_argument("--failures", type=pathlib.Path, default=None,
                    help="one accession per line, runs with a named failure")
    ap.add_argument("--out", type=pathlib.Path,
                    default=REPO / "data/validation/v155_lancet2026.json")
    args = ap.parse_args(argv)

    if args.check:
        return selftest()
    if selftest():
        return 1
    if not (args.calls and args.depths and args.vcf_dir):
        ap.error("--calls, --depths and --vcf-dir are required to score")

    cohort = read_cohort(args.cohort)
    calls = read_tsv(args.calls)
    depths = read_tsv(args.depths)
    failures = set()
    if args.failures is not None:
        failures = {
            ln.strip() for ln in args.failures.read_text().splitlines() if ln.strip()
        }

    require_complete(cohort, depths, failures)

    rows, audit = build_rows(cohort, calls, depths, args.vcf_dir)
    report: dict[str, Any] = {
        "registration": "ANALYSIS_PLAN.md v1.55 + v1.55 amendment",
        "audit": audit,
        "n_failures_named": len(failures),
    }

    if len(rows) < MIN_CARRIERS:
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = (
            f"{len(rows)} eligible carriers, below the registered minimum of "
            f"{MIN_CARRIERS}. The floor does not move."
        )
    else:
        strata = fit_strata(rows)
        report["strata"] = strata
        fitted = {k: v for k, v in strata.items() if v.get("fitted")}
        if not fitted:
            report["verdict"] = "NOT EVALUABLE"
            report["reason"] = (
                "no substitution set reached >=8 buffered and >=8 unbuffered "
                "carriers inside the CN window. The floor does not move."
            )
        else:
            report["verdict"] = {k: v["verdict"] for k, v in fitted.items()}

            # Registered clonality sensitivity: one isolate per cluster.
            clusters = clonal_clusters([r["run"] for r in rows], args.vcf_dir)
            keep = {g[0] for g in clusters}
            deduped = [r for r in rows if r["run"] in keep]
            report["clonality"] = {
                "n_clusters": len(clusters),
                "n_before": len(rows),
                "n_after": len(deduped),
                "largest_cluster": max((len(g) for g in clusters), default=0),
            }
            if len(deduped) < MIN_CARRIERS:
                report["clonality"]["verdict"] = (
                    "NOT EVALUABLE after de-duplication: "
                    f"{len(deduped)} carriers, below {MIN_CARRIERS}"
                )
            else:
                dedup_strata = fit_strata(deduped)
                report["clonality"]["strata"] = dedup_strata
                report["clonality"]["verdict"] = {
                    k: v["verdict"]
                    for k, v in dedup_strata.items() if v.get("fitted")
                } or "no stratum at floor after de-duplication"

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report["audit"], indent=2))
    print("verdict:", report["verdict"])
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
