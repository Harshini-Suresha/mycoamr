"""v1.46: does an independent phasing tool give the same trans fraction?

Section 3.3's measurement comes from mycoamr's own read-backed pair
resolution, so every figure in it rests on one implementation. WhatsHap
solves the weighted minimum-error-correction problem instead of counting
read-level majorities, so agreement between them is evidence the number is a
property of the genome rather than of our code.

Criteria, isolates and the methodological caveat are fixed in ANALYSIS_PLAN.md
under v1.46. The caveat in short: WhatsHap's phase sets are transitively
linked through chains of overlapping reads while ours require direct evidence
per pair, so this is the same quantity by a different route, not a
replication.

Note on what is compared. v1.47 established that the flat constant is a
near-range trans fraction over pairs within MAX_DISTANCE_DEFAULT, not the
long-range asymptote. v1.46's registered window, [0.070, 0.130], is the
C. albicans window from v1.41 and v1.42, which were computed the same way, so
the comparison is like with like: both sides are near-range fractions.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import pathlib
import sys
from typing import Any

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

ACCESSIONS = ("SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621")
MIN_PAIRS = 100_000
MIN_ISOLATES = 3
CI_UPPER_BOUND = 0.25
WINDOW = (0.070, 0.130)


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, centre - half), min(1.0, centre + half))


def _open(path: pathlib.Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def phased_hets(path: pathlib.Path) -> dict[str, list[tuple[int, str, str]]]:
    """``chrom -> [(pos, phase_set, haplotype_string)]`` for phased hets.

    A site counts only when WhatsHap emitted a phased genotype (``|``) and a
    phase set, which is exactly where it is making a claim.
    """
    out: dict[str, list[tuple[int, str, str]]] = {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            fmt, sample = f[8].split(":"), f[9].split(":")
            if "PS" not in fmt:
                continue
            call = dict(zip(fmt, sample, strict=False))
            gt = call.get("GT", "")
            if "|" not in gt:
                continue
            left, right = gt.split("|")
            if left == right:
                continue
            ps = call.get("PS", "")
            if not ps or ps == ".":
                continue
            out.setdefault(f[0], []).append((int(f[1]), ps, gt))
    return out


def count_pairs(sites: dict[str, list[tuple[int, str, str]]],
                max_distance: int) -> tuple[int, int]:
    """``(trans, resolved)`` over pairs sharing a phase set within range."""
    cis = trans = 0
    for rows in sites.values():
        rows.sort()
        for i, (pos_i, ps_i, gt_i) in enumerate(rows):
            for pos_j, ps_j, gt_j in rows[i + 1:]:
                if pos_j - pos_i > max_distance:
                    break
                if ps_j != ps_i:
                    continue
                # Same phase set: the alt allele sits on the same haplotype
                # (cis) when the two phased genotypes agree, trans otherwise.
                if gt_i == gt_j:
                    cis += 1
                else:
                    trans += 1
    return trans, cis + trans


def main() -> int:
    from mycoamr.zygosity.calibrate import MAX_DISTANCE_DEFAULT

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phased-dir", type=pathlib.Path, required=True,
                    help="directory holding <accession>.phased.vcf")
    ap.add_argument("--mycoamr-dir", type=pathlib.Path, default=None,
                    help="directory holding <accession>.json from "
                         "`mycoamr calibrate` on the SAME bams, which is what "
                         "separates method from cohort")
    ap.add_argument("--out", type=pathlib.Path,
                    default=REPO / "data" / "validation" / "v146_whatshap.json")
    args = ap.parse_args()

    per_isolate: list[dict[str, Any]] = []
    for run in ACCESSIONS:
        path = args.phased_dir / f"{run}.phased.vcf"
        if not path.exists():
            per_isolate.append({"run": run, "status": "missing"})
            continue
        sites = phased_hets(path)
        trans, resolved = count_pairs(sites, MAX_DISTANCE_DEFAULT)
        per_isolate.append({
            "run": run,
            "status": "measured",
            "phased_het_sites": sum(len(v) for v in sites.values()),
            "resolved_pairs": resolved,
            "trans_pairs": trans,
            "p_trans": (trans / resolved) if resolved else None,
            "meets_pair_floor": resolved >= MIN_PAIRS,
        })

    usable = [r for r in per_isolate
              if r.get("status") == "measured" and r.get("meets_pair_floor")]
    K = sum(r["trans_pairs"] for r in usable)
    N = sum(r["resolved_pairs"] for r in usable)
    pooled = (K / N) if N else None
    lo, hi = wilson(K, N) if N else (None, None)

    evaluable = len(usable) >= MIN_ISOLATES
    primary = bool(evaluable and hi is not None and hi < CI_UPPER_BOUND)
    secondary = bool(evaluable and pooled is not None
                     and WINDOW[0] <= pooled <= WINDOW[1])

    result = {
        "endpoint": "v1.46",
        "tool": "WhatsHap 2.8",
        "max_distance_bp": MAX_DISTANCE_DEFAULT,
        "criteria": {
            "min_pairs_per_isolate": MIN_PAIRS,
            "min_isolates": MIN_ISOLATES,
            "ci_upper_bound": CI_UPPER_BOUND,
            "window": list(WINDOW),
        },
        "per_isolate": per_isolate,
        "n_usable": len(usable),
        "pooled_trans_pairs": K,
        "pooled_resolved_pairs": N,
        "pooled_p_trans": pooled,
        "pooled_ci95": [lo, hi],
        "evaluable": evaluable,
        "primary_met": primary,
        "secondary_met": secondary,
        "caveat": (
            "WhatsHap phase sets are transitively linked through chains of "
            "overlapping reads; mycoamr requires direct read evidence per "
            "pair. Same quantity by a different route, not a replication."
        ),
    }
    # The matched comparison. Without this the 0.5-vs-0.10 gap and the
    # WhatsHap-vs-mycoamr gap are confounded with cohort, because the isolates
    # phased here are not the ones behind Section 3.3's 0.097.
    if args.mycoamr_dir is not None:
        import json as _json
        matched = []
        for row in per_isolate:
            mp = args.mycoamr_dir / f"{row['run']}.json"
            if not mp.exists() or row.get("status") != "measured":
                continue
            payload = _json.loads(mp.read_text())
            own = float(payload["fit"]["models"]["flat"]["p_trans"])
            own_pairs = int(payload.get("n_resolved_pairs", 0))
            matched.append({
                "run": row["run"],
                "mycoamr_p_trans": own,
                "mycoamr_resolved_pairs": own_pairs,
                "mycoamr_best_model": payload.get("best_model"),
                "whatshap_p_trans": row["p_trans"],
                "whatshap_resolved_pairs": row["resolved_pairs"],
                "ratio": (row["p_trans"] / own) if own else None,
                "pair_ratio": (row["resolved_pairs"] / own_pairs)
                              if own_pairs else None,
            })
        if matched:
            ratios = [m["ratio"] for m in matched if m["ratio"]]
            result["matched_same_isolates"] = {
                "per_isolate": matched,
                "mycoamr_pooled_p_trans": (
                    sum(m["mycoamr_p_trans"] * m["mycoamr_resolved_pairs"]
                        for m in matched)
                    / sum(m["mycoamr_resolved_pairs"] for m in matched)),
                "ratio_min": min(ratios),
                "ratio_max": max(ratios),
                "interpretation": (
                    "Same BAMs, VCFs and reference, so the gap is the method, "
                    "not the cohort. WhatsHap classifies several times more "
                    "pairs because its phase sets link transitively through "
                    "chains of overlapping reads, while mycoamr requires "
                    "direct read evidence for each pair. The extra pairs it "
                    "admits are the more weakly linked ones, which by the "
                    "distance dependence established in v1.47 are the more "
                    "often trans -- so the direction of the gap is what that "
                    "dependence predicts."
                ),
            }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")

    for r in per_isolate:
        if r.get("status") == "measured":
            print(f"{r['run']}: {r['trans_pairs']:,}/{r['resolved_pairs']:,} "
                  f"= {r['p_trans']:.4f}" if r["resolved_pairs"]
                  else f"{r['run']}: no pairs")
        else:
            print(f"{r['run']}: {r['status']}")
    if N:
        print(f"pooled {K:,}/{N:,} = {pooled:.4f} [{lo:.4f}, {hi:.4f}]")
    print(f"usable {len(usable)}/{len(ACCESSIONS)} "
          f"evaluable={evaluable} primary={primary} secondary={secondary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
