"""Score v1.52: the third species, re-attempted on different isolates.

The bars are v1.44's, unchanged: at least 2 of 3 isolates with at least
100,000 read-resolved pairs for the endpoint to be evaluable at all, and the
asymptote below 0.5 with its 95% interval excluding 0.5 in at least 2 of 3
for the primary to be met. Pooling across isolates is not permitted.

Identical bars require an identical estimator, so this script does NOT score
the VCFs the download pipeline produced. That pipeline calls with ``-a AD``
and applies no quality filter, while v1.44 called with ``-a AD,DP`` and then
filtered on ``QUAL>=30 && FORMAT/DP>=10``. An unfiltered call set carries more
het sites and therefore more pairs, so scoring it would let v1.52 clear a
floor that v1.44's filtered calls could not -- a comparison between two
pipelines wearing the costume of a comparison between isolates. Calling is
redone here from the BAMs, which are themselves comparable (same ``bwa mem``,
same read group, same sort).

The measurement itself goes through ``mycoamr.cli calibrate``, the package's
own supported entry point, which is what v1.44's kernel used.
"""

from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

SCRATCH = pathlib.Path("/private/tmp/claude-501/s/562864976202/scratchpad/v152")
REF = SCRATCH / "ref" / "pkud.fa"
OUT = pathlib.Path("data/v152/trans_prior")

RUNS = {                      # fixed by the registration, before measurement
    "SRR10839699": "PRJNA571262",
    "SRR38562927": "PRJNA1464836",
    "SRR10839695": "PRJNA571264",
}

MIN_PAIRS = 100_000           # v1.44's per-isolate floor, unchanged
NEEDED = 2                    # of three, unchanged
ASSUMED = 0.5                 # the value under test
THREADS = 4


def sh(cmd: str, timeout: int = 36_000) -> str:
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True,
                       timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError(f"failed: {cmd}\n{r.stderr[-2000:]}")
    return r.stdout


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def measure(run: str) -> dict:
    """Call and calibrate one isolate, with v1.44's exact chain."""
    bam = SCRATCH / f"{run}.bam"
    if not bam.exists():
        raise SystemExit(f"{run}: no BAM at {bam}; cohort incomplete")
    d = SCRATCH / f"score_{run}"
    d.mkdir(parents=True, exist_ok=True)
    filt = d / "filt.vcf.gz"
    if not filt.exists():
        sh(f"bcftools mpileup -f {REF} -a AD,DP -q 20 -Q 20 -Ou {bam} "
           f"2>/dev/null | bcftools call -mv -Oz -o {d}/raw.vcf.gz 2>/dev/null")
        sh(f"bcftools filter -i 'QUAL>=30 && FORMAT/DP>=10' -Oz "
           f"-o {filt} {d}/raw.vcf.gz 2>/dev/null")
        sh(f"bcftools index -f {filt}")
    meas = d / "trans.json"
    if not meas.exists():
        sh(f"{sys.executable} -m mycoamr.cli calibrate --bam {bam} "
           f"--vcf {filt} --ref {REF} --jobs {THREADS} --json --out {meas}")
    payload = json.loads(meas.read_text())
    if "n_resolved_pairs" not in payload:
        raise RuntimeError(f"{run}: no n_resolved_pairs; keys={sorted(payload)}")
    return payload


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    per = {}
    for run, study in RUNS.items():
        p = measure(run)
        n = int(p["n_resolved_pairs"])
        # The asymptote is the flat model's p_trans; calibrate emits no
        # interval, so it is a binomial proportion on the resolved pairs and
        # gets a Wilson interval, as v1.43 and v1.51 did.
        asym = float(p["fit"]["models"]["flat"]["p_trans"])
        lo, hi = wilson(round(asym * n), n)
        per[run] = {
            "study": study,
            "n_resolved_pairs": n,
            "n_het_sites": p.get("n_het_sites"),
            "mean_depth": p.get("mean_depth"),
            "p_trans_asymptote": asym,
            "p_trans_adjacent": p.get("p_trans_adjacent"),
            "ci95": [lo, hi],
            "meets_pair_floor": n >= MIN_PAIRS,
            "below_assumed": asym < ASSUMED and hi < ASSUMED,
            "best_model": p.get("best_model"),
        }
        (OUT / f"{run}.json").write_text(json.dumps(p, indent=2) + "\n")

    evaluable = sum(1 for v in per.values() if v["meets_pair_floor"])
    met = sum(1 for v in per.values()
              if v["meets_pair_floor"] and v["below_assumed"])
    if evaluable < NEEDED:
        verdict = "NOT EVALUABLE"
        primary = None
    else:
        primary = met >= NEEDED
        verdict = f"primary {'MET' if primary else 'FAILED'}"

    result = {
        "endpoint": "v1.52",
        "species": "Pichia kudriavzevii",
        "per_isolate": per,
        "isolates_meeting_pair_floor": evaluable,
        "isolates_needed": NEEDED,
        "min_pairs": MIN_PAIRS,
        "primary_met": primary,
        "verdict": verdict,
        "note": ("Calling redone from the BAMs with v1.44's mpileup/call/filter "
                 "chain; the download pipeline's own unfiltered VCFs are not "
                 "scored, because an unfiltered call set would clear a floor "
                 "v1.44's filtered calls could not."),
    }
    dest = pathlib.Path("data/validation/v152_third_species.json")
    dest.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: {kk: vv for kk, vv in v.items()
                          if kk in ("n_resolved_pairs", "n_het_sites",
                                    "p_trans_asymptote", "meets_pair_floor")}
                      for k, v in per.items()}, indent=2))
    print(f"\n{verdict}  ({evaluable}/3 above the {MIN_PAIRS:,}-pair floor, "
          f"need {NEEDED})")
    print(f"wrote {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
