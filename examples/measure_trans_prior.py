"""Measure P(trans | both heterozygous) against distance and het-site steps.

    python examples/measure_trans_prior.py \
        --bam data/batch4/bam/SRR1542425.bam \
        --vcf data/batch4/vcf/SRR1542425.csq.vcf.gz \
        --ref data/reference/calb.fa \
        --run SRR1542425 --out data/validation/trans_prior_SRR1542425.json

The measurement this script used to carry now lives in the package, at
``mycoamr.zygosity.calibrate``, because the result it produces is the input
a user needs in order to replace the packaged trans prior with one measured
on their own isolate -- and a capability the library recommends should be
reachable from the library rather than from an example. This file stays as
the thin argv wrapper that produced the archived validation artifacts, so
the commands recorded in ``docs/LONGREAD_VALIDATION_PLAN.md`` and in the
Kaggle kernels keep working unchanged.

For new work prefer the supported entry points, which also fit the switch
models and flag a measurement too poorly resolved to calibrate from:

    mycoamr calibrate --bam sample.bam --vcf sample.vcf.gz --ref calb.fa

    from mycoamr import calibrate_trans_prior
    fit = calibrate_trans_prior(bam=..., vcf=..., ref=...)

``mycoamr calibrate --from-measurement`` re-reads a JSON this script wrote,
so the archived runs can be re-summarised without touching a BAM.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from mycoamr.zygosity.calibrate import (
    MAX_DISTANCE_DEFAULT,
    MAX_STEPS_DEFAULT,
    measure_trans_pairs,
)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--ref", default="data/reference/calb.fa")
    parser.add_argument("--run", default=None, help="label stored in the JSON")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-distance", type=int, default=MAX_DISTANCE_DEFAULT)
    parser.add_argument("--max-steps", type=int, default=MAX_STEPS_DEFAULT)
    parser.add_argument("--min-reads", type=int, default=5)
    parser.add_argument("--min-majority", type=float, default=0.8)
    parser.add_argument("--min-base-qual", type=int, default=20)
    parser.add_argument("--min-map-qual", type=int, default=20)
    parser.add_argument(
        "--no-baq", action="store_true",
        help="pass -B to samtools mpileup (required for long reads; "
        "BAQ over multi-kb reads is extremely slow/memory-hungry)",
    )
    parser.add_argument(
        "--max-depth", type=int, default=0,
        help="samtools mpileup -d depth cap (0 = samtools default 8000)",
    )
    parser.add_argument(
        "--jobs", type=int, default=1,
        help="chromosomes measured concurrently; each worker holds a "
        "full chromosome in RAM — keep 1-2 on 16 GB machines",
    )
    args = parser.parse_args(argv)

    result = measure_trans_pairs(
        args.bam,
        args.vcf,
        args.ref,
        max_distance=args.max_distance,
        max_steps=args.max_steps,
        min_reads=args.min_reads,
        min_majority=args.min_majority,
        min_base_qual=args.min_base_qual,
        min_map_qual=args.min_map_qual,
        jobs=args.jobs,
        no_baq=args.no_baq,
        max_depth=args.max_depth,
    )
    result["run"] = args.run or Path(args.bam).stem
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    for label in ("genomewide", "same_gene_coding"):
        by_steps: dict[int, Counter] = defaultdict(Counter)
        for row in result[label]:
            by_steps[row["steps"]].update(
                {k: row[k] for k in ("cis", "trans", "ambiguous", "insufficient")}
            )
        print(f"{result['run']} {label}:")
        for steps in sorted(by_steps):
            c = by_steps[steps]
            tot = c["cis"] + c["trans"]
            frac = c["trans"] / tot if tot else 0.0
            print(
                f"  steps={steps}: cis={c['cis']} trans={c['trans']} "
                f"frac={frac:.3f} ambiguous={c['ambiguous']} "
                f"insufficient={c['insufficient']}"
            )
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
