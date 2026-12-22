"""Performance characterisation on realistic inputs.

Times the three cost centres a reviewer asks about -- VCF parsing,
zygosity posterior computation, and LOH-HMM decoding -- at 1x/10x/100x
scale (1k/10k/100k variants), reporting wall-clock (best of 3) and peak
RSS delta. Output is a committed markdown table plus a JSON baseline;
``--check-baseline`` fails if any best-of-3 time regresses >25% against
that baseline (the CI `benchmark` job). Best-of-3 (minimum) is used
because the comparison is against a stored minimum, and minima are far
more stable across shared runners than medians.

Usage:
    python examples/performance_benchmark.py            # write table + baseline
    python examples/performance_benchmark.py --check-baseline
"""

from __future__ import annotations

import argparse
import json
import math
import resource
import tempfile
import time
from pathlib import Path
from typing import Any

from mycoamr.variants import AFSource, Variant, read_vcf
from mycoamr.zygosity.hmm import scan_hmm
from mycoamr.zygosity.posterior import posterior_from_counts

SCALES = [1_000, 10_000, 100_000]
REPEATS = 3


def _rss_mb() -> float:
    # ru_maxrss is KiB on Linux, bytes on macOS.
    import platform

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (1024 * 1024) if platform.system() == "Darwin" else rss / 1024


def _time_best(fn: Any) -> tuple[float, float]:
    best = math.inf
    rss0 = _rss_mb()
    for _ in range(REPEATS):
        start = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - start)
    return best, max(0.0, _rss_mb() - rss0)


def _vcf_text(n: int) -> str:
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=200000000>",
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1',
    ]
    for i in range(n):
        ref, alt = 20 + (i % 30), 10 + (i % 25)
        lines.append(
            f"chr1\t{i * 100 + 1}\t.\tA\tT\t50\tPASS\t.\tGT:AD:DP\t0/1:{ref},{alt}:{ref + alt}"
        )
    return "\n".join(lines) + "\n"


def _het_variants(n: int) -> list[Variant]:
    return [
        Variant(
            chrom="chr1",
            pos=(i % 2000) * 10_000 + (i % 997) + 1,
            ref="A",
            alt="T",
            genotype="0/1",
            allele_fraction=0.5,
            af_source=AFSource.FORMAT_AD,
            filter_="PASS",
        )
        for i in range(n)
    ]


def benchmark() -> dict[str, Any]:
    results: dict[str, Any] = {}
    for n in SCALES:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bench.vcf"
            path.write_text(_vcf_text(n), encoding="utf-8")
            t_parse, rss_parse = _time_best(lambda path=path: read_vcf(path))
        t_post, rss_post = _time_best(
            lambda n=n: [
                posterior_from_counts(20 + (i % 30), 10 + (i % 25)) for i in range(n)
            ]
        )
        variants = _het_variants(n)
        t_hmm, rss_hmm = _time_best(
            lambda variants=variants: scan_hmm(
                variants,
                "Candida albicans",
                {"chr1": 20_000_000},
                window_size=10_000,
                min_windows=10,
            )
        )
        results[str(n)] = {
            "parse_s_best3": t_parse,
            "posterior_s_best3": t_post,
            "hmm_s_best3": t_hmm,
            "parse_rss_mb_delta": rss_parse,
            "posterior_rss_mb_delta": rss_post,
            "hmm_rss_mb_delta": rss_hmm,
            "per_1000_parse_s": t_parse / n * 1000,
            "per_1000_posterior_s": t_post / n * 1000,
        }
    return {"scales_variants": SCALES, "results": results, "repeats_best_of": REPEATS}


def render(report: dict[str, Any]) -> str:
    lines = [
        "# Performance characterisation",
        "",
        "Best of 3 runs per cell; RSS is the peak-resident delta over the cell (MB).",
        "Machine-dependent absolute values; the committed baseline JSON is the regression reference.",
        "",
        "| variants | parse (s) | posterior (s) | HMM decode (s) | parse s/1000 | posterior s/1000 |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for n in SCALES:
        r = report["results"][str(n)]
        lines.append(
            f"| {n:,} | {r['parse_s_best3']:.3f} | {r['posterior_s_best3']:.3f} | {r['hmm_s_best3']:.3f} "
            f"| {r['per_1000_parse_s']:.4f} | {r['per_1000_posterior_s']:.4f} |"
        )
    lines.append("")
    return "\n".join(lines)


#: Cells whose measured time is below this are not gated. The multiplier is
#: the catastrophe check, but applied to a few milliseconds it measures the
#: runner's scheduler, not this code: the n=1,000 cells have baselines of
#: 0.5-4.4 ms, and ordinary CI jitter of ~10 ms is already a 3x "regression"
#: there. The threshold is on the MEASURED time, not the baseline, so a cell
#: that genuinely blows up from 4 ms to seconds is still caught -- keying it
#: to the baseline would exempt those cells forever.
MIN_GATED_SECONDS = 0.020


def find_regressions(
    report: dict[str, Any],
    baseline: dict[str, Any],
    factor: float,
    min_seconds: float = MIN_GATED_SECONDS,
) -> list[str]:
    """Cells that regressed beyond ``factor``, ignoring sub-millisecond noise.

    A cell fails only if it is both slower than ``factor`` x its baseline and
    slower than ``min_seconds`` in absolute terms.
    """
    failures: list[str] = []
    for n in SCALES:
        for key in ("parse_s_best3", "posterior_s_best3", "hmm_s_best3"):
            base = baseline["results"][str(n)][key]
            now = report["results"][str(n)][key]
            if now > base * factor and now > min_seconds:
                failures.append(
                    f"{n} {key}: {now:.3f}s vs baseline {base:.3f}s "
                    f"(>{factor:.2f}x regression)"
                )
    return failures


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("data/validation/performance_benchmark.md"))
    parser.add_argument("--baseline", type=Path, default=Path("data/validation/performance_baseline.json"))
    parser.add_argument("--check-baseline", action="store_true")
    parser.add_argument(
        "--factor",
        type=float,
        default=1.25,
        help="regression factor vs baseline (1.25 same-machine; CI uses a "
        "larger factor because runner CPUs differ from the baseline machine)",
    )
    parser.add_argument(
        "--min-seconds",
        type=float,
        default=MIN_GATED_SECONDS,
        help="do not gate cells measured faster than this (default "
        "%(default)ss); the multiplier alone turns runner jitter into a "
        "regression at millisecond scale",
    )
    args = parser.parse_args()
    report = benchmark()
    print(render(report))
    if args.check_baseline:
        if not args.baseline.exists():
            raise SystemExit(f"no baseline at {args.baseline}")
        baseline = json.loads(args.baseline.read_text(encoding="utf-8"))
        failures = find_regressions(
            report, baseline, args.factor, args.min_seconds
        )
        if failures:
            print("\n".join(failures))
            return 1
        print(f"no regression beyond {args.factor:.2f}x against baseline")
        return 0
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render(report), encoding="utf-8")
    args.baseline.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {args.out} and baseline {args.baseline}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
