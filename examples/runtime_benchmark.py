"""Runtime and peak memory for the annotation path.

    python examples/runtime_benchmark.py [--outdir data/validation] [--repeats 3]

Bioinformatics papers in this category report computation time as a dedicated
result (REMAG, btag901, gives it its own numbered subsection). This script
supplies that, measured rather than estimated.

Three things are separated, because the cost is not uniform and a single
end-to-end number would hide where it goes:

A. **Stage cost.** The base annotation path, then with loss-of-heterozygosity
   inference, then with phase resolution, each timed against the same input so
   the increment attributable to each stage is visible.
B. **Scaling.** The same path over subsampled record counts, to show how cost
   grows with input size rather than asserting that it is linear.
C. **Peak memory**, via ``tracemalloc``, since a genome-wide LOH pass holds
   per-window state and a reader would reasonably ask.

Wall-clock timings are medians over ``--repeats`` runs, reported with the
observed minimum and maximum so that run-to-run spread is visible rather than
averaged away. The machine is recorded in the artifact: a timing without the
hardware it was taken on is not reproducible.

Writes ``runtime_benchmark.{json,md}`` under ``--outdir``.
"""

from __future__ import annotations

import argparse
import gzip
import json
import platform
import statistics
import sys
import time
import tracemalloc
from pathlib import Path

from mycoamr import annotate_vcf

DEFAULT_VCF = Path("data/validation/phased/SRR1544598.phased.vcf.gz")
SPECIES = "Candida albicans"


def _open(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def count_records(path: Path) -> int:
    with _open(path) as fh:
        return sum(1 for line in fh if not line.startswith("#"))


def subsample(path: Path, n: int, out: Path) -> Path:
    """Write the header plus the first n records to out."""
    kept = 0
    with _open(path) as fh, open(out, "w") as w:
        for line in fh:
            if line.startswith("#"):
                w.write(line)
            elif kept < n:
                w.write(line)
                kept += 1
            else:
                break
    return out


def time_call(path: Path, repeats: int, **kw) -> dict:
    """Median wall-clock over repeats, with peak memory from a separate run."""
    times = []
    n_calls = None
    for _ in range(repeats):
        t0 = time.perf_counter()
        result = annotate_vcf(str(path), species=SPECIES, **kw)
        times.append(time.perf_counter() - t0)
        calls = result.get("calls") if isinstance(result, dict) else None
        n_calls = len(calls) if calls is not None else n_calls
    tracemalloc.start()
    annotate_vcf(str(path), species=SPECIES, **kw)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return {
        "median_s": round(statistics.median(times), 3),
        "min_s": round(min(times), 3),
        "max_s": round(max(times), 3),
        "repeats": repeats,
        "peak_mib": round(peak / 1048576, 1),
        "calls": n_calls,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data/validation")
    ap.add_argument("--vcf", default=str(DEFAULT_VCF))
    ap.add_argument("--repeats", type=int, default=3)
    args = ap.parse_args()

    vcf = Path(args.vcf)
    if not vcf.exists():
        print(f"input not found: {vcf}", file=sys.stderr)
        return 1
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    total = count_records(vcf)
    print(f"input: {vcf} ({total:,} records)")

    machine = {
        "platform": platform.platform(),
        "processor": platform.processor() or platform.machine(),
        "python": platform.python_version(),
    }

    # A. stage cost
    stages = {}
    for name, kw in [
        ("base", {}),
        ("with_loh", {"loh": True}),
        ("with_phase", {"phase": True}),
        ("loh_and_phase", {"loh": True, "phase": True}),
    ]:
        print(f"  timing {name} ...", flush=True)
        try:
            stages[name] = time_call(vcf, args.repeats, **kw)
        except Exception as exc:  # recorded in the artifact, not hidden
            stages[name] = {"error": f"{type(exc).__name__}: {exc}"}
        print(f"    {stages[name]}")

    # B. scaling
    scaling = {}
    tmp = outdir / "_runtime_tmp.vcf"
    for n in [1000, 5000, 20000, 50000]:
        if n > total:
            continue
        subsample(vcf, n, tmp)
        print(f"  timing n={n} ...", flush=True)
        try:
            scaling[str(n)] = time_call(tmp, args.repeats)
        except Exception as exc:
            scaling[str(n)] = {"error": f"{type(exc).__name__}: {exc}"}
        print(f"    {scaling[str(n)]}")
    scaling[str(total)] = stages.get("base", {})
    tmp.unlink(missing_ok=True)

    payload = {
        "input": str(vcf),
        "records": total,
        "machine": machine,
        "stages": stages,
        "scaling": scaling,
    }
    (outdir / "runtime_benchmark.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = [
        "# Runtime and peak memory",
        "",
        (
            f"Generated by `examples/runtime_benchmark.py`. Input `{vcf}`, "
            f"**{total:,} variant records**. Wall-clock medians over "
            f"{args.repeats} runs with the observed range; peak memory from "
            "a separate traced run."
        ),
        "",
        (
            f"Machine: {machine['platform']}, {machine['processor']}, "
            f"Python {machine['python']}. A timing without the hardware it "
            "was taken on is not reproducible, so it is recorded here rather "
            "than left to the reader."
        ),
        "",
        "## Cost by stage",
        "",
        "| stage | median (s) | range (s) | peak (MiB) | calls |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, r in stages.items():
        if "error" in r:
            lines.append(f"| {name} | — | — | — | {r['error']} |")
        else:
            lines.append(
                f"| {name} | {r['median_s']} | {r['min_s']}–{r['max_s']} "
                f"| {r['peak_mib']} | {r['calls']} |"
            )
    lines += [
        "",
        "## Scaling with input size",
        "",
        "| records | median (s) | range (s) | peak (MiB) |",
        "|---:|---:|---:|---:|",
    ]
    for n, r in sorted(scaling.items(), key=lambda kv: int(kv[0])):
        if not r or "error" in r:
            lines.append(f"| {int(n):,} | — | — | {r.get('error','not run')} |")
        else:
            lines.append(
                f"| {int(n):,} | {r['median_s']} | {r['min_s']}–{r['max_s']} "
                f"| {r['peak_mib']} |"
            )
    lines += [
        "",
        (
            "Read the scaling table as a measurement, not a complexity "
            "claim: it reports what four input sizes took on one machine, "
            "and does not establish an asymptotic bound."
        ),
        "",
    ]
    (outdir / "runtime_benchmark.md").write_text("\n".join(lines))
    print(f"\nwrote {outdir/'runtime_benchmark.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
