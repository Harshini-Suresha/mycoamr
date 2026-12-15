"""Re-call one BAM with an orthogonal caller and measure agreement.

    python orthogonal_validation.py --bam isolate.bam --ref calb.fa \\
        --primary isolate.csq.vcf.gz --outdir validate

The primary VCF is the pipeline's bcftools output. FreeBayes, GATK and
DeepVariant are independent implementations; agreement on genotype at
shared sites is evidence the primary calls are not a caller artefact, and
disagreement is a list of sites to inspect rather than a number to average
away. Re-running with an additional caller merges into the existing
``concordance.json`` instead of overwriting earlier comparisons.

Requires the named callers on PATH. A missing caller is an error, not a
skipped comparison, because a validation that silently did nothing is worse
than none.
"""

from __future__ import annotations

import argparse
import itertools
import json
import shutil
import subprocess
from pathlib import Path

from mycoamr.benchmark.concordance import QUERY, concordance, parse_query


def which(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        raise SystemExit(f"required executable not found on PATH: {name}")
    return path


def run(command: str) -> None:
    print(f"$ {command}")
    subprocess.run(command, shell=True, check=True)


def ensure_reference(ref: Path) -> None:
    if not ref.exists():
        raise SystemExit(f"reference not found: {ref}")
    if not ref.with_suffix(ref.suffix + ".fai").exists():
        run(f"samtools faidx {ref}")


def call_freebayes(bam: Path, ref: Path, out: Path, intervals: Path | None = None) -> None:
    which("freebayes")
    target = f" --targets {intervals}" if intervals else ""
    run(f"freebayes -f {ref} -p 2{target} {bam} > {out}")


def call_gatk(bam: Path, ref: Path, out: Path, intervals: Path | None = None) -> None:
    gatk = which("gatk")
    dict_path = ref.with_suffix(".dict")
    if not dict_path.exists():
        run(f"{gatk} CreateSequenceDictionary -R {ref} -O {dict_path}")
    only = f" -L {intervals}" if intervals else ""
    run(
        f"{gatk} HaplotypeCaller -R {ref} -I {bam} -O {out}{only} "
        "--native-pair-hmm-threads 2"
    )


def call_deepvariant(bam: Path, ref: Path, out: Path, num_shards: int = 4) -> None:
    binary = which("run_deepvariant")
    gvcf = out.with_suffix(".gvcf.gz")
    run(
        f"{binary} --model_type=WGS --ref={ref} --reads={bam} "
        f"--output_vcf={out} --output_gvcf={gvcf} --num_shards={num_shards}"
    )


def query(vcf: Path, out: Path, intervals: Path | None = None) -> dict:
    bcftools = which("bcftools")
    if intervals:
        run(
            f"{bcftools} view -T {intervals} -Ou {vcf} "
            f"| {bcftools} query -f '{QUERY}' > {out}"
        )
    else:
        run(f"{bcftools} query -f '{QUERY}' {vcf} > {out}")
    return parse_query(out.read_text().splitlines())


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--ref", type=Path, required=True)
    parser.add_argument(
        "--primary",
        type=Path,
        required=True,
        help="the pipeline VCF to validate",
    )
    parser.add_argument(
        "--callers",
        default="freebayes,gatk",
        help="comma-separated subset of freebayes,gatk,deepvariant",
    )
    parser.add_argument(
        "--num-shards",
        type=int,
        default=4,
        help="DeepVariant shards (default: 4)",
    )
    parser.add_argument("--outdir", type=Path, default=Path("orthogonal"))
    parser.add_argument(
        "--intervals",
        type=Path,
        default=None,
        help="BED of regions to restrict calling and comparison to "
        "(e.g. resistance-panel genes); DeepVariant does not support it",
    )
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    ensure_reference(args.ref)
    primary = query(args.primary, args.outdir / "primary.tsv", args.intervals)

    callers = [c.strip().lower() for c in args.callers.split(",") if c.strip()]
    called: dict[str, dict] = {}
    for caller in callers:
        vcf = args.outdir / f"{caller}.vcf"
        if caller == "freebayes":
            call_freebayes(args.bam, args.ref, vcf, args.intervals)
        elif caller == "gatk":
            call_gatk(args.bam, args.ref, vcf, args.intervals)
        elif caller == "deepvariant":
            if args.intervals:
                raise SystemExit(
                    "--intervals is not supported for DeepVariant in this wrapper"
                )
            call_deepvariant(args.bam, args.ref, vcf, num_shards=args.num_shards)
        else:
            raise SystemExit(f"unknown caller: {caller}")
        called[caller] = query(vcf, args.outdir / f"{caller}.tsv", args.intervals)

    comparisons = {
        f"primary_vs_{name}": concordance(primary, sites)
        for name, sites in called.items()
    }
    for first, second in itertools.combinations(called, 2):
        comparisons[f"{first}_vs_{second}"] = concordance(
            called[first], called[second]
        )

    # Merge into any existing report so adding a caller later does not
    # discard comparisons already on disk.
    payload = {
        "bam": str(args.bam),
        "reference": str(args.ref),
        "primary": str(args.primary),
        "intervals": str(args.intervals) if args.intervals else None,
        "callers": callers,
        "comparisons": comparisons,
    }
    existing_path = args.outdir / "concordance.json"
    if existing_path.exists():
        existing = json.loads(existing_path.read_text(encoding="utf-8"))
        merged_comparisons = {
            **existing.get("comparisons", {}),
            **comparisons,
        }
        payload = {
            **existing,
            "bam": str(args.bam),
            "reference": str(args.ref),
            "primary": str(args.primary),
            "intervals": str(args.intervals) if args.intervals else existing.get("intervals"),
            "callers": [
                name
                for name in ("freebayes", "gatk", "deepvariant")
                if name in set(existing.get("callers", [])) | set(callers)
            ],
            "comparisons": merged_comparisons,
        }
        comparisons = merged_comparisons
    out_json = args.outdir / "concordance.json"
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# Orthogonal caller concordance",
        "",
        f"- BAM: `{args.bam}`",
        f"- Primary: `{args.primary}`",
        "",
        ("| comparison | shared | exact GT | allele-level | primary-only | "
        "caller-only | het primary/caller | AF rho |"),
        "|---|---:|---:|---:|---:|---:|---|---:|",
    ]
    for name, result in comparisons.items():
        lines.append(
            f"| {name} | {result['shared']} | "
            f"{result['exact_genotype_rate']} | "
            f"{result['allele_level_rate']} | {result['only_first']} | "
            f"{result['only_second']} | "
            f"{result['heterozygous_first']}/{result['heterozygous_second']} | "
            f"{result['af_spearman']} |"
        )
    out_md = args.outdir / "concordance.md"
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {out_json} and {out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
