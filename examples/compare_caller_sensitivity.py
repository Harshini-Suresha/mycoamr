"""Does the choice of variant caller change P(no wild-type copy)?

Implements ANALYSIS_PLAN.md v1.27, registered before either caller was run.

The library consumes allelic depths, so every result in this project inherits
whatever the caller does to them. This measures that dependence directly by
calling one BAM with two independent callers and pushing both sets of depths
through the same posterior.

**This cannot measure accuracy.** There is no truth set for SC5314's
heterozygous sites here, so a disagreement says the callers differ and never
which is right. SC5314 is a methods control: no biological claim attaches to
anything printed below.

Usage:
    python examples/compare_caller_sensitivity.py \
        --bcftools <vcf> --freebayes <vcf> --out <json>
"""

from __future__ import annotations

import argparse
import gzip
import json
import pathlib
import statistics
import sys
from collections.abc import Iterator

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

from mycoamr.zygosity.buffering import p_no_wild_type_copy
from mycoamr.zygosity.posterior import posterior_from_counts

# Fixed by the registration, not chosen after seeing anything.
NUCLEAR = tuple(f"NC_0320{n}.1" for n in range(89, 97))
FLIP_AT = 0.5
MATERIAL_ABOVE = 0.05
MIN_SHARED = 1000
P_LOH = 0.0


def _open(path: pathlib.Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def _records(path: pathlib.Path) -> Iterator[tuple[str, int, str, str, dict[str, str]]]:
    """Yield (chrom, pos, ref, alt, sample_fields) for biallelic SNVs."""
    with _open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            chrom, pos, ref, alt = f[0], f[1], f[3], f[4]
            if chrom not in NUCLEAR:
                continue
            # biallelic SNV only: one ALT, both single bases
            if "," in alt or len(ref) != 1 or len(alt) != 1:
                continue
            if ref == "." or alt == ".":
                continue
            keys = f[8].split(":")
            vals = f[9].split(":")
            # strict=False on purpose: a VCF line may omit trailing FORMAT
            # fields, and dropping the unpaired keys is the right reading.
            yield chrom, int(pos), ref, alt, dict(zip(keys, vals, strict=False))


def _depths(fields: dict[str, str]) -> tuple[int, int] | None:
    """(ref_depth, alt_depth) from AD, or from freebayes' RO/AO."""
    ad = fields.get("AD")
    if ad and ad != ".":
        parts = ad.split(",")
        if len(parts) >= 2:
            try:
                return int(parts[0]), int(parts[1])
            except ValueError:
                return None
    ro, ao = fields.get("RO"), fields.get("AO")
    if ro and ao and ro != "." and ao != ".":
        try:
            return int(ro), int(ao.split(",")[0])
        except ValueError:
            return None
    return None


def _posterior(ref_depth: int, alt_depth: int) -> float:
    post = posterior_from_counts(ref_depth, alt_depth)
    return p_no_wild_type_copy(post, P_LOH).probability


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bcftools", type=pathlib.Path, required=True)
    ap.add_argument("--freebayes", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    report: dict[str, object] = {
        "plan_section": "v1.27",
        "substrate": "SC5314 SRR1635038, methods control, no biological claim",
        "flip_threshold": FLIP_AT,
        "material_above": MATERIAL_ABOVE,
        "p_loh": P_LOH,
        "cannot_measure": "accuracy -- no truth set for SC5314 het sites here",
    }

    for name, path in (("bcftools", args.bcftools), ("freebayes", args.freebayes)):
        if not path.exists() or path.stat().st_size == 0:
            report["verdict"] = "NOT EVALUABLE"
            report["reason"] = f"{name} produced no VCF at {path}"
            args.out.write_text(json.dumps(report, indent=2) + "\n")
            print(f"NOT EVALUABLE: {name} produced no VCF")
            return 0

    bc = {(c, p, r, a): fl for c, p, r, a, fl in _records(args.bcftools)}
    fb = {(c, p, r, a): fl for c, p, r, a, fl in _records(args.freebayes)}
    print(f"  biallelic SNVs on nuclear chromosomes: "
          f"bcftools {len(bc):,}  freebayes {len(fb):,}")

    shared_keys = sorted(set(bc) & set(fb))
    report["sites"] = {
        "bcftools_total": len(bc),
        "freebayes_total": len(fb),
        "shared": len(shared_keys),
        "private_bcftools": len(set(bc) - set(fb)),
        "private_freebayes": len(set(fb) - set(bc)),
    }
    print(f"  shared {len(shared_keys):,}   "
          f"private: bcftools {len(set(bc) - set(fb)):,}  "
          f"freebayes {len(set(fb) - set(bc)):,}")

    # Depth parsing is a registered not-evaluable branch.
    unparsed = 0
    rows = []
    for key in shared_keys:
        d_bc, d_fb = _depths(bc[key]), _depths(fb[key])
        if d_bc is None or d_fb is None:
            unparsed += 1
            continue
        if sum(d_bc) == 0 or sum(d_fb) == 0:
            unparsed += 1
            continue
        rows.append((key, d_bc, d_fb))
    report["sites"]["depth_unparsed"] = unparsed

    if unparsed and unparsed == len(shared_keys):
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = "no shared site yielded per-allele depths from both callers"
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print("NOT EVALUABLE: no usable per-allele depths")
        return 0

    if len(rows) < MIN_SHARED:
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = (f"only {len(rows)} usable shared sites, "
                            f"below the registered minimum of {MIN_SHARED}")
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print(f"NOT EVALUABLE: {len(rows)} usable shared sites < {MIN_SHARED}")
        return 0

    flips, dps, dafs = 0, [], []
    flipped_examples = []
    for key, d_bc, d_fb in rows:
        p_bc, p_fb = _posterior(*d_bc), _posterior(*d_fb)
        dps.append(abs(p_bc - p_fb))
        af_bc = d_bc[1] / sum(d_bc)
        af_fb = d_fb[1] / sum(d_fb)
        dafs.append(abs(af_bc - af_fb))
        if (p_bc > FLIP_AT) != (p_fb > FLIP_AT):
            flips += 1
            if len(flipped_examples) < 5:
                flipped_examples.append({
                    "site": f"{key[0]}:{key[1]} {key[2]}>{key[3]}",
                    "bcftools": {"ref": d_bc[0], "alt": d_bc[1], "p": round(p_bc, 4)},
                    "freebayes": {"ref": d_fb[0], "alt": d_fb[1], "p": round(p_fb, 4)},
                })

    n = len(rows)
    disc = flips / n
    report["primary"] = {
        "usable_shared_sites": n,
        "buffering_call_flips": flips,
        "discordance": round(disc, 6),
    }
    report["secondary"] = {
        "median_abs_delta_p": round(statistics.median(dps), 6),
        "p95_abs_delta_p": round(sorted(dps)[int(0.95 * (n - 1))], 6),
        "median_abs_delta_alt_fraction": round(statistics.median(dafs), 6),
    }
    report["flipped_examples"] = flipped_examples

    material = disc > MATERIAL_ABOVE
    report["verdict"] = (
        "POSITIVE: the caller materially changes the buffering call"
        if material else
        "NEGATIVE: the binary output is robust to caller choice at this depth"
    )

    print(f"\n  primary: {flips:,} of {n:,} shared sites flip the buffering call "
          f"= {disc:.4f}")
    print(f"           registered threshold: material above {MATERIAL_ABOVE}")
    print(f"  median |delta P| {report['secondary']['median_abs_delta_p']:.4f}   "
          f"p95 {report['secondary']['p95_abs_delta_p']:.4f}")
    print(f"  median |delta alt fraction| "
          f"{report['secondary']['median_abs_delta_alt_fraction']:.4f}")
    print(f"\n  VERDICT: {report['verdict']}")
    print("  (this arm cannot measure accuracy; it measures agreement only)")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"  written: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
