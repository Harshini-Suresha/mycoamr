"""Score ANALYSIS_PLAN.md v1.51's secondary and tertiary endpoints.

The question is whether `p_trans_unresolved` is *live* -- whether moving it
between the assumed 0.5 and the shipped measured value changes what a user is
told. The phase endpoints (primary) establish that the two populations differ;
this asks whether that difference reaches the output at all. A parameter can be
badly wrong and inert: the LOH mean tract length is wrong by an order of
magnitude and changes 0.34% of calls (Supplementary S13), so "it is wrong"
and "it matters" are separate questions and this one is registered separately.

Secondary, registered: the fraction of resistance-associated calls whose
P(no wild-type copy) moves by more than 0.05 is above 0.05 -- more than one
call in twenty. Met means the parameter is live; failed means the dispute is
academic for users. Either way it is a result.

Tertiary, registered as DESCRIPTIVE with no bar: the count of calls whose
buffered / not-buffered verdict changes sign at the library's own reporting
threshold, with its denominator. No threshold for "enough to matter" is set
here, and inventing one after seeing the count is what the plan forbids.

Each isolate is annotated twice through the shipped CLI, so what is compared is
what a user would actually be shown.

    python examples/score_v151_output_sensitivity.py \
        --cohort cohort.tsv --species "Candida albicans" --out v151_secondary.json
"""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys
import tempfile

MOVE = 0.05          # registered: "changes by more than 0.05"
BAR = 0.05           # registered: "is above 0.05"
VERDICT = 0.5        # the library's own reporting threshold for buffered/not


def annotate(vcf: pathlib.Path, species: str, p_trans: float,
             out: pathlib.Path) -> dict[tuple, float]:
    cmd = [sys.executable, "-m", "mycoamr.cli", "annotate", str(vcf),
           "--species", species, "--buffering", "--phase",
           "--buffering-p-trans-unresolved", str(p_trans),
           "--format", "json", "-o", str(out)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"annotate failed on {vcf.name}: {r.stderr[-400:]}")
    calls = json.loads(out.read_text())["calls"]
    return {
        (c["gene"], c["mutation"], c["chrom"], c["pos"], c["alt"]):
            c["p_no_wild_type_copy"]
        for c in calls if c.get("p_no_wild_type_copy") is not None
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort", type=pathlib.Path, required=True,
                    help="TSV of isolate<TAB>vcf_path, one per line")
    ap.add_argument("--species", required=True)
    ap.add_argument("--measured", type=float, default=None,
                    help="shipped measured value; default reads the library's table")
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    if args.measured is None:
        from mycoamr.zygosity.buffering import p_trans_unresolved_for
        args.measured = p_trans_unresolved_for(args.species)
        if args.measured is None:
            raise SystemExit(f"no shipped measured value for {args.species}; "
                             "pass --measured and say so in the record")

    rows = [ln.split("\t") for ln in args.cohort.read_text().split("\n") if ln.strip()]
    per: list[dict] = []
    moved = total = flips = 0

    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for name, vcf in rows:
            a = annotate(pathlib.Path(vcf), args.species, 0.5, tmp / "a.json")
            b = annotate(pathlib.Path(vcf), args.species, args.measured, tmp / "b.json")
            shared = sorted(set(a) & set(b))
            m = sum(1 for k in shared if abs(a[k] - b[k]) > MOVE)
            f = sum(1 for k in shared
                    if (a[k] >= VERDICT) != (b[k] >= VERDICT))
            biggest = max((abs(a[k] - b[k]) for k in shared), default=0.0)
            per.append({"isolate": name, "n_calls": len(shared), "n_moved": m,
                        "n_flipped": f, "max_abs_change": biggest})
            moved += m
            total += len(shared)
            flips += f
            print(f"  {name:14s} calls={len(shared):4d}  moved>{MOVE}={m:4d}"
                  f"  flips={f:3d}  max|delta|={biggest:.4f}")

    frac = moved / total if total else float("nan")
    out = {
        "endpoint": "v1.51 secondary and tertiary",
        "species": args.species,
        "priors_compared": {"assumed": 0.5, "measured": args.measured},
        "criteria": {"move_threshold": MOVE, "secondary_bar": BAR,
                     "verdict_threshold": VERDICT,
                     "tertiary": "descriptive, no bar registered"},
        "n_isolates": len(rows),
        "n_calls": total,
        "n_moved": moved,
        "fraction_moved": frac,
        "secondary_met": bool(total and frac > BAR),
        "n_verdict_flips": flips,
        "per_isolate": per,
    }
    args.out.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nsecondary: {moved}/{total} = {frac:.4f} moved by more than {MOVE} "
          f"-- {'MET' if out['secondary_met'] else 'FAILED'} against a bar of {BAR}")
    print(f"tertiary (descriptive): {flips} verdict flips in {total} calls")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
