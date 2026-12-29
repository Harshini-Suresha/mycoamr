"""Pair v1.40's orthogonal calls with their v1.38 primaries.

    python examples/make_v140_isolates.py [--out data/v140/isolates.json]

v1.40 scores a posterior built from DeepVariant's read counts against proxy
truth from the bcftools genotype, so each isolate needs both callers' VCFs.
The 28 accessions are read from ANALYSIS_PLAN.md rather than restated here, so
the set cannot drift from the one the registration pinned.

Raw DeepVariant VCFs are used as they are: v1.40 reads genotypes and allele
depths, never consequence annotation. See
data/validation/v140_annotation_not_required.md.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PLAN = REPO / "ANALYSIS_PLAN.md"
ORTH = REPO / "data" / "v140" / "calling"
PRIM = REPO / "data" / "v138" / "calling"
MIN_SCORABLE = 24  # below this v1.40 is NOT EVALUABLE
PINNED = "The 28 are pinned here to remove any remaining ambiguity:"


def pinned_accessions() -> list[str]:
    text = PLAN.read_text()
    if PINNED not in text:
        raise SystemExit("ANALYSIS_PLAN.md no longer carries v1.40's pinned list")
    block = text.split(PINNED, 1)[1].split("That cohort is currently", 1)[0]
    accs = re.findall(r"SRR\d+", block)
    if len(accs) != 28:
        raise SystemExit(f"expected 28 pinned accessions, found {len(accs)}")
    return accs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO / "data" / "v140" / "isolates.json"))
    args = ap.parse_args()

    rows, missing_orth, missing_prim = [], [], []
    for acc in pinned_accessions():
        o = next(iter(sorted(ORTH.rglob(f"{acc}.deepvariant.vcf.gz"))), None)
        p = next(iter(sorted(PRIM.rglob(f"{acc}.csq.vcf.gz"))), None)
        if o is None:
            missing_orth.append(acc)
        if p is None:
            missing_prim.append(acc)
        if o is not None and p is not None:
            rows.append({"isolate": acc, "primary": str(p), "orthogonal": str(o)})

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"isolates": rows}, indent=2) + "\n")
    print(f"{len(rows)} of 28 isolates paired -> {out}")
    if missing_orth:
        print(f"  no DeepVariant call ({len(missing_orth)}): {' '.join(missing_orth)}")
    if missing_prim:
        print(f"  no bcftools primary ({len(missing_prim)}): {' '.join(missing_prim)}")
    if len(rows) < MIN_SCORABLE:
        print(f"  below the registered floor of {MIN_SCORABLE}: NOT EVALUABLE as it stands")
    return 0


if __name__ == "__main__":
    sys.exit(main())
