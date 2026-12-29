"""Is v1.38's P(no WT) spread real, or is it coverage uncertainty?"""
import csv
import pathlib
import statistics as st
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_v138_fan_dosage import erg11_missense, p_no_wt

REPO = pathlib.Path(__file__).resolve().parents[1]
ROWS = REPO / "data" / "validation" / "v138_result" / "v138_rows.tsv"
VCF = REPO / "data" / "v138" / "vcf_flat"
out = []
for r in csv.DictReader(ROWS.open(), delimiter="\t"):
    run = r["run"]
    calls = erg11_missense(VCF / f"{run}.csq.vcf.gz")
    if not calls:
        continue
    best = max(calls, key=lambda c: p_no_wt(c["ref_depth"], c["alt_depth"]))
    p = p_no_wt(best["ref_depth"], best["alt_depth"])
    out.append((run, p, best["ref_depth"], best["alt_depth"],
                best["ref_depth"] + best["alt_depth"]))

hi = [o for o in out if o[1] > 0.95]
lo = [o for o in out if o[1] < 0.05]
mid = [o for o in out if 0.05 <= o[1] <= 0.95]
for label, grp in (("P>0.95 (lost WT)", hi), ("P<0.05 (retains WT)", lo),
                   ("intermediate", mid)):
    if not grp:
        print(f"{label}: none")
        continue
    dp = [g[4] for g in grp]
    ref = [g[2] for g in grp]
    print(f"{label}: n={len(grp)}  total depth median {st.median(dp):.0f} "
          f"(min {min(dp)})  ref-reads median {st.median(ref):.0f}")
print()
print("low-coverage isolates (<20x) in each group:")
for label, grp in (("P>0.95", hi), ("P<0.05", lo), ("mid", mid)):
    print(f"  {label}: {sum(1 for g in grp if g[4] < 20)} of {len(grp)}")
print()
print("the P<0.05 group's ref/alt, which decides whether they truly retain a copy:")
for g in sorted(lo, key=lambda g: g[4])[:12]:
    print(f"  {g[0]}  P={g[1]:.2e}  ref={g[2]:3d} alt={g[3]:3d} depth={g[4]:3d}")
