"""Equivalence bounds for the registered MIC endpoints.

The registered tests asked whether P(no wild-type copy) *improves* MIC
prediction over a binary count, and none met its rule. A non-significant
increment is not by itself evidence that the increment is zero, and PLOS
Computational Biology's own "Ten simple rules for good research practice"
says so directly: do not report "no association" merely because a p-value
exceeds 0.05, and support claims of invariance with equivalence testing or
a Bayesian analysis.

`examples/p_no_wt_power_sensitivity.py` already answers the design-side
question -- what increment the cohort *could* have detected -- by
simulating under the registered alternative while holding the real design
matrix. This script answers the complementary data-side question: what
increments the observed intervals *rule out*. The two are not the same.
Design sensitivity is a property of the design; equivalence is a property
of the estimate.

The bound. One two-fold dilution step, |b2| = 1.0 on log2(MIC). Broth
microdilution reports MIC in two-fold dilutions, so an increment smaller
than one step is below the granularity of the measurement it would have to
improve, and is neither reportable nor clinically actionable. The bound is
therefore fixed by the assay rather than by these data.

Post hoc, and labelled as such throughout. The bound was not registered,
and it was chosen in full knowledge of the observed coefficients. It is
stated on an assay-granularity argument that does not depend on them, but
a bound set after seeing estimates is weaker evidence than one set before,
and no claim here rests on it alone.

Usage:
    python examples/p_no_wt_equivalence.py [--check]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

#: One two-fold dilution step on log2(MIC). See the module docstring.
SESOI = 1.0

#: The pooled discordance cohort is reported in prose rather than as a
#: machine-readable arm (its fit is cluster-robust with patient-level
#: sign-flipping), so its interval is carried here with its source.
PROSE_ARMS = [
    {
        "cohort": "pooled_discordance",
        "arm": "primary_binary_plus_p_no_wt",
        "n": 17,
        "coef_extra": -9.07,
        "coef_extra_ci95": [-149000.0, 95000.0],
        "freedman_lane_p": 0.236,
        "source": ("manuscript/bioinformatics_draft.md, patient "
                   "bootstrap, 10,000 resamples"),
    }
]


def verdict(lo: float, hi: float, sesoi: float = SESOI) -> tuple[str, str]:
    """Classify an interval against +/-sesoi.

    Returns ``(verdict, why)``. Equivalence needs the whole interval
    inside the bound; anything reaching past it leaves effects of
    reportable size compatible with the data.
    """
    if abs(lo) < sesoi and abs(hi) < sesoi:
        return ("equivalent", f"whole interval within +/-{sesoi} log2 step")
    if lo < -sesoi and hi > sesoi:
        return ("inconclusive",
                ("interval spans both bounds: the data are compatible "
                 "with substantial effects in either direction"))
    edge = hi if hi > sesoi else lo
    return ("inconclusive",
            f"interval reaches {edge:+.3g}, past the {sesoi} bound")


def collect(root: Path) -> list[dict[str, Any]]:
    """Every registered MIC arm that carries an interval, plus prose arms."""
    rows: list[dict[str, Any]] = []
    pattern = "p_no_wt_predicts_mic*.json"
    for path in sorted((root / "data" / "validation").glob(pattern)):
        payload = json.loads(path.read_text())
        for cohort, body in payload.get("cohorts", {}).items():
            if not isinstance(body, dict):
                continue
            for arm, fit in body.items():
                if not isinstance(fit, dict):
                    continue
                ci = fit.get("coef_extra_ci95")
                if not (isinstance(ci, list) and len(ci) == 2):
                    continue
                rows.append({
                    "cohort": cohort,
                    "arm": arm,
                    "n": fit.get("n"),
                    "coef_extra": fit.get("coef_extra"),
                    "coef_extra_ci95": ci,
                    "freedman_lane_p": fit.get("freedman_lane_p"),
                    "source": str(path.relative_to(root)),
                })
    rows.extend(PROSE_ARMS)
    for row in rows:
        lo, hi = row["coef_extra_ci95"]
        row["equivalence"], row["why"] = verdict(float(lo), float(hi))
    return rows


def build(root: Path) -> dict[str, Any]:
    rows = collect(root)
    equivalent = [r for r in rows if r["equivalence"] == "equivalent"]
    return {
        "sesoi_log2_mic": SESOI,
        "sesoi_justification":
            "one two-fold broth-microdilution step; an increment below "
            "the assay's own granularity is neither reportable nor "
            "clinically actionable",
        "registered": False,
        "post_hoc": True,
        "post_hoc_note":
            "the bound was chosen after the coefficients were known; it "
            "rests on an assay-granularity argument independent of them, "
            "but is weaker than a registered bound",
        "n_arms": len(rows),
        "n_equivalent": len(equivalent),
        "arms": rows,
        "conclusion":
            "No arm supports equivalence. Every interval reaches past one "
            "dilution step, most of them by orders of magnitude, so the "
            "data do not rule out increments of reportable size. The "
            "registered endpoints therefore license 'no improvement was "
            "detected, and these cohorts could not have detected one of "
            "plausible size' and not 'the increment is zero'."
        if not equivalent else
            "Some arms meet the equivalence bound; see per-arm verdicts.",
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true",
                    help="verify the stored artifact matches a fresh run")
    args = ap.parse_args()
    root = Path(__file__).resolve().parent.parent
    out = root / "data" / "validation" / "p_no_wt_equivalence.json"
    fresh = build(root)
    if args.check:
        if not out.exists():
            print(f"missing {out}", file=sys.stderr)
            return 1
        if json.loads(out.read_text()) != fresh:
            print(f"{out} is stale", file=sys.stderr)
            return 1
        print(f"{out.name} matches a fresh run")
        return 0
    out.write_text(json.dumps(fresh, indent=2, sort_keys=True) + "\n")
    print(f"wrote {out.relative_to(root)}")
    for row in fresh["arms"]:
        lo, hi = row["coef_extra_ci95"]
        print(f"  {row['cohort'][:28]:<29}{row['arm'].split('_')[0]:<10}"
              f"n={row['n']:<4}b2={row['coef_extra']:>8.3f}  "
              f"[{lo:>11.3g},{hi:>11.3g}]  {row['equivalence']}")
    print(f"\n  {fresh['n_equivalent']} of {fresh['n_arms']} arms equivalent "
          f"at +/-{SESOI} log2(MIC)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
