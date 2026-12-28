"""Score ANALYSIS_PLAN.md v1.37: does fluconazole selection cost the wild-type copy?

    python examples/score_v137_loh_selection.py [--outdir data/validation]

Registered before a single read was downloaded, plan SHA-256
``f3b24123c5ee4cd2667a5604694bf126a6b60707ef86977815e23217e778c5c8`` -- the plan at commit 41f2d512,
"Close two v1.37 specification gaps before any run was called", where this
registration reached its final form: the commit that added the addendum.

**Stamp corrected 2026-12-28, before the endpoint was scored.** It previously
pinned 2cda1fdc, the plan an hour and a half earlier, which does not contain
v1.37's section at all -- the same off-by-one provenance error found in
v1.36's scorer the same day, and found here by checking rather than by
assuming v1.36's was isolated. The criteria implemented below were always
v1.37's and none of them changes. This
script implements that registration and nothing else. It was written before the
inputs existed, so the protocol could not be shaped by the answer.

The cohort is PRJNA1394484's *C. albicans* arm: 47 lineages evolved in
0.7 ug/mL fluconazole against 4 untreated parents. These are laboratory
lineages of a laboratory strain under laboratory selection. **A positive
verdict here supports a mechanism and does not support a clinical claim**, and
it does not reverse, soften or replace any registered null. The verdict string
carries that sentence so it cannot be quoted without it.

Primary: one-sided permutation test on the difference in mean
P(no wild-type copy) across the 10 azole panel loci, evolved minus parents,
10,000 permutations, seed 20261227. The null is no shift. Both pre-committed
thresholds must hold:

1. permutation ``P < 0.05``;
2. difference in means ``>= 0.10``.

A significant shift of 0.02 is not a finding, which is what the second
threshold is for.

The falsification check can only veto. A genome-wide rise in homozygosity under
any stress would move the azole loci without being about azoles, so the same
statistic runs on the 4 non-azole panel genes, for which no drug was applied.
If those move by ``>= 0.10`` as well the primary is **UNINTERPRETABLE** rather
than positive, whatever its P-value.

The baseline rests on 4 near-isogenic parents, so a null here is weak evidence
of absence rather than evidence of no effect. The report says so.

Reads ``v137_runs.json``; writes ``v137_loh_selection.{json,md}`` under
``--outdir``.
"""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

SEED = 20261227
PERMUTATIONS = 10_000
MIN_DIFFERENCE = 0.10
ALPHA = 0.05
EXPECTED_EVOLVED = 47
EXPECTED_PARENTS = 4

AZOLE_LOCI = ("CDR1", "CDR2", "ERG11", "ERG251", "ERG3", "ERG6", "MDR1", "MRR1", "TAC1", "UPC2")
CONTROL_LOCI = ("FCY1", "FCY2", "FKS1", "FUR1")

SCOPE = (
    "laboratory lineages of a laboratory strain under laboratory selection; "
    "supports a mechanism, not a clinical claim, and reverses no registered null"
)


def mean(xs: list[float]) -> float:
    return sum(xs) / len(xs) if xs else float("nan")


def permutation_test(
    evolved: list[float], parents: list[float], seed: int, permutations: int
) -> tuple[float, float, int]:
    """One-sided P that evolved exceeds parents, by label permutation.

    Returns (observed difference, P, number of permutations at least as extreme).
    The observed labelling counts as one draw, so P is never zero: with no
    permutation more extreme the floor is 1/(permutations + 1).
    """
    observed = mean(evolved) - mean(parents)
    pool = evolved + parents
    n_parents = len(parents)
    rng = random.Random(seed)
    at_least = 0
    for _ in range(permutations):
        shuffled = pool[:]
        rng.shuffle(shuffled)
        drawn_parents = shuffled[:n_parents]
        drawn_evolved = shuffled[n_parents:]
        if mean(drawn_evolved) - mean(drawn_parents) >= observed:
            at_least += 1
    return observed, (at_least + 1) / (permutations + 1), at_least


def score_set(runs: list[dict], key: str) -> dict:
    """Permutation result for one locus set."""
    evolved = [float(r[key]) for r in runs if r["arm"] == "evolved"]
    parents = [float(r[key]) for r in runs if r["arm"] == "parent"]
    difference, p_value, at_least = permutation_test(evolved, parents, SEED, PERMUTATIONS)
    return {
        "n_evolved": len(evolved),
        "n_parents": len(parents),
        "mean_evolved": mean(evolved),
        "mean_parents": mean(parents),
        "difference": difference,
        "p_value": p_value,
        "permutations_at_least_as_extreme": at_least,
    }


def verdict_for(primary: dict, control: dict) -> tuple[str, list[str]]:
    """Apply the registration's thresholds and its veto, in that order."""
    reasons: list[str] = []
    passes_p = primary["p_value"] < ALPHA
    passes_size = primary["difference"] >= MIN_DIFFERENCE
    reasons.append(
        f"permutation P = {primary['p_value']:.4f} "
        f"({'below' if passes_p else 'not below'} {ALPHA})"
    )
    reasons.append(
        f"difference in means = {primary['difference']:.4f} "
        f"({'at least' if passes_size else 'below'} {MIN_DIFFERENCE})"
    )

    if not (passes_p and passes_size):
        reasons.append("at least one pre-committed threshold failed")
        return "NEGATIVE", reasons

    if control["difference"] >= MIN_DIFFERENCE:
        reasons.append(
            f"the non-azole control set moved by {control['difference']:.4f}, "
            f"at or above {MIN_DIFFERENCE}: a genome-wide shift cannot be "
            "distinguished from an azole-specific one"
        )
        return "UNINTERPRETABLE", reasons

    reasons.append(
        f"the non-azole control set moved by {control['difference']:.4f}, "
        f"below {MIN_DIFFERENCE}, so the shift is azole-specific"
    )
    return "POSITIVE", reasons


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("data/validation"))
    parser.add_argument("--runs", type=Path, default=None)
    args = parser.parse_args()

    runs_path = args.runs or args.outdir / "v137_runs.json"
    if not runs_path.exists():
        print(f"no input at {runs_path}; nothing scored")
        return 1

    payload = json.loads(runs_path.read_text())
    runs = payload["runs"]
    failures = payload.get("failures", [])

    primary = score_set(runs, "p_no_wild_type_azole")
    control = score_set(runs, "p_no_wild_type_control")
    verdict, reasons = verdict_for(primary, control)

    n_evolved = primary["n_evolved"]
    n_parents = primary["n_parents"]
    shortfall = []
    if n_evolved != EXPECTED_EVOLVED:
        shortfall.append(f"{EXPECTED_EVOLVED - n_evolved} evolved runs missing")
    if n_parents != EXPECTED_PARENTS:
        shortfall.append(f"{EXPECTED_PARENTS - n_parents} parent runs missing")

    result = {
        "endpoint": "v1.37 P(no wild-type copy) under fluconazole selection",
        "plan_sha256": "f3b24123c5ee4cd2667a5604694bf126a6b60707ef86977815e23217e778c5c8",
        "seed": SEED,
        "permutations": PERMUTATIONS,
        "thresholds": {"alpha": ALPHA, "min_difference": MIN_DIFFERENCE},
        "azole_loci": list(AZOLE_LOCI),
        "control_loci": list(CONTROL_LOCI),
        "primary": primary,
        "control": control,
        "verdict": verdict,
        "reasons": reasons,
        "scope": SCOPE,
        "failures": failures,
        "shortfall": shortfall,
        "baseline_caveat": (
            f"the ancestral state rests on {n_parents} near-isogenic parents, so a "
            "null is weak evidence of absence rather than evidence of no effect"
        ),
    }

    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "v137_loh_selection.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n"
    )

    lines = [
        "# Does fluconazole selection cost the wild-type copy? v1.37",
        "",
        f"**Verdict: {verdict}.**",
        "",
        f"Scope: {SCOPE}.",
        "",
        (f"- Evolved: {n_evolved}, mean P(no wild-type copy) at azole loci "
        f"{primary['mean_evolved']:.4f}"),
        f"- Parents: {n_parents}, mean {primary['mean_parents']:.4f}",
        (f"- Difference: {primary['difference']:.4f} "
        f"(threshold {MIN_DIFFERENCE})"),
        (f"- Permutation P: {primary['p_value']:.4f} over {PERMUTATIONS:,} "
        f"permutations, seed {SEED} (threshold {ALPHA})"),
        "",
        "## Falsification check, non-azole loci",
        "",
        (f"- Difference: {control['difference']:.4f} "
        f"(evolved {control['mean_evolved']:.4f}, parents "
        f"{control['mean_parents']:.4f})"),
        "",
        "## How the verdict was reached",
        "",
    ]
    lines += [f"- {r}" for r in reasons]
    lines += ["", f"{result['baseline_caveat'].capitalize()}.", ""]
    if failures:
        lines += ["## Failures, not replaced", ""]
        lines += [f"- `{f.get('run', '?')}`: {f.get('reason', 'unknown')}" for f in failures]
        lines.append("")
    if shortfall:
        lines += ["## Shortfall against the registered set", ""]
        lines += [f"- {s}" for s in shortfall]
        lines.append("")

    (args.outdir / "v137_loh_selection.md").write_text("\n".join(lines))

    print(f"verdict: {verdict}")
    for r in reasons:
        print(f"  {r}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
