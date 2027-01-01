"""Score the SN95 evolution cohort per `sn95_evolution_protocol.md`.

Reads the Kaggle-called VCFs + coverage BEDs under
`data/sn95_evolution/calling/out/`, scores each isolate with the committed
cohort layer, and — only when all 51 registered runs are present — runs the
registered contrasts (exact permutation over the 4 parents):

- Primary: genome-wide LOH burden = HMM expected LOH bp / informative
  covered length, evolved vs untreated SC5314 parents, coverage gate >= 0.95.
- Secondary: panel P(no wild-type copy) sum over ERG11/TAC1/MRR1/UPC2
  resistance calls, and any-call > 0.95 count contrast.

Until all 51 are in, the script writes per-isolate scores only and no
p-values: a partial cohort is a pipeline check, not a result.

Usage:
    python examples/score_sn95_evolution.py --check
    python examples/score_sn95_evolution.py
"""

from __future__ import annotations

import argparse
import itertools
import json
import pathlib
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "examples"))

OUT_DIR = REPO / "data/sn95_evolution/calling/out"
PARENTS = {"SRR36652820", "SRR36652821", "SRR36652814", "SRR36652816"}
PANEL_GENES = {"ERG11", "TAC1", "MRR1", "UPC2"}
EXPECTED_RUNS = 51
COVERAGE_GATE = 0.95
#: 2026-12-31 amendment: below either floor the endpoint is NOT
#: EVALUABLE, and the floor does not move after the counts are seen.
MIN_PARENTS_GATED = 3
MIN_EVOLVED_GATED = 30
BOOTSTRAPS = 20000


def exact_permutation_p(values: np.ndarray, is_parent: np.ndarray,
                        *, alternative: str) -> float:
    """Exact p by enumerating every choice of len(parents) as the parent set."""
    n_parent = int(is_parent.sum())
    obs = float(values[is_parent].mean() - values[~is_parent].mean())
    total = values.sum()
    exceed = 0
    combos = 0
    for combo in itertools.combinations(range(len(values)), n_parent):
        combos += 1
        s = float(values[list(combo)].sum())
        stat = s / n_parent - (total - s) / (len(values) - n_parent)
        hit = (alternative == "greater" and stat >= obs) or (
            alternative == "two-sided" and abs(stat) >= abs(obs))
        exceed += hit
    return exceed / combos


def difference_ci(
    values: np.ndarray, is_parent: np.ndarray, *, seed: int = 20270101
) -> list[float]:
    """Stratified bootstrap 95% CI on evolved-minus-parent mean burden.

    The protocol says in terms: "the effect estimate and interval are the
    result, not the p alone". With three parents the exact permutation
    floor is coarse, so the interval is the part that carries the finding,
    and it is resampled within group so the 3-vs-43 imbalance is preserved
    in every replicate.
    """
    rng = np.random.default_rng(seed)
    evolved = values[~is_parent]
    parents = values[is_parent]
    diffs = np.empty(BOOTSTRAPS)
    for i in range(BOOTSTRAPS):
        e = rng.choice(evolved, size=evolved.size, replace=True)
        p_ = rng.choice(parents, size=parents.size, replace=True)
        diffs[i] = e.mean() - p_.mean()
    return [float(np.quantile(diffs, 0.025)), float(np.quantile(diffs, 0.975))]


def score_isolate(run: str, vcf: pathlib.Path, cov: pathlib.Path | None):
    from mycoamr.annotate.match import ResistanceIndex
    from mycoamr.cohort.metrics import analyse, resistance_calls
    from mycoamr.databases import fungamr

    records, _ = fungamr.load()
    index = ResistanceIndex(list(records), species="Candida albicans")
    analysis = analyse(run, vcf, index, coverage_path=cov,
                       species="Candida albicans")
    m = analysis.metrics
    burden = None
    if analysis.loh_hmm is not None and analysis.loh_hmm.windows_informative:
        denom = analysis.loh_hmm.windows_informative * analysis.loh_hmm.window_size
        burden = analysis.loh_hmm.expected_loh_bp / denom
    panel_sum = 0.0
    panel_any_high = False
    panel_n = 0
    for call, estimate in zip(resistance_calls(analysis.calls),
                              analysis.buffering, strict=True):
        gene = (call.canonical_gene or call.call.gene or "").upper()
        if gene not in PANEL_GENES or estimate.probability is None:
            continue
        panel_n += 1
        panel_sum += estimate.probability
        panel_any_high = panel_any_high or estimate.probability > 0.95
    return {
        "run": run,
        "group": "parent" if run in PARENTS else "evolved",
        "coverage_fraction": m.coverage_fraction,
        "loh_hmm_usable": m.loh_hmm_usable,
        "loh_burden_hmm_expected_fraction": burden,
        "loh_bp_classic": m.loh_bp,
        "panel_n_assessed": panel_n,
        "panel_p_no_wt_sum": panel_sum,
        "panel_any_gt_0.95": panel_any_high,
        "expected_unbuffered_all_panel": m.expected_unbuffered,
        "resistance_matches": m.resistance_matches,
    }


def selftest() -> int:
    values = np.array([10.0, 11.0, 12.0, 1.0, 2.0, 3.0])
    is_parent = np.array([True, True, True, False, False, False])
    p_greater = exact_permutation_p(values, is_parent, alternative="greater")
    # Observed difference is the maximum over all C(6,3)=20 choices.
    assert p_greater == 1 / 20, p_greater
    p_two = exact_permutation_p(values, is_parent, alternative="two-sided")
    assert p_two == 2 / 20, p_two
    print("self-test OK: exact permutation enumerates all parent sets")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    ap.add_argument("--out", default="data/validation/sn95_evolution_scores.json")
    args = ap.parse_args()
    if args.check:
        return selftest()
    if selftest():
        return 1

    out_dir = pathlib.Path(args.out_dir)
    vcfs = sorted(out_dir.glob("*.csq.vcf.gz"))
    scores = []
    for vcf in vcfs:
        run = vcf.name.split(".")[0]
        cov = out_dir / f"{run}.cov.bed"
        scores.append(score_isolate(run, vcf, cov if cov.exists() else None))
        print(f"scored {run} ({scores[-1]['group']}) "
              f"burden={scores[-1]['loh_burden_hmm_expected_fraction']}",
              flush=True)

    complete = len(scores) == EXPECTED_RUNS
    result: dict = {
        "complete": complete,
        "n_scored": len(scores),
        "n_evolved": sum(1 for s in scores if s["group"] == "evolved"),
        "n_parents": sum(1 for s in scores if s["group"] == "parent"),
        "per_isolate": scores,
    }
    if complete:
        gated = [s for s in scores
                 if (s["coverage_fraction"] or 0) >= COVERAGE_GATE
                 and s["loh_burden_hmm_expected_fraction"] is not None]
        result["primary_gated_n"] = len(gated)
        vals = np.array([s["loh_burden_hmm_expected_fraction"] for s in gated])
        is_par = np.array([s["group"] == "parent" for s in gated])
        result["primary"] = {
            "evolved_mean_burden": float(vals[~is_par].mean()),
            "parent_mean_burden": float(vals[is_par].mean()),
            "difference_evolved_minus_parent": float(
                vals[~is_par].mean() - vals[is_par].mean()),
            "difference_bootstrap_ci95": difference_ci(vals, is_par),
            "permutation_p_greater": exact_permutation_p(
                vals, is_par, alternative="greater"),
            "permutation_p_two_sided": exact_permutation_p(
                vals, is_par, alternative="two-sided"),
        }
        n_par_gated = int(is_par.sum())
        n_evo_gated = int((~is_par).sum())
        result["primary"]["n_parents_gated"] = n_par_gated
        result["primary"]["n_evolved_gated"] = n_evo_gated
        if n_par_gated < MIN_PARENTS_GATED or n_evo_gated < MIN_EVOLVED_GATED:
            result["primary"]["verdict"] = (
                f"NOT EVALUABLE: {n_par_gated} parents and {n_evo_gated} "
                f"evolved isolates clear the gate, against the amendment's "
                f"floor of {MIN_PARENTS_GATED} and {MIN_EVOLVED_GATED}"
            )
        result["dropped_by_gate"] = sorted(
            s["run"] for s in scores if s not in gated
        )
        panel = np.array([s["panel_p_no_wt_sum"] for s in scores], dtype=float)
        is_par_all = np.array([s["group"] == "parent" for s in scores])
        result["secondary_panel_sum"] = {
            "under_covered_isolates_included": sorted(
                s["run"] for s in scores
                if (s["coverage_fraction"] or 0) < COVERAGE_GATE
            ),
            "evolved_mean": float(panel[~is_par_all].mean()),
            "parent_mean": float(panel[is_par_all].mean()),
            "permutation_p_greater": exact_permutation_p(
                panel, is_par_all, alternative="greater"),
            "permutation_p_two_sided": exact_permutation_p(
                panel, is_par_all, alternative="two-sided"),
        }
    dest = REPO / args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(result, indent=2) + "\n")
    print(f"complete={complete} n={len(scores)} -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
