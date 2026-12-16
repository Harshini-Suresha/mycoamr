"""Derived-state comparison: what each kind of caller can say about buffering.

Existing fungal AMR tools report mutation *presence* (FUNGAR), a hard
genotype (a thresholded VCF GT), or nothing at the variant-interpretation
layer at all. None of the compared tools' retained outputs carries
zygosity, phase, or LOH, so a like-for-like accuracy race on their own
outputs is impossible. What *can* be measured fairly is the derived
binary state the buffering thesis actually turns on — **is any wild-type
copy left?** — scored against known truth, with each comparator reduced
to the hardest state it can represent:

- ``presence_only``: a variant site is in the call set, so the variant is
  asserted. Predicts unbuffered for every carried variant.
- ``hard_threshold``: the AF-threshold classification (the GT a
  threshold caller emits) says homozygous-alt.
- ``posterior_map``: the MAP genotype of the beta-binomial posterior.
- ``p_no_wild_type_copy``: mycoamr's joint probability (genotype
  posterior, optionally LOH-updated, plus same-gene partners), thresholded
  at 0.5 like the hard states above.

Scoring is restricted to variant-carrying sites (true Aa or aa): a hom-ref
site is never called by anyone, so including it would flatter every
comparator. ``presence_only`` therefore scores specificity 0 by
construction on this subset — that is the measurement, not a bug: presence
carries no buffering information.

The pair panel extends the same scoring to two heterozygous sites in one
gene: cis leaves a wild-type copy, trans leaves none, and unresolved phase
is scored with the stated trans prior rather than a guess.
"""

from __future__ import annotations

import random
from collections.abc import Iterable, Sequence

from mycoamr.model import Zygosity
from mycoamr.zygosity.buffering import p_no_wild_type_copy, partner_from_phase
from mycoamr.zygosity.phase import Phase
from mycoamr.zygosity.posterior import posterior_from_counts
from mycoamr.zygosity.thresholds import DEFAULT as DEFAULT_THRESHOLDS

#: Classifier names, in the order reports present them.
CLASSIFIERS = ("presence_only", "hard_threshold", "posterior_map", "p_no_wild_type_copy")


def single_site_predictions(ref_depth: int, alt_depth: int) -> dict[str, bool]:
    """Each comparator's unbuffered call for one variant-carrying site."""
    total = ref_depth + alt_depth
    af = alt_depth / total if total else None
    posterior = posterior_from_counts(ref_depth, alt_depth)
    estimate = p_no_wild_type_copy(posterior, None)
    return {
        "presence_only": True,
        "hard_threshold": DEFAULT_THRESHOLDS.classify(af) is Zygosity.HOMOZYGOUS_ALT,
        "posterior_map": posterior.as_tuple().index(max(posterior.as_tuple())) == 2,
        "p_no_wild_type_copy": (estimate.probability or 0.0) >= 0.5,
    }


def _confusion(rows: list[tuple[bool, bool]]) -> dict[str, object]:
    tp = sum(1 for truth, pred in rows if truth and pred)
    fp = sum(1 for truth, pred in rows if not truth and pred)
    fn = sum(1 for truth, pred in rows if truth and not pred)
    tn = sum(1 for truth, pred in rows if not truth and not pred)
    n = tp + fp + fn + tn
    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "tn": tn,
        "n": n,
        "accuracy": (tp + tn) / n if n else None,
        "sensitivity_unbuffered": tp / (tp + fn) if tp + fn else None,
        "specificity_buffered": tn / (tn + fp) if tn + fp else None,
    }


def score_single_sites(
    rows: Iterable[tuple[int, int, int]],
) -> dict[str, object]:
    """Score every comparator on ``(truth_index, ref, alt)`` rows.

    Truth index follows the posterior convention 0=AA, 1=Aa, 2=aa.
    AA rows are excluded (never called by anyone) and counted separately.
    """
    per_classifier: dict[str, list[tuple[bool, bool]]] = {name: [] for name in CLASSIFIERS}
    n_hom_ref = 0
    for truth, ref_depth, alt_depth in rows:
        if truth == 0:
            n_hom_ref += 1
            continue
        unbuffered = truth == 2
        for name, pred in single_site_predictions(ref_depth, alt_depth).items():
            per_classifier[name].append((unbuffered, pred))
    out: dict[str, object] = {"n_hom_ref_excluded": n_hom_ref}
    for name, scored in per_classifier.items():
        out[name] = _confusion(scored)
    return out


def simulate_het_pair_counts(
    depth: int,
    reps: int,
    *,
    kappa: float = 20.0,
    seed: int = 20261216,
) -> list[tuple[int, int, int, int]]:
    """Two heterozygous sites' counts: ``(focal_ref, focal_alt, partner_ref, partner_alt)``.

    Per-locus alt fractions are beta(0.5*kappa, 0.5*kappa) draws (the
    well-specified concentration), then binomial reads — the same
    generating process as the calibration grid's het class.
    """
    if depth <= 0 or reps <= 0:
        raise ValueError("depth and reps must be positive")
    rng = random.Random(seed)
    rows: list[tuple[int, int, int, int]] = []
    for _ in range(reps):
        counts: list[int] = []
        for _site in range(2):
            theta = rng.betavariate(0.5 * kappa, 0.5 * kappa)
            alt = sum(1 for _ in range(depth) if rng.random() < theta)
            counts.extend((depth - alt, alt))
        rows.append((counts[0], counts[1], counts[2], counts[3]))
    return rows


def pair_predictions(
    focal: tuple[int, int],
    partner: tuple[int, int],
    phase: Phase | None,
) -> dict[str, bool]:
    """Unbuffered calls for a het-het pair under each comparator.

    ``presence_only`` asserts the variant (unbuffered); ``hard_threshold``
    follows the focal GT (heterozygous, hence buffered); the posterior
    states use the focal posterior plus the partner through
    :func:`partner_from_phase`, so unresolved phase enters at its stated
    prior rather than as a guess.
    """
    focal_posterior = posterior_from_counts(*focal)
    partner_posterior = posterior_from_counts(*partner)
    partner_het = partner_posterior.as_tuple()[1]
    resolved = p_no_wild_type_copy(
        focal_posterior,
        None,
        partners=(partner_from_phase(partner_het, phase),),
    )
    return {
        "presence_only": True,
        "hard_threshold": False,
        "posterior_map": focal_posterior.as_tuple().index(max(focal_posterior.as_tuple())) == 2,
        "p_no_wild_type_copy": (resolved.probability or 0.0) >= 0.5,
    }


def score_pairs(
    rows: Sequence[tuple[int, int, int, int]],
    truth_unbuffered: Sequence[bool],
    phase: Phase | None,
) -> dict[str, dict[str, object]]:
    """Score the pair panel at one supplied phase knowledge level."""
    if len(rows) != len(truth_unbuffered):
        raise ValueError("rows and truth_unbuffered must have the same length")
    per_classifier: dict[str, list[tuple[bool, bool]]] = {name: [] for name in CLASSIFIERS}
    for (focal_ref, focal_alt, partner_ref, partner_alt), truth in zip(
        rows, truth_unbuffered, strict=True
    ):
        preds = pair_predictions((focal_ref, focal_alt), (partner_ref, partner_alt), phase)
        for name, pred in preds.items():
            per_classifier[name].append((bool(truth), pred))
    return {name: _confusion(scored) for name, scored in per_classifier.items()}


__all__ = [
    "CLASSIFIERS",
    "pair_predictions",
    "score_pairs",
    "score_single_sites",
    "simulate_het_pair_counts",
    "single_site_predictions",
]
