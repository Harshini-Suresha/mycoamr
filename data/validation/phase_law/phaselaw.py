"""Shared pieces for the phase-law fit.

The scripts in this directory each do one step of the analysis and import
their models and helpers from here, so the five functional forms are defined
once and every step fits exactly the same thing.
"""

from __future__ import annotations

import collections
import gzip
import json
import pathlib

import numpy as np
from scipy.optimize import minimize

ARTIFACTS = pathlib.Path(__file__).resolve().parent.parent / "trans_prior"
COUNTS = pathlib.Path(__file__).resolve().parent / "counts.json"
SOURCES = pathlib.Path(__file__).resolve().parents[1] / "trans_prior"

# SC5314's full artifact predates the gzip convention and is stored
# uncompressed under a different name; the five replicates follow it.
FILES = {
    "SC5314": "trans_prior_SRR24449796.json",
    "SAMN53807988": "ont_phase_replication_SRR36379603.json.gz",
    "SAMN53807987": "ont_phase_replication_SRR36379475.json.gz",
    "SAMN53807991": "ont_phase_replication_SRR36379805.json.gz",
    "SAMN53807995": "ont_phase_replication_SRR36381676.json.gz",
    "SAMN53807993": "ont_phase_replication_SRR36379894.json.gz",
}
NAMES = list(FILES)

EPS = 1e-12


def load_one(path: pathlib.Path) -> dict[int, tuple[int, int]]:
    """Aggregate one artifact's per-pair records into steps -> (cis, trans)."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        payload = json.load(fh)
    rows = payload.get("genomewide") or payload["trans_prior"]["genomewide"]
    by: dict[int, list[int]] = collections.defaultdict(lambda: [0, 0])
    for row in rows:
        bucket = by[row["steps"]]
        bucket[0] += row["cis"]
        bucket[1] += row["trans"]
    return {step: (cis, trans) for step, (cis, trans) in sorted(by.items())}


def load_counts() -> dict[str, dict[int, tuple[int, int]]]:
    """steps -> (cis, trans) per isolate, from the JSON cache or rebuilt.

    The cache is derived data: every count in it comes from the artifacts in
    ``data/validation/trans_prior/``, which are tracked. It used to be a
    pickle that was never committed, so a clean clone could not run this
    script at all. It is now JSON -- inspectable, diffable, and safe to load,
    which a pickle is not -- and is rebuilt from source when absent, so the
    clone no longer depends on a file someone forgot to add.
    """
    if COUNTS.exists():
        with COUNTS.open(encoding="utf-8") as fh:
            raw = json.load(fh)
        return {
            name: {int(step): (int(c), int(t)) for step, (c, t) in steps.items()}
            for name, steps in raw.items()
        }
    counts = {name: load_one(SOURCES / fname) for name, fname in FILES.items()}
    COUNTS.write_text(
        json.dumps(
            {n: {str(k): list(v) for k, v in d.items()} for n, d in counts.items()},
            indent=1, sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return counts


def arrays(counts, names):
    """Flatten the chosen isolates into (steps, cis, trans) arrays."""
    steps, cis, trans = [], [], []
    for name in names:
        for step, (c, t) in counts[name].items():
            if c + t:
                steps.append(step)
                cis.append(c)
                trans.append(t)
    return np.array(steps, float), np.array(cis, float), np.array(trans, float)


def _clip(p):
    return np.clip(p, EPS, 1 - EPS)


def switch_fixed(theta, s):
    """The published model: a block switch with the asymptote pinned at 0.5."""
    (q,) = theta
    return _clip(0.5 * (1 - (1 - 2 * q) ** s))


def switch_free(theta, s):
    """The same mechanism, with the asymptote fitted rather than assumed."""
    q, a = theta
    return _clip(a * (1 - (1 - 2 * q) ** s))


def saturating_exponential(theta, s):
    a, tau = theta
    return _clip(a * (1 - np.exp(-s / tau)))


def floor_switch(theta, s):
    """A constant floor plus a switch up to a fitted asymptote."""
    floor, a, q = theta
    return _clip(floor + (a - floor) * (1 - (1 - 2 * q) ** s))


def power_law(theta, s):
    a, b = theta
    return _clip(a * s**b)


MODELS = {
    "block-switch (asymptote fixed 0.5)": (
        switch_fixed, [0.0271], [(1e-6, 0.4999)],
    ),
    "block-switch (asymptote fitted)": (
        switch_free, [0.05, 0.11], [(1e-6, 0.4999), (1e-4, 0.5)],
    ),
    "saturating exponential": (
        saturating_exponential, [0.11, 4.0], [(1e-4, 0.5), (0.1, 200.0)],
    ),
    "floor + switch": (
        floor_switch, [0.03, 0.11, 0.1],
        [(0.0, 0.4999), (1e-4, 0.5), (1e-6, 0.4999)],
    ),
    "power law": (power_law, [0.05, 0.3], [(1e-6, 0.5), (-2.0, 2.0)]),
}


def negative_log_likelihood(model, theta, steps, cis, trans):
    p = model(theta, steps)
    return -float(np.sum(trans * np.log(p) + cis * np.log(1 - p)))


def fit(model, x0, bounds, steps, cis, trans):
    """Fit by binomial maximum likelihood from several starts."""
    best = None
    for attempt in range(4):
        shift = 1.0 + 0.25 * attempt * np.array([1, -1, 1][: len(x0)])
        start = np.clip(
            np.array(x0, float) * shift,
            [b[0] for b in bounds],
            [b[1] for b in bounds],
        )
        got = minimize(
            lambda th: negative_log_likelihood(model, th, steps, cis, trans),
            start,
            bounds=bounds,
            method="L-BFGS-B",
        )
        if best is None or got.fun < best.fun:
            best = got
    return best
