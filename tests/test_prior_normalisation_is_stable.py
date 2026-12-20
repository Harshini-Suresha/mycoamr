"""Normalising priors must not depend on the interpreter version.

CPython 3.12 changed ``sum`` over floats from left-to-right addition to
Neumaier-compensated addition. ``sum((0.6, 0.3, 0.1))`` is therefore
0.9999999999999999 on 3.10 and 3.11 and exactly 1.0 from 3.12 on. The
default priors are normalised more than once on the way into a report, and
under a drifting total the second pass moved a prior by one unit in the
last place -- enough to make the golden-output comparison in
``test_public_api`` pass on 3.12 and 3.13 and fail on 3.10 and 3.11, which
is how it was found. Every normaliser now uses ``math.fsum``, which is
exactly rounded on all of them.

These tests pin the property rather than the constant: normalising an
already-normalised vector is a no-op. That holds on every version and
fails if any normaliser goes back to the builtin.
"""

from __future__ import annotations

import math

from mycoamr.zygosity.buffering import _validate_priors as _validate_buffering
from mycoamr.zygosity.posterior import (
    DEFAULT_PRIORS,
    _normalise_weights,
    _validate_priors,
    validate_posterior_parameters,
)

VECTORS = (
    (0.6, 0.3, 0.1),
    (0.5, 0.4, 0.1),
    (0.7, 0.2, 0.1),
    (1.0, 1.0, 1.0),
    (2.0, 3.0, 5.0),
    (0.98, 0.01, 0.01),
)


def test_the_builtin_really_does_differ_by_version() -> None:
    """Document the cause, without asserting which side we are on."""
    builtin = sum(DEFAULT_PRIORS)
    exact = math.fsum(DEFAULT_PRIORS)
    assert exact == 1.0
    assert builtin in (1.0, 0.9999999999999999), repr(builtin)


def test_normalise_weights_is_idempotent() -> None:
    for vector in VECTORS:
        once = _normalise_weights(vector, what="priors")
        twice = _normalise_weights(once, what="priors")
        assert once == twice, f"{vector}: {once} then {twice}"


def test_validate_priors_is_idempotent() -> None:
    for vector in VECTORS:
        once = _validate_priors(vector)
        assert once == _validate_priors(once), vector
        once_b = _validate_buffering(vector)
        assert once_b == _validate_buffering(once_b), vector


def test_validate_posterior_parameters_is_idempotent() -> None:
    for vector in VECTORS:
        once = validate_posterior_parameters(vector, 0.01, 20.0)
        twice = validate_posterior_parameters(once, 0.01, 20.0)
        assert once == twice, f"{vector}: {once} then {twice}"


def test_default_priors_normalise_to_themselves_exactly() -> None:
    """The default is already normalised, so it must survive untouched.

    This is the exact value the committed golden report carries, so a
    regression here reproduces the original failure.
    """
    assert validate_posterior_parameters(DEFAULT_PRIORS, 0.01, 20.0) == DEFAULT_PRIORS
    assert _normalise_weights(DEFAULT_PRIORS, what="priors") == DEFAULT_PRIORS
    assert _validate_priors(DEFAULT_PRIORS) == DEFAULT_PRIORS
    assert _validate_buffering(DEFAULT_PRIORS) == DEFAULT_PRIORS
