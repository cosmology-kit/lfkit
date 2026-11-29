"""Tests for K-correction interpolation domain validation."""

from __future__ import annotations

import numpy as np
import pytest

from lfkit.corrections.kcorrect_backend import _validate_kcorrect_range


@pytest.mark.parametrize(
    "bounds, shift, anchor, valid",
    [
        ((0.0, 2.0), None, False, True),
        ((0.0, 2.0), None, True, True),
        ((0.1, 2.0), None, False, False),
        ((0.1, 2.0), 0.3, False, True),
        ((0.1, 2.0), 0.3, True, False),
        ((0.1, 2.0), 0.05, False, False),
        ((0.0, 2.0), 2.5, False, False),
        ((0.0, 2.0), -0.1, False, False),
    ],
)
def test_kcorrect_range_requirements(bounds, shift, anchor, valid):
    """Tests that backend bounds cover all required reference redshifts."""
    kwargs = {
        "redshift_range": bounds,
        "z": np.linspace(0.2, 1.5, 100),
        "band_shift": shift,
        "anchor_z0": anchor,
        "z_phot": 0.2,
    }

    if valid:
        _validate_kcorrect_range(**kwargs)
    else:
        with pytest.raises(ValueError, match="redshift_range"):
            _validate_kcorrect_range(**kwargs)


@pytest.mark.parametrize("shift", [-1.0, -2.0, np.nan, np.inf])
def test_kcorrect_range_invalid_shift(shift):
    """Tests that invalid passband shifts are rejected."""
    with pytest.raises(ValueError, match="band_shift"):
        _validate_kcorrect_range(
            (0.0, 2.0),
            np.array([0.2, 1.0]),
            band_shift=shift,
            anchor_z0=False,
        )


@pytest.mark.parametrize(
    "bounds",
    [(2.0, 0.0), (0.0, 0.0), (np.nan, 2.0), (0.0, np.inf)],
)
def test_kcorrect_range_invalid_bounds(bounds):
    """Tests that invalid backend interpolation bounds are rejected."""
    with pytest.raises(ValueError, match="redshift_range"):
        _validate_kcorrect_range(
            bounds,
            np.array([0.2, 1.0]),
            band_shift=None,
            anchor_z0=False,
        )


def test_kcorrect_range_photometric_redshift():
    """Tests that backend bounds cover the photometric fitting redshift."""
    with pytest.raises(ValueError, match="photometric fitting"):
        _validate_kcorrect_range(
            (0.0, 2.0),
            np.array([0.2, 1.0]),
            band_shift=None,
            anchor_z0=False,
            z_phot=2.5,
        )


def test_kcorrect_range_evaluation_redshifts():
    """Tests that backend bounds cover the requested evaluation redshifts."""
    with pytest.raises(ValueError, match="evaluation redshift maximum"):
        _validate_kcorrect_range(
            (0.0, 2.0),
            np.array([0.2, 2.5]),
            band_shift=None,
            anchor_z0=False,
        )
