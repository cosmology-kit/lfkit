"""Tests for Cacciato conditional luminosity function models."""

from __future__ import annotations

import numpy as np
import pytest

from lfkit.lf import conditional_number_density
from lfkit.models import (
    cacciato_central_clf,
    cacciato_clf,
    cacciato_satellite_clf,
)


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_satellite_clf, cacciato_clf],
)
def test_cacciato_accepts_scalar_inputs(model) -> None:
    """Tests that scalar inputs produce a finite nonnegative value."""
    result = model(-22.0, 1e12)

    assert np.ndim(result) == 0
    assert np.isfinite(result)
    assert result >= 0.0


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_satellite_clf, cacciato_clf],
)
def test_cacciato_accepts_vector_inputs(model) -> None:
    """Tests that vector inputs preserve the expected output shape."""
    absolute_mag = np.linspace(-26.0, -16.0, 100)

    result = model(absolute_mag, 1e12)

    assert result.shape == absolute_mag.shape
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_satellite_clf, cacciato_clf],
)
def test_cacciato_broadcasts_inputs(model) -> None:
    """Tests that halo masses and magnitudes broadcast correctly."""
    absolute_mag = np.linspace(-26.0, -16.0, 100)[None, :]
    halo_mass = np.geomspace(1e10, 1e15, 40)[:, None]

    result = model(absolute_mag, halo_mass)

    assert result.shape == (40, 100)
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_satellite_clf, cacciato_clf],
)
@pytest.mark.parametrize(
    "halo_mass",
    [0.0, -1e12, np.nan, np.inf, -np.inf],
)
def test_cacciato_rejects_invalid_halo_mass(model, halo_mass) -> None:
    """Tests that invalid halo masses raise a ValueError."""
    with pytest.raises(ValueError):
        model(-22.0, halo_mass)


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_satellite_clf, cacciato_clf],
)
@pytest.mark.parametrize("absolute_mag", [np.nan, np.inf, -np.inf])
def test_cacciato_rejects_invalid_magnitude(model, absolute_mag) -> None:
    """Tests that nonfinite magnitudes raise a ValueError."""
    with pytest.raises(ValueError):
        model(absolute_mag, 1e12)


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_clf],
)
@pytest.mark.parametrize("sigma_c", [0.0, -0.1, np.nan, np.inf])
def test_cacciato_rejects_invalid_scatter(model, sigma_c) -> None:
    """Tests that invalid central scatter raises a ValueError."""
    with pytest.raises(ValueError):
        model(-22.0, 1e12, sigma_c=sigma_c)


@pytest.mark.parametrize(
    "model",
    [cacciato_satellite_clf, cacciato_clf],
)
@pytest.mark.parametrize(
    "luminosity_fraction",
    [0.0, -0.5, np.nan, np.inf],
)
def test_cacciato_rejects_invalid_luminosity_fraction(
    model,
    luminosity_fraction,
) -> None:
    """Tests that invalid luminosity ratios raise a ValueError."""
    with pytest.raises(ValueError):
        model(
            -22.0,
            1e12,
            luminosity_fraction=luminosity_fraction,
        )


def test_cacciato_total_matches_components() -> None:
    """Tests that the total CLF equals the sum of its components."""
    absolute_mag = np.linspace(-26.0, -16.0, 200)[None, :]
    halo_mass = np.geomspace(1e10, 1e15, 50)[:, None]

    central = cacciato_central_clf(absolute_mag, halo_mass)
    satellite = cacciato_satellite_clf(absolute_mag, halo_mass)
    total = cacciato_clf(absolute_mag, halo_mass)

    np.testing.assert_allclose(
        total,
        central + satellite,
        rtol=1e-12,
        atol=0.0,
    )


def test_cacciato_total_matches_custom_components() -> None:
    """Tests that custom parameters propagate consistently to both populations."""
    absolute_mag = np.linspace(-26.0, -16.0, 200)[None, :]
    halo_mass = np.geomspace(1e10, 1e15, 50)[:, None]

    shared = {
        "log_m1": 11.5,
        "log_l0": 10.2,
        "gamma1": 2.8,
        "gamma2": 0.4,
        "m_reference": 4.5,
    }

    central_kwargs = {
        "sigma_c": 0.25,
    }

    satellite_kwargs = {
        "alpha_s": -1.4,
        "b0": -1.0,
        "b1": 1.2,
        "b2": -0.15,
        "luminosity_fraction": 0.7,
    }

    central = cacciato_central_clf(
        absolute_mag,
        halo_mass,
        **shared,
        **central_kwargs,
    )

    satellite = cacciato_satellite_clf(
        absolute_mag,
        halo_mass,
        **shared,
        **satellite_kwargs,
    )

    total = cacciato_clf(
        absolute_mag,
        halo_mass,
        **shared,
        **central_kwargs,
        **satellite_kwargs,
    )

    np.testing.assert_allclose(
        total,
        central + satellite,
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_satellite_clf, cacciato_clf],
)
def test_cacciato_reference_magnitude_shift(model) -> None:
    """Tests that consistent magnitude zero-point shifts preserve the CLF."""
    absolute_mag = np.linspace(-26.0, -16.0, 100)
    shift = 4.5

    expected = model(absolute_mag, 1e12)

    result = model(
        absolute_mag + shift,
        1e12,
        m_reference=shift,
    )

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1e-10,
        atol=1e-15,
    )


@pytest.mark.parametrize(
    "model",
    [cacciato_central_clf, cacciato_satellite_clf, cacciato_clf],
)
def test_cacciato_accepts_array_reference_magnitude(model) -> None:
    """Tests that array-valued reference magnitudes broadcast correctly."""
    absolute_mag = np.linspace(-26.0, -16.0, 100)[None, :]
    halo_mass = np.geomspace(1e10, 1e15, 20)[:, None]
    reference = np.linspace(0.0, 5.0, 20)[:, None]

    expected = model(absolute_mag, halo_mass)

    result = model(
        absolute_mag + reference,
        halo_mass,
        m_reference=reference,
    )

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1e-10,
        atol=1e-15,
    )


def test_cacciato_central_has_unit_occupation() -> None:
    """Tests that the central CLF integrates to unit occupation."""
    halo_mass = np.geomspace(1e10, 1e15, 50)

    result = conditional_number_density(
        halo_mass,
        conditional_lf=cacciato_central_clf,
        m_bright=-40.0,
        m_faint=-5.0,
        n_m=4096,
    )

    np.testing.assert_allclose(
        result,
        np.ones_like(halo_mass),
        rtol=1e-8,
        atol=0.0,
    )


def test_cacciato_integrated_total_matches_components() -> None:
    """Tests that total occupation equals central plus satellite occupation."""
    halo_mass = np.geomspace(1e10, 1e15, 50)

    kwargs = {
        "m_bright": -26.0,
        "m_faint": -16.0,
        "n_m": 512,
    }

    central = conditional_number_density(
        halo_mass,
        conditional_lf=cacciato_central_clf,
        **kwargs,
    )

    satellite = conditional_number_density(
        halo_mass,
        conditional_lf=cacciato_satellite_clf,
        **kwargs,
    )

    total = conditional_number_density(
        halo_mass,
        conditional_lf=cacciato_clf,
        **kwargs,
    )

    np.testing.assert_allclose(
        total,
        central + satellite,
        rtol=1e-12,
        atol=0.0,
    )
