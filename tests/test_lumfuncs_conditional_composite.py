"""Tests for declarative conditional luminosity function composition."""

from __future__ import annotations

from copy import deepcopy

import numpy as np
import pytest

from lfkit.lf import (
    conditional_number_density,
    conditional_weighted_density,
    luminosity_weight,
)
from lfkit.models import (
    composite_lf,
    lognormal_lf,
    make_conditional_lf,
    schechter,
)


@pytest.fixture
def components():
    """Returns independently evolving central and satellite populations."""
    return [
        (
            lognormal_lf,
            {
                "mean_absolute_mag": {
                    "model": "linear",
                    "intercept": -21.0,
                    "slope": -0.5,
                    "x_ref": 12.0,
                },
                "sigma_log_luminosity": 0.157,
                "amplitude": 1.0,
            },
        ),
        (
            schechter,
            {
                "phi_star": {
                    "model": "exponential10",
                    "amplitude": 0.004,
                    "exponent": 0.5,
                    "x_ref": 12.0,
                },
                "m_star": -20.37,
                "alpha": -1.18,
                "cutoff_power": 2.0,
            },
        ),
    ]


def reference_lf(mag, mass):
    """Returns an independent reference for the conditional population."""
    central = lognormal_lf(
        mag,
        mean_absolute_mag=-21.0 - 0.5 * (mass - 12.0),
        sigma_log_luminosity=0.157,
        amplitude=1.0,
    )

    satellite = schechter(
        mag,
        phi_star=0.004 * 10.0 ** (0.5 * (mass - 12.0)),
        m_star=-20.37,
        alpha=-1.18,
        cutoff_power=2.0,
    )

    return central + satellite


def test_conditional_composite_matches_reference(components) -> None:
    """Tests that the implementation correctly handles independently evolving luminosity function components."""
    mag = np.linspace(-24.0, -14.0, 500)[None, :]
    mass = np.linspace(10.0, 15.0, 100)[:, None]

    clf = make_conditional_lf(composite_lf)

    result = clf(mag, mass, components=components)

    assert result.shape == (100, 500)
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    np.testing.assert_allclose(
        result,
        reference_lf(mag, mass),
        rtol=1e-12,
    )


def test_conditional_composite_accepts_scalar_input(components) -> None:
    """Tests that the implementation correctly handles conditional composition at scalar coordinates."""
    clf = make_conditional_lf(composite_lf)

    result = clf(-21.0, 12.0, components=components)

    assert isinstance(result, np.ndarray)
    assert result.shape == ()

    np.testing.assert_allclose(
        result,
        reference_lf(-21.0, 12.0),
        rtol=1e-12,
    )


def test_conditional_composite_preserves_parameters(components) -> None:
    """Tests that conditional evaluation preserves model specifications."""
    original = deepcopy(components)

    clf = make_conditional_lf(composite_lf)

    clf(-21.0, 12.0, components=components)
    clf(-20.0, 13.0, components=components)

    assert components == original


def test_conditional_composite_number_density(components) -> None:
    """Tests that the implementation correctly handles magnitude integration of a conditional composite population."""
    mag = np.linspace(-24.0, -14.0, 500)
    mass = np.linspace(10.0, 15.0, 100)

    clf = make_conditional_lf(composite_lf)

    result = conditional_number_density(
        mass,
        conditional_lf=clf,
        conditional_lf_kwargs={"components": components},
        m_bright=-24.0,
        m_faint=-14.0,
        n_m=500,
    )

    expected = np.trapezoid(
        reference_lf(mag[None, :], mass[:, None]),
        x=mag,
        axis=-1,
    )

    assert result.shape == mass.shape

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_conditional_composite_weighted_density(components) -> None:
    """Tests that the implementation correctly handles luminosity-weighted integration of composite populations."""
    mag = np.linspace(-24.0, -14.0, 500)
    mass = np.linspace(10.0, 15.0, 100)

    clf = make_conditional_lf(composite_lf)

    result = conditional_weighted_density(
        mass,
        conditional_lf=clf,
        conditional_lf_kwargs={"components": components},
        weight=luminosity_weight,
        weight_kwargs={"m_reference": -21.0},
        m_bright=-24.0,
        m_faint=-14.0,
        n_m=500,
    )

    weight = 10.0 ** (-0.4 * (mag + 21.0))

    expected = np.trapezoid(
        reference_lf(mag[None, :], mass[:, None]) * weight,
        x=mag,
        axis=-1,
    )

    assert result.shape == mass.shape

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_conditional_composite_rejects_multiple_declarative_conditions(
    components,
) -> None:
    """Tests that the implementation correctly handles the conditioning requirements of named evolution models."""
    clf = make_conditional_lf(composite_lf)

    with pytest.raises(ValueError, match="exactly one conditioning"):
        clf(-21.0, 12.0, 0.5, components=components)


def test_conditional_composite_accepts_constant_parameters() -> None:
    """Tests that the implementation correctly handles composition without condition-dependent parameters."""
    mag = np.linspace(-24.0, -14.0, 100)

    components = [
        (
            schechter,
            {
                "phi_star": 0.004,
                "m_star": -21.0,
                "alpha": -1.18,
            },
        ),
    ]

    clf = make_conditional_lf(composite_lf)

    np.testing.assert_array_equal(
        clf(mag, 12.0, components=components),
        composite_lf(mag, components=components),
    )


def test_conditional_composite_accepts_multiple_conditions() -> None:
    """Tests that the implementation correctly handles custom parameter evolution across multiple coordinates."""
    mag = np.linspace(-24.0, -14.0, 100)[None, None, :]
    mass = np.linspace(10.0, 15.0, 20)[:, None, None]
    redshift = np.linspace(0.0, 2.0, 10)[None, :, None]

    components = [
        (
            schechter,
            {
                "phi_star": 0.004,
                "m_star": np.add,
                "alpha": -1.18,
                "cutoff_power": 2.0,
            },
        ),
    ]

    clf = make_conditional_lf(composite_lf)

    result = clf(
        mag,
        -mass - 9.0,
        -redshift,
        components=components,
    )

    expected = schechter(
        mag,
        phi_star=0.004,
        m_star=-mass - 9.0 - redshift,
        alpha=-1.18,
        cutoff_power=2.0,
    )

    assert result.shape == (20, 10, 100)

    np.testing.assert_allclose(result, expected, rtol=1e-12)
