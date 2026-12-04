"""Regression tests for luminosity function signature resolution."""

import numpy as np
import pytest

from lfkit.lf import (
    conditional_number_density,
    integrated_number_density,
)
from lfkit.models import (
    composite_lf,
    make_conditional_lf,
    schechter,
)

Z = np.linspace(0.1, 2.0, 50)

BOUNDS = {
    "m_bright": -24.0,
    "m_faint": -18.0,
    "n_m": 1024,
}

STATIC_PARAMETERS = {
    "phi_star": 1e-3,
    "m_star": -20.5,
    "alpha": -1.1,
}

EVOLVING_PARAMETERS = {
    "phi_star": {
        "model": "power_law",
        "amplitude": 1e-3,
        "exponent": 0.8,
        "offset": 1.0,
    },
    "m_star": {
        "model": "linear",
        "intercept": -20.5,
        "slope": -0.7,
    },
    "alpha": -1.1,
}


def positional_redshift_lf(magnitude, z, /):
    """Return a constant magnitude distribution with positional redshift."""
    return np.ones_like(magnitude) * (1.0 + z)


def keyword_redshift_lf(magnitude, *, redshift):
    """Return a constant magnitude distribution with keyword-only redshift."""
    return np.ones_like(magnitude) * (1.0 + redshift)


def test_static_lf_resolution() -> None:
    """Tests that static LF integration is independent of redshift."""
    actual = integrated_number_density(
        Z,
        schechter,
        lf_kwargs=STATIC_PARAMETERS,
        **BOUNDS,
    )

    magnitude = np.linspace(
        BOUNDS["m_bright"],
        BOUNDS["m_faint"],
        BOUNDS["n_m"],
    )

    expected = np.trapezoid(
        schechter(magnitude, **STATIC_PARAMETERS),
        x=magnitude,
    )

    assert actual.shape == Z.shape
    np.testing.assert_allclose(actual, expected, rtol=1e-12)


def test_static_composite_lf_resolution() -> None:
    """Tests that static composite LF components are integrated without redshift."""
    single = integrated_number_density(
        Z,
        schechter,
        lf_kwargs=STATIC_PARAMETERS,
        **BOUNDS,
    )

    actual = integrated_number_density(
        Z,
        composite_lf,
        lf_kwargs={
            "components": [
                (schechter, STATIC_PARAMETERS),
                (schechter, STATIC_PARAMETERS),
            ],
        },
        **BOUNDS,
    )

    assert actual.shape == Z.shape
    np.testing.assert_allclose(actual, 2.0 * single, rtol=1e-12)


@pytest.mark.parametrize(
    ("model", "parameters"),
    [
        (
            schechter,
            EVOLVING_PARAMETERS,
        ),
        (
            composite_lf,
            {
                "components": [
                    (schechter, EVOLVING_PARAMETERS),
                    (schechter, STATIC_PARAMETERS),
                ],
            },
        ),
    ],
    ids=["schechter", "composite"],
)
def test_conditional_lf_resolution(model, parameters) -> None:
    """Tests that ordinary and conditional LF integration agree."""
    clf = make_conditional_lf(model)

    expected = conditional_number_density(
        Z,
        conditional_lf=clf,
        conditional_lf_kwargs=parameters,
        **BOUNDS,
    )

    actual = integrated_number_density(
        Z,
        clf,
        lf_kwargs=parameters,
        **BOUNDS,
    )

    assert actual.shape == Z.shape

    np.testing.assert_allclose(
        actual,
        expected,
        rtol=1e-12,
        atol=1e-15,
    )


@pytest.mark.parametrize(
    "model",
    [
        positional_redshift_lf,
        keyword_redshift_lf,
    ],
    ids=["positional_only", "keyword_only"],
)
def test_custom_redshift_signature_resolution(model) -> None:
    """Tests that custom LF redshift signatures are resolved correctly."""
    actual = integrated_number_density(
        Z,
        model,
        **BOUNDS,
    )

    expected = (BOUNDS["m_faint"] - BOUNDS["m_bright"]) * (1.0 + Z)

    assert actual.shape == Z.shape

    np.testing.assert_allclose(
        actual,
        expected,
        rtol=1e-12,
    )


@pytest.mark.parametrize("weight", [-2.0, 0.0, 0.5, 1.0, 3.0])
def test_weighted_integration_consistency(weight) -> None:
    """Tests that all weighted LF integration paths agree for constant weights."""
    from lfkit.lf import (
        conditional_weighted_density,
        integrate_weighted_conditional_lf,
        lf_weighted_integral,
    )

    clf = make_conditional_lf(schechter)

    magnitude = np.linspace(
        BOUNDS["m_bright"],
        BOUNDS["m_faint"],
        BOUNDS["n_m"],
    )

    ordinary = lf_weighted_integral(
        Z,
        clf,
        weight=weight,
        lf_kwargs=EVOLVING_PARAMETERS,
        **BOUNDS,
    )

    conditional = conditional_weighted_density(
        Z,
        conditional_lf=clf,
        conditional_lf_kwargs=EVOLVING_PARAMETERS,
        weight=weight,
        **BOUNDS,
    )

    explicit = integrate_weighted_conditional_lf(
        magnitude[None, :],
        Z[:, None],
        conditional_lf=clf,
        conditional_lf_kwargs=EVOLVING_PARAMETERS,
        weight=weight,
        axis=-1,
    )

    expected = weight * integrated_number_density(
        Z,
        clf,
        lf_kwargs=EVOLVING_PARAMETERS,
        **BOUNDS,
    )

    assert ordinary.shape == Z.shape
    assert conditional.shape == Z.shape
    assert explicit.shape == Z.shape

    for result in (ordinary, conditional, explicit):
        np.testing.assert_allclose(
            result,
            expected,
            rtol=1e-12,
            atol=1e-15,
        )


def test_signed_weighted_integration_consistency() -> None:
    """Tests that magnitude-dependent signed weights agree across integration paths."""
    from lfkit.lf import (
        conditional_weighted_density,
        integrate_weighted_conditional_lf,
        lf_weighted_integral,
    )

    def weight(magnitude, redshift):
        """Return a signed magnitude-dependent weight."""
        return (magnitude + 21.0) * (1.0 + redshift)

    clf = make_conditional_lf(schechter)

    magnitude = np.linspace(
        BOUNDS["m_bright"],
        BOUNDS["m_faint"],
        BOUNDS["n_m"],
    )

    ordinary = lf_weighted_integral(
        Z,
        clf,
        weight=weight,
        lf_kwargs=EVOLVING_PARAMETERS,
        **BOUNDS,
    )

    conditional = conditional_weighted_density(
        Z,
        conditional_lf=clf,
        conditional_lf_kwargs=EVOLVING_PARAMETERS,
        weight=weight,
        **BOUNDS,
    )

    explicit = integrate_weighted_conditional_lf(
        magnitude[None, :],
        Z[:, None],
        conditional_lf=clf,
        conditional_lf_kwargs=EVOLVING_PARAMETERS,
        weight=weight,
        axis=-1,
    )

    np.testing.assert_allclose(
        ordinary,
        conditional,
        rtol=1e-12,
        atol=1e-15,
    )

    np.testing.assert_allclose(
        ordinary,
        explicit,
        rtol=1e-12,
        atol=1e-15,
    )


@pytest.mark.parametrize(
    "model_name",
    ["conditional_tabulated", "conditional_binned"],
)
def test_non_parametric_lf_integration(model_name: str) -> None:
    """Tests that non-parametric LF models support ordinary and conditional integration."""
    from lfkit.lf import (
        conditional_weighted_density,
        integrated_luminosity_density,
        luminosity_weight,
    )
    from lfkit.models import (
        conditional_binned_lf,
        conditional_tabulated_lf,
    )

    magnitude_grid = np.linspace(-25.0, -17.0, 65)
    redshift_grid = np.linspace(0.0, 2.1, 43)

    if model_name == "conditional_tabulated":
        model = conditional_tabulated_lf

        phi_grid = np.broadcast_to(
            1e-3 * (1.0 + redshift_grid[:, None]),
            (redshift_grid.size, magnitude_grid.size),
        ).copy()

        parameters = {
            "magnitude_grid": magnitude_grid,
            "condition_grid": redshift_grid,
            "phi_grid": phi_grid,
        }

        normalization = 1e-3 * (1.0 + Z)

    else:
        model = conditional_binned_lf

        redshift_centers = 0.5 * (redshift_grid[:-1] + redshift_grid[1:])

        phi_grid = np.broadcast_to(
            1e-3 * (1.0 + redshift_centers[:, None]),
            (
                redshift_centers.size,
                magnitude_grid.size - 1,
            ),
        ).copy()

        parameters = {
            "magnitude_bin_edges": magnitude_grid,
            "condition_bin_edges": redshift_grid,
            "phi_bin_values": phi_grid,
        }

        indices = np.searchsorted(redshift_grid, Z, side="right") - 1

        normalization = 1e-3 * (1.0 + redshift_centers[indices])

    expected = normalization * (BOUNDS["m_faint"] - BOUNDS["m_bright"])

    ordinary = integrated_number_density(
        Z,
        model,
        lf_kwargs=parameters,
        **BOUNDS,
    )

    conditional = conditional_number_density(
        Z,
        conditional_lf=model,
        conditional_lf_kwargs=parameters,
        **BOUNDS,
    )

    np.testing.assert_allclose(ordinary, expected, rtol=1e-12)

    np.testing.assert_allclose(conditional, expected, rtol=1e-12)

    ordinary_weighted = integrated_luminosity_density(
        Z,
        model,
        lf_kwargs=parameters,
        **BOUNDS,
    )

    conditional_weighted = conditional_weighted_density(
        Z,
        conditional_lf=model,
        conditional_lf_kwargs=parameters,
        weight=luminosity_weight,
        **BOUNDS,
    )

    magnitude = np.linspace(
        BOUNDS["m_bright"],
        BOUNDS["m_faint"],
        BOUNDS["n_m"],
    )

    expected_weighted = normalization * np.trapezoid(
        10.0 ** (-0.4 * magnitude),
        x=magnitude,
    )

    np.testing.assert_allclose(
        ordinary_weighted,
        expected_weighted,
        rtol=1e-12,
    )

    np.testing.assert_allclose(
        conditional_weighted,
        expected_weighted,
        rtol=1e-12,
    )
