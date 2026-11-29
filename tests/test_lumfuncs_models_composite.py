"""Unit tests for ``lfkit.lf.models.composite``."""

from __future__ import annotations

import numpy as np
import pytest

from lfkit.lf.models.composite import (
    composite_lf,
)
from lfkit.lf.models.gaussian import lognormal_lf
from lfkit.lf.models.schechter import schechter


def test_composite_lf_sums_single_component() -> None:
    """Tests that composite_lf returns a single component unchanged."""
    absolute_mag = np.array([-22.0, -21.0, -20.0])

    result = composite_lf(
        absolute_mag,
        lambda mag: np.ones_like(mag),
    )

    np.testing.assert_allclose(result, np.ones_like(absolute_mag))


def test_composite_lf_sums_multiple_components() -> None:
    """Tests that composite_lf sums several component functions."""
    absolute_mag = np.array([-22.0, -21.0, -20.0])

    result = composite_lf(
        absolute_mag,
        lambda mag: np.ones_like(mag),
        lambda mag: 2.0 * np.ones_like(mag),
        lambda mag: mag + 25.0,
    )

    expected = 3.0 + absolute_mag + 25.0
    np.testing.assert_allclose(result, expected)


def test_composite_lf_accepts_scalar_input() -> None:
    """Tests that composite_lf accepts scalar magnitude input."""
    result = composite_lf(
        -21.0,
        lambda mag: np.ones_like(mag),
        lambda mag: 2.0 * np.ones_like(mag),
    )

    assert np.shape(result) == ()
    np.testing.assert_allclose(result, np.array(3.0))


def test_composite_lf_preserves_array_shape() -> None:
    """Tests that composite_lf preserves the input magnitude shape."""
    absolute_mag = np.array([[-23.0, -22.0], [-21.0, -20.0]])

    result = composite_lf(
        absolute_mag,
        lambda mag: np.ones_like(mag),
        lambda mag: mag + 25.0,
    )

    assert result.shape == absolute_mag.shape


def test_composite_lf_returns_float_array() -> None:
    """Tests that composite_lf returns a floating-point array."""
    result = composite_lf(
        np.array([-22, -21, -20]),
        lambda mag: np.ones_like(mag, dtype=int),
    )

    assert result.dtype.kind == "f"


def test_composite_lf_rejects_missing_components() -> None:
    """Tests that composite_lf requires at least one component."""
    with pytest.raises(
        ValueError,
        match="At least one luminosity function component is required",
    ):
        composite_lf(np.array([-22.0, -21.0]))


def test_composite_lf_rejects_nonfinite_magnitudes() -> None:
    """Tests that composite_lf rejects non-finite magnitude values."""
    with pytest.raises(
        ValueError, match="absolute_mag contains NaN or infinite values"
    ):
        composite_lf(
            np.array([-22.0, np.nan]),
            lambda mag: np.ones_like(mag),
        )


def test_composite_lf_supports_broadcastable_scalar_component() -> None:
    """Tests that composite_lf supports scalar component outputs."""
    absolute_mag = np.array([-22.0, -21.0, -20.0])

    result = composite_lf(
        absolute_mag,
        lambda mag: 1.0,
        lambda mag: np.ones_like(mag),
    )

    np.testing.assert_allclose(result, 2.0 * np.ones_like(absolute_mag))


@pytest.mark.parametrize("n_components", [1, 2, 3, 5])
def test_composite_lf_accepts_parameterized_components(
    n_components: int,
) -> None:
    """Tests that the implementation correctly handles composition of independently parameterized luminosity functions."""
    absolute_mag = np.linspace(-24.0, -16.0, 100)

    parameters = [
        {
            "phi_star": 1e-3 * (i + 1),
            "m_star": -21.0 + 0.2 * i,
            "alpha": -1.1,
            "cutoff_power": 1.0 + 0.5 * i,
        }
        for i in range(n_components)
    ]

    components = [(schechter, params) for params in parameters]

    result = composite_lf(absolute_mag, *components)

    expected = sum(schechter(absolute_mag, **params) for params in parameters)

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_composite_lf_combines_different_model_families() -> None:
    """Tests that the implementation correctly handles composition of distinct luminosity function families."""
    absolute_mag = np.linspace(-24.0, -16.0, 100)

    central_kwargs = {
        "mean_absolute_mag": -21.0,
        "sigma_log_luminosity": 0.157,
        "amplitude": 1.0,
    }

    satellite_kwargs = {
        "phi_star": 0.004,
        "m_star": -20.37,
        "alpha": -1.18,
        "cutoff_power": 2.0,
    }

    result = composite_lf(
        absolute_mag,
        (lognormal_lf, central_kwargs),
        (schechter, satellite_kwargs),
    )

    expected = lognormal_lf(absolute_mag, **central_kwargs) + schechter(
        absolute_mag, **satellite_kwargs
    )

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_composite_lf_accepts_mixed_component_types() -> None:
    """Tests that the implementation correctly handles composition of callable and parameterized components."""
    absolute_mag = np.linspace(-24.0, -16.0, 100)

    parameters = {
        "phi_star": 0.004,
        "m_star": -21.0,
        "alpha": -1.18,
    }

    result = composite_lf(
        absolute_mag,
        np.ones_like,
        (schechter, parameters),
    )

    expected = 1.0 + schechter(absolute_mag, **parameters)

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_composite_lf_broadcasts_conditioning_grid() -> None:
    """Tests that the implementation correctly handles composition across independently varying conditioning grids."""
    absolute_mag = np.linspace(-24.0, -16.0, 100)[None, :]

    central_kwargs = {
        "mean_absolute_mag": np.linspace(-22.0, -20.0, 20)[:, None],
        "sigma_log_luminosity": 0.157,
        "amplitude": 1.0,
    }

    satellite_kwargs = {
        "phi_star": np.linspace(1e-3, 4e-3, 20)[:, None],
        "m_star": np.linspace(-21.5, -19.5, 20)[:, None],
        "alpha": -1.18,
        "cutoff_power": 2.0,
    }

    result = composite_lf(
        absolute_mag,
        (lognormal_lf, central_kwargs),
        (schechter, satellite_kwargs),
    )

    expected = lognormal_lf(absolute_mag, **central_kwargs) + schechter(
        absolute_mag, **satellite_kwargs
    )

    assert result.shape == (20, 100)
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_composite_lf_parameterized_scalar_input() -> None:
    """Tests that the implementation correctly handles scalar evaluation of parameterized components."""
    parameters = {
        "phi_star": 0.004,
        "m_star": -21.0,
        "alpha": -1.18,
    }

    result = composite_lf(
        -21.0,
        (schechter, parameters),
        (schechter, parameters),
    )

    assert isinstance(result, np.ndarray)
    assert result.shape == ()

    np.testing.assert_allclose(
        result,
        2.0 * schechter(-21.0, **parameters),
        rtol=1e-12,
    )


def test_composite_lf_preserves_parameter_dictionary() -> None:
    """Tests that composition does not modify model parameters."""
    parameters = {
        "phi_star": 0.004,
        "m_star": -21.0,
        "alpha": -1.18,
        "cutoff_power": 2.0,
    }

    original = parameters.copy()

    composite_lf(-21.0, (schechter, parameters))

    assert parameters == original


@pytest.mark.parametrize(
    "component",
    [
        None,
        1.0,
        "schechter",
        (schechter,),
        (schechter, None),
        (schechter, []),
        ("schechter", {}),
        (schechter, {}, {}),
    ],
)
def test_composite_lf_rejects_invalid_components(component) -> None:
    """Tests that malformed component specifications are rejected."""
    with pytest.raises(TypeError, match="Component 0"):
        composite_lf(-21.0, component)


def test_composite_lf_rejects_negative_component() -> None:
    """Tests that individual luminosity functions must be nonnegative."""
    with pytest.raises(ValueError, match="returned negative values"):
        composite_lf(
            np.array([1.0, 2.0]),
            np.negative,
        )


@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_composite_lf_rejects_nonfinite_component(
    value: float,
) -> None:
    """Tests that component values must be finite."""
    with pytest.raises(ValueError, match="component_0"):
        composite_lf(
            np.array([-22.0, -21.0]),
            (np.full_like, {"fill_value": value}),
        )


def test_composite_lf_rejects_incompatible_component_shapes() -> None:
    """Tests that incompatible component grids cannot be combined."""
    absolute_mag = np.linspace(-24.0, -16.0, 100)[None, :]

    parameters = {
        "phi_star": 0.004,
        "m_star": -21.0,
        "alpha": -1.18,
    }

    with pytest.raises(ValueError):
        composite_lf(
            absolute_mag,
            (
                schechter,
                {
                    **parameters,
                    "m_star": np.full((10, 1), -21.0),
                },
            ),
            (
                schechter,
                {
                    **parameters,
                    "m_star": np.full((20, 1), -21.0),
                },
            ),
        )


@pytest.mark.parametrize("container", [list, tuple])
def test_composite_lf_accepts_keyword_components(container) -> None:
    """Tests that the implementation correctly handles keyword-based composition of luminosity functions."""
    mag = np.linspace(-24.0, -16.0, 100)

    components = container(
        [
            (
                schechter,
                {
                    "phi_star": 0.004,
                    "m_star": -21.0,
                    "alpha": -1.18,
                    "cutoff_power": 2.0,
                },
            ),
            np.ones_like,
        ]
    )

    np.testing.assert_array_equal(
        composite_lf(mag, components=components),
        composite_lf(mag, *components),
    )


def test_composite_lf_rejects_mixed_interfaces() -> None:
    """Tests that ambiguous component specifications are rejected."""
    with pytest.raises(ValueError, match="not both"):
        composite_lf(
            -21.0,
            np.ones_like,
            components=[np.ones_like],
        )


@pytest.mark.parametrize("components", [[], ()])
def test_composite_lf_rejects_empty_keyword_components(
    components,
) -> None:
    """Tests that keyword composition requires at least one component."""
    with pytest.raises(ValueError, match="At least one"):
        composite_lf(-21.0, components=components)


@pytest.mark.parametrize("components", [1.0, "schechter", {}, np.ones_like])
def test_composite_lf_rejects_invalid_keyword_components(
    components,
) -> None:
    """Tests that keyword components must form a sequence."""
    with pytest.raises(TypeError, match="components must be a sequence"):
        composite_lf(-21.0, components=components)
