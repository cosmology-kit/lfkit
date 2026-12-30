"""Unit tests for ``lfkit.photometry.conditional_lf_models``."""

import numpy as np
import pytest

from lfkit.lf.models.schechter import double_schechter, schechter
from lfkit.lf.registry import get_lf_model
from lfkit.models import (
    apply_luminosity_cutoff,
    composite_lf,
    make_conditional_lf,
)

conditional_schechter = make_conditional_lf(get_lf_model("schechter"))
conditional_double_schechter = make_conditional_lf(get_lf_model("double_schechter"))
conditional_lognormal_lf = make_conditional_lf(get_lf_model("lognormal"))


def test_conditional_schechter_matches_schechter_for_scalar_parameters() -> None:
    """Tests that the conditional Schechter wrapper matches Schechter."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([0.1, 0.2, 0.3])

    result = conditional_schechter(
        absolute_mag,
        condition,
        phi_star=1.0e-3,
        m_star=-21.0,
        alpha=-1.1,
    )

    expected = schechter(
        absolute_mag,
        phi_star=1.0e-3,
        m_star=-21.0,
        alpha=-1.1,
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_conditional_schechter_accepts_callable_parameters() -> None:
    """Tests that conditional Schechter parameters can be callables."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([0.0, 1.0, 2.0])

    result = conditional_schechter(
        absolute_mag,
        condition,
        phi_star=lambda x: 1.0e-3 * (1.0 + x),
        m_star=lambda x: -21.0 - 0.1 * x,
        alpha=lambda x: -1.0 - 0.05 * x,
    )

    expected = schechter(
        absolute_mag,
        phi_star=np.array([1.0e-3, 2.0e-3, 3.0e-3]),
        m_star=np.array([-21.0, -21.1, -21.2]),
        alpha=np.array([-1.0, -1.05, -1.1]),
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_conditional_schechter_rejects_non_finite_condition() -> None:
    """Tests that non-finite condition values are rejected."""

    with pytest.raises(
        ValueError, match="condition_0 contains NaN or infinite values."
    ):
        conditional_schechter(
            [-22.0, -21.0, -20.0],
            [0.0, np.nan, 1.0],
            phi_star=1.0e-3,
            m_star=-21.0,
            alpha=-1.1,
        )


def test_conditional_schechter_rejects_non_finite_callable_parameter() -> None:
    """Tests that non-finite callable parameter values are rejected."""

    with pytest.raises(ValueError, match="phi_star contains NaN or infinite values."):
        conditional_schechter(
            [-22.0, -21.0, -20.0],
            [0.0, 1.0, 2.0],
            phi_star=lambda x: np.array([1.0e-3, np.nan, 2.0e-3]),
            m_star=-21.0,
            alpha=-1.1,
        )


def test_conditional_double_schechter_matches_double_schechter() -> None:
    """Tests that the conditional double-Schechter wrapper matches the model."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([0.0, 1.0, 2.0])

    result = conditional_double_schechter(
        absolute_mag,
        condition,
        phi_star=1.0e-3,
        m_star=-21.0,
        alpha=-1.0,
        beta=-0.5,
        m_transition=-19.5,
    )

    expected = double_schechter(
        absolute_mag,
        phi_star=1.0e-3,
        m_star=-21.0,
        alpha=-1.0,
        beta=-0.5,
        m_transition=-19.5,
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_conditional_double_schechter_accepts_callable_parameters() -> None:
    """Tests that the implementation correctly handles callable parameters for the conditional double-Schechter model."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([0.0, 1.0, 2.0])

    result = conditional_double_schechter(
        absolute_mag,
        condition,
        phi_star=lambda x: 1.0e-3 * (1.0 + x),
        m_star=lambda x: -21.0 - 0.1 * x,
        alpha=-1.0,
        beta=-0.5,
        m_transition=lambda x: -19.5 - 0.2 * x,
    )

    expected = double_schechter(
        absolute_mag,
        phi_star=np.array([1.0e-3, 2.0e-3, 3.0e-3]),
        m_star=np.array([-21.0, -21.1, -21.2]),
        alpha=-1.0,
        beta=-0.5,
        m_transition=np.array([-19.5, -19.7, -19.9]),
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_conditional_lognormal_lf_matches_expected_formula() -> None:
    """Tests that the implementation correctly handles the lognormal conditional LF formula."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([0.0, 1.0, 2.0])
    mean_absolute_mag = np.array([-21.0, -21.0, -21.0])
    sigma_log_luminosity = np.array([0.2, 0.2, 0.2])
    amplitude = np.array([1.0, 2.0, 3.0])

    result = conditional_lognormal_lf(
        absolute_mag,
        condition,
        mean_absolute_mag=mean_absolute_mag,
        sigma_log_luminosity=sigma_log_luminosity,
        amplitude=amplitude,
    )

    delta_log_luminosity = -0.4 * (absolute_mag - mean_absolute_mag)
    expected = (
        amplitude
        * 0.4
        / (np.sqrt(2.0 * np.pi) * sigma_log_luminosity)
        * np.exp(-0.5 * (delta_log_luminosity / sigma_log_luminosity) ** 2.0)
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_conditional_lognormal_lf_accepts_callable_parameters() -> None:
    """Tests that the implementation correctly handles callable parameters for the lognormal conditional LF."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([0.0, 1.0, 2.0])

    result = conditional_lognormal_lf(
        absolute_mag,
        condition,
        mean_absolute_mag=lambda x: -21.0 - 0.1 * x,
        sigma_log_luminosity=lambda x: 0.2 + 0.01 * x,
        amplitude=lambda x: 1.0 + x,
    )

    mean_absolute_mag = np.array([-21.0, -21.1, -21.2])
    sigma_log_luminosity = np.array([0.2, 0.21, 0.22])
    amplitude = np.array([1.0, 2.0, 3.0])

    delta_log_luminosity = -0.4 * (absolute_mag - mean_absolute_mag)
    expected = (
        amplitude
        * 0.4
        / (np.sqrt(2.0 * np.pi) * sigma_log_luminosity)
        * np.exp(-0.5 * (delta_log_luminosity / sigma_log_luminosity) ** 2.0)
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_conditional_lognormal_lf_rejects_zero_sigma() -> None:
    """Tests that zero lognormal scatter is rejected."""

    with pytest.raises(ValueError, match="sigma_log_luminosity must be positive."):
        conditional_lognormal_lf(
            [-22.0, -21.0, -20.0],
            [0.0, 1.0, 2.0],
            mean_absolute_mag=-21.0,
            sigma_log_luminosity=0.0,
            amplitude=1.0,
        )


def test_conditional_lognormal_lf_rejects_negative_sigma() -> None:
    """Tests that negative lognormal scatter is rejected."""

    with pytest.raises(ValueError, match="sigma_log_luminosity must be positive."):
        conditional_lognormal_lf(
            [-22.0, -21.0, -20.0],
            [0.0, 1.0, 2.0],
            mean_absolute_mag=-21.0,
            sigma_log_luminosity=-0.2,
            amplitude=1.0,
        )


def test_conditional_lognormal_lf_rejects_negative_amplitude() -> None:
    """Tests that negative lognormal amplitude is rejected."""

    with pytest.raises(ValueError, match="amplitude must be non-negative."):
        conditional_lognormal_lf(
            [-22.0, -21.0, -20.0],
            [0.0, 1.0, 2.0],
            mean_absolute_mag=-21.0,
            sigma_log_luminosity=0.2,
            amplitude=-1.0,
        )


def test_make_conditional_lf_preserves_wrapped_model_name() -> None:
    """Tests that conditional wrappers preserve model metadata."""

    def toy_lf(absolute_mag, amplitude):
        return amplitude * np.ones_like(absolute_mag, dtype=float)

    conditional_toy_lf = make_conditional_lf(toy_lf)

    assert conditional_toy_lf.__name__ == "toy_lf"


def test_make_conditional_lf_passes_non_callable_kwargs_unchanged() -> None:
    """Tests that non-callable keyword arguments pass through unchanged."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])

    def toy_lf(absolute_mag, amplitude, offset):
        return amplitude * np.ones_like(absolute_mag, dtype=float) + offset

    conditional_toy_lf = make_conditional_lf(toy_lf)

    result = conditional_toy_lf(
        absolute_mag,
        np.array([0.0, 1.0, 2.0]),
        amplitude=2.0,
        offset=3.0,
    )

    np.testing.assert_allclose(result, np.array([5.0, 5.0, 5.0]))
    assert result.dtype == np.float64


def test_make_conditional_lf_rejects_negative_wrapped_output() -> None:
    """Tests that negative wrapped LF outputs are rejected."""

    def toy_lf(absolute_mag, amplitude):
        return np.array([1.0, -1.0, 2.0])

    conditional_toy_lf = make_conditional_lf(toy_lf)

    with pytest.raises(
        ValueError,
        match="toy_lf returned negative values, which are not allowed.",
    ):
        conditional_toy_lf(
            [-22.0, -21.0, -20.0],
            [0.0, 1.0, 2.0],
            amplitude=1.0,
        )


def test_make_conditional_lf_rejects_non_finite_wrapped_output() -> None:
    """Tests that non-finite wrapped LF outputs are rejected."""

    def toy_lf(absolute_mag, amplitude):
        return np.array([1.0, np.inf, 2.0])

    conditional_toy_lf = make_conditional_lf(toy_lf)

    with pytest.raises(ValueError, match="toy_lf contains NaN or infinite values."):
        conditional_toy_lf(
            [-22.0, -21.0, -20.0],
            [0.0, 1.0, 2.0],
            amplitude=1.0,
        )


def test_conditional_schechter_accepts_scalar_condition_with_callable_parameter() -> (
    None
):
    """Tests that the implementation correctly handles callable parameter evaluation for scalar condition input."""

    result = conditional_schechter(
        np.array([-22.0, -21.0, -20.0]),
        2.0,
        phi_star=lambda x: 1.0e-3 * (1.0 + x),
        m_star=-21.0,
        alpha=-1.1,
    )

    expected = schechter(
        np.array([-22.0, -21.0, -20.0]),
        phi_star=3.0e-3,
        m_star=-21.0,
        alpha=-1.1,
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_declarative_conditional_schechter():
    """Tests that the implementation correctly reproduces a Schechter LF with declarative parameter evolution."""
    magnitude = np.linspace(-24.0, -16.0, 100)
    redshift = np.linspace(0.0, 2.0, 20)[:, None]

    clf = make_conditional_lf(schechter)

    result = clf(
        magnitude,
        redshift,
        phi_star={
            "model": "power_law",
            "amplitude": 1e-3,
            "exponent": 0.8,
            "offset": 1.0,
        },
        m_star={
            "model": "linear",
            "intercept": -20.5,
            "slope": -0.7,
            "x_ref": 0.1,
        },
        alpha=-1.1,
    )

    expected = schechter(
        magnitude,
        phi_star=1e-3 * (1.0 + redshift) ** 0.8,
        m_star=-20.5 - 0.7 * (redshift - 0.1),
        alpha=-1.1,
    )

    assert result.shape == (20, 100)
    np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize(
    "condition, config, expected",
    [
        (
            1.0,
            {
                "model": "linear",
                "intercept": -20.0,
                "slope": -0.5,
            },
            -20.5,
        ),
        (
            2.0,
            {
                "model": "power_law",
                "amplitude": -5.0,
                "exponent": 2.0,
            },
            -20.0,
        ),
        (
            10.0,
            {
                "model": "log_linear",
                "intercept": -20.0,
                "slope": -0.5,
            },
            -20.5,
        ),
        (
            12.0,
            {
                "model": "exponential10",
                "amplitude": -20.0,
                "exponent": 0.3,
                "x_ref": 12.0,
            },
            -20.0,
        ),
    ],
)
def test_declarative_conditional_models(condition, config, expected):
    """Tests that the implementation correctly reproduces all supported declarative evolution models."""
    magnitude = np.linspace(-24.0, -16.0, 50)
    clf = make_conditional_lf(schechter)

    result = clf(
        magnitude,
        condition,
        phi_star=1e-3,
        m_star=config,
        alpha=-1.1,
    )

    reference = schechter(
        magnitude,
        phi_star=1e-3,
        m_star=expected,
        alpha=-1.1,
    )

    np.testing.assert_allclose(result, reference)


def test_declarative_conditional_mixed_parameters():
    """Tests that the implementation supports numerical, array, callable, and declarative parameters."""
    magnitude = np.linspace(-24.0, -16.0, 50)
    redshift = np.linspace(0.0, 2.0, 10)[:, None]
    alpha = np.full_like(redshift, -1.1)

    def density(z):
        """Return the evolving LF normalization."""
        return 1e-3 * (1.0 + z)

    clf = make_conditional_lf(schechter)

    result = clf(
        magnitude,
        redshift,
        phi_star=density,
        m_star={
            "model": "linear",
            "intercept": -20.0,
            "slope": -0.5,
        },
        alpha=alpha,
    )

    expected = schechter(
        magnitude,
        phi_star=density(redshift),
        m_star=-20.0 - 0.5 * redshift,
        alpha=alpha,
    )

    np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize(
    "config, error",
    [
        ({"model": "unknown"}, ValueError),
        ({"model": "linear"}, TypeError),
        (
            {
                "model": "linear",
                "intercept": np.nan,
                "slope": 1.0,
            },
            ValueError,
        ),
        (
            {
                "model": "linear",
                "intercept": -20.0,
                "slope": 1.0,
                "unknown": 2.0,
            },
            TypeError,
        ),
    ],
)
def test_declarative_conditional_invalid_configuration(config, error):
    """Tests that the implementation rejects invalid declarative parameter configurations."""
    clf = make_conditional_lf(schechter)

    with pytest.raises(error):
        clf(
            -20.0,
            1.0,
            phi_star=1e-3,
            m_star=config,
            alpha=-1.1,
        )


def test_declarative_conditional_multiple_conditions():
    """Tests that the implementation rejects declarative models with multiple conditioning variables."""
    clf = make_conditional_lf(schechter)

    with pytest.raises(
        ValueError,
        match="exactly one conditioning variable",
    ):
        clf(
            -20.0,
            1.0,
            12.0,
            phi_star=1e-3,
            m_star={
                "model": "linear",
                "intercept": -20.0,
                "slope": -0.5,
            },
            alpha=-1.1,
        )


def test_declarative_conditional_preserves_configuration():
    """Tests that the implementation preserves the supplied evolution model configuration."""
    config = {
        "model": "linear",
        "intercept": -20.0,
        "slope": -0.5,
    }
    original = config.copy()

    clf = make_conditional_lf(schechter)

    clf(
        -20.0,
        1.0,
        phi_star=1e-3,
        m_star=config,
        alpha=-1.1,
    )

    assert config == original


def test_conditional_preserves_unrelated_mapping():
    """Tests that the implementation preserves mappings unrelated to parameter evolution."""
    config = {"normalization": 2.0}

    def model(magnitude, settings):
        """Return a constant luminosity function."""
        assert settings is config
        return np.full_like(magnitude, settings["normalization"])

    clf = make_conditional_lf(model)

    np.testing.assert_allclose(
        clf([-22.0, -20.0], 1.0, settings=config),
        [2.0, 2.0],
    )


def test_declarative_conditional_negative_density():
    """Tests that the implementation rejects negative LF normalization from an evolution model."""
    clf = make_conditional_lf(schechter)

    with pytest.raises(ValueError):
        clf(
            -20.0,
            1.0,
            phi_star={
                "model": "linear",
                "intercept": -1.0,
                "slope": 0.0,
            },
            m_star=-20.0,
            alpha=-1.1,
        )


@pytest.mark.parametrize("composite", [False, True])
def test_conditional_luminosity_cutoff_preserves_base_lf(composite):
    """Tests that conditional modifiers preserve the base LF callable."""
    magnitude = np.linspace(-24.0, -16.0, 100)
    redshift = np.linspace(0.0, 2.0, 20)[:, None]

    parameters = {
        "base_lf": schechter,
        "phi_star": 1e-3,
        "m_star": {
            "model": "linear",
            "intercept": -21.0,
            "slope": -0.5,
        },
        "alpha": -1.1,
        "cutoff_power": 2.0,
        "cutoff_amplitude": 0.5,
    }

    m_star = -21.0 - 0.5 * redshift
    x = 10.0 ** (-0.4 * (magnitude - m_star))

    expected = schechter(
        magnitude,
        phi_star=1e-3,
        m_star=m_star,
        alpha=-1.1,
    ) * np.exp(-0.5 * x**2)

    if composite:
        lf = make_conditional_lf(composite_lf)
        result = lf(
            magnitude,
            redshift,
            components=[
                (apply_luminosity_cutoff, parameters),
                (
                    schechter,
                    {
                        "phi_star": 2e-3,
                        "m_star": -20.0,
                        "alpha": -1.0,
                    },
                ),
            ],
        )

        expected += schechter(
            magnitude,
            phi_star=2e-3,
            m_star=-20.0,
            alpha=-1.0,
        )
    else:
        lf = make_conditional_lf(apply_luminosity_cutoff)
        result = lf(magnitude, redshift, **parameters)

    assert result.shape == (20, 100)
    np.testing.assert_allclose(result, expected, rtol=1e-12)
