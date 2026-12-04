"""Unit tests for ``lfkit.photometry.conditional_lf_integrals``."""

import numpy as np
import pytest

from lfkit.lf.conditional_integrals import (
    conditional_number_density,
    conditional_weighted_density,
    evaluate_conditional_lf,
    integrate_conditional_lf,
    integrate_weighted_conditional_lf,
)


def test_evaluate_conditional_lf_accepts_scalar_inputs() -> None:
    """Tests that scalar inputs are evaluated as float arrays."""

    def conditional_lf(absolute_mag, condition):
        return condition * np.exp(-0.1 * absolute_mag)

    result = evaluate_conditional_lf(
        -20.0,
        2.0,
        conditional_lf=conditional_lf,
    )

    expected = 2.0 * np.exp(2.0)

    assert isinstance(result, np.ndarray)
    assert result.dtype == np.float64
    assert result.shape == ()
    assert result == pytest.approx(expected)


def test_evaluate_conditional_lf_accepts_array_inputs() -> None:
    """Tests that array inputs are evaluated element-wise."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([1.0, 2.0, 3.0])

    def conditional_lf(absolute_mag, condition):
        return condition * (absolute_mag + 23.0)

    result = evaluate_conditional_lf(
        absolute_mag,
        condition,
        conditional_lf=conditional_lf,
    )

    expected = np.array([1.0, 4.0, 9.0])

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_evaluate_conditional_lf_accepts_broadcastable_inputs() -> (
    None
):
    """Tests that broadcastable magnitude and condition arrays are supported."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([[1.0], [2.0]])

    def conditional_lf(absolute_mag, condition):
        return condition * (absolute_mag + 23.0)

    result = evaluate_conditional_lf(
        absolute_mag,
        condition,
        conditional_lf=conditional_lf,
    )

    expected = np.array(
        [
            [1.0, 2.0, 3.0],
            [2.0, 4.0, 6.0],
        ]
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_evaluate_conditional_lf_rejects_non_finite_absolute_mag() -> (
    None
):
    """Tests that non-finite absolute magnitudes are rejected."""

    def conditional_lf(absolute_mag, condition):
        return np.ones_like(absolute_mag)

    with pytest.raises(
        ValueError, match="absolute_mag contains NaN or infinite values."
    ):
        evaluate_conditional_lf(
            [-22.0, np.nan, -20.0],
            1.0,
            conditional_lf=conditional_lf,
        )


def test_evaluate_conditional_lf_rejects_non_finite_condition() -> (
    None
):
    """Tests that non-finite condition values are rejected."""

    def conditional_lf(absolute_mag, condition):
        return np.ones_like(absolute_mag)

    with pytest.raises(
        ValueError, match="condition_0 contains NaN or infinite values."
    ):
        evaluate_conditional_lf(
            [-22.0, -21.0, -20.0],
            np.inf,
            conditional_lf=conditional_lf,
        )


def test_evaluate_conditional_lf_rejects_non_finite_result() -> None:
    """Tests that non-finite conditional luminosity values are rejected."""

    def conditional_lf(absolute_mag, condition):
        return np.array([1.0, np.nan, 3.0])

    with pytest.raises(
        ValueError,
        match="conditional_lf returned NaN or infinite values.",
    ):
        evaluate_conditional_lf(
            [-22.0, -21.0, -20.0],
            1.0,
            conditional_lf=conditional_lf,
        )


def test_evaluate_conditional_lf_rejects_negative_result() -> None:
    """Tests that negative conditional luminosity values are rejected."""

    def conditional_lf(absolute_mag, condition):
        return np.array([1.0, -2.0, 3.0])

    with pytest.raises(
        ValueError,
        match="conditional_lf returned negative values, which are not allowed.",
    ):
        evaluate_conditional_lf(
            [-22.0, -21.0, -20.0],
            1.0,
            conditional_lf=conditional_lf,
        )


def test_integrate_conditional_lf_integrates_over_last_axis() -> None:
    """Tests that the implementation correctly handles conditional luminosity function integration over magnitude."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([[1.0], [2.0]])

    def conditional_lf(absolute_mag, condition):
        return condition * (absolute_mag + 23.0)

    result = integrate_conditional_lf(
        absolute_mag,
        condition,
        conditional_lf=conditional_lf,
    )

    expected = np.trapezoid(
        np.array(
            [
                [1.0, 2.0, 3.0],
                [2.0, 4.0, 6.0],
            ]
        ),
        x=absolute_mag,
        axis=-1,
    )

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_integrate_conditional_lf_integrates_over_requested_axis() -> None:
    """Tests that the implementation correctly handles conditional luminosity function integration over a custom axis."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([[1.0, 2.0]])

    def conditional_lf(absolute_mag, condition):
        return (absolute_mag[:, None] + 23.0) * condition

    result = integrate_conditional_lf(
        absolute_mag,
        condition,
        conditional_lf=conditional_lf,
        axis=0,
    )

    phi = np.array(
        [
            [1.0, 2.0],
            [2.0, 4.0],
            [3.0, 6.0],
        ]
    )
    expected = np.trapezoid(phi, x=absolute_mag, axis=0)

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_integrate_conditional_lf_rejects_invalid_conditional_lf() -> None:
    """Tests that integration propagates invalid conditional LF errors."""

    def conditional_lf(absolute_mag, condition):
        return np.array([1.0, -1.0, 3.0])

    with pytest.raises(
        ValueError,
        match="conditional_lf returned negative values, which are not allowed.",
    ):
        integrate_conditional_lf(
            [-22.0, -21.0, -20.0],
            1.0,
            conditional_lf=conditional_lf,
        )


def test_integrate_weighted_conditional_lf_integrates_weighted_values() -> None:
    """Tests that the implementation correctly handles weighted conditional luminosity function integration."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([[1.0], [2.0]])

    def conditional_lf(absolute_mag, condition):
        return condition * (absolute_mag + 23.0)

    def weight(absolute_mag, condition):
        return absolute_mag + 24.0

    result = integrate_weighted_conditional_lf(
        absolute_mag,
        condition,
        conditional_lf=conditional_lf,
        weight=weight,
    )

    phi = np.array(
        [
            [1.0, 2.0, 3.0],
            [2.0, 4.0, 6.0],
        ]
    )
    weight_arr = np.array([2.0, 3.0, 4.0])
    expected = np.trapezoid(phi * weight_arr, x=absolute_mag, axis=-1)

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_integrate_weighted_conditional_lf_integrates_over_requested_axis() -> None:
    """Tests that the implementation correctly handles weighted conditional LF integration over a custom axis."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])
    condition = np.array([[1.0, 2.0]])

    def conditional_lf(absolute_mag, condition):
        return (absolute_mag[:, None] + 23.0) * condition

    def weight(absolute_mag, condition):
        return absolute_mag[:, None] + 24.0

    result = integrate_weighted_conditional_lf(
        absolute_mag,
        condition,
        conditional_lf=conditional_lf,
        weight=weight,
        axis=0,
    )

    phi = np.array(
        [
            [1.0, 2.0],
            [2.0, 4.0],
            [3.0, 6.0],
        ]
    )
    weight_arr = np.array(
        [
            [2.0],
            [3.0],
            [4.0],
        ]
    )
    expected = np.trapezoid(phi * weight_arr, x=absolute_mag, axis=0)

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_integrate_weighted_conditional_lf_rejects_non_finite_weight() -> None:
    """Tests that non-finite weights are rejected."""

    def conditional_lf(absolute_mag, condition):
        return np.ones_like(absolute_mag)

    def weight(absolute_mag, condition):
        return np.array([1.0, np.inf, 3.0])

    with pytest.raises(ValueError, match="weight returned NaN or infinite values."):
        integrate_weighted_conditional_lf(
            [-22.0, -21.0, -20.0],
            1.0,
            conditional_lf=conditional_lf,
            weight=weight,
        )


def test_integrate_weighted_conditional_lf_allows_negative_weight() -> None:
    """Tests that negative weights are allowed."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])

    def conditional_lf(absolute_mag, condition):
        return np.ones_like(absolute_mag)

    def weight(absolute_mag, condition):
        return np.array([1.0, -2.0, 3.0])

    result = integrate_weighted_conditional_lf(
        absolute_mag,
        1.0,
        conditional_lf=conditional_lf,
        weight=weight,
    )

    expected = np.trapezoid(np.array([1.0, -2.0, 3.0]), x=absolute_mag)

    assert result == pytest.approx(expected)
    assert result.dtype == np.float64


def test_integrate_weighted_conditional_lf_rejects_invalid_conditional_lf() -> None:
    """Tests that weighted integration propagates invalid conditional LF errors."""

    def conditional_lf(absolute_mag, condition):
        return np.array([1.0, -1.0, 3.0])

    def weight(absolute_mag, condition):
        return np.ones_like(absolute_mag)

    with pytest.raises(
        ValueError,
        match="conditional_lf returned negative values, which are not allowed.",
    ):
        integrate_weighted_conditional_lf(
            [-22.0, -21.0, -20.0],
            1.0,
            conditional_lf=conditional_lf,
            weight=weight,
        )


def test_evaluate_conditional_lf_allows_zero_values() -> None:
    """Tests that zero conditional LF values are allowed."""

    def conditional_lf(absolute_mag, condition):
        return np.zeros_like(absolute_mag, dtype=float)

    result = evaluate_conditional_lf(
        [-22.0, -21.0, -20.0],
        1.0,
        conditional_lf=conditional_lf,
    )

    np.testing.assert_allclose(result, np.zeros(3))


def test_evaluate_conditional_lf_rejects_non_finite_broadcasted_condition() -> None:
    """Tests that non-finite broadcasted condition arrays are rejected."""

    def conditional_lf(absolute_mag, condition):
        return np.ones((2, 3))

    with pytest.raises(
        ValueError, match="condition_0 contains NaN or infinite values."
    ):
        evaluate_conditional_lf(
            np.array([-22.0, -21.0, -20.0]),
            np.array([[1.0], [np.nan]]),
            conditional_lf=conditional_lf,
        )


def test_integrate_conditional_lf_matches_constant_function_width() -> None:
    """Tests that integration works for a constant conditional LF over magnitude width."""

    absolute_mag = np.array([-23.0, -22.0, -21.0, -20.0])

    def conditional_lf(absolute_mag, condition):
        return 2.0 * np.ones_like(absolute_mag)

    result = integrate_conditional_lf(
        absolute_mag,
        1.0,
        conditional_lf=conditional_lf,
    )

    assert result == pytest.approx(6.0)


def test_integrate_weighted_conditional_lf_accepts_scalar_weight() -> None:
    """Tests that scalar weights broadcast over the conditional LF."""

    absolute_mag = np.array([-22.0, -21.0, -20.0])

    def conditional_lf(absolute_mag, condition):
        return np.ones_like(absolute_mag)

    def weight(absolute_mag, condition):
        return 2.0

    result = integrate_weighted_conditional_lf(
        absolute_mag,
        1.0,
        conditional_lf=conditional_lf,
        weight=weight,
    )

    expected = np.trapezoid(2.0 * np.ones_like(absolute_mag), x=absolute_mag)

    assert result == pytest.approx(expected)


def test_integrate_weighted_conditional_lf_rejects_nan_weight() -> None:
    """Tests that NaN weights are rejected."""

    def conditional_lf(absolute_mag, condition):
        return np.ones_like(absolute_mag)

    def weight(absolute_mag, condition):
        return np.array([1.0, np.nan, 3.0])

    with pytest.raises(ValueError, match="weight returned NaN or infinite values."):
        integrate_weighted_conditional_lf(
            [-22.0, -21.0, -20.0],
            1.0,
            conditional_lf=conditional_lf,
            weight=weight,
        )


def constant_conditional_lf(
    magnitude: np.ndarray,
    condition: np.ndarray,
) -> np.ndarray:
    """Return a constant conditional luminosity function."""
    return np.ones_like(magnitude) * condition


def linear_conditional_lf(
    magnitude: np.ndarray,
    condition: np.ndarray,
) -> np.ndarray:
    """Return a conditional luminosity function linear in magnitude."""
    return condition * (magnitude + 24.0)


def constant_weight(
    magnitude: np.ndarray,
    *conditions: np.ndarray,
) -> np.ndarray:
    """Return a constant weight."""
    return np.full_like(magnitude, 2.0)


@pytest.mark.parametrize(
    ("condition", "expected"),
    [
        (1.0, 6.0),
        (2.0, 12.0),
        ([1.0, 2.0, 3.0], [6.0, 12.0, 18.0]),
    ],
)
def test_conditional_number_density_constant(condition, expected) -> None:
    """Tests that the implementation correctly handles number density for a constant conditional LF."""
    result = conditional_number_density(
        condition,
        conditional_lf=constant_conditional_lf,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(result, expected)


def test_conditional_number_density_linear() -> None:
    """Tests that the implementation correctly handles number density against an analytical linear integral."""
    result = conditional_number_density(
        [1.0, 2.0, 3.0],
        conditional_lf=linear_conditional_lf,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(result, [18.0, 36.0, 54.0])


def test_conditional_number_density_variable_bounds() -> None:
    """Tests that the implementation correctly handles condition-dependent bright and faint magnitude limits."""
    result = conditional_number_density(
        [1.0, 2.0, 3.0],
        conditional_lf=constant_conditional_lf,
        m_bright=[-24.0, -23.0, -22.0],
        m_faint=[-18.0, -19.0, -20.0],
    )

    np.testing.assert_allclose(result, [6.0, 8.0, 6.0])


def test_conditional_number_density_empty_intervals() -> None:
    """Tests that empty magnitude intervals return zero."""
    result = conditional_number_density(
        [1.0, 2.0, 3.0],
        conditional_lf=constant_conditional_lf,
        m_bright=[-24.0, -18.0, -20.0],
        m_faint=[-18.0, -20.0, -20.0],
    )

    np.testing.assert_allclose(result, [6.0, 0.0, 0.0])


def test_conditional_number_density_broadcasting() -> None:
    """Tests that broadcasting works for conditioning values and magnitude limits."""
    condition = np.array([[1.0], [2.0]])

    result = conditional_number_density(
        condition,
        conditional_lf=constant_conditional_lf,
        m_bright=-24.0,
        m_faint=[-22.0, -20.0, -18.0],
    )

    expected = np.array(
        [
            [2.0, 4.0, 6.0],
            [4.0, 8.0, 12.0],
        ]
    )

    assert result.shape == (2, 3)
    np.testing.assert_allclose(result, expected)


def test_conditional_number_density_multiple_conditions() -> None:
    """Tests that the implementation correctly handles number density with multiple conditioning variables."""

    def model(magnitude, x, y):
        """Return a conditional LF depending on two variables."""
        return np.ones_like(magnitude) * x * y

    result = conditional_number_density(
        np.array([[1.0], [2.0]]),
        np.array([3.0, 4.0, 5.0]),
        conditional_lf=model,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    expected = np.array(
        [
            [18.0, 24.0, 30.0],
            [36.0, 48.0, 60.0],
        ]
    )

    assert result.shape == (2, 3)
    np.testing.assert_allclose(result, expected)


def test_conditional_number_density_declarative_model() -> None:
    """Tests that the implementation correctly handles bounded integration with declarative LF evolution."""
    from lfkit.models import make_conditional_lf, schechter

    redshift = np.linspace(0.0, 2.0, 20)
    magnitude = np.linspace(-24.0, -18.0, 800)

    clf = make_conditional_lf(schechter)

    kwargs = {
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

    result = conditional_number_density(
        redshift,
        conditional_lf=clf,
        conditional_lf_kwargs=kwargs,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=800,
    )

    expected = integrate_conditional_lf(
        magnitude,
        redshift[:, None],
        conditional_lf=clf,
        conditional_lf_kwargs=kwargs,
    )

    assert result.shape == redshift.shape
    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_conditional_weighted_density_constant() -> None:
    """Tests that the implementation correctly handles weighted density with a constant weight."""
    result = conditional_weighted_density(
        [1.0, 2.0, 3.0],
        conditional_lf=constant_conditional_lf,
        weight=constant_weight,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(result, [12.0, 24.0, 36.0])


def test_conditional_weighted_density_variable_bounds() -> None:
    """Tests that the implementation correctly handles weighted density with variable magnitude limits."""
    result = conditional_weighted_density(
        [1.0, 2.0, 3.0],
        conditional_lf=constant_conditional_lf,
        weight=constant_weight,
        m_bright=-24.0,
        m_faint=[-22.0, -20.0, -18.0],
    )

    np.testing.assert_allclose(result, [4.0, 16.0, 36.0])


def test_conditional_weighted_density_linear_weight() -> None:
    """Tests that the implementation correctly handles weighted density against an analytical integral."""

    def weight(magnitude, condition):
        """Return a magnitude-dependent weight."""
        return magnitude + 24.0

    result = conditional_weighted_density(
        [1.0, 2.0],
        conditional_lf=constant_conditional_lf,
        weight=weight,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(result, [18.0, 36.0])


def test_conditional_weighted_density_negative_weight() -> None:
    """Tests that signed weights are supported."""

    def weight(magnitude, condition):
        """Return a negative constant weight."""
        return -2.0

    result = conditional_weighted_density(
        1.0,
        conditional_lf=constant_conditional_lf,
        weight=weight,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    assert result == pytest.approx(-12.0)


def test_conditional_weighted_density_empty_intervals() -> None:
    """Tests that the implementation correctly handles weighted density for empty magnitude intervals."""
    result = conditional_weighted_density(
        [1.0, 2.0],
        conditional_lf=constant_conditional_lf,
        weight=constant_weight,
        m_bright=[-24.0, -18.0],
        m_faint=[-18.0, -20.0],
    )

    np.testing.assert_allclose(result, [12.0, 0.0])


@pytest.mark.parametrize(
    "integrator, kwargs",
    [
        (conditional_number_density, {}),
        (conditional_weighted_density, {"weight": constant_weight}),
    ],
)
def test_conditional_density_requires_conditions(integrator, kwargs) -> None:
    """Tests that conditional density requires a conditioning variable."""
    with pytest.raises(ValueError, match="At least one conditioning"):
        integrator(
            conditional_lf=constant_conditional_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            **kwargs,
        )


@pytest.mark.parametrize(
    ("bounds", "message"),
    [
        (
            {"m_bright": np.nan, "m_faint": -18.0},
            "m_bright contains NaN or infinite values",
        ),
        (
            {"m_bright": -24.0, "m_faint": np.inf},
            "m_faint contains NaN or infinite values",
        ),
        (
            {"m_bright": -24.0, "m_faint": -18.0, "n_m": 1},
            "n_m must be at least 2",
        ),
    ],
)
def test_conditional_density_invalid_bounds(bounds, message) -> None:
    """Tests that the implementation correctly handles validation of magnitude bounds and integration resolution."""
    with pytest.raises(ValueError, match=message):
        conditional_number_density(
            1.0,
            conditional_lf=constant_conditional_lf,
            **bounds,
        )


def test_conditional_density_negative_lf() -> None:
    """Tests that the implementation rejects negative conditional LF values."""
    with pytest.raises(ValueError, match="negative values"):
        conditional_number_density(
            -1.0,
            conditional_lf=constant_conditional_lf,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_conditional_weighted_density_nonfinite_weight() -> None:
    """Tests that the implementation rejects non-finite weights."""

    def weight(magnitude, condition):
        """Return a non-finite weight."""
        return np.nan

    with pytest.raises(ValueError, match="weight returned NaN"):
        conditional_weighted_density(
            1.0,
            conditional_lf=constant_conditional_lf,
            weight=weight,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_conditional_density_public_exports() -> None:
    """Tests that the implementation correctly handles the public conditional density API."""
    from lfkit import lf

    assert lf.conditional_number_density is conditional_number_density
    assert lf.conditional_weighted_density is conditional_weighted_density


@pytest.mark.parametrize("weight", [-2.0, 0.0, 0.5, 1.0, 2.0])
def test_conditional_density_numerical_weight(weight) -> None:
    """Tests that the implementation correctly handles constant signed conditional weights."""
    from lfkit.lf import conditional_weighted_density

    def clf(magnitude, condition):
        """Return a constant conditional luminosity function."""
        return np.ones_like(magnitude)

    result = conditional_weighted_density(
        np.arange(1.0, 4.0),
        conditional_lf=clf,
        weight=weight,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(result, 6.0 * weight)


def test_conditional_density_array_weights() -> None:
    """Tests that the implementation correctly handles conditioning-dependent numerical weights."""
    from lfkit.lf import conditional_weighted_density

    def clf(magnitude, condition):
        """Return a constant conditional luminosity function."""
        return np.ones_like(magnitude)

    conditions = np.arange(1.0, 4.0)
    weights = np.array([-1.0, 0.5, 2.0])

    result = conditional_weighted_density(
        conditions,
        conditional_lf=clf,
        weight=weights,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(result, 6.0 * weights)


def test_conditional_density_weight_kwargs() -> None:
    """Tests that the implementation correctly handles parameterized weights with multiple conditioning variables."""
    from lfkit.lf import conditional_weighted_density

    def clf(magnitude, x, y):
        """Return a constant conditional luminosity function."""
        return np.ones_like(magnitude)

    def weight(magnitude, x, y, *, amplitude):
        """Return a scaled sum of conditioning variables."""
        return amplitude * (x + y)

    x = np.arange(1.0, 4.0)[:, None]
    y = np.arange(1.0, 5.0)[None, :]

    result = conditional_weighted_density(
        x,
        y,
        conditional_lf=clf,
        weight=weight,
        weight_kwargs={"amplitude": 2.0},
        m_bright=-24.0,
        m_faint=-18.0,
    )

    assert result.shape == (3, 4)
    np.testing.assert_allclose(result, 12.0 * (x + y))


@pytest.mark.parametrize("axis", [0, -1])
def test_explicit_conditional_weight_kwargs(axis) -> None:
    """Tests that the implementation correctly handles parameterized conditional weights along different axes."""
    from lfkit.lf import (
        integrate_weighted_conditional_lf,
    )

    magnitude = np.linspace(-24.0, -18.0, 100)
    conditions = np.arange(1.0, 4.0)

    def clf(magnitude, condition):
        """Return a conditional luminosity function grid."""
        if axis == 0:
            return np.ones_like(magnitude[:, None]) * condition
        return condition[:, None] * np.ones_like(magnitude)

    def weight(magnitude, condition, *, amplitude):
        """Return a constant signed weight."""
        return amplitude

    result = integrate_weighted_conditional_lf(
        magnitude,
        conditions,
        conditional_lf=clf,
        weight=weight,
        weight_kwargs={"amplitude": -2.0},
        axis=axis,
    )

    np.testing.assert_allclose(result, -12.0 * conditions)


@pytest.mark.parametrize("weight", [np.nan, np.inf, -np.inf])
def test_conditional_density_invalid_numerical_weight(weight) -> None:
    """Tests that the implementation rejects non-finite conditional weights."""
    from lfkit.lf import conditional_weighted_density

    def clf(magnitude, condition):
        """Return a constant conditional luminosity function."""
        return np.ones_like(magnitude)

    with pytest.raises(ValueError, match="weight"):
        conditional_weighted_density(
            1.0,
            conditional_lf=clf,
            weight=weight,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_conditional_density_rejects_numerical_weight_kwargs() -> None:
    """Tests that the implementation rejects callable arguments for numerical weights."""
    from lfkit.lf import conditional_weighted_density

    def clf(magnitude, condition):
        """Return a constant conditional luminosity function."""
        return np.ones_like(magnitude)

    with pytest.raises(TypeError, match="requires a callable"):
        conditional_weighted_density(
            1.0,
            conditional_lf=clf,
            weight=0.5,
            weight_kwargs={"amplitude": 2.0},
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_conditional_density_rejects_invalid_weight_kwargs() -> None:
    """Tests that the implementation rejects invalid weight keyword mappings."""
    from lfkit.lf import conditional_weighted_density

    def clf(magnitude, condition):
        """Return a constant conditional luminosity function."""
        return np.ones_like(magnitude)

    with pytest.raises(TypeError, match="must be a mapping"):
        conditional_weighted_density(
            1.0,
            conditional_lf=clf,
            weight=0.5,
            weight_kwargs=[],
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_conditional_density_smooth_selection() -> None:
    """Tests that the implementation correctly handles conditional galaxy densities with smooth selection."""
    from lfkit.lf import (
        conditional_number_density,
        conditional_weighted_density,
        smooth_magnitude_selection,
    )
    from lfkit.models import make_conditional_lf, schechter

    z = np.linspace(0.1, 2.0, 20)
    magnitude = np.linspace(-24.0, -14.0, 1000)

    clf = make_conditional_lf(schechter)

    clf_kwargs = {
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
            "x_ref": 0.1,
        },
        "alpha": -1.1,
    }

    kwargs = {
        "conditional_lf": clf,
        "conditional_lf_kwargs": clf_kwargs,
        "m_bright": -24.0,
        "m_faint": -14.0,
        "n_m": 1000,
    }

    result = conditional_weighted_density(
        z,
        weight=smooth_magnitude_selection,
        weight_kwargs={
            "m_limit": {
                "model": "linear",
                "intercept": -18.5,
                "slope": -1.2,
            },
            "width": 0.35,
        },
        **kwargs,
    )

    total = conditional_number_density(z, **kwargs)

    phi = clf(
        magnitude[None, :],
        z[:, None],
        **clf_kwargs,
    )

    m_limit = -18.5 - 1.2 * z[:, None]

    selection = 1.0 / (1.0 + np.exp((magnitude[None, :] - m_limit) / 0.35))

    expected = np.trapezoid(
        phi * selection,
        x=magnitude,
        axis=-1,
    )

    assert result.shape == z.shape
    assert np.all(result >= 0.0)
    assert np.all(result <= total)

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1e-12,
        atol=0.0,
    )
