"""Unit tests for ``lfkit.parameters.evolution``."""

from __future__ import annotations

from unittest.mock import Mock

import numpy as np
import pytest

from lfkit.parameters import (
    alpha_constant,
    alpha_linear,
    available_lf_parameter_models,
    double_power_law,
    evaluate_lf_parameters,
    evaluate_parameter_model,
    exponential10,
    exponential10_quadratic,
    linear,
    log_linear,
    m_star_constant,
    m_star_linear_q,
    phi_star_constant,
    phi_star_linear_p,
    power_law,
    quadratic,
    register_alpha_model,
    register_m_star_model,
    register_phi_star_model,
)
from lfkit.parameters.evolution import (
    _ALPHA_MODELS,
    _M_STAR_MODELS,
    _PHI_STAR_MODELS,
    _get_parameter_model,
)


def test_phi_star_constant_returns_constant_array() -> None:
    """Tests that phi_star_constant returns the same value at all redshifts."""
    z = np.array([0.0, 0.5, 1.0])
    result = phi_star_constant(z, phi_star=1.2e-3)
    expected = np.array([1.2e-3, 1.2e-3, 1.2e-3])

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_phi_star_constant_preserves_input_shape() -> None:
    """Tests that phi_star_constant preserves the shape of the input redshift array."""
    z = np.array([[0.0, 0.2], [0.4, 0.6]])
    result = phi_star_constant(z, phi_star=2.5e-3)

    assert result.shape == z.shape
    np.testing.assert_allclose(result, np.full_like(z, 2.5e-3, dtype=float))


def test_phi_star_linear_p_matches_expected_formula() -> None:
    """Tests that phi_star_linear_p matches the density-evolution formula."""
    z = np.array([0.0, 0.5, 1.0])
    phi_0_star = 1.0e-3
    p = 2.0

    result = phi_star_linear_p(z, phi_0_star=phi_0_star, p=p)
    expected = phi_0_star * 10.0 ** (0.4 * p * z)

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_m_star_constant_returns_constant_array() -> None:
    """Tests that m_star_constant returns the same value at all redshifts."""
    z = np.array([0.0, 0.3, 0.8])
    result = m_star_constant(z, m_star=-20.5)
    expected = np.array([-20.5, -20.5, -20.5])

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_m_star_linear_q_matches_expected_formula() -> None:
    """Tests that m_star_linear_q matches the luminosity-evolution formula."""
    z = np.array([0.0, 0.1, 0.5, 1.0])
    m_0_star = -21.0
    q = 1.3
    z_ref = 0.1

    result = m_star_linear_q(z, m_0_star=m_0_star, q=q, z_ref=z_ref)
    expected = m_0_star - q * (z - z_ref)

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_m_star_linear_q_uses_default_reference_redshift() -> None:
    """Tests that m_star_linear_q uses the default reference redshift when omitted."""
    z = np.array([0.1, 0.6])
    result = m_star_linear_q(z, m_0_star=-20.0, q=1.0)
    expected = np.array([-20.0, -20.5])

    np.testing.assert_allclose(result, expected)


def test_alpha_constant_returns_constant_array() -> None:
    """Tests that alpha_constant returns the same value at all redshifts."""
    z = np.array([0.0, 0.5, 1.0])
    result = alpha_constant(z, alpha=-1.25)
    expected = np.array([-1.25, -1.25, -1.25])

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_alpha_linear_matches_expected_formula() -> None:
    """Tests that alpha_linear matches the linear redshift-evolution formula."""
    z = np.array([0.0, 0.1, 0.5, 1.0])
    alpha_0 = -1.3
    alpha_1 = 0.2
    z_ref = 0.1

    result = alpha_linear(z, alpha_0=alpha_0, alpha_1=alpha_1, z_ref=z_ref)
    expected = alpha_0 + alpha_1 * (z - z_ref)

    np.testing.assert_allclose(result, expected)
    assert result.dtype == np.float64


def test_get_parameter_model_returns_registered_model() -> None:
    """Tests that _get_parameter_model returns the correct registered callable."""
    model = _get_parameter_model(
        "constant",
        _PHI_STAR_MODELS,
        model_kind="phi_model",
    )

    assert model is phi_star_constant


def test_get_parameter_model_raises_for_unknown_model() -> None:
    """Tests that _get_parameter_model raises a helpful error for unknown models."""
    with pytest.raises(ValueError, match="Unknown phi_model 'bad_model'"):
        _get_parameter_model(
            "bad_model",
            _PHI_STAR_MODELS,
            model_kind="phi_model",
        )


def test_get_parameter_model_lists_available_models_in_error() -> None:
    """Tests that _get_parameter_model includes available model names in the error."""
    with pytest.raises(ValueError) as exc_info:
        _get_parameter_model(
            "not_real",
            _M_STAR_MODELS,
            model_kind="m_star_model",
        )

    message = str(exc_info.value)
    assert "constant" in message
    assert "linear_q" in message


def test_evaluate_lf_parameters_with_constant_models() -> None:
    """Tests that evaluate_lf_parameters evaluates constant models correctly."""
    z = np.array([0.0, 0.4, 0.9])

    phi_star, m_star, alpha = evaluate_lf_parameters(
        z,
        phi_model="constant",
        phi_kwargs={"phi_star": 1.5e-3},
        m_star_model="constant",
        m_star_kwargs={"m_star": -20.7},
        alpha_model="constant",
        alpha_kwargs={"alpha": -1.2},
    )

    np.testing.assert_allclose(phi_star, np.array([1.5e-3, 1.5e-3, 1.5e-3]))
    np.testing.assert_allclose(m_star, np.array([-20.7, -20.7, -20.7]))
    np.testing.assert_allclose(alpha, np.array([-1.2, -1.2, -1.2]))


def test_evaluate_lf_parameters_with_mixed_models() -> None:
    """Tests that evaluate_lf_parameters evaluates mixed evolution models correctly."""
    z = np.array([0.1, 0.6, 1.1])

    phi_star, m_star, alpha = evaluate_lf_parameters(
        z,
        phi_model="linear_p",
        phi_kwargs={"phi_0_star": 2.0e-3, "p": 1.0},
        m_star_model="linear_q",
        m_star_kwargs={"m_0_star": -21.0, "q": 0.8, "z_ref": 0.1},
        alpha_model="linear",
        alpha_kwargs={"alpha_0": -1.1, "alpha_1": -0.05, "z_ref": 0.1},
    )

    expected_phi = 2.0e-3 * 10.0 ** (0.4 * 1.0 * z)
    expected_m_star = -21.0 - 0.8 * (z - 0.1)
    expected_alpha = -1.1 + (-0.05) * (z - 0.1)

    np.testing.assert_allclose(phi_star, expected_phi)
    np.testing.assert_allclose(m_star, expected_m_star)
    np.testing.assert_allclose(alpha, expected_alpha)


def test_evaluate_lf_parameters_accepts_none_kwargs_for_selected_models() -> None:
    """Tests that evaluate_lf_parameters handles None kwargs when models need none beyond provided defaults."""
    z = np.array([0.0, 0.5])

    phi_star, m_star, alpha = evaluate_lf_parameters(
        z,
        phi_model="constant",
        phi_kwargs={"phi_star": 1.0e-3},
        m_star_model="linear_q",
        m_star_kwargs={"m_0_star": -20.5, "q": 1.0},
        alpha_model="constant",
        alpha_kwargs={"alpha": -1.3},
    )

    np.testing.assert_allclose(phi_star, np.array([1.0e-3, 1.0e-3]))
    np.testing.assert_allclose(m_star, np.array([-20.4, -20.9]))
    np.testing.assert_allclose(alpha, np.array([-1.3, -1.3]))


def test_evaluate_lf_parameters_raises_for_unknown_phi_model() -> None:
    """Tests that evaluate_lf_parameters raises for an unknown phi evolution model."""
    z = np.array([0.0, 0.5])

    with pytest.raises(ValueError, match="Unknown phi_model 'wrong'"):
        evaluate_lf_parameters(
            z,
            phi_model="wrong",
            phi_kwargs={"phi_star": 1.0e-3},
            m_star_model="constant",
            m_star_kwargs={"m_star": -20.0},
            alpha_model="constant",
            alpha_kwargs={"alpha": -1.0},
        )


def test_evaluate_lf_parameters_raises_for_unknown_m_star_model() -> None:
    """Tests that evaluate_lf_parameters raises for an unknown m_star evolution model."""
    z = np.array([0.0, 0.5])

    with pytest.raises(ValueError, match="Unknown m_star_model 'wrong'"):
        evaluate_lf_parameters(
            z,
            phi_model="constant",
            phi_kwargs={"phi_star": 1.0e-3},
            m_star_model="wrong",
            m_star_kwargs={"m_star": -20.0},
            alpha_model="constant",
            alpha_kwargs={"alpha": -1.0},
        )


def test_evaluate_lf_parameters_raises_for_unknown_alpha_model() -> None:
    """Tests that evaluate_lf_parameters raises for an unknown alpha evolution model."""
    z = np.array([0.0, 0.5])

    with pytest.raises(ValueError, match="Unknown alpha_model 'wrong'"):
        evaluate_lf_parameters(
            z,
            phi_model="constant",
            phi_kwargs={"phi_star": 1.0e-3},
            m_star_model="constant",
            m_star_kwargs={"m_star": -20.0},
            alpha_model="wrong",
            alpha_kwargs={"alpha": -1.0},
        )


def test_model_registries_contain_expected_keys() -> None:
    """Tests that the model registries contain the expected built-in model names."""
    assert set(_PHI_STAR_MODELS) == {"constant", "linear_p"}
    assert set(_M_STAR_MODELS) == {"constant", "linear_q"}
    assert set(_ALPHA_MODELS) == {"constant", "linear"}


def test_scalar_input_returns_numpy_array() -> None:
    """Tests that scalar redshift input still returns NumPy arrays."""
    phi = phi_star_constant(0.5, phi_star=1.0e-3)
    m_star = m_star_constant(0.5, m_star=-20.0)
    alpha = alpha_constant(0.5, alpha=-1.1)

    assert isinstance(phi, np.ndarray)
    assert isinstance(m_star, np.ndarray)
    assert isinstance(alpha, np.ndarray)
    assert phi.dtype == np.float64
    assert m_star.dtype == np.float64
    assert alpha.dtype == np.float64


def test_available_lf_parameter_models_returns_sorted_builtin_names() -> None:
    """Tests that available_lf_parameter_models returns sorted built-in model names."""
    result = available_lf_parameter_models()

    assert result["phi_star"] == ["constant", "linear_p"]
    assert result["m_star"] == ["constant", "linear_q"]
    assert result["alpha"] == ["constant", "linear"]


def test_register_phi_star_model_adds_custom_model() -> None:
    """Tests that register_phi_star_model adds a custom phi_star model."""

    def custom_phi(z: np.ndarray, *, amplitude: float) -> np.ndarray:
        return np.full_like(z, amplitude, dtype=float)

    register_phi_star_model("custom_phi_test", custom_phi)

    try:
        z = np.array([0.0, 0.5, 1.0])
        model = _get_parameter_model(
            "custom_phi_test",
            _PHI_STAR_MODELS,
            model_kind="phi_model",
        )
        result = model(z, amplitude=3.0e-3)

        np.testing.assert_allclose(result, np.array([3.0e-3, 3.0e-3, 3.0e-3]))
    finally:
        _PHI_STAR_MODELS.pop("custom_phi_test", None)


def test_register_m_star_model_adds_custom_model() -> None:
    """Tests that register_m_star_model adds a custom M_star model."""

    def custom_m_star(z: np.ndarray, *, base: float, slope: float) -> np.ndarray:
        return np.asarray(base + slope * z, dtype=float)

    register_m_star_model("custom_m_star_test", custom_m_star)

    try:
        z = np.array([0.0, 0.5, 1.0])
        model = _get_parameter_model(
            "custom_m_star_test",
            _M_STAR_MODELS,
            model_kind="m_star_model",
        )
        result = model(z, base=-20.0, slope=-1.0)

        np.testing.assert_allclose(result, np.array([-20.0, -20.5, -21.0]))
    finally:
        _M_STAR_MODELS.pop("custom_m_star_test", None)


def test_register_alpha_model_adds_custom_model() -> None:
    """Tests that register_alpha_model adds a custom alpha model."""

    def custom_alpha(z: np.ndarray, *, alpha: float) -> np.ndarray:
        return np.full_like(z, alpha, dtype=float)

    register_alpha_model("custom_alpha_test", custom_alpha)

    try:
        z = np.array([0.0, 0.5, 1.0])
        model = _get_parameter_model(
            "custom_alpha_test",
            _ALPHA_MODELS,
            model_kind="alpha_model",
        )
        result = model(z, alpha=-1.4)

        np.testing.assert_allclose(result, np.array([-1.4, -1.4, -1.4]))
    finally:
        _ALPHA_MODELS.pop("custom_alpha_test", None)


def test_evaluate_lf_parameters_uses_registered_custom_models() -> None:
    """Tests that evaluate_lf_parameters can use registered custom models."""

    def custom_phi(z: np.ndarray, *, amplitude: float) -> np.ndarray:
        return np.full_like(z, amplitude, dtype=float)

    def custom_m_star(z: np.ndarray, *, base: float) -> np.ndarray:
        return np.asarray(base - z, dtype=float)

    def custom_alpha(z: np.ndarray, *, alpha: float) -> np.ndarray:
        return np.full_like(z, alpha, dtype=float)

    register_phi_star_model("eval_custom_phi_test", custom_phi)
    register_m_star_model("eval_custom_m_star_test", custom_m_star)
    register_alpha_model("eval_custom_alpha_test", custom_alpha)

    try:
        z = np.array([0.0, 0.5, 1.0])

        phi_star, m_star, alpha = evaluate_lf_parameters(
            z,
            phi_model="eval_custom_phi_test",
            phi_kwargs={"amplitude": 2.0e-3},
            m_star_model="eval_custom_m_star_test",
            m_star_kwargs={"base": -20.0},
            alpha_model="eval_custom_alpha_test",
            alpha_kwargs={"alpha": -1.2},
        )

        np.testing.assert_allclose(phi_star, np.array([2.0e-3, 2.0e-3, 2.0e-3]))
        np.testing.assert_allclose(m_star, np.array([-20.0, -20.5, -21.0]))
        np.testing.assert_allclose(alpha, np.array([-1.2, -1.2, -1.2]))
    finally:
        _PHI_STAR_MODELS.pop("eval_custom_phi_test", None)
        _M_STAR_MODELS.pop("eval_custom_m_star_test", None)
        _ALPHA_MODELS.pop("eval_custom_alpha_test", None)


def test_register_parameter_model_raises_for_empty_name() -> None:
    """Tests that registering a model with an empty name raises an error."""

    def custom_model(z: np.ndarray) -> np.ndarray:
        return np.asarray(z, dtype=float)

    with pytest.raises(ValueError, match="phi_star model name cannot be empty"):
        register_phi_star_model("", custom_model)


def test_register_parameter_model_raises_for_non_callable_model() -> None:
    """Tests that registering a non-callable model raises an error."""
    with pytest.raises(TypeError, match="phi_star model must be callable"):
        register_phi_star_model("not_callable_test", 3.0)  # type: ignore[arg-type]


def test_register_parameter_model_raises_for_duplicate_without_overwrite() -> None:
    """Tests that registering a duplicate model without overwrite raises an error."""

    def custom_model(z: np.ndarray) -> np.ndarray:
        return np.asarray(z, dtype=float)

    register_phi_star_model("duplicate_phi_test", custom_model)

    try:
        with pytest.raises(ValueError, match="already registered"):
            register_phi_star_model("duplicate_phi_test", custom_model)
    finally:
        _PHI_STAR_MODELS.pop("duplicate_phi_test", None)


def test_register_parameter_model_allows_duplicate_with_overwrite() -> None:
    """Tests that registering a duplicate model with overwrite replaces the model."""

    def first_model(z: np.ndarray) -> np.ndarray:
        return np.full_like(z, 1.0, dtype=float)

    def second_model(z: np.ndarray) -> np.ndarray:
        return np.full_like(z, 2.0, dtype=float)

    register_phi_star_model("overwrite_phi_test", first_model)

    try:
        register_phi_star_model("overwrite_phi_test", second_model, overwrite=True)

        z = np.array([0.0, 0.5])
        result = _PHI_STAR_MODELS["overwrite_phi_test"](z)

        np.testing.assert_allclose(result, np.array([2.0, 2.0]))
    finally:
        _PHI_STAR_MODELS.pop("overwrite_phi_test", None)


def test_parameter_models_raise_for_non_finite_redshift() -> None:
    """Tests that parameter models reject non-finite redshift values."""
    z = np.array([0.0, np.nan, 1.0])

    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        phi_star_constant(z, phi_star=1.0e-3)

    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        m_star_constant(z, m_star=-20.0)

    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        alpha_constant(z, alpha=-1.0)


def test_evaluate_lf_parameters_rejects_non_finite_redshift() -> None:
    """Tests that evaluate_lf_parameters rejects non-finite redshift values."""
    z = np.array([0.0, np.inf])

    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        evaluate_lf_parameters(
            z,
            phi_model="constant",
            phi_kwargs={"phi_star": 1.0e-3},
            m_star_model="constant",
            m_star_kwargs={"m_star": -20.0},
            alpha_model="constant",
            alpha_kwargs={"alpha": -1.0},
        )


def test_linear_parameter_models_reject_non_finite_redshift() -> None:
    """Tests that linear parameter models reject non-finite redshift values."""
    z = np.array([0.0, np.nan, 1.0])

    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        phi_star_linear_p(z, phi_0_star=1.0e-3, p=1.0)

    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        m_star_linear_q(z, m_0_star=-20.0, q=1.0)

    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        alpha_linear(z, alpha_0=-1.0, alpha_1=0.1)


def test_evaluate_lf_parameters_propagates_missing_model_kwargs() -> None:
    """Tests that missing kwargs from selected models raise TypeError."""
    with pytest.raises(TypeError):
        evaluate_lf_parameters(
            np.array([0.0, 0.5]),
            phi_model="linear_p",
            phi_kwargs=None,
            m_star_model="constant",
            m_star_kwargs={"m_star": -20.0},
            alpha_model="constant",
            alpha_kwargs={"alpha": -1.0},
        )


def test_available_lf_parameter_models_includes_registered_custom_model() -> None:
    """Tests that available model listing includes newly registered models."""

    def custom_phi(z: np.ndarray) -> np.ndarray:
        return np.ones_like(z, dtype=float)

    register_phi_star_model("zzz_custom_phi_test", custom_phi)

    try:
        result = available_lf_parameter_models()
        assert "zzz_custom_phi_test" in result["phi_star"]
    finally:
        _PHI_STAR_MODELS.pop("zzz_custom_phi_test", None)


@pytest.mark.parametrize(
    "model,kwargs,expected",
    [
        (phi_star_constant, {"phi_star": 1e-3}, 1e-3),
        (m_star_constant, {"m_star": -20.0}, -20.0),
        (alpha_constant, {"alpha": -1.2}, -1.2),
    ],
)
def test_constant_models_multidimensional_input(model, kwargs, expected):
    """Tests that constant models preserve multidimensional redshift shapes."""
    z = np.arange(6, dtype=float).reshape(2, 3)

    result = model(z, **kwargs)

    assert result.shape == z.shape
    assert result.dtype == np.float64
    np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize(
    "model,parameter,values",
    [
        (phi_star_constant, "phi_star", [1e-3, 2e-3, 3e-3]),
        (m_star_constant, "m_star", [-20.0, -21.0, -22.0]),
        (alpha_constant, "alpha", [-1.0, -1.2, -1.4]),
    ],
)
def test_constant_models_broadcast_parameter_arrays(model, parameter, values):
    """Tests that constant models accept broadcastable parameter arrays."""
    z = np.zeros((2, 3))

    result = model(z, **{parameter: values})

    np.testing.assert_allclose(result, np.broadcast_to(values, z.shape))


@pytest.mark.parametrize(
    "model,kwargs",
    [
        (phi_star_constant, {"phi_star": np.nan}),
        (m_star_constant, {"m_star": np.inf}),
        (alpha_constant, {"alpha": -np.inf}),
        (phi_star_linear_p, {"phi_0_star": np.nan, "p": 1.0}),
        (phi_star_linear_p, {"phi_0_star": 1e-3, "p": np.inf}),
        (m_star_linear_q, {"m_0_star": np.nan, "q": 1.0}),
        (m_star_linear_q, {"m_0_star": -20.0, "q": np.inf}),
        (m_star_linear_q, {"m_0_star": -20.0, "q": 1.0, "z_ref": np.nan}),
        (alpha_linear, {"alpha_0": np.nan, "alpha_1": 0.1}),
        (alpha_linear, {"alpha_0": -1.0, "alpha_1": np.inf}),
        (alpha_linear, {"alpha_0": -1.0, "alpha_1": 0.1, "z_ref": np.nan}),
    ],
)
def test_evolution_models_reject_nonfinite_parameters(model, kwargs):
    """Tests that evolution models reject non-finite parameter values."""
    with pytest.raises(ValueError, match="NaN or infinite"):
        model([0.0, 0.5, 1.0], **kwargs)


@pytest.mark.parametrize(
    "model,kwargs",
    [
        (phi_star_constant, {"phi_star": -1e-3}),
        (phi_star_linear_p, {"phi_0_star": -1e-3, "p": 1.0}),
    ],
)
def test_density_evolution_rejects_negative_normalization(model, kwargs):
    """Tests that density evolution rejects negative normalization."""
    with pytest.raises(ValueError, match="non-negative"):
        model([0.0, 0.5, 1.0], **kwargs)


@pytest.mark.parametrize(
    "model,kwargs",
    [
        (phi_star_constant, {"phi_star": 0.0}),
        (phi_star_linear_p, {"phi_0_star": 0.0, "p": 1.0}),
    ],
)
def test_density_evolution_accepts_zero_normalization(model, kwargs):
    """Tests that density evolution accepts zero normalization."""
    result = model([0.0, 0.5, 1.0], **kwargs)

    np.testing.assert_array_equal(result, np.zeros(3))


@pytest.mark.parametrize(
    "model",
    [phi_star_constant, m_star_constant, alpha_constant],
)
def test_constant_models_reject_incompatible_shape(model):
    """Tests that constant models reject incompatible parameter shapes."""
    parameter = model.__name__.removesuffix("_constant")

    with pytest.raises(ValueError, match="broadcastable"):
        model(np.zeros(3), **{parameter: np.ones(4)})


def test_phi_star_linear_p_broadcasts_coefficients():
    """Tests that density evolution broadcasts array-valued coefficients."""
    z = np.array([[0.0], [0.5], [1.0]]) + np.zeros((1, 2))
    phi_0_star = np.array([1e-3, 2e-3])
    p = np.array([1.0, -1.0])

    result = phi_star_linear_p(z, phi_0_star=phi_0_star, p=p)
    expected = phi_0_star * 10.0 ** (0.4 * p * z)

    np.testing.assert_allclose(result, expected)


def test_m_star_linear_q_broadcasts_coefficients():
    """Tests that luminosity evolution broadcasts array-valued coefficients."""
    z = np.array([[0.0, 0.5], [1.0, 1.5]])
    m_0_star = np.array([-20.0, -21.0])
    q = np.array([1.0, -0.5])

    result = m_star_linear_q(z, m_0_star=m_0_star, q=q)
    expected = m_0_star - q * (z - 0.1)

    np.testing.assert_allclose(result, expected)


def test_alpha_linear_broadcasts_coefficients():
    """Tests that slope evolution broadcasts array-valued coefficients."""
    z = np.array([[0.0, 0.5], [1.0, 1.5]])
    alpha_0 = np.array([-1.0, -1.5])
    alpha_1 = np.array([0.1, -0.2])

    result = alpha_linear(z, alpha_0=alpha_0, alpha_1=alpha_1)
    expected = alpha_0 + alpha_1 * (z - 0.1)

    np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize(
    "model,kwargs",
    [
        (phi_star_linear_p, {"phi_0_star": 1e-3, "p": 1e308}),
        (m_star_linear_q, {"m_0_star": -20.0, "q": 1e308}),
        (alpha_linear, {"alpha_0": -1.0, "alpha_1": 1e308}),
    ],
)
def test_evolution_models_reject_nonfinite_results(model, kwargs):
    """Tests that evolution models reject numerical overflow."""
    with pytest.raises(ValueError, match="NaN or infinite"):
        model([10.0], **kwargs)


def test_evaluate_lf_parameters_broadcasts_custom_scalar_models(monkeypatch):
    """Tests that registered scalar outputs broadcast over redshift."""
    monkeypatch.setitem(_PHI_STAR_MODELS, "scalar", Mock(return_value=1e-3))
    monkeypatch.setitem(_M_STAR_MODELS, "scalar", Mock(return_value=-20.0))
    monkeypatch.setitem(_ALPHA_MODELS, "scalar", Mock(return_value=-1.2))

    z = np.zeros((2, 3))

    phi_star, m_star, alpha = evaluate_lf_parameters(
        z,
        phi_model="scalar",
        m_star_model="scalar",
        alpha_model="scalar",
    )

    for result, expected in (
        (phi_star, 1e-3),
        (m_star, -20.0),
        (alpha, -1.2),
    ):
        assert result.shape == z.shape
        assert result.dtype == np.float64
        np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize(
    "registry,model_kind,output,error",
    [
        (_PHI_STAR_MODELS, "phi_model", -1.0, "non-negative"),
        (_PHI_STAR_MODELS, "phi_model", np.nan, "NaN or infinite"),
        (_M_STAR_MODELS, "m_star_model", np.inf, "NaN or infinite"),
        (_ALPHA_MODELS, "alpha_model", np.nan, "NaN or infinite"),
        (_PHI_STAR_MODELS, "phi_model", np.ones(4), "broadcastable"),
        (_M_STAR_MODELS, "m_star_model", np.ones(4), "broadcastable"),
        (_ALPHA_MODELS, "alpha_model", np.ones(4), "broadcastable"),
    ],
)
def test_evaluate_lf_parameters_rejects_invalid_custom_outputs(
    monkeypatch, registry, model_kind, output, error
):
    """Tests that registered models must return valid parameter values."""
    monkeypatch.setitem(registry, "invalid_output", Mock(return_value=output))

    kwargs = {
        "phi_model": "constant",
        "phi_kwargs": {"phi_star": 1e-3},
        "m_star_model": "constant",
        "m_star_kwargs": {"m_star": -20.0},
        "alpha_model": "constant",
        "alpha_kwargs": {"alpha": -1.2},
    }
    kwargs[model_kind] = "invalid_output"

    with pytest.raises(ValueError, match=error):
        evaluate_lf_parameters(np.zeros(3), **kwargs)


@pytest.mark.parametrize(
    "model, kwargs, expected",
    [
        (
            linear,
            {"intercept": 2.0, "slope": 3.0},
            [2.0, 5.0, 8.0],
        ),
        (
            power_law,
            {"amplitude": 2.0, "exponent": 2.0, "offset": 1.0},
            [2.0, 8.0, 18.0],
        ),
        (
            log_linear,
            {"intercept": 2.0, "slope": 3.0},
            [2.0, 5.0, 8.0],
        ),
        (
            exponential10,
            {"amplitude": 2.0, "exponent": 1.0},
            [2.0, 20.0, 200.0],
        ),
    ],
)
def test_generic_evolution_values(model, kwargs, expected):
    """Tests that the implementation correctly reproduces the mathematical values of generic evolution models."""
    x = (
        np.array([1.0, 10.0, 100.0])
        if model is log_linear
        else np.array([0.0, 1.0, 2.0])
    )

    np.testing.assert_allclose(model(x, **kwargs), expected)


@pytest.mark.parametrize(
    "model, kwargs",
    [
        (linear, {"intercept": 2.0, "slope": 0.5}),
        (power_law, {"amplitude": 2.0, "exponent": 0.5}),
        (log_linear, {"intercept": 2.0, "slope": 0.5}),
        (exponential10, {"amplitude": 2.0, "exponent": 0.5}),
    ],
)
@pytest.mark.parametrize("shape", [(), (4,), (2, 3), (2, 3, 4)])
def test_generic_evolution_output_shape(model, kwargs, shape):
    """Tests that evolution models preserve the coordinate shape."""
    x = np.full(shape, 2.0)
    result = model(x, **kwargs)

    assert result.shape == shape
    assert result.dtype == np.float64
    assert np.all(np.isfinite(result))


@pytest.mark.parametrize(
    "model, kwargs, x",
    [
        (
            linear,
            {"intercept": 3.0, "slope": 2.0, "x_ref": 4.0},
            4.0,
        ),
        (
            power_law,
            {
                "amplitude": 3.0,
                "exponent": 2.0,
                "offset": 1.0,
                "x_ref": 5.0,
            },
            4.0,
        ),
        (
            log_linear,
            {"intercept": 3.0, "slope": 2.0, "x_ref": 4.0},
            4.0,
        ),
        (
            exponential10,
            {"amplitude": 3.0, "exponent": 2.0, "x_ref": 4.0},
            4.0,
        ),
    ],
)
def test_generic_evolution_reference_value(model, kwargs, x):
    """Tests that the implementation correctly reproduces the parameter value at the reference coordinate."""
    np.testing.assert_allclose(model(x, **kwargs), 3.0)


@pytest.mark.parametrize(
    "model, kwargs, coefficient, expected",
    [
        (
            linear,
            {"slope": 1.0},
            "intercept",
            [[2.0, 3.0, 4.0], [3.0, 4.0, 5.0]],
        ),
        (
            power_law,
            {"exponent": 1.0},
            "amplitude",
            [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0]],
        ),
        (
            log_linear,
            {"slope": 1.0},
            "intercept",
            [
                [1.0, 1.0 + np.log10(2.0), 1.0 + np.log10(3.0)],
                [2.0, 2.0 + np.log10(2.0), 2.0 + np.log10(3.0)],
            ],
        ),
        (
            exponential10,
            {"exponent": 1.0},
            "amplitude",
            [[10.0, 100.0, 1000.0], [20.0, 200.0, 2000.0]],
        ),
    ],
)
def test_generic_evolution_broadcasting(model, kwargs, coefficient, expected):
    """Tests that broadcasting works for array-valued evolution coefficients."""
    x = np.broadcast_to(np.array([1.0, 2.0, 3.0]), (2, 3))
    parameters = {
        **kwargs,
        coefficient: np.array([[1.0], [2.0]]),
    }

    np.testing.assert_allclose(model(x, **parameters), expected)


@pytest.mark.parametrize(
    "model, kwargs",
    [
        (linear, {"intercept": 2.0, "slope": 0.5}),
        (power_law, {"amplitude": 2.0, "exponent": 0.5}),
        (log_linear, {"intercept": 2.0, "slope": 0.5}),
        (exponential10, {"amplitude": 2.0, "exponent": 0.5}),
    ],
)
@pytest.mark.parametrize("invalid", [np.nan, np.inf, -np.inf])
def test_generic_evolution_nonfinite_coordinate(model, kwargs, invalid):
    """Tests that the implementation rejects non-finite independent variables."""
    with pytest.raises(ValueError):
        model(invalid, **kwargs)


@pytest.mark.parametrize(
    "model, kwargs",
    [
        (linear, {"intercept": np.nan, "slope": 1.0}),
        (power_law, {"amplitude": 1.0, "exponent": np.inf}),
        (log_linear, {"intercept": 1.0, "slope": np.nan}),
        (exponential10, {"amplitude": np.inf, "exponent": 1.0}),
    ],
)
def test_generic_evolution_nonfinite_coefficient(model, kwargs):
    """Tests that the implementation rejects non-finite evolution coefficients."""
    with pytest.raises(ValueError):
        model(2.0, **kwargs)


@pytest.mark.parametrize(
    "model, kwargs",
    [
        (linear, {"intercept": [1.0, 2.0], "slope": 1.0}),
        (power_law, {"amplitude": [1.0, 2.0], "exponent": 1.0}),
        (log_linear, {"intercept": [1.0, 2.0], "slope": 1.0}),
        (
            exponential10,
            {"amplitude": [1.0, 2.0], "exponent": 1.0},
        ),
    ],
)
def test_generic_evolution_incompatible_shape(model, kwargs):
    """Tests that the implementation rejects coefficients incompatible with the coordinate shape."""
    with pytest.raises(ValueError):
        model(np.array([1.0, 2.0, 3.0]), **kwargs)


@pytest.mark.parametrize("x_ref", [0.0, -1.0])
@pytest.mark.parametrize(
    "model, kwargs",
    [
        (power_law, {"amplitude": 1.0, "exponent": 2.0}),
        (log_linear, {"intercept": 1.0, "slope": 2.0}),
    ],
)
def test_generic_evolution_invalid_reference(model, kwargs, x_ref):
    """Tests that the implementation rejects non-positive reference scales."""
    with pytest.raises(ValueError):
        model(2.0, x_ref=x_ref, **kwargs)


@pytest.mark.parametrize("x", [0.0, -1.0])
def test_log_linear_invalid_coordinate(x):
    """Tests that the implementation rejects coordinates outside the logarithmic domain."""
    with pytest.raises(ValueError):
        log_linear(x, intercept=1.0, slope=2.0)


@pytest.mark.parametrize(
    "x, exponent",
    [
        (-1.0, 0.5),
        (0.0, -1.0),
    ],
)
def test_power_law_invalid_domain(x, exponent):
    """Tests that the implementation rejects power laws without finite real-valued results."""
    with pytest.raises(ValueError):
        power_law(x, amplitude=1.0, exponent=exponent)


@pytest.mark.parametrize(
    "model, kwargs",
    [
        (linear, {"intercept": 1.0, "slope": 1e308}),
        (power_law, {"amplitude": 1.0, "exponent": 1000.0}),
        (log_linear, {"intercept": 1.0, "slope": 1e308}),
        (exponential10, {"amplitude": 1.0, "exponent": 1000.0}),
    ],
)
def test_generic_evolution_overflow(model, kwargs):
    """Tests that the implementation rejects non-finite results caused by numerical overflow."""
    with pytest.raises(ValueError):
        model(100.0, **kwargs)


def test_linear_magnitude_evolution_equivalence():
    """Tests that the results agree with characteristic magnitude evolution."""
    z = np.linspace(0.0, 3.0, 50)

    np.testing.assert_allclose(
        linear(z, intercept=-20.5, slope=-0.7, x_ref=0.1),
        m_star_linear_q(z, m_0_star=-20.5, q=0.7, z_ref=0.1),
    )


def test_linear_alpha_evolution_equivalence():
    """Tests that the results agree with faint-end slope evolution."""
    z = np.linspace(0.0, 3.0, 50)

    np.testing.assert_allclose(
        linear(z, intercept=-1.1, slope=-0.2, x_ref=0.1),
        alpha_linear(z, alpha_0=-1.1, alpha_1=-0.2, z_ref=0.1),
    )


def test_exponential_density_evolution_equivalence():
    """Tests that the results agree with Schechter density evolution."""
    z = np.linspace(0.0, 3.0, 50)
    p = 0.8

    np.testing.assert_allclose(
        exponential10(z, amplitude=1e-3, exponent=0.4 * p),
        phi_star_linear_p(z, phi_0_star=1e-3, p=p),
    )


@pytest.mark.parametrize(
    "model, kwargs, function",
    [
        (
            "linear",
            {"intercept": 2.0, "slope": 0.5},
            linear,
        ),
        (
            "power_law",
            {"amplitude": 2.0, "exponent": 0.5},
            power_law,
        ),
        (
            "log_linear",
            {"intercept": 2.0, "slope": 0.5},
            log_linear,
        ),
        (
            "exponential10",
            {"amplitude": 2.0, "exponent": 0.5},
            exponential10,
        ),
    ],
)
def test_evaluate_parameter_model_values(model, kwargs, function):
    """Tests that named models reproduce direct model evaluations."""
    x = np.linspace(1.0, 3.0, 10)

    np.testing.assert_allclose(
        evaluate_parameter_model(x, model=model, **kwargs),
        function(x, **kwargs),
    )


def test_evaluate_parameter_model_configuration():
    """Tests that the implementation evaluates an evolution model from a parameter dictionary."""
    x = np.array([0.0, 1.0, 2.0])
    config = {
        "model": "power_law",
        "amplitude": 2.0,
        "exponent": 2.0,
        "offset": 1.0,
    }

    np.testing.assert_allclose(
        evaluate_parameter_model(x, **config),
        [2.0, 8.0, 18.0],
    )


def test_evaluate_parameter_model_unknown_model():
    """Tests that the implementation rejects unsupported evolution model names."""
    with pytest.raises(ValueError, match="Unknown parameter model"):
        evaluate_parameter_model(1.0, model="unknown")


def test_evaluate_parameter_model_missing_parameters():
    """Tests that the implementation rejects incomplete evolution model parameters."""
    with pytest.raises(TypeError):
        evaluate_parameter_model(1.0, model="linear")


def test_evaluate_parameter_model_unexpected_parameters():
    """Tests that the implementation rejects unsupported evolution model parameters."""
    with pytest.raises(TypeError):
        evaluate_parameter_model(
            1.0,
            model="linear",
            intercept=2.0,
            slope=1.0,
            unknown=3.0,
        )


def test_evaluate_parameter_model_invalid_values():
    """Tests that the implementation rejects invalid numerical evolution parameters."""
    with pytest.raises(ValueError):
        evaluate_parameter_model(
            1.0,
            model="linear",
            intercept=np.nan,
            slope=1.0,
        )


def test_evaluate_parameter_model_preserves_configuration():
    """Tests that the implementation preserves the supplied parameter configuration."""
    config = {
        "model": "linear",
        "intercept": 2.0,
        "slope": 1.0,
    }
    original = config.copy()

    evaluate_parameter_model(1.0, **config)

    assert config == original


def test_quadratic_reference_formula():
    """Tests that the implementation correctly reproduces quadratic evolution against its mathematical definition."""
    x = np.linspace(-5.0, 5.0, 100)
    dx = x - 1.5

    actual = quadratic(
        x,
        intercept=2.0,
        slope=0.5,
        curvature=-0.2,
        x_ref=1.5,
    )

    expected = 2.0 + 0.5 * dx - 0.2 * dx**2

    np.testing.assert_allclose(actual, expected, rtol=1e-12)


def test_quadratic_linear_limit():
    """Tests that zero curvature recovers linear evolution."""
    x = np.linspace(-5.0, 5.0, 100)

    actual = quadratic(
        x,
        intercept=2.0,
        slope=0.5,
        curvature=0.0,
        x_ref=1.5,
    )

    expected = linear(
        x,
        intercept=2.0,
        slope=0.5,
        x_ref=1.5,
    )

    np.testing.assert_allclose(actual, expected, rtol=1e-12)


def test_exponential10_quadratic_reference_formula():
    """Tests that the implementation correctly reproduces exponential quadratic evolution against its definition."""
    x = np.linspace(-5.0, 5.0, 100)
    dx = x - 1.5

    actual = exponential10_quadratic(
        x,
        amplitude=0.01,
        exponent=0.5,
        curvature=-0.2,
        x_ref=1.5,
    )

    expected = 0.01 * 10.0 ** (0.5 * dx - 0.2 * dx**2)

    np.testing.assert_allclose(actual, expected, rtol=1e-12)


def test_exponential10_quadratic_linear_limit():
    """Tests that zero curvature recovers exponential evolution."""
    x = np.linspace(-5.0, 5.0, 100)

    actual = exponential10_quadratic(
        x,
        amplitude=0.01,
        exponent=0.5,
        curvature=0.0,
        x_ref=1.5,
    )

    expected = exponential10(
        x,
        amplitude=0.01,
        exponent=0.5,
        x_ref=1.5,
    )

    np.testing.assert_allclose(actual, expected, rtol=1e-12)


@pytest.mark.parametrize(
    "low_slope, high_slope",
    [
        (3.0, 0.5),
        (0.5, 3.0),
        (-2.0, -0.5),
        (2.0, -1.0),
        (0.0, 0.0),
    ],
)
def test_double_power_law_reference_formula(low_slope, high_slope):
    """Tests that the implementation correctly reproduces double power laws for different slope combinations."""
    x = np.geomspace(1e-4, 1e4, 200)
    ratio = x / 2.0

    actual = double_power_law(
        x,
        amplitude=3.0,
        low_slope=low_slope,
        high_slope=high_slope,
        x_ref=2.0,
    )

    expected = 3.0 * ratio**low_slope / (1.0 + ratio) ** (low_slope - high_slope)

    np.testing.assert_allclose(
        actual,
        expected,
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.parametrize("slope", [-2.0, 0.0, 0.5, 2.0])
def test_double_power_law_equal_slopes(slope):
    """Tests that equal slopes recover a single power law."""
    x = np.geomspace(1e-4, 1e4, 200)

    actual = double_power_law(
        x,
        amplitude=3.0,
        low_slope=slope,
        high_slope=slope,
        x_ref=2.0,
    )

    expected = power_law(
        x,
        amplitude=3.0,
        exponent=slope,
        x_ref=2.0,
    )

    np.testing.assert_allclose(actual, expected, rtol=1e-12)


def test_double_power_law_asymptotic_slopes():
    """Tests that the implementation correctly reproduces the low- and high-coordinate asymptotic slopes."""
    x = np.array([1e-10, 1e-9, 1e9, 1e10])

    values = double_power_law(
        x,
        amplitude=3.0,
        low_slope=2.0,
        high_slope=0.5,
    )

    slopes = np.diff(np.log10(values)) / np.diff(np.log10(x))

    np.testing.assert_allclose(
        slopes[[0, -1]],
        [2.0, 0.5],
        rtol=1e-8,
    )


def test_double_power_law_reference_normalization():
    """Tests that the implementation correctly reproduces the normalization at the transition coordinate."""
    actual = double_power_law(
        2.0,
        amplitude=3.0,
        low_slope=2.0,
        high_slope=0.5,
        x_ref=2.0,
    )

    expected = 3.0 / 2.0**1.5

    np.testing.assert_allclose(actual, expected, rtol=1e-12)


@pytest.mark.parametrize("x", [0.0, -1.0])
def test_double_power_law_invalid_coordinate(x):
    """Tests that the implementation rejects non-positive independent variables."""
    with pytest.raises(ValueError):
        double_power_law(
            x,
            amplitude=1.0,
            low_slope=2.0,
            high_slope=0.5,
        )


def test_double_power_law_large_coordinate():
    """Tests that the implementation correctly reproduces finite results when direct powers would overflow."""
    x = np.array([1e100, 1e200, 1e300])

    actual = double_power_law(
        x,
        amplitude=1.0,
        low_slope=4.0,
        high_slope=0.5,
    )

    np.testing.assert_allclose(
        actual,
        np.sqrt(x),
        rtol=1e-12,
    )


def test_quadratic_broadcasting():
    """Tests that broadcasting works for quadratic coefficients."""
    x = np.broadcast_to(np.arange(3.0), (2, 3))
    curvature = np.array([[0.1], [-0.2]])

    actual = quadratic(
        x,
        intercept=2.0,
        slope=0.5,
        curvature=curvature,
    )

    expected = 2.0 + 0.5 * x + curvature * x**2

    np.testing.assert_allclose(actual, expected)


def test_exponential10_quadratic_broadcasting():
    """Tests that broadcasting works for exponential quadratic coefficients."""
    x = np.broadcast_to(np.arange(3.0), (2, 3))
    curvature = np.array([[0.1], [-0.2]])

    actual = exponential10_quadratic(
        x,
        amplitude=2.0,
        exponent=0.5,
        curvature=curvature,
    )

    expected = 2.0 * 10.0 ** (0.5 * x + curvature * x**2)

    np.testing.assert_allclose(actual, expected)


def test_double_power_law_broadcasting():
    """Tests that broadcasting works for double power-law coefficients."""
    x = np.broadcast_to(np.array([0.5, 1.0, 2.0]), (2, 3))
    low_slope = np.array([[1.0], [2.0]])
    high_slope = np.array([[0.5], [-0.5]])

    actual = double_power_law(
        x,
        amplitude=2.0,
        low_slope=low_slope,
        high_slope=high_slope,
    )

    expected = 2.0 * x**low_slope / (1.0 + x) ** (low_slope - high_slope)

    np.testing.assert_allclose(actual, expected)
