r"""Luminosity function parameter-evolution models.

This module provides helper functions for evaluating redshift-dependent
luminosity function parameters such as ``phi_star(z)``, ``M_star(z)``, and
``alpha(z)``.

These helpers are used by luminosity function models that allow parameter
evolution with redshift. They evaluate only the parameters, not the full
luminosity function.

Built-in options include constant evolution and simple linear forms commonly
used in luminosity function analyses.
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from lfkit.utils.evaluators import evaluate_parameter
from lfkit.utils.types import FloatArray, FloatInput, ParameterModel, ParameterValue
from lfkit.utils.validators import validate_array

__all__ = [
    "ALPHA_MODELS",
    "M_STAR_MODELS",
    "PHI_STAR_MODELS",
    "alpha_constant",
    "alpha_linear",
    "available_lf_parameter_models",
    "double_power_law",
    "evaluate_lf_parameters",
    "evaluate_parameter_model",
    "exponential10",
    "exponential10_quadratic",
    "get_parameter_model",
    "linear",
    "log_linear",
    "m_star_constant",
    "m_star_linear_q",
    "phi_star_constant",
    "phi_star_linear_p",
    "power_law",
    "quadratic",
    "register_alpha_model",
    "register_m_star_model",
    "register_phi_star_model",
]


def linear(
    x: FloatInput,
    *,
    intercept: ParameterValue,
    slope: ParameterValue,
    x_ref: ParameterValue = 0.0,
) -> FloatArray:
    r"""Evaluate a linear parameter model.

    .. math::

       f(x) = a + b(x - x_0).

    Args:
        x: Independent variable.
        intercept: Parameter value at the reference coordinate.
        slope: Linear evolution coefficient.
        x_ref: Reference coordinate.

    Returns:
        Linear parameter values evaluated at ``x``.

    Raises:
        ValueError: If the inputs or evaluated values are invalid.
    """
    x = validate_array(x, name="x")
    intercept = evaluate_parameter(intercept, x, name="intercept")
    slope = evaluate_parameter(slope, x, name="slope")
    x_ref = evaluate_parameter(x_ref, x, name="x_ref")

    with np.errstate(over="ignore", invalid="ignore"):
        values = intercept + slope * (x - x_ref)

    return evaluate_parameter(values, x)


def power_law(
    x: FloatInput,
    *,
    amplitude: ParameterValue,
    exponent: ParameterValue,
    offset: ParameterValue = 0.0,
    x_ref: ParameterValue = 1.0,
) -> FloatArray:
    r"""Evaluate a power-law parameter model.

    .. math::

       f(x) = a \left(\frac{x+c}{x_0}\right)^b.

    Args:
        x: Independent variable.
        amplitude: Parameter value where ``x + offset = x_ref``.
        exponent: Power-law exponent.
        offset: Additive shift of the independent variable.
        x_ref: Positive reference scale.

    Returns:
        Power-law parameter values evaluated at ``x``.

    Raises:
        ValueError: If the inputs or evaluated values are invalid.
    """
    x = validate_array(x, name="x")
    amplitude = evaluate_parameter(amplitude, x, name="amplitude")
    exponent = evaluate_parameter(exponent, x, name="exponent")
    offset = evaluate_parameter(offset, x, name="offset")
    x_ref = evaluate_parameter(x_ref, x, name="x_ref", domain="positive")

    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        values = amplitude * ((x + offset) / x_ref) ** exponent

    return evaluate_parameter(values, x)


def log_linear(
    x: FloatInput,
    *,
    intercept: ParameterValue,
    slope: ParameterValue,
    x_ref: ParameterValue = 1.0,
) -> FloatArray:
    r"""Evaluate a parameter model linear in the base-10 logarithm.

    .. math::

       f(x) = a + b \log_{10}\left(\frac{x}{x_0}\right).

    Args:
        x: Positive independent variable.
        intercept: Parameter value at the reference coordinate.
        slope: Evolution coefficient per decade in ``x``.
        x_ref: Positive reference coordinate.

    Returns:
        Log-linear parameter values evaluated at ``x``.

    Raises:
        ValueError: If the inputs or evaluated values are invalid.
    """
    x = evaluate_parameter(x, name="x", domain="positive")
    intercept = evaluate_parameter(intercept, x, name="intercept")
    slope = evaluate_parameter(slope, x, name="slope")
    x_ref = evaluate_parameter(x_ref, x, name="x_ref", domain="positive")

    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        values = intercept + slope * np.log10(x / x_ref)

    return evaluate_parameter(values, x)


def exponential10(
    x: FloatInput,
    *,
    amplitude: ParameterValue,
    exponent: ParameterValue,
    x_ref: ParameterValue = 0.0,
) -> FloatArray:
    r"""Evaluate a base-10 exponential parameter model.

    .. math::

       f(x) = a 10^{b(x-x_0)}.

    Args:
        x: Independent variable.
        amplitude: Parameter value at the reference coordinate.
        exponent: Exponential evolution coefficient.
        x_ref: Reference coordinate.

    Returns:
        Exponential parameter values evaluated at ``x``.

    Raises:
        ValueError: If the inputs or evaluated values are invalid.
    """
    x = validate_array(x, name="x")
    amplitude = evaluate_parameter(amplitude, x, name="amplitude")
    exponent = evaluate_parameter(exponent, x, name="exponent")
    x_ref = evaluate_parameter(x_ref, x, name="x_ref")

    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        values = amplitude * 10.0 ** (exponent * (x - x_ref))

    return evaluate_parameter(values, x)


def quadratic(
    x: FloatInput,
    *,
    intercept: ParameterValue,
    slope: ParameterValue,
    curvature: ParameterValue,
    x_ref: ParameterValue = 0.0,
) -> FloatArray:
    r"""Evaluate a quadratic parameter model.

    .. math::

       f(x) = a + b(x-x_0) + c(x-x_0)^2.

    Args:
        x: Independent variable.
        intercept: Parameter value at the reference coordinate.
        slope: Linear evolution coefficient.
        curvature: Quadratic evolution coefficient.
        x_ref: Reference coordinate.

    Returns:
        Quadratic parameter values evaluated at ``x``.

    Raises:
        ValueError: If the inputs or evaluated values are invalid.
    """
    x = validate_array(x, name="x")
    intercept = evaluate_parameter(intercept, x, name="intercept")
    slope = evaluate_parameter(slope, x, name="slope")
    curvature = evaluate_parameter(curvature, x, name="curvature")
    x_ref = evaluate_parameter(x_ref, x, name="x_ref")

    with np.errstate(over="ignore", invalid="ignore"):
        dx = x - x_ref
        values = intercept + slope * dx + curvature * dx**2

    return evaluate_parameter(values, x)


def exponential10_quadratic(
    x: FloatInput,
    *,
    amplitude: ParameterValue,
    exponent: ParameterValue,
    curvature: ParameterValue,
    x_ref: ParameterValue = 0.0,
) -> FloatArray:
    r"""Evaluate a base-10 exponential with quadratic evolution.

    .. math::

       f(x) = a 10^{b(x-x_0)+c(x-x_0)^2}.

    Args:
        x: Independent variable.
        amplitude: Parameter value at the reference coordinate.
        exponent: Linear coefficient in the exponent.
        curvature: Quadratic coefficient in the exponent.
        x_ref: Reference coordinate.

    Returns:
        Exponential parameter values evaluated at ``x``.

    Raises:
        ValueError: If the inputs or evaluated values are invalid.
    """
    x = validate_array(x, name="x")
    amplitude = evaluate_parameter(amplitude, x, name="amplitude")

    log_evolution = quadratic(
        x,
        intercept=0.0,
        slope=exponent,
        curvature=curvature,
        x_ref=x_ref,
    )

    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        values = amplitude * 10.0**log_evolution

    return evaluate_parameter(values, x)


def double_power_law(
    x: FloatInput,
    *,
    amplitude: ParameterValue,
    low_slope: ParameterValue,
    high_slope: ParameterValue,
    x_ref: ParameterValue = 1.0,
) -> FloatArray:
    r"""Evaluate a smoothly transitioning double power-law relation.

    .. math::

       f(x) = a
       \frac{(x/x_0)^p}{(1+x/x_0)^{p-q}}.

    The relation approaches power laws with slopes ``low_slope``
    and ``high_slope`` below and above the reference scale.

    Args:
        x: Positive independent variable.
        amplitude: Overall normalization of the relation.
        low_slope: Power-law slope below the reference scale.
        high_slope: Power-law slope above the reference scale.
        x_ref: Positive transition scale.

    Returns:
        Double power-law parameter values evaluated at ``x``.

    Raises:
        ValueError: If the inputs or evaluated values are invalid.
    """
    x = evaluate_parameter(x, name="x", domain="positive")
    amplitude = evaluate_parameter(amplitude, x, name="amplitude")
    low_slope = evaluate_parameter(low_slope, x, name="low_slope")
    high_slope = evaluate_parameter(high_slope, x, name="high_slope")
    x_ref = evaluate_parameter(x_ref, x, name="x_ref", domain="positive")

    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        log_ratio = np.log(x) - np.log(x_ref)
        log_shape = low_slope * log_ratio - (low_slope - high_slope) * np.logaddexp(
            0.0, log_ratio
        )
        values = amplitude * np.exp(log_shape)

    return evaluate_parameter(values, x)


def phi_star_constant(
    z: FloatInput,
    *,
    phi_star: ParameterValue,
) -> FloatArray:
    r"""Return a constant Schechter normalization over redshift.

    This evaluates

    .. math::

       \phi_\star(z) = \phi_\star.

    Args:
        z: Redshift value or array-like of redshift values.
        phi_star: Constant Schechter normalization.

    Returns:
        Schechter normalization evaluated at ``z`` with the same shape as ``z``.
    """
    z_arr = validate_array(z, name="z")
    return evaluate_parameter(
        phi_star,
        z_arr,
        name="phi_star",
        domain="non_negative",
    )


def phi_star_linear_p(
    z: FloatInput,
    *,
    phi_0_star: ParameterValue,
    p: ParameterValue,
) -> FloatArray:
    r"""Return a Schechter normalization with density evolution.

    This evaluates

    .. math::

       \phi_\star(z) = \phi_{0,\star} 10^{0.4 p z}.

    Args:
        z: Redshift value or array-like of redshift values.
        phi_0_star: Schechter normalization at redshift zero.
        p: Density-evolution parameter.

    Returns:
        Redshift-dependent Schechter normalization evaluated at ``z``.
    """
    z_arr = validate_array(z, name="z")
    phi_0_star = evaluate_parameter(
        phi_0_star,
        z_arr,
        name="phi_0_star",
        domain="non_negative",
    )
    p = evaluate_parameter(p, z_arr, name="p")

    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        values = phi_0_star * 10.0 ** (0.4 * p * z_arr)

    return evaluate_parameter(
        values,
        z_arr,
        name="phi_star",
        domain="non_negative",
    )


def m_star_constant(
    z: FloatInput,
    *,
    m_star: ParameterValue,
) -> FloatArray:
    r"""Return a constant characteristic magnitude over redshift.

    This evaluates

    .. math::

       M_\star(z) = M_\star.

    Args:
        z: Redshift value or array-like of redshift values.
        m_star: Constant characteristic magnitude.

    Returns:
        Characteristic magnitude evaluated at ``z`` with the same shape as ``z``.
    """
    z_arr = validate_array(z, name="z")
    return evaluate_parameter(m_star, z_arr, name="m_star")


def m_star_linear_q(
    z: FloatInput,
    *,
    m_0_star: ParameterValue,
    q: ParameterValue,
    z_ref: ParameterValue = 0.1,
) -> FloatArray:
    r"""Return a characteristic magnitude with luminosity evolution.

    This evaluates

    .. math::

       M_\star(z) = M_{0,\star} - q (z - z_{\mathrm{ref}}).

    Args:
        z: Redshift value or array-like of redshift values.
        m_0_star: Characteristic magnitude at the reference redshift.
        q: Luminosity-evolution parameter.
        z_ref: Reference redshift.

    Returns:
        Redshift-dependent characteristic magnitude evaluated at ``z``.
    """
    z_arr = validate_array(z, name="z")
    m_0_star = evaluate_parameter(m_0_star, z_arr, name="m_0_star")
    q = evaluate_parameter(q, z_arr, name="q")
    z_ref = evaluate_parameter(z_ref, z_arr, name="z_ref")

    with np.errstate(over="ignore", invalid="ignore"):
        values = m_0_star - q * (z_arr - z_ref)

    return evaluate_parameter(values, z_arr, name="m_star")


def alpha_constant(
    z: FloatInput,
    *,
    alpha: ParameterValue,
) -> FloatArray:
    r"""Return a constant faint-end slope over redshift.

    This evaluates

    .. math::

       \alpha(z) = \alpha.

    Args:
        z: Redshift value or array-like of redshift values.
        alpha: Constant faint-end slope.

    Returns:
        Faint-end slope evaluated at ``z`` with the same shape as ``z``.
    """
    z_arr = validate_array(z, name="z")
    return evaluate_parameter(alpha, z_arr, name="alpha")


def alpha_linear(
    z: FloatInput,
    *,
    alpha_0: ParameterValue,
    alpha_1: ParameterValue,
    z_ref: ParameterValue = 0.1,
) -> FloatArray:
    r"""Return a faint-end slope that varies linearly with redshift.

    This evaluates

    .. math::

       \alpha(z) = \alpha_0 + \alpha_1 (z - z_{\mathrm{ref}}).

    Args:
        z: Redshift value or array-like of redshift values.
        alpha_0: Faint-end slope at the reference redshift.
        alpha_1: Linear redshift-evolution coefficient.
        z_ref: Reference redshift.

    Returns:
        Redshift-dependent faint-end slope evaluated at ``z``.
    """
    z_arr = validate_array(z, name="z")
    alpha_0 = evaluate_parameter(alpha_0, z_arr, name="alpha_0")
    alpha_1 = evaluate_parameter(alpha_1, z_arr, name="alpha_1")
    z_ref = evaluate_parameter(z_ref, z_arr, name="z_ref")

    with np.errstate(over="ignore", invalid="ignore"):
        values = alpha_0 + alpha_1 * (z_arr - z_ref)

    return evaluate_parameter(values, z_arr, name="alpha")


def get_parameter_model(
    model_name: str,
    registry: Mapping[str, ParameterModel],
    *,
    model_kind: str,
) -> ParameterModel:
    r"""Return a registered luminosity function parameter model.

    Args:
        model_name: Name of the requested parameter-evolution model.
        registry: Mapping from model names to parameter-evolution callables.
        model_kind: Human-readable parameter kind used in error messages.

    Returns:
        Registered parameter-evolution callable.

    Raises:
        ValueError: If ``model_name`` is not present in ``registry``.
    """
    try:
        return registry[model_name]
    except KeyError as exc:
        raise ValueError(
            f"Unknown {model_kind} '{model_name}'. Available models: {list(registry)}."
        ) from exc


def available_lf_parameter_models() -> dict[str, list[str]]:
    """Return available luminosity function parameter-evolution models.

    Returns:
        Dictionary mapping parameter names to sorted lists of registered model names.
    """
    return {
        "phi_star": sorted(PHI_STAR_MODELS),
        "m_star": sorted(M_STAR_MODELS),
        "alpha": sorted(ALPHA_MODELS),
    }


def _register_parameter_model(
    name: str,
    model: ParameterModel,
    registry: dict[str, ParameterModel],
    *,
    model_kind: str,
    overwrite: bool = False,
) -> None:
    """Register a luminosity function parameter-evolution model.

    Args:
        name: Name used to register the model.
        model: Callable parameter-evolution model.
        registry: Registry to update.
        model_kind: Human-readable parameter kind used in error messages.
        overwrite: If ``True``, replace an existing model with the same name.

    Raises:
        ValueError: If ``name`` is empty or already registered and
            ``overwrite=False``.
        TypeError: If ``model`` is not callable.
    """
    if not name:
        raise ValueError(f"{model_kind} model name cannot be empty.")

    if not callable(model):
        raise TypeError(f"{model_kind} model must be callable.")

    if name in registry and not overwrite:
        raise ValueError(
            f"{model_kind} model '{name}' is already registered. "
            "Use overwrite=True to replace it."
        )

    registry[name] = model


def register_phi_star_model(
    name: str,
    model: ParameterModel,
    *,
    overwrite: bool = False,
) -> None:
    """Register a ``phi_star`` evolution model.

    Args:
        name: Name used to register the model.
        model: Callable accepting redshift and returning ``phi_star(z)``.
        overwrite: If ``True``, replace an existing model with the same name.
    """
    _register_parameter_model(
        name,
        model,
        PHI_STAR_MODELS,
        model_kind="phi_star",
        overwrite=overwrite,
    )


def register_m_star_model(
    name: str,
    model: ParameterModel,
    *,
    overwrite: bool = False,
) -> None:
    """Register an ``M_star`` evolution model.

    Args:
        name: Name used to register the model.
        model: Callable accepting redshift and returning ``M_star(z)``.
        overwrite: If ``True``, replace an existing model with the same name.
    """
    _register_parameter_model(
        name,
        model,
        M_STAR_MODELS,
        model_kind="m_star",
        overwrite=overwrite,
    )


def register_alpha_model(
    name: str,
    model: ParameterModel,
    *,
    overwrite: bool = False,
) -> None:
    """Register an ``alpha`` evolution model.

    Args:
        name: Name used to register the model.
        model: Callable accepting redshift and returning ``alpha(z)``.
        overwrite: If ``True``, replace an existing model with the same name.
    """
    _register_parameter_model(
        name,
        model,
        ALPHA_MODELS,
        model_kind="alpha",
        overwrite=overwrite,
    )


def evaluate_parameter_model(
    x: FloatInput,
    *,
    model: str,
    **kwargs: ParameterValue,
) -> FloatArray:
    """Evaluate a named parameter-evolution model.

    Args:
        x: Independent variable.
        model: Evolution model name. Supported models are
            ``linear``, ``power_law``, ``log_linear``,
            ``exponential10``, ``quadratic``,
            ``exponential10_quadratic``, and ``double_power_law``.
        **kwargs: Parameters of the selected evolution model.

    Returns:
        Parameter values evaluated at ``x``.

    Raises:
        ValueError: If the model is unknown or its numerical
            inputs or outputs are invalid.
        TypeError: If the supplied model parameters are invalid.
    """
    models = {
        "linear": linear,
        "power_law": power_law,
        "log_linear": log_linear,
        "exponential10": exponential10,
        "quadratic": quadratic,
        "exponential10_quadratic": exponential10_quadratic,
        "double_power_law": double_power_law,
    }

    parameter_model = get_parameter_model(
        model,
        models,
        model_kind="parameter model",
    )

    return parameter_model(x, **kwargs)


def evaluate_lf_parameters(
    z: FloatInput,
    *,
    phi_model: str = "linear_p",
    phi_kwargs: Mapping[str, ParameterValue] | None = None,
    m_star_model: str = "linear_q",
    m_star_kwargs: Mapping[str, ParameterValue] | None = None,
    alpha_model: str = "constant",
    alpha_kwargs: Mapping[str, ParameterValue] | None = None,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    r"""Evaluate luminosity function parameters at redshift ``z``.

    Args:
        z: Redshift value or array-like of redshift values.
        phi_model: Registered evolution model used for ``phi_star``.
        phi_kwargs: Keyword arguments passed to the selected ``phi_star`` model.
        m_star_model: Registered evolution model used for ``M_star``.
        m_star_kwargs: Keyword arguments passed to the selected ``M_star`` model.
        alpha_model: Registered evolution model used for ``alpha``.
        alpha_kwargs: Keyword arguments passed to the selected ``alpha`` model.

    Returns:
        Tuple ``(phi_star, m_star, alpha)`` evaluated at ``z``.

    Raises:
        ValueError: If an unsupported parameter-evolution model is requested.
    """
    z_arr = validate_array(z, name="z")

    phi_kwargs_dict: dict[str, ParameterValue] = (
        {} if phi_kwargs is None else dict(phi_kwargs)
    )
    m_star_kwargs_dict: dict[str, ParameterValue] = (
        {} if m_star_kwargs is None else dict(m_star_kwargs)
    )
    alpha_kwargs_dict: dict[str, ParameterValue] = (
        {} if alpha_kwargs is None else dict(alpha_kwargs)
    )

    phi_fn = get_parameter_model(
        phi_model,
        PHI_STAR_MODELS,
        model_kind="phi_model",
    )
    m_star_fn = get_parameter_model(
        m_star_model,
        M_STAR_MODELS,
        model_kind="m_star_model",
    )
    alpha_fn = get_parameter_model(
        alpha_model,
        ALPHA_MODELS,
        model_kind="alpha_model",
    )

    phi_star = evaluate_parameter(
        phi_fn(z_arr, **phi_kwargs_dict),
        z_arr,
        name="phi_star",
        domain="non_negative",
    )
    m_star = evaluate_parameter(
        m_star_fn(z_arr, **m_star_kwargs_dict),
        z_arr,
        name="m_star",
    )
    alpha = evaluate_parameter(
        alpha_fn(z_arr, **alpha_kwargs_dict),
        z_arr,
        name="alpha",
    )

    return phi_star, m_star, alpha


PHI_STAR_MODELS: dict[str, ParameterModel] = {
    "constant": phi_star_constant,
    "linear_p": phi_star_linear_p,
}

M_STAR_MODELS: dict[str, ParameterModel] = {
    "constant": m_star_constant,
    "linear_q": m_star_linear_q,
}

ALPHA_MODELS: dict[str, ParameterModel] = {
    "constant": alpha_constant,
    "linear": alpha_linear,
}
