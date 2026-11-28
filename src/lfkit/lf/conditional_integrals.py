"""Conditional luminosity function integration utilities.

This module provides numerical helpers for conditional luminosity functions of
the form ``Phi(M | x_1, x_2, ...)``, where ``M`` is absolute magnitude and the
``x_i`` are external conditioning variables.

The conditioning variables are intentionally generic. They may represent halo
mass, redshift, environment, galaxy type, richness, stellar mass, or any other
quantities. This module does not implement HOD or halo-model machinery.

The goal is to support conditional luminosity function evaluation and
integration while keeping halo model calculations outside LFKit.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import Any

import numpy as np

from lfkit.utils.integrators import integrate_between_variable_bounds
from lfkit.utils.types import (
    ConditionalParameter,
    FloatArray,
    FloatInput,
)
from lfkit.utils.validators import validate_array

__all__ = [
    "conditional_number_density",
    "conditional_weighted_density",
    "evaluate_conditional_luminosity_function",
    "integrate_conditional_luminosity_function",
    "integrate_weighted_conditional_luminosity_function",
]


def _validate_conditions(conditions: tuple[FloatInput, ...]) -> tuple[FloatArray, ...]:
    """Return validated conditioning-variable arrays."""
    if not conditions:
        raise ValueError("At least one conditioning variable is required.")

    return tuple(
        validate_array(condition, name=f"condition_{i}")
        for i, condition in enumerate(conditions)
    )


def _evaluate_weight(
    weight: ConditionalParameter,
    absolute_mag: FloatArray,
    *conditions: FloatArray,
    weight_kwargs: Mapping[str, Any] | None = None,
) -> FloatArray:
    """Evaluate finite weights for a conditional galaxy population.

    Args:
        weight: Numerical weight or callable accepting absolute magnitude
            and conditioning variables.
        absolute_mag: Absolute magnitude values.
        *conditions: Conditioning-variable values.
        weight_kwargs: Optional keyword arguments for the weight callable.

    Returns:
        Finite numerical weights, which may be positive, negative, or zero.

    Raises:
        TypeError: If weight_kwargs is not a mapping or keyword arguments
            are supplied for a numerical weight.
        ValueError: If the evaluated weights are non-finite.
    """
    if weight_kwargs is not None and not isinstance(weight_kwargs, Mapping):
        raise TypeError("weight_kwargs must be a mapping or None.")

    if callable(weight):
        values = weight(
            absolute_mag,
            *conditions,
            **(weight_kwargs or {}),
        )
    else:
        if weight_kwargs:
            raise TypeError("weight_kwargs requires a callable weight.")
        values = weight

    weight_arr = np.asarray(values, dtype=np.float64)

    if not np.all(np.isfinite(weight_arr)):
        raise ValueError("weight returned NaN or infinite values.")

    return weight_arr


def evaluate_conditional_luminosity_function(
    absolute_mag: FloatInput,
    *conditions: FloatInput,
    conditional_lf: Callable[..., Any],
    conditional_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    """Evaluate a conditional luminosity function.

    Args:
        absolute_mag: Absolute magnitude values.
        *conditions: Values of one or more conditioning variables.
        conditional_lf: Callable returning ``Phi(M | x_1, x_2, ...)`` for
            absolute magnitude ``M`` and the supplied conditioning variables.
        conditional_lf_kwargs: Optional dictionary of conditional LF model
            parameters.

    Returns:
        Conditional luminosity function values evaluated at the requested
        absolute magnitudes and conditioning values.

    Raises:
        ValueError: If no conditioning variables are supplied, if the inputs
            contain non-finite values, or if the evaluated conditional luminosity
            function contains non-finite or negative values.
    """
    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")
    condition_arrays = _validate_conditions(conditions)

    phi = np.asarray(
        conditional_lf(
            absolute_mag_arr,
            *condition_arrays,
            **(conditional_lf_kwargs or {}),
        ),
        dtype=float,
    )

    if not np.all(np.isfinite(phi)):
        raise ValueError("conditional_lf returned NaN or infinite values.")

    if np.any(phi < 0.0):
        raise ValueError(
            "conditional_lf returned negative values, which are not allowed."
        )

    return np.asarray(phi, dtype=np.float64)


def integrate_conditional_luminosity_function(
    absolute_mag: FloatInput,
    *conditions: FloatInput,
    conditional_lf: Callable[..., Any],
    axis: int = -1,
    conditional_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    """Integrate a conditional luminosity function over absolute magnitude.

    Args:
        absolute_mag: Absolute magnitude grid.
        *conditions: Values of one or more conditioning variables.
        conditional_lf: Callable returning ``Phi(M | x_1, x_2, ...)`` for
            absolute magnitude ``M`` and the supplied conditioning variables.
        axis: Axis corresponding to the absolute magnitude grid.
        conditional_lf_kwargs: Optional dictionary of conditional LF model
            parameters.

    Returns:
        Conditional luminosity function integrated over absolute magnitude.

    Raises:
        ValueError: If no conditioning variables are supplied, if the inputs
            contain non-finite values, or if the evaluated conditional luminosity
            function contains non-finite or negative values.
    """
    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")

    phi = evaluate_conditional_luminosity_function(
        absolute_mag_arr,
        *conditions,
        conditional_lf=conditional_lf,
        **(
            {"conditional_lf_kwargs": conditional_lf_kwargs}
            if conditional_lf_kwargs is not None
            else {}
        ),
    )

    return np.asarray(
        np.trapezoid(phi, x=absolute_mag_arr, axis=axis),
        dtype=np.float64,
    )


def integrate_weighted_conditional_luminosity_function(
    absolute_mag: FloatInput,
    *conditions: FloatInput,
    conditional_lf: Callable[..., Any],
    weight: ConditionalParameter,
    weight_kwargs: Mapping[str, Any] | None = None,
    axis: int = -1,
    conditional_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    """Integrate a weighted conditional luminosity function.

    Args:
        absolute_mag: Absolute magnitude grid.
        *conditions: Values of one or more conditioning variables.
        conditional_lf: Callable returning ``Phi(M | x_1, x_2, ...)`` for
            absolute magnitude ``M`` and the supplied conditioning variables.
        weight: Numerical weight or callable returning weights for absolute
            magnitude and the supplied conditioning variables. Values must
            be finite and broadcastable to the conditional LF values.
        weight_kwargs: Optional keyword arguments for the weight callable.
        axis: Axis corresponding to the absolute magnitude grid.
        conditional_lf_kwargs: Optional dictionary of conditional LF model
            parameters.

    Returns:
        Weighted conditional luminosity function integrated over absolute
        magnitude.

    Raises:
        ValueError: If no conditioning variables are supplied, if the inputs
            contain non-finite values, if the evaluated conditional luminosity
            function contains non-finite or negative values, or if the weights
            contain non-finite values.
    """
    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")
    condition_arrays = _validate_conditions(conditions)

    phi = evaluate_conditional_luminosity_function(
        absolute_mag_arr,
        *condition_arrays,
        conditional_lf=conditional_lf,
        **(
            {"conditional_lf_kwargs": conditional_lf_kwargs}
            if conditional_lf_kwargs is not None
            else {}
        ),
    )

    weight_arr = _evaluate_weight(
        weight,
        absolute_mag_arr,
        *condition_arrays,
        weight_kwargs=weight_kwargs,
    )

    weighted_phi = np.asarray(weight_arr * phi, dtype=float)

    return np.asarray(
        np.trapezoid(weighted_phi, x=absolute_mag_arr, axis=axis),
        dtype=np.float64,
    )


def conditional_number_density(
    *conditions: FloatInput,
    conditional_lf: Callable[..., Any],
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    conditional_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    """Compute the number density of a conditional galaxy population.

    The number density is the integral of the conditional luminosity
    function between the bright and faint absolute magnitude limits.

    Args:
        *conditions: Values of one or more conditioning variables.
        conditional_lf: Conditional luminosity function model.
        m_bright: Bright absolute magnitude limit.
        m_faint: Faint absolute magnitude limit.
        n_m: Number of magnitude integration points.
        conditional_lf_kwargs: Optional conditional LF model parameters.

    Returns:
        Conditional number density with the broadcast shape of the
        conditioning variables and magnitude limits. Empty magnitude
        intervals return zero.

    Raises:
        ValueError: If conditioning variables, magnitude limits, or
            luminosity function values are invalid.
    """
    condition_arrays = _validate_conditions(conditions)

    def integrand(
        absolute_mag: FloatArray,
        *coordinates: FloatArray,
    ) -> FloatArray:
        return evaluate_conditional_luminosity_function(
            absolute_mag,
            *coordinates,
            conditional_lf=conditional_lf,
            conditional_lf_kwargs=conditional_lf_kwargs,
        )

    return integrate_between_variable_bounds(
        *condition_arrays,
        lower=m_bright,
        upper=m_faint,
        integrand_fn=integrand,
        n_grid=n_m,
        y_name="condition_0",
        lower_name="m_bright",
        upper_name="m_faint",
        n_grid_name="n_m",
    )


def conditional_weighted_density(
    *conditions: FloatInput,
    conditional_lf: Callable[..., Any],
    weight: ConditionalParameter,
    weight_kwargs: Mapping[str, Any] | None = None,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    conditional_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    """Compute the weighted density of a conditional galaxy population.

    The weighted density is the integral of the conditional luminosity
    function multiplied by a weight between the bright and faint
    absolute magnitude limits.

    Args:
        *conditions: Values of one or more conditioning variables.
        conditional_lf: Conditional luminosity function model.
        weight: Numerical weight or callable accepting absolute magnitude
            and conditioning variables. Values must be finite and broadcastable
            to the magnitude integration grid.
        weight_kwargs: Optional keyword arguments for the weight callable.
        m_bright: Bright absolute magnitude limit.
        m_faint: Faint absolute magnitude limit.
        n_m: Number of magnitude integration points.
        conditional_lf_kwargs: Optional conditional LF model parameters.

    Returns:
        Conditional weighted density with the broadcast shape of the
        conditioning variables and magnitude limits. Empty magnitude
        intervals return zero.

    Raises:
        ValueError: If conditioning variables, magnitude limits,
            luminosity function values, or weights are invalid.
    """
    condition_arrays = _validate_conditions(conditions)

    def integrand(
        absolute_mag: FloatArray,
        *coordinates: FloatArray,
    ) -> FloatArray:
        phi = evaluate_conditional_luminosity_function(
            absolute_mag,
            *coordinates,
            conditional_lf=conditional_lf,
            conditional_lf_kwargs=conditional_lf_kwargs,
        )

        weight_arr = _evaluate_weight(
            weight,
            absolute_mag,
            *coordinates,
            weight_kwargs=weight_kwargs,
        )

        return np.asarray(phi * weight_arr, dtype=np.float64)

    return integrate_between_variable_bounds(
        *condition_arrays,
        lower=m_bright,
        upper=m_faint,
        integrand_fn=integrand,
        n_grid=n_m,
        y_name="condition_0",
        lower_name="m_bright",
        upper_name="m_faint",
        n_grid_name="n_m",
    )
