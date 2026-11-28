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

from collections.abc import Callable
from typing import Any

import numpy as np

from lfkit.utils.integrators import integrate_between_variable_bounds
from lfkit.utils.types import FloatArray, FloatInput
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
    weight: Callable[..., Any],
    axis: int = -1,
    conditional_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    """Integrate a weighted conditional luminosity function.

    Args:
        absolute_mag: Absolute magnitude grid.
        *conditions: Values of one or more conditioning variables.
        conditional_lf: Callable returning ``Phi(M | x_1, x_2, ...)`` for
            absolute magnitude ``M`` and the supplied conditioning variables.
        weight: Callable returning weights ``w(M, x_1, x_2, ...)`` for absolute
            magnitude ``M`` and the supplied conditioning variables.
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

    weight_arr = np.asarray(
        weight(absolute_mag_arr, *condition_arrays),
        dtype=float,
    )

    if not np.all(np.isfinite(weight_arr)):
        raise ValueError("weight returned NaN or infinite values.")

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
    weight: Callable[..., Any],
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
        weight: Weight function of absolute magnitude and conditioning
            variables.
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

        weight_arr = np.asarray(
            weight(absolute_mag, *coordinates),
            dtype=float,
        )

        if not np.all(np.isfinite(weight_arr)):
            raise ValueError("weight returned NaN or infinite values.")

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
