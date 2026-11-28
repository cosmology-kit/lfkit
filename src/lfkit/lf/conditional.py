"""Conditional luminosity function model utilities.

This module provides generic conditional wrappers around LFKit luminosity
function models.

A conditional luminosity function has the form ``Phi(M | x_1, x_2, ...)``,
where ``M`` is absolute magnitude and the ``x_i`` are external conditioning
variables. Model parameters may be constant or depend on the supplied
conditioning variables through named evolution models or custom callables.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from functools import wraps
from typing import Any

import numpy as np

from lfkit.parameters import evaluate_parameter_model
from lfkit.utils.types import FloatArray, FloatInput
from lfkit.utils.validators import validate_array


def conditionalize_lf_model(
    lf_model: Callable[..., FloatArray],
) -> Callable[..., FloatArray]:
    """Return a conditional version of a luminosity function model.

    The conditional luminosity function describes the magnitude distribution
    of a galaxy population at specified conditioning variables, such as
    redshift, halo mass, or star formation rate.

    Model parameters may be supplied as numerical values, arrays, named
    evolution model dictionaries, or custom callables. Named evolution models
    depend on one conditioning variable, while custom callables may depend
    on multiple conditioning variables.

    Evolution model dictionaries contain a ``model`` name and the parameters
    of the selected evolution model. Other keyword arguments retain their
    original meaning in the luminosity function model.

    Args:
        lf_model: Luminosity function model to wrap.

    Returns:
        Conditional luminosity function model with signature
        ``conditional_model(absolute_mag, *conditions, **kwargs)``.
    """

    @wraps(lf_model)
    def conditional_model(
        absolute_mag: FloatInput,
        *conditions: FloatInput,
        **kwargs: Any,
    ) -> FloatArray:
        absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")
        condition_arrays = _validate_conditions(conditions)

        evaluated_kwargs: dict[str, Any] = {}
        for name, value in kwargs.items():
            if isinstance(value, Mapping) and "model" in value:
                if len(condition_arrays) != 1:
                    raise ValueError(
                        "Declarative parameter models require exactly "
                        "one conditioning variable."
                    )

                evaluated_kwargs[name] = evaluate_parameter_model(
                    condition_arrays[0],
                    **value,
                )
            elif callable(value):
                evaluated_kwargs[name] = validate_array(
                    value(*condition_arrays),
                    name=name,
                )
            else:
                evaluated_kwargs[name] = value

        phi = lf_model(absolute_mag_arr, **evaluated_kwargs)
        return _validate_lf_output(phi, name=lf_model.__name__)

    return conditional_model


def _validate_conditions(conditions: tuple[FloatInput, ...]) -> tuple[FloatArray, ...]:
    """Return validated conditioning variable arrays.

    Args:
        conditions: Conditioning variable values.

    Returns:
        Validated conditioning variable arrays.

    Raises:
        ValueError: If no conditioning variables are supplied.
    """
    if not conditions:
        raise ValueError("At least one conditioning variable is required.")

    return tuple(
        validate_array(condition, name=f"condition_{i}")
        for i, condition in enumerate(conditions)
    )


def _validate_lf_output(
    phi: FloatInput,
    *,
    name: str,
) -> FloatArray:
    """Validate luminosity function model output.

    Args:
        phi: Luminosity function values returned by a model.
        name: Model name used in validation errors.

    Returns:
        Validated luminosity function values as a float array.

    Raises:
        ValueError: If any luminosity function value is negative.
    """
    phi_arr = validate_array(phi, name=name)

    if np.any(phi_arr < 0.0):
        raise ValueError(f"{name} returned negative values, which are not allowed.")

    return np.asarray(phi_arr, dtype=np.float64)


__all__ = ["conditionalize_lf_model"]
