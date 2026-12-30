"""Conditional luminosity function model utilities.

This module provides generic conditional wrappers around LFKit luminosity
function models.

A conditional luminosity function has the form ``Phi(M | x_1, x_2, ...)``,
where ``M`` is absolute magnitude and the ``x_i`` are external conditioning
variables. Model parameters may be constant or depend on the supplied
conditioning variables through named evolution models or custom callables.
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import wraps
from typing import Any

import numpy as np

from lfkit.parameters import evaluate_parameter_model
from lfkit.utils.types import FloatArray, FloatInput, LuminosityFunction
from lfkit.utils.validators import validate_array


def make_conditional_lf(
    lf_model: LuminosityFunction,
) -> LuminosityFunction:
    """Return a conditional version of a luminosity function model.

    The conditional luminosity function describes the magnitude distribution
    of a galaxy population at specified conditioning variables, such as
    redshift, halo mass, or star formation rate.

    Model parameters may be supplied as numerical values, arrays, named
    evolution model dictionaries, or custom callables. Named evolution models
    depend on one conditioning variable, while custom callables may depend
    on multiple conditioning variables.

    Evolution model dictionaries contain a ``model`` name and the parameters
    of the selected evolution model. Composite luminosity functions may
    supply independent evolution specifications for each component through
    the ``components`` keyword. Other keyword arguments retain their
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

        evaluated_kwargs = _evaluate_model_kwargs(
            kwargs,
            condition_arrays,
        )

        if "components" in evaluated_kwargs:
            evaluated_kwargs["components"] = _evaluate_components(
                evaluated_kwargs["components"],
                condition_arrays,
            )

        phi = lf_model(absolute_mag_arr, **evaluated_kwargs)
        return _validate_lf_output(phi, name=lf_model.__name__)

    conditional_model._lfkit_conditional = True
    return conditional_model


def _evaluate_model_kwargs(
    parameters: Mapping[str, Any],
    conditions: tuple[FloatArray, ...],
) -> dict[str, Any]:
    """Resolve condition-dependent luminosity function parameters.

    Args:
        parameters: Model parameters and evolution specifications.
        conditions: Validated conditioning variables.

    Returns:
        Model parameters evaluated at the supplied conditions.

    Raises:
        ValueError: If a named evolution model receives more than one
            conditioning variable.
    """
    evaluated: dict[str, Any] = {}

    for name, value in parameters.items():
        if name == "base_lf":
            evaluated[name] = value
        elif isinstance(value, Mapping) and "model" in value:
            if len(conditions) != 1:
                raise ValueError(
                    "Declarative parameter models require exactly "
                    "one conditioning variable."
                )

            evaluated[name] = evaluate_parameter_model(
                conditions[0],
                **value,
            )
        elif callable(value):
            evaluated[name] = validate_array(
                value(*conditions),
                name=name,
            )
        else:
            evaluated[name] = value

    return evaluated


def _evaluate_components(
    components: Any,
    conditions: tuple[FloatArray, ...],
) -> Any:
    """Resolve condition-dependent parameters of composite populations.

    Args:
        components: Composite luminosity function components.
        conditions: Validated conditioning variables.

    Returns:
        Components with their model parameters evaluated at the
        supplied conditions.
    """
    if not isinstance(components, (list, tuple)):
        return components

    evaluated = []

    for component in components:
        if (
            isinstance(component, tuple)
            and len(component) == 2
            and callable(component[0])
            and isinstance(component[1], Mapping)
        ):
            model, parameters = component

            evaluated.append(
                (
                    model,
                    _evaluate_model_kwargs(parameters, conditions),
                )
            )
        else:
            evaluated.append(component)

    return tuple(evaluated)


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


__all__ = ["make_conditional_lf"]
