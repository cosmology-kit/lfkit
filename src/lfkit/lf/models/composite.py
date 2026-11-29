"""Composite luminosity function models."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from typing import Any

import numpy as np

from lfkit.utils.types import FloatArray, FloatInput
from lfkit.utils.validators import validate_array

__all__ = [
    "additive_lf",
]


def additive_lf(
    absolute_mag: FloatInput,
    *lf_components: (
        Callable[..., FloatArray] | tuple[Callable[..., FloatArray], Mapping[str, Any]]
    ),
    components: Sequence[
        Callable[..., FloatArray] | tuple[Callable[..., FloatArray], Mapping[str, Any]]
    ]
    | None = None,
) -> FloatArray:
    """Return the sum of independently modelled luminosity functions.

    Each component may describe a distinct galaxy population with its
    own functional form and parameters.

    Args:
        absolute_mag: Absolute magnitude value(s).
        *lf_components: Luminosity function callables or callable-parameter
            pairs supplied positionally.
        components: Alternative keyword-based sequence of components.

    Returns:
        Summed luminosity function values.

    Raises:
        ValueError: If components are missing, ambiguous, nonfinite,
            negative, or have incompatible shapes.
        TypeError: If a component specification is invalid.
    """
    absolute_mag_arr = validate_array(
        absolute_mag,
        name="absolute_mag",
    )

    if components is not None:
        if lf_components:
            raise ValueError(
                "Supply components either positionally or by keyword, not both."
            )

        if not isinstance(components, Sequence) or isinstance(components, (str, bytes)):
            raise TypeError("components must be a sequence.")

        lf_components = tuple(components)

    if not lf_components:
        raise ValueError("At least one luminosity function component is required.")

    phi = np.zeros_like(absolute_mag_arr, dtype=float)

    for i, component in enumerate(lf_components):
        if callable(component):
            values = component(absolute_mag_arr)
        elif (
            isinstance(component, tuple)
            and len(component) == 2
            and callable(component[0])
            and isinstance(component[1], Mapping)
        ):
            model, parameters = component
            values = model(absolute_mag_arr, **parameters)
        else:
            raise TypeError(
                f"Component {i} must be a callable or a callable-parameter pair."
            )

        values = validate_array(values, name=f"component_{i}")

        if np.any(values < 0.0):
            raise ValueError(f"Component {i} returned negative values.")

        phi = phi + values

    return validate_array(phi, name="total_lf")
