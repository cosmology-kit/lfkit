"""Non-parametric luminosity functions in magnitude and conditioning coordinates."""

from __future__ import annotations

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from lfkit.utils.types import FloatArray, FloatInput, ParameterValue
from lfkit.utils.validators import (
    validate_2d_binned_grid,
    validate_2d_tabulated_grid,
    validate_array,
    validate_binned_grid,
    validate_tabulated_grid,
)

__all__ = [
    "binned_lf",
    "conditional_binned_lf",
    "conditional_tabulated_lf",
    "tabulated_lf",
]


def tabulated_lf(
    absolute_mag: FloatInput,
    *,
    magnitude_grid: ParameterValue,
    phi_grid: ParameterValue,
    fill_value: float = 0.0,
    log_phi: bool = False,
) -> FloatArray:
    r"""Return a luminosity function interpolated from tabulated values.

    This evaluates a non-parametric luminosity function by interpolating
    tabulated values,

    .. math::

        \phi(M_i) = \phi_i,

    where ``magnitude_grid`` contains the sampled absolute magnitudes
    :math:`M_i` and ``phi_grid`` contains the corresponding luminosity function
    values :math:`\phi_i`.

    For magnitudes between tabulated points, this function performs linear
    interpolation,

    .. math::

        \phi(M) =
        \mathrm{interp}\left(M; \{M_i\}, \{\phi_i\}\right).

    If ``log_phi`` is True, interpolation is instead performed in
    :math:`\log_{10}\phi`,

    .. math::

        \log_{10}\phi(M) =
        \mathrm{interp}\left(
        M; \{M_i\}, \{\log_{10}\phi_i\}
        \right),

    and the result is transformed back to linear space. Logarithmic
    interpolation is often better for luminosity functions because LF values
    can vary by many orders of magnitude across the magnitude range.

    This model is useful when the luminosity function is known from a table,
    simulation, external fit, or observational measurement and no analytic
    Schechter-like form should be imposed. It gives a continuous interpolated representation of
    the tabulated curve, but it does not extrapolate beyond the supplied
    magnitude range. Values outside the table are set to ``fill_value``.

    Args:
        absolute_mag: Absolute magnitude value(s) where the luminosity function
            should be evaluated.
        magnitude_grid: One-dimensional strictly increasing grid of absolute
            magnitudes where the LF is tabulated.
        phi_grid: One-dimensional array of non-negative LF values evaluated at
            ``magnitude_grid``.
        fill_value: Value returned outside the tabulated magnitude range.
        log_phi: If True, interpolate in ``log10(phi)`` instead of directly in
            ``phi``.

    Returns:
        NumPy array containing the interpolated luminosity function evaluated
        at ``absolute_mag``.

    Raises:
        ValueError: If the magnitude grid is not one-dimensional, if the grid
            is not strictly increasing, if the grid and value arrays have
            inconsistent lengths, if any LF value is negative, if
            ``fill_value`` is not finite, or if ``log_phi`` is True and any
            tabulated LF value is not positive.
    """
    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")
    magnitude_grid_arr, phi_grid_arr = validate_tabulated_grid(
        magnitude_grid,
        phi_grid,
        coordinate_name="magnitude_grid",
        values_name="phi_grid",
        positive_values=log_phi,
    )

    if not np.isfinite(fill_value):
        raise ValueError("fill_value must be finite.")

    if log_phi:
        log_phi_grid = np.log10(phi_grid_arr)

        if fill_value > 0.0:
            log_fill_value = np.log10(fill_value)
        elif fill_value == 0.0:
            log_fill_value = -np.inf
        else:
            raise ValueError("fill_value must be non-negative.")

        interpolated = np.interp(
            absolute_mag_arr,
            magnitude_grid_arr,
            log_phi_grid,
            left=log_fill_value,
            right=log_fill_value,
        )
        phi = 10.0**interpolated
        phi = np.where(np.isfinite(phi), phi, fill_value)
    else:
        if fill_value < 0.0:
            raise ValueError("fill_value must be non-negative.")

        phi = np.interp(
            absolute_mag_arr,
            magnitude_grid_arr,
            phi_grid_arr,
            left=fill_value,
            right=fill_value,
        )

    return np.asarray(phi, dtype=float)


def binned_lf(
    absolute_mag: FloatInput,
    *,
    magnitude_bin_edges: ParameterValue,
    phi_bin_values: ParameterValue,
    fill_value: float = 0.0,
) -> FloatArray:
    r"""Return a piecewise constant binned luminosity function.

    This evaluates a non-parametric luminosity function defined by constant
    values inside absolute magnitude bins. If the bin edges are

    .. math::

        M_0 < M_1 < \cdots < M_N,

    and the supplied bin values are :math:`\phi_j`, then

    .. math::

        \phi(M) = \phi_j
        \quad \mathrm{for} \quad
        M_j \le M < M_{j+1}.

    All bins are left-inclusive and right-exclusive. The final edge is
    excluded. Values outside the supplied bin range are set to ``fill_value``.

    This representation is closest to how many observational luminosity
    functions are reported: as measurements in finite magnitude bins. Unlike
    ``tabulated_lf``, this function does not smooth or interpolate between
    measurements. It preserves the step-like structure of the binned estimate.

    This is useful when the bin values themselves are the model parameters,
    when one wants a deliberately non-parametric LF, or when interpolation
    between bins would imply more information than the data actually provide.

    Args:
        absolute_mag: Absolute magnitude value(s) where the luminosity function
            should be evaluated.
        magnitude_bin_edges: One-dimensional strictly increasing absolute
            magnitude bin edges. This array must have one more element than
            ``phi_bin_values``.
        phi_bin_values: One-dimensional array of non-negative LF values inside
            each magnitude bin.
        fill_value: Value returned outside the supplied magnitude bin range.

    Returns:
        NumPy array containing the binned luminosity function evaluated at
        ``absolute_mag``.

    Raises:
        ValueError: If the bin edges or bin values are not one-dimensional, if
            the number of edges is not one larger than the number of values, if
            the edges are not strictly increasing, if any LF value is negative,
            or if ``fill_value`` is not finite and non-negative.
    """
    absolute_mag_arr = validate_array(absolute_mag, name="absolute_mag")
    edges, values = validate_binned_grid(
        magnitude_bin_edges,
        phi_bin_values,
        edges_name="magnitude_bin_edges",
        values_name="phi_bin_values",
    )

    if not np.isfinite(fill_value):
        raise ValueError("fill_value must be finite.")

    if fill_value < 0.0:
        raise ValueError("fill_value must be non-negative.")

    indices = np.searchsorted(edges, absolute_mag_arr, side="right") - 1
    valid = (indices >= 0) & (indices < values.size)

    phi = np.full(absolute_mag_arr.shape, fill_value, dtype=float)
    phi[valid] = values[indices[valid]]

    return np.asarray(phi, dtype=float)


def conditional_tabulated_lf(
    absolute_mag: FloatInput,
    condition: FloatInput,
    *,
    magnitude_grid: ParameterValue,
    condition_grid: ParameterValue,
    phi_grid: ParameterValue,
    fill_value: float = 0.0,
    log_phi: bool = False,
) -> FloatArray:
    r"""Evaluate a luminosity function tabulated over magnitude and a condition.

    The supplied table represents

    .. math::

        \\phi(M_i, c_j) = \\phi_{ji},

    where the conditioning coordinate may represent redshift, halo mass,
    comoving distance, or another physical quantity.

    Bilinear interpolation provides a continuous representation within
    the supplied grid without assuming an analytic luminosity function
    or parameter evolution model.

    When ``log_phi`` is True, interpolation is performed in
    :math:`\\log_{10}\\phi`. Values outside either coordinate range
    are set to ``fill_value``.

    Args:
        absolute_mag: Absolute magnitudes at which to evaluate the LF.
        condition: Conditioning coordinates broadcastable with absolute_mag.
        magnitude_grid: Strictly increasing one-dimensional magnitude grid.
        condition_grid: Strictly increasing one-dimensional conditioning grid.
        phi_grid: LF values with shape
            ``(condition_grid.size, magnitude_grid.size)``.
        fill_value: Non-negative LF value outside the supplied grid.
        log_phi: Whether to interpolate in logarithmic LF values.

    Returns:
        Interpolated LF values with the broadcast shape of the inputs.

    Raises:
        ValueError: If the coordinates, table, or fill value are invalid,
            or logarithmic interpolation is requested with non-positive
            LF values.
    """
    magnitude, coordinate = np.broadcast_arrays(
        validate_array(absolute_mag, name="absolute_mag"),
        validate_array(condition, name="condition"),
    )

    magnitudes, conditions, values = validate_2d_tabulated_grid(
        magnitude_grid,
        condition_grid,
        phi_grid,
        x_name="magnitude_grid",
        y_name="condition_grid",
        values_name="phi_grid",
        positive_values=log_phi,
    )

    if not np.isfinite(fill_value):
        raise ValueError("fill_value must be finite.")

    if fill_value < 0.0:
        raise ValueError("fill_value must be non-negative.")

    if log_phi:
        values = np.log10(values)
        outside_value = np.log10(fill_value) if fill_value > 0.0 else -np.inf
    else:
        outside_value = fill_value

    interpolator = RegularGridInterpolator(
        (conditions, magnitudes),
        values,
        method="linear",
        bounds_error=False,
        fill_value=outside_value,
    )

    points = np.stack((coordinate, magnitude), axis=-1)
    result = interpolator(points).reshape(magnitude.shape)

    if log_phi:
        result = 10.0**result

    return np.asarray(result, dtype=float)


def conditional_binned_lf(
    absolute_mag: FloatInput,
    condition: FloatInput,
    *,
    magnitude_bin_edges: ParameterValue,
    condition_bin_edges: ParameterValue,
    phi_bin_values: ParameterValue,
    fill_value: float = 0.0,
) -> FloatArray:
    r"""Evaluate a luminosity function defined in magnitude and condition bins.

    The supplied bin values define a piecewise constant luminosity function,

    .. math::

        \\phi(M,c) = \\phi_{ji},

    for

    .. math::

        M_i \\le M < M_{i+1},
        \\qquad
        c_j \\le c < c_{j+1}.

    This representation preserves independent measurements or model
    parameters in each bin without imposing interpolation structure.

    All bins are left-inclusive and right-exclusive. The final edge
    of each coordinate is excluded.

    Args:
        absolute_mag: Absolute magnitudes at which to evaluate the LF.
        condition: Conditioning coordinates broadcastable with absolute_mag.
        magnitude_bin_edges: Strictly increasing magnitude bin edges.
        condition_bin_edges: Strictly increasing conditioning bin edges.
        phi_bin_values: LF values with shape
            ``(condition_bin_edges.size - 1,
            magnitude_bin_edges.size - 1)``.
        fill_value: Non-negative LF value outside the supplied bins.

    Returns:
        Piecewise constant LF values with the broadcast shape of the inputs.

    Raises:
        ValueError: If the coordinates, bin edges, bin values, or fill
            value are invalid.
    """
    magnitude, coordinate = np.broadcast_arrays(
        validate_array(absolute_mag, name="absolute_mag"),
        validate_array(condition, name="condition"),
    )

    mag_edges, condition_edges, values = validate_2d_binned_grid(
        magnitude_bin_edges,
        condition_bin_edges,
        phi_bin_values,
        x_edges_name="magnitude_bin_edges",
        y_edges_name="condition_bin_edges",
        values_name="phi_bin_values",
    )

    if not np.isfinite(fill_value):
        raise ValueError("fill_value must be finite.")

    if fill_value < 0.0:
        raise ValueError("fill_value must be non-negative.")

    mag_indices = np.searchsorted(mag_edges, magnitude, side="right") - 1

    condition_indices = np.searchsorted(condition_edges, coordinate, side="right") - 1

    valid = (
        (mag_indices >= 0)
        & (mag_indices < mag_edges.size - 1)
        & (condition_indices >= 0)
        & (condition_indices < condition_edges.size - 1)
    )

    result = np.full(magnitude.shape, fill_value, dtype=float)
    result[valid] = values[
        condition_indices[valid],
        mag_indices[valid],
    ]

    return np.asarray(result, dtype=float)
