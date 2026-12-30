r"""Luminosity function redshift density utilities.

This module provides helpers for converting a luminosity function callable into
a redshift density curve.

The core operation integrates the luminosity function over the observable
absolute magnitude range implied by an apparent magnitude limit,

.. math::

   n_{\mathrm{LF}}(z) =
   \int_{M_{\mathrm{bright}}}^{M_{\mathrm{lim}}(z)}
   \phi(M, z)\,dM.

A second helper multiplies this integrated number density by a user supplied
redshift or volume weight. Distance and volume quantities may be supplied
as numerical values, arrays, or callables, keeping the interface independent
of any cosmology backend.

Magnitude corrections may be supplied as scalars, arrays, or callables
evaluated on the same redshift grid.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from lfkit.lf.integrals import integrated_number_density
from lfkit.utils.evaluators import evaluate_parameter
from lfkit.utils.types import (
    ConditionalParameter,
    FloatArray,
    FloatInput,
    LuminosityFunction,
)
from lfkit.utils.validators import validate_array

__all__ = [
    "lf_weighted_redshift_density",
]


def lf_weighted_redshift_density(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_lim: float,
    m_bright: float,
    n_m: int = 512,
    luminosity_distance_mpc: ConditionalParameter,
    luminosity_distance_kwargs: dict[str, Any] | None = None,
    volume_weight: ConditionalParameter,
    volume_weight_kwargs: dict[str, Any] | None = None,
    h: float | None = None,
    k_correction: ConditionalParameter | None = None,
    k_correction_kwargs: dict[str, Any] | None = None,
    e_correction: ConditionalParameter | None = None,
    e_correction_kwargs: dict[str, Any] | None = None,
    normalize: bool = True,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return an LF-weighted redshift-density curve.

    This computes

    .. math::

        n(z) \propto W(z)
        \int_{M_{\mathrm{bright}}}^{M_{\mathrm{lim}}(z)}
        \phi(M, z)\,dM,

    where ``W(z)`` is supplied by ``volume_weight``.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_lim: Apparent magnitude limit of the catalog.
        m_bright: Bright absolute magnitude integration bound.
        n_m: Number of magnitude-grid points used for the integral.
        luminosity_distance_mpc: Luminosity distance in Mpc, supplied as
            a scalar, array, or callable of redshift.
        luminosity_distance_kwargs: Optional keyword arguments for the
            luminosity-distance callable.
        volume_weight: Redshift or volume weight, supplied as a scalar,
            array, or callable of redshift.
        volume_weight_kwargs: Optional keyword arguments for the
            volume-weight callable.
        h: Optional dimensionless Hubble parameter for h-scaled
            absolute magnitudes. If None, use physical absolute magnitudes.
        k_correction: Optional scalar, array, or callable k-correction.
        k_correction_kwargs: Optional keyword arguments for the
            k-correction callable.
        e_correction: Optional scalar, array, or callable evolution
            correction.
        e_correction_kwargs: Optional keyword arguments for the
            e-correction callable.
        normalize: If True, normalize the returned curve to integrate to one
            over the supplied redshift range. Use a one-dimensional,
            increasing redshift grid for normalization.
        lf_kwargs: Optional dictionary of luminosity-function model parameters.

    Returns:
        NumPy array of LF-weighted redshift-density values. Without
        normalization, the units are determined by the luminosity-function
        number density and the supplied volume weight. A normalized curve
        represents a probability density per unit redshift.

    Raises:
        ValueError: If any redshift value is negative, if the luminosity function
            number density cannot be evaluated, if ``volume_weight`` returns
            negative or non-finite values, or if normalization is requested but the
            integral over redshift is not positive and finite.
    """
    z_arr = validate_array(z, name="z")

    if np.any(z_arr < 0.0):
        raise ValueError("Redshift z must be >= 0.")

    n_lf = integrated_number_density(
        z_arr,
        lf,
        apparent_m_faint=m_lim,
        m_bright=m_bright,
        n_m=n_m,
        luminosity_distance_mpc=luminosity_distance_mpc,
        luminosity_distance_kwargs=luminosity_distance_kwargs,
        h=h,
        k_correction=k_correction,
        k_correction_kwargs=k_correction_kwargs,
        e_correction=e_correction,
        e_correction_kwargs=e_correction_kwargs,
        lf_kwargs=lf_kwargs,
    )

    volume_weight_arr = evaluate_parameter(
        volume_weight,
        z_arr,
        name="volume_weight",
        parameter_kwargs=volume_weight_kwargs,
        domain="non_negative",
    )

    nz = n_lf * volume_weight_arr

    if normalize:
        norm = np.trapezoid(nz, x=z_arr)

        if not np.isfinite(norm) or norm <= 0.0:
            raise ValueError(
                "Cannot normalize LF-weighted redshift density with "
                "non-positive integral."
            )

        nz = nz / norm

    return np.asarray(nz, dtype=float)
