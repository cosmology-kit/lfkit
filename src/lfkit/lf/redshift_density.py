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
from lfkit.photometry.magnitudes import absolute_magnitude_from_luminosity_distance
from lfkit.utils.evaluators import evaluate_parameter
from lfkit.utils.types import (
    ConditionalParameter,
    FloatArray,
    FloatInput,
    LuminosityFunction,
)
from lfkit.utils.validators import validate_array

__all__ = [
    "lf_integrated_number_density",
    "lf_weighted_redshift_density",
]


def lf_integrated_number_density(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_lim: float,
    m_bright: float,
    n_m: int = 512,
    luminosity_distance_mpc: ConditionalParameter,
    h: float | None = None,
    k_correction: ConditionalParameter | None = None,
    e_correction: ConditionalParameter | None = None,
    lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return LF-integrated number density as a function of redshift.

    This computes

    .. math::

        n_{\mathrm{LF}}(z) =
        \int_{M_{\mathrm{bright}}}^{M_{\mathrm{lim}}(z)}
        \phi(M, z)\,dM,

    where ``M_lim(z)`` is the absolute magnitude limit implied by the apparent
    magnitude cut ``m_lim``.

    The magnitude conversion follows

    .. math::

        M_{\mathrm{lim}}(z) =
        m_{\mathrm{lim}} - \mu(z) - k(z) - e(z),

    where ``mu`` is the distance modulus, ``k`` is the k-correction, and ``e``
    is the evolution correction.

    Args:
        z: Redshift value or array-like of redshift values.
        lf: Static or redshift-dependent luminosity function.
        m_lim: Apparent magnitude limit of the catalog.
        m_bright: Bright absolute magnitude integration bound.
        n_m: Number of magnitude-grid points used for the integral.
        luminosity_distance_mpc: Luminosity distance in Mpc, supplied as
            a scalar, array, or callable of redshift.
        h: Optional dimensionless Hubble parameter for h-scaled
            absolute magnitudes. If None, use physical absolute magnitudes.
        k_correction: Optional scalar, array, or callable k-correction.
        e_correction: Optional scalar, array, or callable evolution
            correction.
        lf_kwargs: Optional dictionary of luminosity-function model parameters.

    Returns:
        NumPy array of LF-integrated number densities evaluated at ``z``.

    Raises:
        ValueError: If any redshift value is negative, if ``m_lim`` or
            ``m_bright`` is not finite, if ``luminosity_distance_mpc`` returns
            invalid values, or if the magnitude integration bounds are invalid.
    """
    z_arr = validate_array(z, name="z")

    if np.any(z_arr < 0.0):
        raise ValueError("Redshift z must be >= 0.")

    if not np.isfinite(m_lim):
        raise ValueError("m_lim must be finite.")

    if not np.isfinite(m_bright):
        raise ValueError("m_bright must be finite.")

    luminosity_distance = evaluate_parameter(
        luminosity_distance_mpc,
        z_arr,
        name="luminosity_distance_mpc",
        domain="positive",
    )

    k_correction_arr = _optional_correction_array(
        k_correction,
        z_arr,
        name="k_correction",
    )

    e_correction_arr = _optional_correction_array(
        e_correction,
        z_arr,
        name="e_correction",
    )

    m_faint = absolute_magnitude_from_luminosity_distance(
        m_lim,
        luminosity_distance,
        h=h,
        k_correction=k_correction_arr,
        e_correction=e_correction_arr,
    )

    return integrated_number_density(
        z_arr,
        lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )


def lf_weighted_redshift_density(
    z: FloatInput,
    lf: LuminosityFunction,
    *,
    m_lim: float,
    m_bright: float,
    n_m: int = 512,
    luminosity_distance_mpc: ConditionalParameter,
    volume_weight: ConditionalParameter,
    h: float | None = None,
    k_correction: ConditionalParameter | None = None,
    e_correction: ConditionalParameter | None = None,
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
        volume_weight: Redshift or volume weight, supplied as a scalar,
            array, or callable of redshift.
        h: Optional dimensionless Hubble parameter for h-scaled
            absolute magnitudes. If None, use physical absolute magnitudes.
        k_correction: Optional scalar, array, or callable k-correction.
        e_correction: Optional scalar, array, or callable evolution
            correction.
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

    n_lf = lf_integrated_number_density(
        z_arr,
        lf,
        m_lim=m_lim,
        m_bright=m_bright,
        n_m=n_m,
        luminosity_distance_mpc=luminosity_distance_mpc,
        h=h,
        k_correction=k_correction,
        e_correction=e_correction,
        lf_kwargs=lf_kwargs,
    )

    volume_weight_arr = evaluate_parameter(
        volume_weight,
        z_arr,
        name="volume_weight",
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


def _optional_correction_array(
    correction: ConditionalParameter | None,
    z: FloatArray,
    *,
    name: str,
) -> FloatArray:
    """Return an optional magnitude correction on a redshift grid.

    Args:
        correction: Optional scalar, array, or callable correction.
        z: Redshift grid.
        name: Correction name used in validation errors.

    Returns:
        Correction values broadcast to the redshift grid, or zeros
        if no correction is supplied.
    """
    return evaluate_parameter(
        0.0 if correction is None else correction,
        z,
        name=name,
    )
