"""Magnitude conversion utilities for LFKit.

This module provides helpers to translate between apparent ``m`` and
absolute magnitudes ``M`` using the cosmology utilities defined in LFKit.

The conversions follow the convention

    M = m - mu - k - e
    m = M + mu + k + e

where ``mu`` is the distance modulus, ``k`` is the k-correction,
and ``e`` is the signed evolution correction, defined as the
evolved absolute magnitude minus the reference absolute magnitude.
Negative values describe intrinsic brightening.

All returned quantities are NumPy arrays of dtype float.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from lfkit.cosmology.distances import (
    distance_modulus_from_luminosity_distance,
    luminosity_distance_mpc,
)
from lfkit.utils.types import (
    ConditionalParameter,
    Cosmology,
    FloatArray,
    FloatInput,
)

__all__ = [
    "absolute_magnitude",
    "absolute_magnitude_from_luminosity_distance",
    "apparent_magnitude",
    "apparent_magnitude_from_luminosity_distance",
    "total_magnitude_correction",
]


def total_magnitude_correction(
    *,
    z: FloatInput | None = None,
    k_correction: ConditionalParameter | None = None,
    e_correction: ConditionalParameter | None = None,
    k_correction_kwargs: dict[str, Any] | None = None,
    e_correction_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    """Return the net signed photometric correction k + e.

    The correction convention is

    ``M = m - mu - correction``.

    Args:
        z: Optional redshift values. Required for callable corrections.
        k_correction: Scalar, array, or callable k-correction.
        e_correction: Scalar, array, or callable signed e-correction.
        k_correction_kwargs: Optional keyword arguments for the
            k-correction callable.
        e_correction_kwargs: Optional keyword arguments for the
            e-correction callable.

    Returns:
        NumPy array of net correction values.

    Raises:
        ValueError: If a callable correction is supplied without redshift.
        TypeError: If keyword arguments are supplied for a non-callable
            correction.
    """
    correction = np.asarray(0.0, dtype=float)

    if z is not None:
        correction = np.zeros_like(np.asarray(z, dtype=float))

    for name, value, kwargs in (
        ("k_correction", k_correction, k_correction_kwargs),
        ("e_correction", e_correction, e_correction_kwargs),
    ):
        if callable(value):
            if z is None:
                raise ValueError(f"Redshift z is required for callable {name}.")

            value = value(np.asarray(z, dtype=float), **(kwargs or {}))
        elif kwargs is not None:
            raise TypeError(f"{name}_kwargs requires a callable {name}.")

        if value is not None:
            correction = correction + np.asarray(value, dtype=float)

    return np.asarray(correction, dtype=np.float64)


def absolute_magnitude(
    cosmo_obj: Cosmology,
    z: FloatInput,
    apparent_mag: FloatInput,
    *,
    h: float | None = None,
    k_correction: FloatInput | None = None,
    e_correction: FloatInput | None = None,
) -> FloatArray:
    """Convert apparent magnitude m to absolute magnitude M.

    The convention used is

    ``M = m - mu - k - e``.

    Args:
        cosmo_obj: Cosmology object passed to LFKit distance utilities.
        z: Redshift value or array-like of redshift values.
        apparent_mag: Apparent magnitude value(s).
        h: Optional dimensionless Hubble parameter. If provided,
            the distance modulus uses ``mu = 5 log10(d_L * h) + 25``.
        k_correction: Optional k-correction term(s).
        e_correction: Optional signed e-correction term(s).

    Returns:
        NumPy array of absolute magnitudes. Zero luminosity distance
        returns positive infinity for finite magnitudes and corrections.
    """
    return absolute_magnitude_from_luminosity_distance(
        apparent_mag,
        luminosity_distance_mpc(cosmo_obj, z),
        h=h,
        k_correction=k_correction,
        e_correction=e_correction,
    )


def apparent_magnitude(
    cosmo_obj: Cosmology,
    z: FloatInput,
    absolute_mag: FloatInput,
    *,
    h: float | None = None,
    k_correction: FloatInput | None = None,
    e_correction: FloatInput | None = None,
) -> FloatArray:
    """Convert absolute magnitude M to apparent magnitude m.

    The convention used is

    ``m = M + mu + k + e``.

    Args:
        cosmo_obj: Cosmology object passed to LFKit distance utilities.
        z: Redshift value or array-like of redshift values.
        absolute_mag: Absolute magnitude value(s).
        h: Optional dimensionless Hubble parameter. If provided,
            the distance modulus uses ``mu = 5 log10(d_L * h) + 25``.
        k_correction: Optional k-correction term(s).
        e_correction: Optional signed e-correction term(s).

    Returns:
        NumPy array of apparent magnitudes. Zero luminosity distance
        returns negative infinity for finite magnitudes and corrections.
    """
    return apparent_magnitude_from_luminosity_distance(
        absolute_mag,
        luminosity_distance_mpc(cosmo_obj, z),
        h=h,
        k_correction=k_correction,
        e_correction=e_correction,
    )


def absolute_magnitude_from_luminosity_distance(
    apparent_mag: FloatInput,
    luminosity_distance_mpc: FloatInput,
    *,
    h: float | None = None,
    k_correction: FloatInput | None = None,
    e_correction: FloatInput | None = None,
) -> FloatArray:
    """Convert apparent magnitude to absolute magnitude from luminosity distance.

    The convention used is

    ``M = m - mu - k - e``,

    with

    ``mu = 5 log10(d_L / Mpc) + 25``.

    If ``h`` is provided, the distance is rescaled by ``h`` before computing
    the distance modulus.

    Args:
        apparent_mag: Apparent magnitude value(s).
        luminosity_distance_mpc: Non-negative luminosity distance value(s)
            in Mpc.
        h: Optional dimensionless Hubble parameter used to rescale the
            luminosity distance.
        k_correction: Optional k-correction term(s).
        e_correction: Optional signed e-correction term(s).

    Returns:
        NumPy array of absolute magnitudes. Zero luminosity distance
        returns positive infinity for finite magnitudes and corrections.
    """
    m = np.asarray(apparent_mag, dtype=float)
    mu = distance_modulus_from_luminosity_distance(
        luminosity_distance_mpc,
        h=h,
    )
    correction = total_magnitude_correction(
        k_correction=k_correction,
        e_correction=e_correction,
    )

    return np.asarray(m - mu - correction, dtype=np.float64)


def apparent_magnitude_from_luminosity_distance(
    absolute_mag: FloatInput,
    luminosity_distance_mpc: FloatInput,
    *,
    h: float | None = None,
    k_correction: FloatInput | None = None,
    e_correction: FloatInput | None = None,
) -> FloatArray:
    """Convert absolute magnitude to apparent magnitude from luminosity distance.

    The convention used is

    ``m = M + mu + k + e``,

    with

    ``mu = 5 log10(d_L / Mpc) + 25``.

    If ``h`` is provided, the distance is rescaled by ``h`` before computing
    the distance modulus.

    Args:
        absolute_mag: Absolute magnitude value(s).
        luminosity_distance_mpc: Non-negative luminosity distance value(s)
            in Mpc.
        h: Optional dimensionless Hubble parameter used to rescale the
            luminosity distance.
        k_correction: Optional k-correction term(s).
        e_correction: Optional signed e-correction term(s).

    Returns:
        NumPy array of apparent magnitudes. Zero luminosity distance
        returns negative infinity for finite magnitudes and corrections.
    """
    M = np.asarray(absolute_mag, dtype=float)
    mu = distance_modulus_from_luminosity_distance(
        luminosity_distance_mpc,
        h=h,
    )
    correction = total_magnitude_correction(
        k_correction=k_correction,
        e_correction=e_correction,
    )

    return np.asarray(M + mu + correction, dtype=np.float64)
