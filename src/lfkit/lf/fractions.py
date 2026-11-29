r"""Luminosity function population fractions.

This module provides helpers for computing population fractions from
luminosity functions. These functions are thin wrappers around the generic
luminosity function integration utilities.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from lfkit.lf.integrals import integrated_number_density
from lfkit.utils.numerics import safe_divide
from lfkit.utils.types import FloatArray, FloatInput, LuminosityFunction
from lfkit.utils.validators import validate_magnitude_range

__all__ = [
    "blue_fraction",
    "complement_fraction",
    "fraction",
    "population_densities",
    "red_blue",
    "red_fraction",
]


def _population_and_total_densities(
    z: FloatInput,
    population_lf: LuminosityFunction,
    total_lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int,
    population_lf_kwargs: dict[str, Any] | None,
    total_lf_kwargs: dict[str, Any] | None,
) -> tuple[FloatArray, FloatArray]:
    """Return the integrated densities of selected and total populations."""
    validate_magnitude_range(m_bright=m_bright, m_faint=m_faint)

    population_density = integrated_number_density(
        z,
        population_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        lf_kwargs=population_lf_kwargs,
    )
    total_density = integrated_number_density(
        z,
        total_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        lf_kwargs=total_lf_kwargs,
    )

    return population_density, total_density


def fraction(
    z: FloatInput,
    population_lf: LuminosityFunction,
    total_lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    population_lf_kwargs: dict[str, Any] | None = None,
    total_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return the fraction of a selected galaxy population.

    This computes

    .. math::

        f(z) =
        \frac{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{pop}}(M,z)\,\mathrm{d}M
        }{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{tot}}(M,z)\,\mathrm{d}M
        }.

    Args:
        z: Redshift value or array-like of redshift values.
        population_lf: Selected population luminosity function callable with signature
            ``lf(M, z)``.
        total_lf: Total population luminosity function callable with signature
            ``lf(M, z)``.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        n_m: Number of magnitude-grid points used for each integral.
        population_lf_kwargs: Optional parameters for the selected population LF.
        total_lf_kwargs: Optional parameters for the total population LF.

    Returns:
        NumPy array of population fractions. Entries are zero where the
        total population number density is zero.

    Raises:
        ValueError: If redshift values are negative, if magnitude bounds are
            invalid, or if either luminosity function returns invalid values.
    """
    population_density, total_density = _population_and_total_densities(
        z,
        population_lf,
        total_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        population_lf_kwargs=population_lf_kwargs,
        total_lf_kwargs=total_lf_kwargs,
    )

    return np.asarray(
        safe_divide(population_density, total_density),
        dtype=float,
    )


def complement_fraction(
    z: FloatInput,
    population_lf: LuminosityFunction,
    total_lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    population_lf_kwargs: dict[str, Any] | None = None,
    total_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return the fraction outside a selected galaxy population.

    This computes

    .. math::

        f_{\mathrm{comp}}(z) = 1 - f(z),

    wherever the total population number density is positive, where

    .. math::

        f(z) =
        \frac{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{pop}}(M,z)\,\mathrm{d}M
        }{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{tot}}(M,z)\,\mathrm{d}M
        }.

    Args:
        z: Redshift value or array-like of redshift values.
        population_lf: Selected population luminosity function callable with signature
            ``lf(M, z)``.
        total_lf: Total population luminosity function callable with signature
            ``lf(M, z)``.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        n_m: Number of magnitude-grid points used for each integral.
        population_lf_kwargs: Optional parameters for the selected population LF.
        total_lf_kwargs: Optional parameters for the total population LF.

    Returns:
        NumPy array of remaining population fractions. Entries are zero
        where the total population number density is zero.
    """
    population_density, total_density = _population_and_total_densities(
        z,
        population_lf,
        total_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        population_lf_kwargs=population_lf_kwargs,
        total_lf_kwargs=total_lf_kwargs,
    )

    return np.asarray(
        safe_divide(total_density - population_density, total_density),
        dtype=float,
    )


def red_fraction(
    z: FloatInput,
    red_lf: LuminosityFunction,
    total_lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    red_lf_kwargs: dict[str, Any] | None = None,
    total_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return the red fraction from red and total luminosity functions.

    This computes

    .. math::

        f_{\mathrm{red}}(z) =
        \frac{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{red}}(M,z)\,\mathrm{d}M
        }{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{tot}}(M,z)\,\mathrm{d}M
        }.

    Args:
        z: Redshift value or array-like of redshift values.
        red_lf: Red galaxy luminosity function callable with signature
            ``lf(M, z)``.
        total_lf: Total luminosity function callable with signature
            ``lf(M, z)``.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        n_m: Number of magnitude-grid points used for each integral.
        red_lf_kwargs: Optional parameters for the red population LF.
        total_lf_kwargs: Optional parameters for the total population LF.

    Returns:
        NumPy array of red fractions. Entries are zero where the total number
        density is zero.
    """
    return fraction(
        z,
        red_lf,
        total_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        population_lf_kwargs=red_lf_kwargs,
        total_lf_kwargs=total_lf_kwargs,
    )


def blue_fraction(
    z: FloatInput,
    blue_lf: LuminosityFunction,
    total_lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    blue_lf_kwargs: dict[str, Any] | None = None,
    total_lf_kwargs: dict[str, Any] | None = None,
) -> FloatArray:
    r"""Return the blue fraction from blue and total luminosity functions.

    This computes

    .. math::

        f_{\mathrm{blue}}(z) =
        \frac{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{blue}}(M,z)\,\mathrm{d}M
        }{
            \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
            \phi_{\mathrm{tot}}(M,z)\,\mathrm{d}M
        }.

    Args:
        z: Redshift value or array-like of redshift values.
        blue_lf: Blue galaxy luminosity function callable with signature
            ``lf(M, z)``.
        total_lf: Total luminosity function callable with signature
            ``lf(M, z)``.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        n_m: Number of magnitude-grid points used for each integral.
        blue_lf_kwargs: Optional parameters for the blue population LF.
        total_lf_kwargs: Optional parameters for the total population LF.

    Returns:
        NumPy array of blue fractions. Entries are zero where the total number
        density is zero.
    """
    return fraction(
        z,
        blue_lf,
        total_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        population_lf_kwargs=blue_lf_kwargs,
        total_lf_kwargs=total_lf_kwargs,
    )


def red_blue(
    z: FloatInput,
    red_lf: LuminosityFunction,
    blue_lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    red_lf_kwargs: dict[str, Any] | None = None,
    blue_lf_kwargs: dict[str, Any] | None = None,
) -> tuple[FloatArray, FloatArray]:
    r"""Return red and blue fractions from red and blue luminosity functions.

    This computes

    .. math::

        f_{\mathrm{red}}(z) =
        \frac{n_{\mathrm{red}}(z)}
             {n_{\mathrm{red}}(z) + n_{\mathrm{blue}}(z)},

    and

    .. math::

        f_{\mathrm{blue}}(z) =
        \frac{n_{\mathrm{blue}}(z)}
             {n_{\mathrm{red}}(z) + n_{\mathrm{blue}}(z)},

    where

    .. math::

        n_{\mathrm{red}}(z) =
        \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
        \phi_{\mathrm{red}}(M,z)\,\mathrm{d}M,

    and similarly for the blue luminosity function.

    Args:
        z: Redshift value or array-like of redshift values.
        red_lf: Red galaxy luminosity function callable with signature
            ``lf(M, z)``.
        blue_lf: Blue galaxy luminosity function callable with signature
            ``lf(M, z)``.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        n_m: Number of magnitude-grid points used for each integral.
        red_lf_kwargs: Optional parameters for the red LF.
        blue_lf_kwargs: Optional parameters for the blue LF.

    Returns:
        Tuple containing ``(f_red, f_blue)``. Entries are zero
        where the combined red plus blue number density is zero.

    Raises:
        ValueError: If redshift values are negative, if magnitude bounds are
            invalid, or if either luminosity function returns invalid values.
    """
    red_density, blue_density, total_density = population_densities(
        z,
        red_lf,
        blue_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        first_lf_kwargs=red_lf_kwargs,
        second_lf_kwargs=blue_lf_kwargs,
    )

    f_red = safe_divide(red_density, total_density)
    f_blue = safe_divide(blue_density, total_density)

    return (
        np.asarray(f_red, dtype=float),
        np.asarray(f_blue, dtype=float),
    )


def population_densities(
    z: FloatInput,
    first_lf: LuminosityFunction,
    second_lf: LuminosityFunction,
    *,
    m_bright: FloatInput,
    m_faint: FloatInput,
    n_m: int = 512,
    first_lf_kwargs: dict[str, Any] | None = None,
    second_lf_kwargs: dict[str, Any] | None = None,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    r"""Return two population densities and their sum.

    This computes

    .. math::

        n_1(z) =
        \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
        \phi_1(M,z)\,\mathrm{d}M,

    .. math::

        n_2(z) =
        \int_{M_{\mathrm{bright}}}^{M_{\mathrm{faint}}}
        \phi_2(M,z)\,\mathrm{d}M,

    and

    .. math::

        n_{\mathrm{tot}}(z) = n_1(z) + n_2(z).

    Args:
        z: Redshift value or array-like of redshift values.
        first_lf: First population luminosity function callable with signature
            ``lf(M, z)``.
        second_lf: Second population luminosity function callable with
            signature ``lf(M, z)``.
        m_bright: Bright absolute magnitude bound. May be scalar or array-like.
        m_faint: Faint absolute magnitude bound. May be scalar or array-like.
        n_m: Number of magnitude-grid points used for each integral.
        first_lf_kwargs: Optional parameters for the first LF.
        second_lf_kwargs: Optional parameters for the second LF.

    Returns:
        Tuple containing ``(first_density, second_density, total_density)``.
    """
    validate_magnitude_range(m_bright=m_bright, m_faint=m_faint)

    first_density = integrated_number_density(
        z,
        first_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        lf_kwargs=first_lf_kwargs,
    )
    second_density = integrated_number_density(
        z,
        second_lf,
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=n_m,
        lf_kwargs=second_lf_kwargs,
    )
    total_density = first_density + second_density

    return (
        np.asarray(first_density, dtype=float),
        np.asarray(second_density, dtype=float),
        np.asarray(total_density, dtype=float),
    )
