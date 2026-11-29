"""Cacciato conditional luminosity functions for central and satellite galaxies."""

from __future__ import annotations

import numpy as np

from lfkit.lf.models.composite import composite_lf
from lfkit.lf.models.gaussian import lognormal_lf
from lfkit.lf.models.schechter import schechter
from lfkit.parameters import double_power_law, exponential10_quadratic
from lfkit.photometry import (
    magnitude_difference_from_luminosity_ratio,
    magnitude_from_luminosity,
)
from lfkit.utils.types import FloatArray, FloatInput, ParameterValue
from lfkit.utils.validators import validate_array

__all__ = [
    "cacciato_central_clf",
    "cacciato_clf",
    "cacciato_satellite_clf",
]


def _central_magnitude(
    halo_mass: FloatInput,
    *,
    log_m1: ParameterValue,
    log_l0: ParameterValue,
    gamma1: ParameterValue,
    gamma2: ParameterValue,
    m_reference: ParameterValue,
) -> FloatArray:
    """Return the characteristic magnitude of central galaxies."""
    luminosity = double_power_law(
        halo_mass,
        amplitude=10.0 ** np.asarray(log_l0),
        low_slope=gamma1,
        high_slope=gamma2,
        x_ref=10.0 ** np.asarray(log_m1),
    )

    return magnitude_from_luminosity(
        luminosity,
        reference_magnitude=m_reference,
    )


def cacciato_central_clf(
    absolute_mag: FloatInput,
    halo_mass: FloatInput,
    *,
    log_m1: ParameterValue = 11.24,
    log_l0: ParameterValue = 9.95,
    gamma1: ParameterValue = 3.18,
    gamma2: ParameterValue = 0.245,
    sigma_c: ParameterValue = 0.157,
    m_reference: ParameterValue = 0.0,
) -> FloatArray:
    """Return the Cacciato central galaxy conditional luminosity function.

    The central population follows a lognormal luminosity distribution
    with unit integrated occupation and a halo-mass-dependent
    characteristic luminosity.

    Args:
        absolute_mag: Absolute magnitude values.
        halo_mass: Positive halo masses in units of h^-1 solar masses.
        log_m1: Base-10 logarithm of the characteristic halo mass.
        log_l0: Base-10 logarithm of the luminosity normalization.
        gamma1: Low-mass slope of the central luminosity relation.
        gamma2: High-mass slope of the central luminosity relation.
        sigma_c: Scatter in base-10 logarithmic luminosity.
        m_reference: Magnitude corresponding to unit reference luminosity.

    Returns:
        Central galaxy occupation density per unit magnitude.
    """
    central_mag = _central_magnitude(
        halo_mass,
        log_m1=log_m1,
        log_l0=log_l0,
        gamma1=gamma1,
        gamma2=gamma2,
        m_reference=m_reference,
    )

    return lognormal_lf(
        absolute_mag,
        mean_absolute_mag=central_mag,
        sigma_log_luminosity=sigma_c,
        amplitude=1.0,
    )


def cacciato_satellite_clf(
    absolute_mag: FloatInput,
    halo_mass: FloatInput,
    *,
    log_m1: ParameterValue = 11.24,
    log_l0: ParameterValue = 9.95,
    gamma1: ParameterValue = 3.18,
    gamma2: ParameterValue = 0.245,
    alpha_s: ParameterValue = -1.18,
    b0: ParameterValue = -1.17,
    b1: ParameterValue = 1.53,
    b2: ParameterValue = -0.217,
    luminosity_fraction: ParameterValue = 0.562,
    m_reference: ParameterValue = 0.0,
) -> FloatArray:
    """Return the Cacciato satellite galaxy conditional luminosity function.

    The satellite population follows a generalized Schechter distribution
    with a quadratic bright-end cutoff and halo-mass-dependent
    characteristic luminosity and normalization.

    Args:
        absolute_mag: Absolute magnitude values.
        halo_mass: Positive halo masses in units of h^-1 solar masses.
        log_m1: Base-10 logarithm of the characteristic halo mass.
        log_l0: Base-10 logarithm of the luminosity normalization.
        gamma1: Low-mass slope of the central luminosity relation.
        gamma2: High-mass slope of the central luminosity relation.
        alpha_s: Satellite faint-end slope.
        b0: Constant satellite log-normalization coefficient.
        b1: Linear satellite log-normalization coefficient.
        b2: Quadratic satellite log-normalization coefficient.
        luminosity_fraction: Satellite-to-central characteristic luminosity
            ratio.
        m_reference: Magnitude corresponding to unit reference luminosity.

    Returns:
        Satellite galaxy occupation density per unit magnitude.
    """
    halo_mass = validate_array(halo_mass, name="halo_mass")

    central_mag = _central_magnitude(
        halo_mass,
        log_m1=log_m1,
        log_l0=log_l0,
        gamma1=gamma1,
        gamma2=gamma2,
        m_reference=m_reference,
    )

    satellite_mag = central_mag + (
        magnitude_difference_from_luminosity_ratio(luminosity_fraction)
    )

    phi_star = exponential10_quadratic(
        np.log10(halo_mass),
        amplitude=10.0 ** np.asarray(b0),
        exponent=b1,
        curvature=b2,
        x_ref=12.0,
    )

    return schechter(
        absolute_mag,
        phi_star=phi_star,
        m_star=satellite_mag,
        alpha=alpha_s,
        cutoff_power=2.0,
    )


def cacciato_clf(
    absolute_mag: FloatInput,
    halo_mass: FloatInput,
    *,
    log_m1: ParameterValue = 11.24,
    log_l0: ParameterValue = 9.95,
    gamma1: ParameterValue = 3.18,
    gamma2: ParameterValue = 0.245,
    sigma_c: ParameterValue = 0.157,
    alpha_s: ParameterValue = -1.18,
    b0: ParameterValue = -1.17,
    b1: ParameterValue = 1.53,
    b2: ParameterValue = -0.217,
    luminosity_fraction: ParameterValue = 0.562,
    m_reference: ParameterValue = 0.0,
) -> FloatArray:
    """Return the total Cacciato conditional luminosity function.

    The total galaxy population is the sum of the central lognormal
    and satellite generalized Schechter populations.

    Args:
        absolute_mag: Absolute magnitude values.
        halo_mass: Positive halo masses in units of h^-1 solar masses.
        log_m1: Base-10 logarithm of the characteristic halo mass.
        log_l0: Base-10 logarithm of the luminosity normalization.
        gamma1: Low-mass slope of the central luminosity relation.
        gamma2: High-mass slope of the central luminosity relation.
        sigma_c: Scatter in base-10 logarithmic central luminosity.
        alpha_s: Satellite faint-end slope.
        b0: Constant satellite log-normalization coefficient.
        b1: Linear satellite log-normalization coefficient.
        b2: Quadratic satellite log-normalization coefficient.
        luminosity_fraction: Satellite-to-central characteristic luminosity
            ratio.
        m_reference: Magnitude corresponding to unit reference luminosity.

    Returns:
        Total galaxy occupation density per unit magnitude.
    """
    halo_mass = validate_array(halo_mass, name="halo_mass")

    central_mag = _central_magnitude(
        halo_mass,
        log_m1=log_m1,
        log_l0=log_l0,
        gamma1=gamma1,
        gamma2=gamma2,
        m_reference=m_reference,
    )

    satellite_mag = central_mag + (
        magnitude_difference_from_luminosity_ratio(luminosity_fraction)
    )

    phi_star = exponential10_quadratic(
        np.log10(halo_mass),
        amplitude=10.0 ** np.asarray(b0),
        exponent=b1,
        curvature=b2,
        x_ref=12.0,
    )

    return composite_lf(
        absolute_mag,
        components=[
            (
                lognormal_lf,
                {
                    "mean_absolute_mag": central_mag,
                    "sigma_log_luminosity": sigma_c,
                    "amplitude": 1.0,
                },
            ),
            (
                schechter,
                {
                    "phi_star": phi_star,
                    "m_star": satellite_mag,
                    "alpha": alpha_s,
                    "cutoff_power": 2.0,
                },
            ),
        ],
    )
