"""Analytical reference benchmarks for conditional LF integrals."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import gamma, gammaincc

from lfkit.lf import (
    conditional_number_density,
    conditional_weighted_density,
    luminosity_weight,
    make_conditional_lf,
)
from lfkit.models import schechter

pytestmark = pytest.mark.benchmark


def _reference_schechter_moment(
    phi_star,
    m_star,
    alpha,
    cutoff_power,
    m_bright,
    m_faint,
    moment,
):
    """Return an analytical generalized Schechter luminosity moment."""
    x_min = 10.0 ** (-0.4 * (m_faint - m_star))
    x_max = 10.0 ** (-0.4 * (m_bright - m_star))

    shape = (alpha + moment + 1.0) / cutoff_power
    l_star = 10.0 ** (-0.4 * m_star)

    return (
        phi_star
        * l_star**moment
        / cutoff_power
        * gamma(shape)
        * (
            gammaincc(shape, x_min**cutoff_power)
            - gammaincc(shape, x_max**cutoff_power)
        )
    )


@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 1.5, 2.0, 3.0])
@pytest.mark.parametrize("alpha", [-0.8, -0.3, 0.5])
def test_conditional_number_density_matches_analytical_reference(
    cutoff_power,
    alpha,
):
    """Tests that evolving number densities match incomplete gamma integrals."""
    redshift = np.linspace(0.0, 2.0, 40)

    phi_star = 1e-3 * (1.0 + redshift) ** 0.8
    m_star = -20.5 - 0.7 * redshift

    clf = make_conditional_lf(schechter)

    result = conditional_number_density(
        redshift,
        conditional_lf=clf,
        conditional_lf_kwargs={
            "phi_star": {
                "model": "power_law",
                "amplitude": 1e-3,
                "exponent": 0.8,
                "offset": 1.0,
            },
            "m_star": {
                "model": "linear",
                "intercept": -20.5,
                "slope": -0.7,
            },
            "alpha": alpha,
            "cutoff_power": cutoff_power,
        },
        m_bright=-26.0,
        m_faint=-16.0,
        n_m=4096,
    )

    expected = _reference_schechter_moment(
        phi_star,
        m_star,
        alpha,
        cutoff_power,
        -26.0,
        -16.0,
        0,
    )

    np.testing.assert_allclose(
        result,
        expected,
        rtol=2e-6,
        atol=0.0,
    )


@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 1.5, 2.0, 3.0])
@pytest.mark.parametrize("alpha", [-1.8, -1.18, -0.5])
def test_conditional_luminosity_density_matches_analytical_reference(
    cutoff_power,
    alpha,
):
    """Tests that evolving luminosity densities match analytical moments."""
    redshift = np.linspace(0.0, 2.0, 40)

    phi_star = 1e-3 * (1.0 + redshift) ** 0.8
    m_star = -20.5 - 0.7 * redshift

    clf = make_conditional_lf(schechter)

    result = conditional_weighted_density(
        redshift,
        conditional_lf=clf,
        conditional_lf_kwargs={
            "phi_star": {
                "model": "power_law",
                "amplitude": 1e-3,
                "exponent": 0.8,
                "offset": 1.0,
            },
            "m_star": {
                "model": "linear",
                "intercept": -20.5,
                "slope": -0.7,
            },
            "alpha": alpha,
            "cutoff_power": cutoff_power,
        },
        weight=luminosity_weight,
        weight_kwargs={"m_reference": 0.0},
        m_bright=-26.0,
        m_faint=-16.0,
        n_m=4096,
    )

    expected = _reference_schechter_moment(
        phi_star,
        m_star,
        alpha,
        cutoff_power,
        -26.0,
        -16.0,
        1,
    )

    np.testing.assert_allclose(
        result,
        expected,
        rtol=2e-6,
        atol=0.0,
    )


@pytest.mark.parametrize("alpha", [-2.5, -2.0, -1.8, -1.18, -1.0])
@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 2.0, 3.0])
def test_steep_conditional_lf_matches_quadrature_reference(
    alpha,
    cutoff_power,
):
    """Tests that steep-slope number densities match quadrature references."""
    from scipy.integrate import quad

    redshift = np.linspace(0.0, 2.0, 30)

    phi_star = 1e-3 * (1.0 + redshift) ** 0.8
    m_star = -20.5 - 0.7 * redshift

    m_bright = -25.0 - 0.2 * redshift
    m_faint = -17.0 - 0.5 * redshift

    result = conditional_number_density(
        redshift,
        conditional_lf=make_conditional_lf(schechter),
        conditional_lf_kwargs={
            "phi_star": {
                "model": "power_law",
                "amplitude": 1e-3,
                "exponent": 0.8,
                "offset": 1.0,
            },
            "m_star": {
                "model": "linear",
                "intercept": -20.5,
                "slope": -0.7,
            },
            "alpha": alpha,
            "cutoff_power": cutoff_power,
        },
        m_bright=m_bright,
        m_faint=m_faint,
        n_m=8192,
    )

    def integrand(x):
        """Return the dimensionless luminosity-space Schechter integrand."""
        return x**alpha * np.exp(-(x**cutoff_power))

    expected = np.empty_like(redshift)

    for i in range(redshift.size):
        x_min = 10.0 ** (-0.4 * (m_faint[i] - m_star[i]))
        x_max = 10.0 ** (-0.4 * (m_bright[i] - m_star[i]))

        integral, _ = quad(
            integrand,
            x_min,
            x_max,
            epsabs=1e-12,
            epsrel=1e-12,
        )

        expected[i] = phi_star[i] * integral

    np.testing.assert_allclose(
        result,
        expected,
        rtol=2e-6,
        atol=0.0,
    )


@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 2.0, 3.0])
@pytest.mark.parametrize("moment", [0, 1])
def test_conditional_integral_convergence(cutoff_power, moment):
    """Tests that conditional integration converges to analytical moments."""
    redshift = np.linspace(0.0, 3.0, 40)

    alpha = -0.8
    phi_star = 1e-3 * (1.0 + redshift) ** 0.8
    m_star = -20.5 - 0.7 * redshift

    m_bright = -25.0 - 0.2 * redshift
    m_faint = -17.0 - 0.5 * redshift

    expected = _reference_schechter_moment(
        phi_star,
        m_star,
        alpha,
        cutoff_power,
        m_bright,
        m_faint,
        moment,
    )

    kwargs = {
        "conditional_lf": make_conditional_lf(schechter),
        "conditional_lf_kwargs": {
            "phi_star": {
                "model": "power_law",
                "amplitude": 1e-3,
                "exponent": 0.8,
                "offset": 1.0,
            },
            "m_star": {
                "model": "linear",
                "intercept": -20.5,
                "slope": -0.7,
            },
            "alpha": alpha,
            "cutoff_power": cutoff_power,
        },
        "m_bright": m_bright,
        "m_faint": m_faint,
    }

    resolutions = [128, 256, 512, 1024, 2048, 4096]
    errors = []

    for n_m in resolutions:
        if moment == 0:
            result = conditional_number_density(
                redshift,
                n_m=n_m,
                **kwargs,
            )
        else:
            result = conditional_weighted_density(
                redshift,
                weight=luminosity_weight,
                weight_kwargs={"m_reference": 0.0},
                n_m=n_m,
                **kwargs,
            )

        relative_error = np.max(np.abs(result - expected) / np.abs(expected))

        errors.append(relative_error)

    errors = np.asarray(errors)
    convergence_ratios = errors[:-1] / errors[1:]

    print(f"\nMoment={moment}, cutoff_power={cutoff_power}")

    for n_m, error in zip(resolutions, errors):
        print(f"n_m={n_m:5d}: max relative error={error:.6e}")

    print(f"Convergence ratios: {convergence_ratios}")

    assert np.all(np.isfinite(errors))
    assert np.all(np.diff(errors) < 0.0)

    # Default integration resolution.
    assert errors[2] < 1e-4

    # High-resolution integration.
    assert errors[-1] < 2e-6

    # Approximately second-order convergence.
    np.testing.assert_allclose(
        convergence_ratios,
        4.0,
        rtol=0.25,
        atol=0.0,
    )
