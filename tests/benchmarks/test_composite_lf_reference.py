"""Independent reference benchmarks for composite conditional LFs."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import gamma, gammaincc, ndtr

from lfkit.lf import (
    conditional_number_density,
    conditional_weighted_density,
    luminosity_weight,
    make_conditional_lf,
)
from lfkit.models import composite_lf, lognormal_lf, schechter

pytestmark = pytest.mark.benchmark


@pytest.mark.parametrize(
    ("n_populations", "cutoff_power"),
    [
        (1, 1.0),
        (2, 1.0),
        (3, 0.5),
        (3, 1.0),
        (3, 2.0),
        (3, 3.0),
    ],
)
def test_composite_conditional_lf_matches_reference(
    n_populations,
    cutoff_power,
):
    """Tests that composite CLFs match independently evolving populations."""
    redshift = np.linspace(0.0, 3.0, 80)[:, None]
    absolute_mag = np.linspace(-26.0, -14.0, 600)[None, :]

    components = [
        (
            lognormal_lf,
            {
                "mean_absolute_mag": {
                    "model": "linear",
                    "intercept": -21.0,
                    "slope": -0.5,
                },
                "sigma_log_luminosity": 0.2,
                "amplitude": {
                    "model": "power_law",
                    "amplitude": 6e-4,
                    "exponent": 0.5,
                    "offset": 1.0,
                },
            },
        ),
        (
            schechter,
            {
                "phi_star": {
                    "model": "power_law",
                    "amplitude": 1e-3,
                    "exponent": 0.8,
                    "offset": 1.0,
                },
                "m_star": {
                    "model": "linear",
                    "intercept": -20.0,
                    "slope": -0.3,
                },
                "alpha": -1.1,
            },
        ),
        (
            schechter,
            {
                "phi_star": {
                    "model": "exponential10",
                    "amplitude": 3e-4,
                    "exponent": -0.2,
                },
                "m_star": {
                    "model": "linear",
                    "intercept": -19.5,
                    "slope": -0.8,
                },
                "alpha": -1.5,
                "cutoff_power": cutoff_power,
            },
        ),
    ]

    clf = make_conditional_lf(composite_lf)

    result = clf(
        absolute_mag,
        redshift,
        components=components[:n_populations],
    )

    # Independent lognormal reference.
    central_mag = -21.0 - 0.5 * redshift
    central_amplitude = 6e-4 * (1.0 + redshift) ** 0.5

    central = (
        central_amplitude
        * 0.4
        / (np.sqrt(2.0 * np.pi) * 0.2)
        * np.exp(-0.5 * (-0.4 * (absolute_mag - central_mag) / 0.2) ** 2)
    )

    # Independent standard Schechter reference.
    m_star_1 = -20.0 - 0.3 * redshift
    phi_star_1 = 1e-3 * (1.0 + redshift) ** 0.8
    x1 = 10.0 ** (-0.4 * (absolute_mag - m_star_1))

    population_1 = 0.4 * np.log(10.0) * phi_star_1 * x1 ** (-0.1) * np.exp(-x1)

    # Independent generalized Schechter reference.
    m_star_2 = -19.5 - 0.8 * redshift
    phi_star_2 = 3e-4 * 10.0 ** (-0.2 * redshift)
    x2 = 10.0 ** (-0.4 * (absolute_mag - m_star_2))

    population_2 = (
        0.4 * np.log(10.0) * phi_star_2 * x2 ** (-0.5) * np.exp(-(x2**cutoff_power))
    )

    expected = np.sum(
        [central, population_1, population_2][:n_populations],
        axis=0,
    )

    assert result.shape == (80, 600)
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1e-10,
        atol=1e-15,
    )


@pytest.mark.parametrize("moment", [0, 1])
@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 2.0, 3.0])
def test_composite_conditional_density_matches_reference(
    moment,
    cutoff_power,
):
    """Tests that composite LF moments match analytical integrals."""
    redshift = np.linspace(0.0, 3.0, 50)

    m_bright = -26.0 - 0.2 * redshift
    m_faint = -16.0 - 0.5 * redshift

    components = [
        (
            lognormal_lf,
            {
                "mean_absolute_mag": {
                    "model": "linear",
                    "intercept": -21.0,
                    "slope": -0.5,
                },
                "sigma_log_luminosity": 0.2,
                "amplitude": 6e-4,
            },
        ),
        (
            schechter,
            {
                "phi_star": {
                    "model": "power_law",
                    "amplitude": 1e-3,
                    "exponent": 0.8,
                    "offset": 1.0,
                },
                "m_star": {
                    "model": "linear",
                    "intercept": -20.0,
                    "slope": -0.3,
                },
                "alpha": -0.8,
            },
        ),
        (
            schechter,
            {
                "phi_star": {
                    "model": "exponential10",
                    "amplitude": 3e-4,
                    "exponent": -0.2,
                },
                "m_star": {
                    "model": "linear",
                    "intercept": -19.5,
                    "slope": -0.8,
                },
                "alpha": -0.5,
                "cutoff_power": cutoff_power,
            },
        ),
    ]

    kwargs = {
        "conditional_lf": make_conditional_lf(composite_lf),
        "conditional_lf_kwargs": {"components": components},
        "m_bright": m_bright,
        "m_faint": m_faint,
        "n_m": 8192,
    }

    if moment == 0:
        result = conditional_number_density(
            redshift,
            **kwargs,
        )
    else:
        result = conditional_weighted_density(
            redshift,
            weight=luminosity_weight,
            weight_kwargs={"m_reference": 0.0},
            **kwargs,
        )

    # Independent truncated lognormal moment.
    mu = -0.4 * (-21.0 - 0.5 * redshift)
    sigma = 0.2
    t = moment * np.log(10.0)

    log_l_min = -0.4 * m_faint
    log_l_max = -0.4 * m_bright

    expected = (
        6e-4
        * np.exp(t * mu + 0.5 * t**2 * sigma**2)
        * (
            ndtr((log_l_max - mu - t * sigma**2) / sigma)
            - ndtr((log_l_min - mu - t * sigma**2) / sigma)
        )
    )

    # Independent generalized Schechter moments.
    populations = [
        (
            1e-3 * (1.0 + redshift) ** 0.8,
            -20.0 - 0.3 * redshift,
            -0.8,
            1.0,
        ),
        (
            3e-4 * 10.0 ** (-0.2 * redshift),
            -19.5 - 0.8 * redshift,
            -0.5,
            cutoff_power,
        ),
    ]

    for phi_star, m_star, alpha, power in populations:
        x_min = 10.0 ** (-0.4 * (m_faint - m_star))
        x_max = 10.0 ** (-0.4 * (m_bright - m_star))

        l_star = 10.0 ** (-0.4 * m_star)
        shape = (alpha + moment + 1.0) / power

        expected += (
            phi_star
            * l_star**moment
            / power
            * gamma(shape)
            * (gammaincc(shape, x_min**power) - gammaincc(shape, x_max**power))
        )

    assert result.shape == redshift.shape
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    np.testing.assert_allclose(
        result,
        expected,
        rtol=2e-6,
        atol=0.0,
    )
