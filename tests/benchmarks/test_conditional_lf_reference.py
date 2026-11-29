"""Scientific reference benchmarks for multivariate conditional LFs."""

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


def _normalization(halo_mass, redshift):
    """Return a normalization evolving with halo mass and redshift."""
    return 1e-3 * (halo_mass / 1e12) ** 0.3 * (1.0 + redshift) ** 0.8


def _characteristic_magnitude(halo_mass, redshift):
    """Return a characteristic magnitude depending on mass and redshift."""
    return -20.5 - 0.6 * np.log10(halo_mass / 1e12) - 0.7 * redshift


@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 2.0, 3.0])
def test_multivariate_conditional_lf_matches_reference(cutoff_power):
    """Tests that mass-redshift conditional LFs match the reference formula."""
    halo_mass = np.geomspace(1e10, 1e15, 40)[:, None, None]
    redshift = np.linspace(0.0, 3.0, 30)[None, :, None]
    absolute_mag = np.linspace(-26.0, -16.0, 400)[None, None, :]

    clf = make_conditional_lf(schechter)

    result = clf(
        absolute_mag,
        halo_mass,
        redshift,
        phi_star=_normalization,
        m_star=_characteristic_magnitude,
        alpha=-0.8,
        cutoff_power=cutoff_power,
    )

    phi_star = 1e-3 * (halo_mass / 1e12) ** 0.3 * (1.0 + redshift) ** 0.8

    m_star = -20.5 - 0.6 * np.log10(halo_mass / 1e12) - 0.7 * redshift

    x = 10.0 ** (-0.4 * (absolute_mag - m_star))

    expected = 0.4 * np.log(10.0) * phi_star * x**0.2 * np.exp(-(x**cutoff_power))

    assert result.shape == (40, 30, 400)

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1e-10,
        atol=1e-15,
    )


@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 2.0, 3.0])
@pytest.mark.parametrize("moment", [0, 1])
def test_multivariate_conditional_density_matches_reference(
    cutoff_power,
    moment,
):
    """Tests that multivariate LF moments match analytical integrals."""
    halo_mass = np.geomspace(1e10, 1e15, 24)[:, None]
    redshift = np.linspace(0.0, 3.0, 20)[None, :]

    clf = make_conditional_lf(schechter)

    kwargs = {
        "conditional_lf": clf,
        "conditional_lf_kwargs": {
            "phi_star": _normalization,
            "m_star": _characteristic_magnitude,
            "alpha": -0.8,
            "cutoff_power": cutoff_power,
        },
        "m_bright": -26.0,
        "m_faint": -16.0,
        "n_m": 4096,
    }

    if moment == 0:
        result = conditional_number_density(
            halo_mass,
            redshift,
            **kwargs,
        )
    else:
        result = conditional_weighted_density(
            halo_mass,
            redshift,
            weight=luminosity_weight,
            **kwargs,
        )

    phi_star = 1e-3 * (halo_mass / 1e12) ** 0.3 * (1.0 + redshift) ** 0.8

    m_star = -20.5 - 0.6 * np.log10(halo_mass / 1e12) - 0.7 * redshift

    l_star = 10.0 ** (-0.4 * m_star)

    x_min = 10.0 ** (-0.4 * (-16.0 - m_star))
    x_max = 10.0 ** (-0.4 * (-26.0 - m_star))

    shape = (0.2 + moment) / cutoff_power

    expected = (
        phi_star
        * l_star**moment
        / cutoff_power
        * gamma(shape)
        * (
            gammaincc(shape, x_min**cutoff_power)
            - gammaincc(shape, x_max**cutoff_power)
        )
    )

    assert result.shape == (24, 20)

    np.testing.assert_allclose(
        result,
        expected,
        rtol=2e-6,
        atol=0.0,
    )
