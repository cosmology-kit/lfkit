"""Scientific benchmarks for consistent LF magnitude conventions."""

import numpy as np
import pytest
from scipy.special import gamma, gammainc

from lfkit.cosmology import luminosity_distance_mpc
from lfkit.lf import (
    integrated_number_density,
    lf_weighted_redshift_density,
    observed_number_density,
)
from lfkit.models import schechter


@pytest.mark.benchmark
@pytest.mark.parametrize("h", [None, 1.0, 0.67, 0.72])
@pytest.mark.parametrize("k_correction,e_correction", [(0.0, 0.0), (0.3, -0.2)])
def test_magnitude_conventions_reference(cosmology, h, k_correction, e_correction):
    """Tests that LF integration interfaces agree with analytical number densities."""
    z = np.linspace(0.1, 1.5, 30)
    distance = luminosity_distance_mpc(cosmology, z)

    m_lim = 24.0
    m_bright = -28.0
    m_faint = 0.0
    n_m = 8192

    lf_kwargs = {
        "phi_star": 1e-3,
        "m_star": -21.0,
        "alpha": -0.8,
    }

    h_scale = 1.0 if h is None else h

    m_limit = (
        m_lim - 5.0 * np.log10(distance * h_scale) - 25.0 - k_correction - e_correction
    )

    assert np.all(m_limit > m_bright)
    assert np.all(m_limit < m_faint)

    x_bright = 10.0 ** (0.4 * (lf_kwargs["m_star"] - m_bright))
    x_limit = 10.0 ** (0.4 * (lf_kwargs["m_star"] - m_limit))
    shape = lf_kwargs["alpha"] + 1.0

    expected = (
        lf_kwargs["phi_star"]
        * gamma(shape)
        * (gammainc(shape, x_bright) - gammainc(shape, x_limit))
    )

    common = {
        "h": h,
        "k_correction": k_correction,
        "e_correction": e_correction,
        "m_bright": m_bright,
        "n_m": n_m,
        "lf_kwargs": lf_kwargs,
    }

    observed = observed_number_density(
        cosmology,
        z,
        schechter,
        m_lim=m_lim,
        m_faint=m_faint,
        **common,
    )

    mixed = integrated_number_density(
        z,
        schechter,
        apparent_m_faint=m_lim,
        luminosity_distance_mpc=distance,
        **common,
    )

    absolute = integrated_number_density(
        z,
        schechter,
        m_bright=m_bright,
        m_faint=m_limit,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )

    apparent = integrated_number_density(
        z,
        schechter,
        apparent_m_bright=(
            m_bright
            + 5.0 * np.log10(distance * h_scale)
            + 25.0
            + k_correction
            + e_correction
        ),
        apparent_m_faint=m_lim,
        luminosity_distance_mpc=distance,
        h=h,
        k_correction=k_correction,
        e_correction=e_correction,
        n_m=n_m,
        lf_kwargs=lf_kwargs,
    )

    weighted = lf_weighted_redshift_density(
        z,
        schechter,
        m_lim=m_lim,
        luminosity_distance_mpc=distance,
        volume_weight=1.0,
        normalize=False,
        **common,
    )

    for result in (observed, absolute, apparent, mixed, weighted):
        np.testing.assert_allclose(result, expected, rtol=2e-6)

    np.testing.assert_allclose(observed, absolute, rtol=1e-12)
    np.testing.assert_allclose(mixed, absolute, rtol=1e-12)
    np.testing.assert_allclose(apparent, absolute, rtol=1e-12)
    np.testing.assert_allclose(weighted, absolute, rtol=1e-12)
