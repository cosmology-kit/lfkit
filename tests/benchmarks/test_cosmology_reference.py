"""Analytical benchmarks for cosmological background quantities."""

import numpy as np
import pytest
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM

from lfkit.cosmology import (
    comoving_distance_mpc,
    differential_comoving_volume,
    expansion_rate,
    hubble_parameter,
    lookback_time_gyr,
    luminosity_distance_mpc,
    transverse_comoving_distance_mpc,
    z_from_lookback_time,
)


@pytest.fixture(params=["astropy", "ccl"])
def eds_cosmology(request):
    """Return a radiation-free Einstein-de Sitter cosmology."""
    if request.param == "astropy":
        return FlatLambdaCDM(
            H0=70.0,
            Om0=1.0,
            Tcmb0=0.0,
        )

    ccl = pytest.importorskip("pyccl")

    return ccl.Cosmology(
        Omega_c=0.95,
        Omega_b=0.05,
        h=0.7,
        sigma8=0.8,
        n_s=0.96,
        Omega_k=0.0,
        Neff=0.0,
        T_CMB=0.0,
        m_nu=0.0,
        transfer_function="eisenstein_hu",
    )


@pytest.mark.benchmark
def test_einstein_de_sitter_background(eds_cosmology):
    """Tests that background observables reproduce analytical Einstein-de Sitter solutions."""
    z = np.geomspace(1e-3, 10.0, 500)

    h0 = 70.0
    c = 299792.458

    ez = (1.0 + z) ** 1.5
    hz = h0 * ez

    dc = 2.0 * c / h0 * (
        1.0 - (1.0 + z) ** -0.5
    )

    dl = (1.0 + z) * dc
    dv = 4.0 * np.pi * c * dc**2 / hz

    hubble_time = (
        1.0 / (h0 * u.km / u.s / u.Mpc)
    ).to_value(u.Gyr)

    tlb = (
        2.0 / 3.0
        * hubble_time
        * (1.0 - (1.0 + z) ** -1.5)
    )

    references = {
        expansion_rate: ez,
        hubble_parameter: hz,
        comoving_distance_mpc: dc,
        transverse_comoving_distance_mpc: dc,
        luminosity_distance_mpc: dl,
        differential_comoving_volume: dv,
        lookback_time_gyr: tlb,
    }

    rtol = (
        1e-11
        if isinstance(eds_cosmology, FlatLambdaCDM)
        else 5e-5
    )

    for function, expected in references.items():
        np.testing.assert_allclose(
            function(eds_cosmology, z),
            expected,
            rtol=rtol,
            atol=0.0,
            err_msg=function.__name__,
        )


@pytest.mark.benchmark
def test_lookback_time_inversion_convergence(eds_cosmology):
    """Tests that lookback-time inversion exhibits second-order convergence."""
    z = np.geomspace(1e-3, 10.0, 500)
    times = lookback_time_gyr(eds_cosmology, z)

    grid_sizes = (512, 1024, 2048, 4096, 8192)
    errors = []

    for nz in grid_sizes:
        recovered = z_from_lookback_time(
            eds_cosmology,
            times,
            zmax=20.0,
            nz=nz,
        )

        errors.append(np.max(np.abs(recovered - z)))

    errors = np.asarray(errors)

    assert np.all(np.diff(errors) < 0.0)

    np.testing.assert_allclose(
        errors[:-1] / errors[1:],
        4.0,
        rtol=0.1,
    )

    assert errors[3] < 1e-5
    assert errors[4] < 3e-6


@pytest.mark.benchmark
@pytest.mark.parametrize(
    ("omega_k", "w0", "wa"),
    [
        (0.0, -1.0, 0.0),
        (0.1, -1.0, 0.0),
        (-0.1, -1.0, 0.0),
        (0.1, -0.9, 0.2),
    ],
    ids=[
        "flat_lcdm",
        "open_lcdm",
        "closed_lcdm",
        "curved_w0wa",
    ],
)
def test_cosmology_backend_consistency(omega_k, w0, wa):
    """Tests that physically matched cosmological backends produce consistent observables."""
    from astropy.cosmology import w0waCDM

    from lfkit.cosmology import distance_modulus

    ccl = pytest.importorskip("pyccl")

    z = np.geomspace(1e-3, 10.0, 500)

    astropy_cosmo = w0waCDM(
        H0=67.0,
        Om0=0.3,
        Ode0=1.0 - 0.3 - omega_k,
        Ob0=0.05,
        w0=w0,
        wa=wa,
        Tcmb0=0.0,
    )

    ccl_cosmo = ccl.Cosmology(
        Omega_c=0.25,
        Omega_b=0.05,
        Omega_k=omega_k,
        h=0.67,
        sigma8=0.81,
        n_s=0.96,
        w0=w0,
        wa=wa,
        Neff=0.0,
        T_CMB=0.0,
        m_nu=0.0,
        transfer_function="eisenstein_hu",
    )

    functions = (
        expansion_rate,
        hubble_parameter,
        comoving_distance_mpc,
        transverse_comoving_distance_mpc,
        luminosity_distance_mpc,
        differential_comoving_volume,
        lookback_time_gyr,
    )

    for function in functions:
        np.testing.assert_allclose(
            function(ccl_cosmo, z),
            function(astropy_cosmo, z),
            rtol=5e-5,
            atol=0.0,
            err_msg=function.__name__,
        )

    np.testing.assert_allclose(
        distance_modulus(ccl_cosmo, z),
        distance_modulus(astropy_cosmo, z),
        rtol=0.0,
        atol=5e-5,
    )

    ez_reference = np.sqrt(
        0.3 * (1.0 + z) ** 3
        + omega_k * (1.0 + z) ** 2
        + (1.0 - 0.3 - omega_k)
        * (1.0 + z) ** (3.0 * (1.0 + w0 + wa))
        * np.exp(-3.0 * wa * z / (1.0 + z))
    )

    np.testing.assert_allclose(
        expansion_rate(astropy_cosmo, z),
        ez_reference,
        rtol=1e-12,
        atol=0.0,
    )

    np.testing.assert_allclose(
        expansion_rate(ccl_cosmo, z),
        ez_reference,
        rtol=5e-5,
        atol=0.0,
    )
