"""Scientific benchmarks for non-parametric luminosity functions."""

from __future__ import annotations

import numpy as np
import pytest

from lfkit.models import conditional_tabulated_lf, schechter

pytestmark = pytest.mark.benchmark


@pytest.mark.parametrize("log_phi", [False, True])
@pytest.mark.parametrize("n_grid", [5, 10, 30])
def test_conditional_tabulated_lf_analytic_reference(
    log_phi: bool,
    n_grid: int,
) -> None:
    """Tests that bilinear interpolation reproduces analytical reference functions."""
    magnitude_grid = np.linspace(-24.0, -16.0, n_grid)
    condition_grid = np.linspace(-2.0, 2.0, n_grid)

    m_grid = magnitude_grid[None, :] + 20.0
    c_grid = condition_grid[:, None]

    phi_grid = 2.0 + 0.1 * m_grid + 0.2 * c_grid + 0.03 * m_grid * c_grid

    rng = np.random.default_rng(42)

    magnitude = rng.uniform(-24.0, -16.0, 10000)
    condition = rng.uniform(-2.0, 2.0, 10000)

    m = magnitude + 20.0

    expected = 2.0 + 0.1 * m + 0.2 * condition + 0.03 * m * condition

    if log_phi:
        phi_grid = 10.0**phi_grid
        expected = 10.0**expected

    result = conditional_tabulated_lf(
        magnitude,
        condition,
        magnitude_grid=magnitude_grid,
        condition_grid=condition_grid,
        phi_grid=phi_grid,
        log_phi=log_phi,
    )

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.parametrize("log_phi", [False, True])
def test_conditional_tabulated_lf_schechter_convergence(
    log_phi: bool,
) -> None:
    """Tests that tabulated Schechter luminosity functions converge with resolution."""
    magnitude = np.linspace(-23.0, -17.0, 137)[None, :]
    redshift = np.linspace(0.1, 1.5, 83)[:, None]

    expected = schechter(
        magnitude,
        phi_star=1.0e-3 * (1.0 + redshift) ** 0.8,
        m_star=-20.5 - 0.7 * redshift,
        alpha=-1.1,
    )

    errors = []

    for n_grid in (16, 32, 64, 128):
        magnitude_grid = np.linspace(-24.0, -16.0, n_grid)
        redshift_grid = np.linspace(0.0, 2.0, n_grid)

        z_grid = redshift_grid[:, None]

        phi_grid = schechter(
            magnitude_grid[None, :],
            phi_star=1.0e-3 * (1.0 + z_grid) ** 0.8,
            m_star=-20.5 - 0.7 * z_grid,
            alpha=-1.1,
        )

        result = conditional_tabulated_lf(
            magnitude,
            redshift,
            magnitude_grid=magnitude_grid,
            condition_grid=redshift_grid,
            phi_grid=phi_grid,
            log_phi=log_phi,
        )

        error = np.sqrt(np.mean(((result - expected) / expected) ** 2))

        errors.append(error)

        print(f"log_phi={log_phi}, n_grid={n_grid:3d}, relative RMS error={error:.6e}")

    errors = np.asarray(errors)

    assert np.all(np.diff(errors) < 0.0)

    ratios = errors[:-1] / errors[1:]

    print(f"Convergence ratios: {ratios}")

    assert np.all(ratios > 2.5)
    assert errors[-1] < 5.0e-2
