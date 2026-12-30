"""Unit tests for ``lfkit.lf.models.schechter``."""

import numpy as np
import pytest

from lfkit.lf.models.schechter import (
    double_schechter,
    evolving_schechter,
    evolving_schechter_from_m,
    multi_schechter,
    schechter,
    schechter_cumulative,
    schechter_cumulative_evolving,
    schechter_from_m,
    truncated_schechter,
)
from lfkit.photometry import apparent_magnitude
from lfkit.photometry.luminosities import luminosity_ratio


def test_schechter_positive_output():
    """Tests that schechter returns positive values for valid inputs."""
    M = np.linspace(-22, -18, 10)
    phi = schechter(M, phi_star=1e-3, m_star=-20.0, alpha=-1.2)
    assert np.all(phi >= 0)


def test_schechter_zero_phi_star_warning():
    """Tests that schechter warns when phi_star is zero."""
    M = np.array([-20.0])
    with pytest.warns(UserWarning):
        phi = schechter(M, phi_star=0.0, m_star=-20.0, alpha=-1.0)
    assert np.all(phi == 0)


def test_schechter_negative_phi_star_error():
    """Tests that schechter raises for negative phi_star."""
    M = np.array([-20.0])
    with pytest.raises(ValueError):
        schechter(M, phi_star=-1.0, m_star=-20.0, alpha=-1.0)


def test_evolving_schechter_matches_constant_case():
    """Tests that evolving_schechter reduces to schechter for constant models."""
    M = np.array([-20.0])
    z = np.array([0.5])

    phi1 = schechter(
        M,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.0,
    )

    phi2 = evolving_schechter(
        M,
        z,
        phi_model="constant",
        phi_kwargs={"phi_star": 1e-3},
        m_star_model="constant",
        m_star_kwargs={"m_star": -20.0},
        alpha_model="constant",
        alpha_kwargs={"alpha": -1.0},
    )

    assert np.allclose(phi1, phi2)


def test_evolving_schechter_invalid_model():
    """Tests that evolving_schechter raises for invalid model names."""
    with pytest.raises(ValueError):
        evolving_schechter(
            [-20.0],
            [0.5],
            phi_model="invalid",
        )


def test_double_schechter_positive():
    """Tests that double_schechter returns finite positive values."""
    M = np.linspace(-22, -18, 10)
    phi = double_schechter(
        M,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.2,
        beta=1.0,
        m_transition=-18.0,
    )
    assert np.all(np.isfinite(phi))
    assert np.all(phi >= 0)


def test_double_schechter_invalid_alpha():
    """Tests that double_schechter raises for non-finite alpha."""
    with pytest.raises(ValueError):
        double_schechter(
            [-20.0],
            phi_star=1e-3,
            m_star=-20.0,
            alpha=np.inf,
            beta=1.0,
            m_transition=-18.0,
        )


def test_schechter_cumulative_positive():
    """Tests that schechter_cumulative returns positive densities."""
    M_lim = np.array([-20.0])
    n = schechter_cumulative(
        M_lim,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-0.5,
    )
    assert np.all(n > 0)


def test_schechter_cumulative_rejects_divergent_faint_end():
    """Tests that fainter-than cumulative density rejects divergent slopes."""
    with pytest.raises(ValueError, match="diverges"):
        schechter_cumulative(
            [-20.0],
            phi_star=1e-3,
            m_star=-20.0,
            alpha=-1.5,
            brighter_than=False,
        )


def test_schechter_cumulative_evolving_shape():
    """Tests that schechter_cumulative_evolving broadcasts correctly."""
    M_lim = np.array([-20.0, -19.0])
    z = np.array([0.5, 1.0])

    n = schechter_cumulative_evolving(
        M_lim,
        z,
        phi_model="constant",
        phi_kwargs={"phi_star": 1e-3},
        m_star_model="constant",
        m_star_kwargs={"m_star": -20.0},
        alpha_model="constant",
        alpha_kwargs={"alpha": -0.5},
    )

    assert n.shape == M_lim.shape


def test_schechter_cumulative_evolving_invalid_model():
    """Tests that schechter_cumulative_evolving raises for invalid models."""
    with pytest.raises(ValueError):
        schechter_cumulative_evolving(
            [-20.0],
            [0.5],
            phi_model="invalid",
        )


def test_schechter_broadcasting_scalar_params():
    """Tests that schechter broadcasts scalar parameters over array magnitudes."""
    M = np.array([-22.0, -21.0, -20.0])
    phi = schechter(M, phi_star=1e-3, m_star=-20.0, alpha=-1.0)

    assert phi.shape == M.shape


def test_luminosity_ratio_accepts_list_input():
    """Tests that luminosity_ratio correctly handles list inputs."""
    M = [-20.0, -21.0]
    out = luminosity_ratio(M, reference_magnitude=-20.0)

    assert isinstance(out, np.ndarray)
    assert out.shape == (2,)


def test_schechter_cumulative_brighter_vs_fainter():
    """Tests that brighter and fainter cumulative sums are consistent."""
    M_lim = np.array([-20.0])

    n_bright = schechter_cumulative(
        M_lim,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-0.5,
        brighter_than=True,
    )

    n_faint = schechter_cumulative(
        M_lim,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-0.5,
        brighter_than=False,
    )

    # total = bright + faint
    total = n_bright + n_faint

    assert np.all(total > 0)


def test_schechter_cumulative_evolving_matches_constant():
    """Tests that evolving cumulative reduces to standard cumulative for constant models."""
    M_lim = np.array([-20.0])
    z = np.array([0.5])

    n1 = schechter_cumulative(
        M_lim,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-0.5,
    )

    n2 = schechter_cumulative_evolving(
        M_lim,
        z,
        phi_model="constant",
        phi_kwargs={"phi_star": 1e-3},
        m_star_model="constant",
        m_star_kwargs={"m_star": -20.0},
        alpha_model="constant",
        alpha_kwargs={"alpha": -0.5},
    )

    assert np.allclose(n1, n2)


def test_double_schechter_transition_effect():
    """Tests that double_schechter changes slope across transition magnitude."""
    M = np.array([-19.0, -17.0])

    phi = double_schechter(
        M,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.2,
        beta=2.0,
        m_transition=-18.0,
    )

    assert phi[1] != phi[0]


def test_schechter_extreme_magnitudes_finite():
    """Tests that schechter remains finite for extreme magnitudes."""
    M = np.array([-30.0, -10.0])
    phi = schechter(M, phi_star=1e-3, m_star=-20.0, alpha=-1.0)

    assert np.all(np.isfinite(phi))


def test_evolving_schechter_missing_kwargs():
    """Tests that evolving_schechter raises if required kwargs are missing."""
    with pytest.raises(TypeError):
        evolving_schechter(
            [-20.0],
            [0.5],
            phi_model="linear_p",  # requires phi_0_star and p
        )


def test_schechter_matches_manual_formula() -> None:
    """Tests that schechter matches the analytic magnitude-space formula."""
    m = np.array([-22.0, -21.0, -20.0])
    phi_star = 1e-3
    m_star = -20.0
    alpha = -1.2

    result = schechter(m, phi_star=phi_star, m_star=m_star, alpha=alpha)

    x = luminosity_ratio(m, m_star)
    expected = 0.4 * np.log(10.0) * phi_star * x ** (alpha + 1.0) * np.exp(-x)

    np.testing.assert_allclose(result, expected)


def test_schechter_rejects_nonfinite_phi_star() -> None:
    """Tests that schechter rejects non-finite phi_star."""
    with pytest.raises(ValueError, match="phi_star contains NaN or infinite values"):
        schechter([-20.0], phi_star=np.nan, m_star=-20.0, alpha=-1.0)


def test_schechter_rejects_nonfinite_alpha() -> None:
    """Tests that schechter rejects non-finite alpha."""
    with pytest.raises(ValueError, match="alpha contains NaN or infinite values"):
        schechter([-20.0], phi_star=1e-3, m_star=-20.0, alpha=np.inf)


def test_schechter_allows_array_parameters() -> None:
    """Tests that schechter supports array-valued parameters."""
    m = np.array([-22.0, -21.0, -20.0])

    result = schechter(
        m,
        phi_star=np.array([1e-3, 2e-3, 3e-3]),
        m_star=-20.0,
        alpha=np.array([-1.2, -1.0, -0.8]),
    )

    assert result.shape == m.shape
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)


def test_double_schechter_matches_manual_formula() -> None:
    """Tests that double_schechter matches the analytic formula."""
    m = np.array([-22.0, -21.0, -20.0])
    phi_star = 1e-3
    m_star = -20.0
    alpha = -1.2
    beta = 1.5
    m_transition = -18.0

    result = double_schechter(
        m,
        phi_star=phi_star,
        m_star=m_star,
        alpha=alpha,
        beta=beta,
        m_transition=m_transition,
    )

    x = luminosity_ratio(m, m_star)
    x_t = luminosity_ratio(m_transition, m_star)
    expected = (
        0.4
        * np.log(10.0)
        * phi_star
        * x ** (alpha + 1.0)
        * np.exp(-x)
        * (1.0 + (x / x_t) ** beta)
    )

    np.testing.assert_allclose(result, expected)


def test_double_schechter_zero_phi_star_warning() -> None:
    """Tests that double_schechter warns when phi_star is zero."""
    with pytest.warns(UserWarning):
        result = double_schechter(
            [-20.0],
            phi_star=0.0,
            m_star=-20.0,
            alpha=-1.0,
            beta=1.0,
            m_transition=-18.0,
        )

    np.testing.assert_allclose(result, np.array([0.0]))


def test_double_schechter_rejects_negative_phi_star() -> None:
    """Tests that double_schechter rejects negative phi_star."""
    with pytest.raises(ValueError, match="phi_star must be non-negative"):
        double_schechter(
            [-20.0],
            phi_star=-1e-3,
            m_star=-20.0,
            alpha=-1.0,
            beta=1.0,
            m_transition=-18.0,
        )


def test_double_schechter_rejects_nonfinite_beta() -> None:
    """Tests that double_schechter rejects non-finite beta."""
    with pytest.raises(ValueError, match="beta contains NaN or infinite values"):
        double_schechter(
            np.array([-20.0]),
            phi_star=1.0e-3,
            m_star=-20.5,
            alpha=-1.1,
            beta=np.nan,
            m_transition=-18.0,
        )


def test_schechter_cumulative_rejects_nonfinite_phi_star() -> None:
    """Tests that schechter_cumulative rejects non-finite phi_star."""
    with pytest.raises(ValueError, match="phi_star contains NaN or infinite values"):
        schechter_cumulative(
            [-20.0],
            phi_star=np.inf,
            m_star=-20.0,
            alpha=-0.5,
        )


def test_schechter_cumulative_rejects_negative_phi_star() -> None:
    """Tests that schechter_cumulative rejects negative phi_star."""
    with pytest.raises(ValueError, match="phi_star must be non-negative"):
        schechter_cumulative(
            [-20.0],
            phi_star=-1e-3,
            m_star=-20.0,
            alpha=-0.5,
        )


def test_schechter_cumulative_zero_phi_star_returns_zero() -> None:
    """Tests that zero phi_star gives zero cumulative density."""
    result = schechter_cumulative(
        [-20.0],
        phi_star=0.0,
        m_star=-20.0,
        alpha=-0.5,
    )

    np.testing.assert_allclose(result, np.array([0.0]))


def test_schechter_cumulative_faint_plus_bright_equals_total_gamma() -> None:
    """Tests that bright and faint cumulative branches sum to total density."""
    m_lim = np.array([-20.0, -19.0])
    phi_star = 1e-3
    alpha = -0.5

    n_bright = schechter_cumulative(
        m_lim,
        phi_star=phi_star,
        m_star=-20.0,
        alpha=alpha,
        brighter_than=True,
    )
    n_faint = schechter_cumulative(
        m_lim,
        phi_star=phi_star,
        m_star=-20.0,
        alpha=alpha,
        brighter_than=False,
    )

    expected_total = phi_star * np.sqrt(np.pi)
    np.testing.assert_allclose(n_bright + n_faint, expected_total)


def test_schechter_cumulative_evolving_rejects_negative_phi_star() -> None:
    """Tests that evolving cumulative rejects negative evolved phi_star."""
    with pytest.raises(ValueError, match="phi_star must be non-negative"):
        schechter_cumulative_evolving(
            [-20.0],
            [0.5],
            phi_model="constant",
            phi_kwargs={"phi_star": -1e-3},
            m_star_model="constant",
            m_star_kwargs={"m_star": -20.0},
            alpha_model="constant",
            alpha_kwargs={"alpha": -0.5},
        )


def test_schechter_cumulative_evolving_rejects_divergent_alpha() -> None:
    """Tests that evolving fainter-than density rejects divergent slopes."""
    with pytest.raises(ValueError, match="diverges"):
        schechter_cumulative_evolving(
            [-20.0],
            [0.5],
            phi_model="constant",
            phi_kwargs={"phi_star": 1e-3},
            m_star_model="constant",
            m_star_kwargs={"m_star": -20.0},
            alpha_model="constant",
            alpha_kwargs={"alpha": -1.0},
            brighter_than=False,
        )


def test_double_schechter_accepts_array_phi_star() -> None:
    """Tests that double_schechter broadcasts array phi_star."""

    result = double_schechter(
        [-22.0, -21.0],
        phi_star=np.array([1e-3, 2e-3]),
        m_star=-20.0,
        alpha=-1.0,
        beta=1.0,
        m_transition=-18.0,
    )

    assert result.shape == (2,)
    assert np.all(result >= 0.0)


def test_truncated_schechter_matches_schechter_inside_limits() -> None:
    """Tests that truncated_schechter matches schechter inside the limits."""
    m = np.array([-21.0, -20.0, -19.0])

    result = truncated_schechter(
        m,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.2,
        m_bright=-22.0,
        m_faint=-18.0,
    )
    expected = schechter(
        m,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.2,
    )

    np.testing.assert_allclose(result, expected)


def test_truncated_schechter_zeroes_values_outside_limits() -> None:
    """Tests that truncated_schechter is zero outside the magnitude limits."""
    m = np.array([-23.0, -21.0, -20.0, -19.0, -17.0])

    result = truncated_schechter(
        m,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.2,
        m_bright=-22.0,
        m_faint=-18.0,
    )

    assert result[0] == 0.0
    assert result[-1] == 0.0
    assert np.all(result[1:-1] > 0.0)


def test_truncated_schechter_allows_only_bright_limit() -> None:
    """Tests that truncated_schechter supports only a bright limit."""
    m = np.array([-23.0, -22.0, -21.0])

    result = truncated_schechter(
        m,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.2,
        m_bright=-22.0,
    )

    assert result[0] == 0.0
    assert np.all(result[1:] > 0.0)


def test_truncated_schechter_allows_only_faint_limit() -> None:
    """Tests that truncated_schechter supports only a faint limit."""
    m = np.array([-21.0, -20.0, -17.0])

    result = truncated_schechter(
        m,
        phi_star=1e-3,
        m_star=-20.0,
        alpha=-1.2,
        m_faint=-18.0,
    )

    assert np.all(result[:2] > 0.0)
    assert result[-1] == 0.0


def test_truncated_schechter_rejects_nonfinite_bright_limit() -> None:
    """Tests that truncated_schechter rejects non-finite m_bright."""
    with pytest.raises(ValueError, match="m_bright must be finite"):
        truncated_schechter(
            [-20.0],
            phi_star=1e-3,
            m_star=-20.0,
            alpha=-1.2,
            m_bright=np.nan,
        )


def test_truncated_schechter_rejects_nonfinite_faint_limit() -> None:
    """Tests that truncated_schechter rejects non-finite m_faint."""
    with pytest.raises(ValueError, match="m_faint must be finite"):
        truncated_schechter(
            [-20.0],
            phi_star=1e-3,
            m_star=-20.0,
            alpha=-1.2,
            m_faint=np.inf,
        )


def test_truncated_schechter_rejects_reversed_limits() -> None:
    """Tests that truncated_schechter rejects m_bright >= m_faint."""
    with pytest.raises(ValueError, match="m_bright must be less than m_faint"):
        truncated_schechter(
            [-20.0],
            phi_star=1e-3,
            m_star=-20.0,
            alpha=-1.2,
            m_bright=-18.0,
            m_faint=-22.0,
        )


def test_truncated_schechter_propagates_schechter_validation() -> None:
    """Tests that truncated_schechter propagates base Schechter validation."""
    with pytest.raises(ValueError, match="phi_star must be non-negative"):
        truncated_schechter(
            [-20.0],
            phi_star=-1e-3,
            m_star=-20.0,
            alpha=-1.2,
            m_bright=-22.0,
            m_faint=-18.0,
        )


def test_multi_schechter_matches_sum_of_components() -> None:
    """Tests that multi_schechter equals the sum of individual components."""
    m = np.array([-22.0, -21.0, -20.0])

    result = multi_schechter(
        m,
        phi_stars=np.array([1e-3, 2e-3]),
        m_stars=np.array([-20.0, -19.5]),
        alphas=np.array([-1.2, -0.5]),
    )

    expected = schechter(m, phi_star=1e-3, m_star=-20.0, alpha=-1.2) + schechter(
        m, phi_star=2e-3, m_star=-19.5, alpha=-0.5
    )

    np.testing.assert_allclose(result, expected)


def test_multi_schechter_single_component_matches_schechter() -> None:
    """Tests that one-component multi_schechter matches schechter."""
    m = np.array([-22.0, -21.0, -20.0])

    result = multi_schechter(
        m,
        phi_stars=np.array([1e-3]),
        m_stars=np.array([-20.0]),
        alphas=np.array([-1.2]),
    )
    expected = schechter(m, phi_star=1e-3, m_star=-20.0, alpha=-1.2)

    np.testing.assert_allclose(result, expected)


def test_multi_schechter_rejects_mismatched_component_shapes() -> None:
    """Tests that multi_schechter rejects mismatched component arrays."""
    with pytest.raises(
        ValueError,
        match="phi_stars, m_stars, and alphas must have matching shapes",
    ):
        multi_schechter(
            [-20.0],
            phi_stars=np.array([1e-3, 2e-3]),
            m_stars=np.array([-20.0]),
            alphas=np.array([-1.2, -0.5]),
        )


def test_multi_schechter_rejects_non_1d_component_arrays() -> None:
    """Tests that multi_schechter rejects non-1D component arrays."""
    with pytest.raises(
        ValueError,
        match="phi_stars, m_stars, and alphas must be 1D arrays",
    ):
        multi_schechter(
            [-20.0],
            phi_stars=np.array([[1e-3, 2e-3]]),
            m_stars=np.array([[-20.0, -19.5]]),
            alphas=np.array([[-1.2, -0.5]]),
        )


def test_multi_schechter_rejects_negative_phi_stars() -> None:
    """Tests that multi_schechter rejects negative component normalizations."""
    with pytest.raises(ValueError, match="phi_stars must be non-negative"):
        multi_schechter(
            [-20.0],
            phi_stars=np.array([1e-3, -2e-3]),
            m_stars=np.array([-20.0, -19.5]),
            alphas=np.array([-1.2, -0.5]),
        )


def test_multi_schechter_zero_phi_star_component_warning() -> None:
    """Tests that multi_schechter warns when a component has zero normalization."""
    with pytest.warns(UserWarning):
        result = multi_schechter(
            [-20.0],
            phi_stars=np.array([1e-3, 0.0]),
            m_stars=np.array([-20.0, -19.5]),
            alphas=np.array([-1.2, -0.5]),
        )

    expected = schechter([-20.0], phi_star=1e-3, m_star=-20.0, alpha=-1.2)
    np.testing.assert_allclose(result, expected)


def test_multi_schechter_rejects_nonfinite_component_values() -> None:
    """Tests that multi_schechter rejects non-finite component arrays."""
    with pytest.raises(ValueError, match="m_stars contains NaN or infinite values"):
        multi_schechter(
            [-20.0],
            phi_stars=np.array([1e-3]),
            m_stars=np.array([np.nan]),
            alphas=np.array([-1.2]),
        )


@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 1.5, 2.0, 3.0])
def test_schechter_generalized_cutoff_matches_formula(
    cutoff_power: float,
) -> None:
    """Tests that the implementation correctly handles the generalized Schechter form against its analytic expression."""
    absolute_mag = np.linspace(-24.0, -16.0, 200)
    phi_star = 0.004
    m_star = -21.0
    alpha = -1.18

    x = 10.0 ** (0.4 * (m_star - absolute_mag))

    expected = (
        0.4 * np.log(10.0) * phi_star * x ** (alpha + 1.0) * np.exp(-(x**cutoff_power))
    )

    result = schechter(
        absolute_mag,
        phi_star=phi_star,
        m_star=m_star,
        alpha=alpha,
        cutoff_power=cutoff_power,
    )

    np.testing.assert_allclose(result, expected, rtol=1e-12, atol=0.0)


def test_schechter_default_cutoff_matches_explicit_unit_power() -> None:
    """Tests that the default cutoff preserves the standard Schechter form."""
    absolute_mag = np.linspace(-25.0, -15.0, 200)

    params = {
        "phi_star": 0.004,
        "m_star": -21.0,
        "alpha": -1.18,
    }

    np.testing.assert_array_equal(
        schechter(absolute_mag, **params),
        schechter(absolute_mag, **params, cutoff_power=1.0),
    )


@pytest.mark.parametrize("cutoff_power", [0.5, 1.0, 2.0, 3.0])
def test_schechter_cutoff_at_characteristic_magnitude(
    cutoff_power: float,
) -> None:
    """Tests that the characteristic magnitude retains its normalization."""
    phi_star = 0.004
    m_star = -21.0

    result = schechter(
        m_star,
        phi_star=phi_star,
        m_star=m_star,
        alpha=-1.18,
        cutoff_power=cutoff_power,
    )

    expected = 0.4 * np.log(10.0) * phi_star / np.e

    assert isinstance(result, np.ndarray)
    assert result.shape == ()

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_schechter_accepts_array_cutoff_powers() -> None:
    """Tests that the implementation correctly handles independently varying bright-end cutoff exponents."""
    absolute_mag = np.array([-23.0, -22.0, -20.0])
    cutoff_power = np.array([0.5, 1.0, 2.0])

    result = schechter(
        absolute_mag,
        phi_star=0.004,
        m_star=-21.0,
        alpha=-1.18,
        cutoff_power=cutoff_power,
    )

    x = 10.0 ** (0.4 * (-21.0 - absolute_mag))

    expected = 0.4 * np.log(10.0) * 0.004 * x ** (-0.18) * np.exp(-(x**cutoff_power))

    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_schechter_cutoff_broadcasts_conditioning_grid() -> None:
    """Tests that the implementation correctly handles cutoff evolution across a conditioning grid."""
    absolute_mag = np.linspace(-24.0, -16.0, 100)[None, :]
    m_star = np.linspace(-22.0, -20.0, 20)[:, None]
    cutoff_power = np.linspace(0.5, 3.0, 20)[:, None]

    result = schechter(
        absolute_mag,
        phi_star=0.004,
        m_star=m_star,
        alpha=-1.18,
        cutoff_power=cutoff_power,
    )

    x = 10.0 ** (0.4 * (m_star - absolute_mag))

    expected = 0.4 * np.log(10.0) * 0.004 * x ** (-0.18) * np.exp(-(x**cutoff_power))

    assert result.shape == (20, 100)
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    np.testing.assert_allclose(result, expected, rtol=1e-12)


@pytest.mark.parametrize("cutoff_power", [0.0, -1.0, -2.0])
def test_schechter_rejects_nonpositive_cutoff_power(
    cutoff_power: float,
) -> None:
    """Tests that the cutoff exponent must be strictly positive."""
    with pytest.raises(ValueError, match="cutoff_power must be positive"):
        schechter(
            -21.0,
            phi_star=0.004,
            m_star=-21.0,
            alpha=-1.18,
            cutoff_power=cutoff_power,
        )


@pytest.mark.parametrize("cutoff_power", [np.nan, np.inf, -np.inf])
def test_schechter_rejects_nonfinite_cutoff_power(
    cutoff_power: float,
) -> None:
    """Tests that the cutoff exponent must be finite."""
    with pytest.raises(ValueError, match="cutoff_power"):
        schechter(
            -21.0,
            phi_star=0.004,
            m_star=-21.0,
            alpha=-1.18,
            cutoff_power=cutoff_power,
        )


def test_schechter_supports_declarative_cutoff_evolution() -> None:
    """Tests that the implementation correctly handles conditional evolution of the bright-end cutoff exponent."""
    from lfkit.models import make_conditional_lf

    absolute_mag = np.linspace(-24.0, -16.0, 100)[None, :]
    condition = np.linspace(0.0, 2.0, 20)[:, None]

    clf = make_conditional_lf(schechter)

    result = clf(
        absolute_mag,
        condition,
        phi_star=0.004,
        m_star=-21.0,
        alpha=-1.18,
        cutoff_power={
            "model": "linear",
            "intercept": 1.0,
            "slope": 0.5,
        },
    )

    expected = schechter(
        absolute_mag,
        phi_star=0.004,
        m_star=-21.0,
        alpha=-1.18,
        cutoff_power=1.0 + 0.5 * condition,
    )

    assert result.shape == (20, 100)

    np.testing.assert_allclose(result, expected, rtol=1e-12)


@pytest.mark.parametrize(
    "alpha",
    [-3.0, -2.5, -2.0, -1.5, -1.1, -1.000001, -1.0, -0.999999, -0.5, 0.5],
)
def test_schechter_cumulative_matches_quadrature(alpha):
    """Tests that brighter-than cumulative densities match independent quadrature."""
    from scipy.integrate import quad

    magnitude_limits = np.array([-24.0, -22.0, -20.5, -18.0, -15.0, -10.0])
    phi_star = 1e-3
    m_star = -20.5

    x_limits = 10.0 ** (0.4 * (m_star - magnitude_limits))

    def integrand(x):
        return x**alpha * np.exp(-x)

    expected = np.array(
        [
            phi_star
            * quad(
                integrand,
                x_limit,
                np.inf,
                epsabs=0.0,
                epsrel=1e-10,
            )[0]
            for x_limit in x_limits
        ]
    )

    result = schechter_cumulative(
        magnitude_limits,
        phi_star=phi_star,
        m_star=m_star,
        alpha=alpha,
        brighter_than=True,
    )

    np.testing.assert_allclose(result, expected, rtol=1e-8, atol=0.0)

    assert result.shape == magnitude_limits.shape
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)
    assert np.all(np.diff(result) >= 0.0)


@pytest.mark.parametrize("alpha", [-2.5, -2.0, -1.5, -1.1, -1.0, -0.5])
def test_schechter_cumulative_evolving_matches_static(alpha):
    """Tests that evolving cumulative densities recover constant Schechter models."""
    magnitude_limits = np.linspace(-24.0, -14.0, 20)
    redshift = np.linspace(0.1, 2.0, 10)[:, None]

    expected = schechter_cumulative(
        magnitude_limits,
        phi_star=1e-3,
        m_star=-20.5,
        alpha=alpha,
    )

    result = schechter_cumulative_evolving(
        magnitude_limits[None, :],
        redshift,
        phi_model="constant",
        phi_kwargs={"phi_star": 1e-3},
        m_star_model="constant",
        m_star_kwargs={"m_star": -20.5},
        alpha_model="constant",
        alpha_kwargs={"alpha": alpha},
    )

    assert result.shape == (10, 20)

    np.testing.assert_allclose(
        result,
        np.broadcast_to(expected, result.shape),
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.parametrize("alpha", [-3.0, -2.0, -1.5, -1.0])
def test_schechter_cumulative_steep_slope_zero_normalization(alpha):
    """Tests that zero normalization gives zero brighter-than density."""
    result = schechter_cumulative(
        [-24.0, -20.0, -16.0],
        phi_star=0.0,
        m_star=-20.5,
        alpha=alpha,
    )

    np.testing.assert_array_equal(result, np.zeros(3))


@pytest.mark.parametrize("alpha", [-3.0, -2.0, -1.5, -1.0])
def test_schechter_cumulative_divergent_faint_end(alpha):
    """Tests that divergent fainter-than cumulative densities are rejected."""
    with pytest.raises(ValueError, match="diverges"):
        schechter_cumulative(
            -18.0,
            phi_star=1e-3,
            m_star=-20.5,
            alpha=alpha,
            brighter_than=False,
        )


@pytest.mark.parametrize("alpha", [-0.99, -0.5, 0.0, 1.0])
def test_schechter_cumulative_faint_end_matches_quadrature(alpha):
    """Tests that convergent fainter-than densities match independent quadrature."""
    from scipy.integrate import quad

    magnitude_limits = np.array([-24.0, -20.5, -18.0, -14.0])
    x_limits = 10.0 ** (0.4 * (-20.5 - magnitude_limits))

    def integrand(x):
        return x**alpha * np.exp(-x)

    expected = np.array(
        [
            1e-3
            * quad(
                integrand,
                0.0,
                x_limit,
                epsabs=0.0,
                epsrel=1e-10,
            )[0]
            for x_limit in x_limits
        ]
    )

    result = schechter_cumulative(
        magnitude_limits,
        phi_star=1e-3,
        m_star=-20.5,
        alpha=alpha,
        brighter_than=False,
    )

    np.testing.assert_allclose(result, expected, rtol=1e-8, atol=0.0)
    assert np.all(np.diff(result) <= 0.0)


@pytest.mark.parametrize(
    "cutoff_power",
    [0.5, 1.0, 2.0, np.array([0.5, 1.0, 2.0])],
)
def test_schechter_wrappers_forward_cutoff_power(
    cosmology,
    cutoff_power,
):
    """Tests that Schechter wrappers preserve the generalized cutoff."""
    magnitude = np.array([-22.0, -21.0, -19.0])
    z = np.array([0.2, 0.5, 0.8])

    phi_star = 0.004
    m_star = -21.0
    alpha = -1.18

    evolution = {
        "phi_model": "constant",
        "phi_kwargs": {"phi_star": phi_star},
        "m_star_model": "constant",
        "m_star_kwargs": {"m_star": m_star},
        "alpha_model": "constant",
        "alpha_kwargs": {"alpha": alpha},
    }

    apparent_mag = apparent_magnitude(cosmology, z, magnitude)

    x = 10.0 ** (-0.4 * (magnitude - m_star))
    expected = (
        0.4 * np.log(10.0) * phi_star * x ** (alpha + 1.0) * np.exp(-(x**cutoff_power))
    )

    results = (
        evolving_schechter(
            magnitude,
            z,
            cutoff_power=cutoff_power,
            **evolution,
        ),
        schechter_from_m(
            cosmology,
            z,
            apparent_mag,
            phi_star=phi_star,
            m_star=m_star,
            alpha=alpha,
            cutoff_power=cutoff_power,
        ),
        evolving_schechter_from_m(
            cosmology,
            z,
            apparent_mag,
            cutoff_power=cutoff_power,
            **evolution,
        ),
    )

    for result in results:
        assert result.shape == magnitude.shape
        np.testing.assert_allclose(result, expected, rtol=1e-10, atol=0.0)
