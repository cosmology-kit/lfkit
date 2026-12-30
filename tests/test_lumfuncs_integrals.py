"""Unit tests for the ``lfkit.lf.lf_integrals``."""

from unittest.mock import Mock

import numpy as np
import pytest

import lfkit.lf.integrals as li
from lfkit.models import schechter
from lfkit.parameters import linear


def constant_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a constant luminosity function."""
    return np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def double_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a constant luminosity function with amplitude two."""
    return 2.0 * np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def zero_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a zero luminosity function."""
    return np.zeros_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def linear_magnitude_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a positive LF that varies linearly with absolute magnitude."""
    return np.asarray(m_abs + 25.0, dtype=float)


def test_integrated_number_density_integrates_constant_lf() -> None:
    """Tests that finite-range integration returns the expected width."""
    result = li.integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_integrated_number_density_integrates_lf_amplitude() -> None:
    """Tests that finite-range integration preserves LF amplitude."""
    result = li.integrated_number_density(
        [0.1, 0.2],
        double_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([12.0, 12.0]))


def test_integrated_number_density_supports_array_bounds() -> None:
    """Tests that finite-range integration supports redshift-dependent bounds."""
    result = li.integrated_number_density(
        [0.1, 0.2, 0.3],
        constant_lf,
        m_bright=np.array([-24.0, -23.0, -22.0]),
        m_faint=np.array([-18.0, -18.0, -18.0]),
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 5.0, 4.0]))


def test_integrated_number_density_returns_zero_for_empty_ranges() -> None:
    """Tests that empty magnitude ranges return zero density."""
    result = li.integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        m_bright=np.array([-18.0, -20.0]),
        m_faint=np.array([-20.0, -20.0]),
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_integrated_number_density_accepts_scalar_redshift() -> None:
    """Tests that finite-range integration accepts scalar redshift input."""
    result = li.integrated_number_density(
        0.1,
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    assert result.shape == ()
    assert result == pytest.approx(6.0)


def test_integrated_number_density_accepts_broadcastable_scalar_lf_output() -> None:
    """Tests that scalar luminosity function outputs are broadcast."""

    def scalar_lf(m_abs: np.ndarray, z: np.ndarray) -> float:
        """Return a scalar LF value."""
        return 2.0

    result = li.integrated_number_density(
        [0.1, 0.2],
        scalar_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([12.0, 12.0]))


def test_integrated_number_density_rejects_negative_redshift() -> None:
    """Tests that finite-range integration rejects negative redshifts."""
    with pytest.raises(ValueError, match="Redshift z must be >= 0"):
        li.integrated_number_density(
            [-0.1, 0.2],
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_integrated_number_density_rejects_small_magnitude_grid() -> None:
    """Tests that finite-range integration requires at least two grid points."""
    with pytest.raises(ValueError, match="n_m must be at least 2"):
        li.integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            n_m=1,
        )


def test_integrated_number_density_rejects_nonfinite_magnitude_lower_bound() -> None:
    """Tests that non-finite lower magnitude bounds are rejected."""
    with pytest.raises(ValueError, match="m_bright contains NaN or infinite values"):
        li.integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            m_bright=np.nan,
            m_faint=-18.0,
        )


def test_integrated_number_density_rejects_nonfinite_magnitude_upper_bound() -> None:
    """Tests that non-finite upper magnitude bounds are rejected."""
    with pytest.raises(ValueError, match="m_faint contains NaN or infinite values"):
        li.integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            m_bright=-24.0,
            m_faint=np.inf,
        )


def test_integrated_number_density_rejects_nonfinite_lf_values() -> None:
    """Tests that non-finite luminosity function values are rejected."""

    def bad_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return non-finite LF values."""
        return np.full_like(m_abs, np.nan, dtype=float)

    with pytest.raises(ValueError, match="lf contains NaN or infinite values"):
        li.integrated_number_density(
            [0.1, 0.2],
            bad_lf,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_integrated_number_density_rejects_negative_lf_values() -> None:
    """Tests that negative luminosity function values are rejected."""

    def bad_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return negative LF values."""
        return -np.ones_like(m_abs, dtype=float)

    with pytest.raises(ValueError, match="lf must be non-negative"):
        li.integrated_number_density(
            [0.1, 0.2],
            bad_lf,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_integrated_number_density_rejects_unbroadcastable_lf_values() -> None:
    """Tests that unbroadcastable luminosity function outputs are rejected."""

    def bad_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return LF values with an invalid shape."""
        return np.ones((3, 3), dtype=float)

    with pytest.raises(
        ValueError,
        match="lf must return values broadcastable",
    ):
        li.integrated_number_density(
            [0.1, 0.2],
            bad_lf,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_lf_weighted_integral_applies_constant_weight() -> None:
    """Tests that weighted LF integration applies a constant weight."""

    def weight(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return constant weights."""
        return 3.0 * np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)

    result = li.lf_weighted_integral(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=weight,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([18.0, 18.0]))


def test_lf_weighted_integral_applies_magnitude_weight() -> None:
    """Tests that weighted LF integration supports magnitude-dependent weights."""

    def weight(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return a positive magnitude-dependent weight."""
        return np.asarray(m_abs + 25.0, dtype=float)

    result = li.lf_weighted_integral(
        0.1,
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=weight,
        n_m=128,
    )

    assert result == pytest.approx(24.0)


def test_lf_weighted_integral_rejects_nonfinite_weight_values() -> None:
    """Tests that non-finite weight values are rejected."""

    def bad_weight_fn(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return non-finite weights."""
        return np.full_like(m_abs, np.nan, dtype=float)

    with pytest.raises(ValueError, match="weight contains NaN or infinite values"):
        li.lf_weighted_integral(
            [0.1, 0.2],
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            weight=bad_weight_fn,
        )


def test_lf_weighted_integral_accepts_negative_weight_values() -> None:
    """Tests that negative weights produce signed LF integrals."""

    def weight(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return negative weights."""
        return -np.ones_like(m_abs, dtype=float)

    result = li.lf_weighted_integral(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=weight,
    )

    np.testing.assert_allclose(result, [-6.0, -6.0])


def test_lf_weighted_integral_rejects_unbroadcastable_weight_values() -> None:
    """Tests that unbroadcastable weight outputs are rejected."""

    def bad_weight_fn(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return weights with an invalid shape."""
        return np.ones((3, 3), dtype=float)

    with pytest.raises(
        ValueError,
        match="weight must return values broadcastable",
    ):
        li.lf_weighted_integral(
            [0.1, 0.2],
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            weight=bad_weight_fn,
        )


def test_selection_weighted_number_density_matches_weighted_integral() -> None:
    """Tests that selection-weighted density applies the selection function."""

    def selection(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Return a constant fifty-percent selection."""
        return 0.5 * np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)

    result = li.selection_weighted_number_density(
        [0.1, 0.2],
        double_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        selection=selection,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_integrated_luminosity_density_uses_reference_magnitude() -> None:
    """Tests that the implementation correctly handles luminosity-density integration with relative luminosity weights."""
    result = li.integrated_luminosity_density(
        0.1,
        constant_lf,
        m_bright=0.0,
        m_faint=1.0,
        m_reference=0.0,
        n_m=1024,
    )

    expected = (1.0 - 10.0**-0.4) / (0.4 * np.log(10.0))
    assert result == pytest.approx(expected, rel=1.0e-5)


def test_integrated_luminosity_density_rejects_nonfinite_reference() -> None:
    """Tests that luminosity-density integration rejects non-finite references."""
    with pytest.raises(ValueError, match="m_reference must be finite"):
        li.integrated_luminosity_density(
            0.1,
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            m_reference=np.nan,
        )


def test_mean_luminosity_returns_luminosity_density_over_number_density() -> None:
    """Tests that mean luminosity divides luminosity density by number density."""
    result = li.mean_luminosity(
        0.1,
        constant_lf,
        m_bright=0.0,
        m_faint=1.0,
        m_reference=0.0,
        n_m=1024,
    )

    expected = (1.0 - 10.0**-0.4) / (0.4 * np.log(10.0))
    assert result == pytest.approx(expected, rel=1.0e-5)


def test_mean_luminosity_returns_zero_for_zero_number_density() -> None:
    """Tests that mean luminosity is zero when number density is zero."""
    result = li.mean_luminosity(
        [0.1, 0.2],
        zero_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        m_reference=0.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_cumulative_number_density_brighter_than_threshold() -> None:
    """Tests that the implementation correctly handles cumulative number density brighter than a threshold."""
    result = li.cumulative_number_density(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-21.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([3.0, 3.0]))


def test_cumulative_number_density_fainter_than_threshold() -> None:
    """Tests that the implementation correctly handles cumulative number density fainter than a threshold."""
    result = li.cumulative_number_density(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-21.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=False,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([3.0, 3.0]))


def test_cumulative_number_density_clips_bright_threshold_to_faint_bound() -> None:
    """Tests that brighter-than cumulative density clips to the faint bound."""
    result = li.cumulative_number_density(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-17.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_cumulative_number_density_returns_zero_for_too_bright_threshold() -> None:
    """Tests that brighter-than cumulative density is zero for too-bright cuts."""
    result = li.cumulative_number_density(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-25.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_cumulative_number_density_clips_faint_threshold_to_bright_bound() -> None:
    """Tests that fainter-than cumulative density clips to the bright bound."""
    result = li.cumulative_number_density(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-25.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=False,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_cumulative_number_density_returns_zero_for_too_faint_threshold() -> None:
    """Tests that fainter-than cumulative density is zero for too-faint cuts."""
    result = li.cumulative_number_density(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-17.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=False,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_cumulative_number_density_supports_array_thresholds() -> None:
    """Tests that cumulative number density supports redshift-dependent thresholds."""
    result = li.cumulative_number_density(
        [0.1, 0.2, 0.3],
        constant_lf,
        m_threshold=np.array([-22.0, -21.0, -20.0]),
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([2.0, 3.0, 4.0]))


def test_cumulative_number_density_rejects_negative_redshift() -> None:
    """Tests that cumulative number density rejects negative redshifts."""
    with pytest.raises(ValueError, match="Redshift z must be >= 0"):
        li.cumulative_number_density(
            [-0.1, 0.2],
            constant_lf,
            m_threshold=-21.0,
            m_bright=-24.0,
            m_faint=-18.0,
        )


def test_integrated_number_density_window_uses_absolute_bounds() -> None:
    """Tests that the implementation correctly handles magnitude-window density with direct absolute magnitude bounds."""
    result = li.integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_integrated_number_density_window_supports_mixed_bounds() -> None:
    """Tests that the implementation correctly handles magnitude-window density with one apparent and one absolute bound."""

    def luminosity_distance_mpc(z: np.ndarray) -> np.ndarray:
        """Return a constant luminosity distance."""
        return 10.0 * np.ones_like(z, dtype=float)

    result = li.integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        apparent_m_faint=12.0,
        luminosity_distance_mpc=luminosity_distance_mpc,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_integrated_number_density_window_rejects_missing_bright_bound() -> None:
    """Tests that magnitude-window density requires a bright bound."""
    with pytest.raises(
        ValueError,
        match="Must provide either m_bright or apparent_m_bright",
    ):
        li.integrated_number_density(
            0.1,
            constant_lf,
            m_faint=-18.0,
        )


def test_integrated_number_density_window_rejects_missing_faint_bound() -> None:
    """Tests that magnitude-window density requires a faint bound."""
    with pytest.raises(
        ValueError,
        match="Must provide either m_faint or apparent_m_faint",
    ):
        li.integrated_number_density(
            0.1,
            constant_lf,
            m_bright=-24.0,
        )


def test_integrated_number_density_window_rejects_duplicate_bright_bounds() -> None:
    """Tests that absolute and apparent bright bounds cannot both be supplied."""
    with pytest.raises(
        ValueError,
        match="Provide only one of m_bright or apparent_m_bright",
    ):
        li.integrated_number_density(
            0.1,
            constant_lf,
            m_bright=-24.0,
            apparent_m_bright=18.0,
            m_faint=-18.0,
        )


def test_integrated_number_density_window_requires_distance_for_apparent_bounds() -> (
    None
):
    """Tests that apparent magnitude bounds require a distance callable."""
    with pytest.raises(
        ValueError,
        match="luminosity_distance_mpc is required",
    ):
        li.integrated_number_density(
            0.1,
            constant_lf,
            apparent_m_bright=18.0,
            m_faint=-18.0,
        )


def test_integrated_number_density_window_applies_k_and_e_corrections() -> None:
    """Tests that the implementation correctly handles apparent magnitude conversion with k- and e-corrections."""

    def luminosity_distance_mpc(z: np.ndarray) -> np.ndarray:
        """Return a constant luminosity distance."""
        return 10.0 * np.ones_like(z, dtype=float)

    def k_correction(z: np.ndarray) -> np.ndarray:
        """Return a constant k-correction."""
        return 1.0 * np.ones_like(z, dtype=float)

    def e_correction(z: np.ndarray) -> np.ndarray:
        """Return a constant e-correction."""
        return 0.5 * np.ones_like(z, dtype=float)

    result = li.integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        apparent_m_faint=12.0,
        luminosity_distance_mpc=luminosity_distance_mpc,
        k_correction=k_correction,
        e_correction=e_correction,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([4.5, 4.5]))


def test_luminosity_weight_matches_expected_scaling() -> None:
    """Tests that luminosity weights follow the expected magnitude scaling."""
    magnitudes = np.array([0.0, 2.5, 5.0])
    result = li.luminosity_weight(magnitudes)
    expected = np.array([1.0, 0.1, 0.01])
    np.testing.assert_allclose(result, expected)


def test_luminosity_weight_respects_reference_magnitude() -> None:
    """Tests that the reference magnitude shifts the luminosity zero-point."""
    result = li.luminosity_weight(
        np.array([1.0, 2.0]),
        m_reference=1.0,
    )
    expected = np.array([1.0, 10.0 ** (-0.4)])
    np.testing.assert_allclose(result, expected)


def test_luminosity_weight_rejects_nonfinite_reference() -> None:
    """Tests that non-finite luminosity-weight references raise ValueError."""
    with pytest.raises(ValueError, match="m_reference must be finite"):
        li.luminosity_weight(-20.0, m_reference=np.nan)


@pytest.mark.parametrize("beta", [0.0, 0.5, 1.0, 1.1, 2.0, -1.0, -0.5])
def test_luminosity_weight_exponent(beta: float) -> None:
    """Tests that luminosity weights support arbitrary finite exponents."""
    magnitudes = np.array([-22.5, -20.0, -17.5])

    result = li.luminosity_weight(
        magnitudes,
        m_reference=-20.0,
        beta=beta,
    )

    expected = np.array([10.0, 1.0, 0.1]) ** beta

    np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize("beta", [np.nan, np.inf, -np.inf])
def test_luminosity_weight_rejects_nonfinite_beta(beta: float) -> None:
    """Tests that non-finite luminosity exponents raise ValueError."""
    with pytest.raises(ValueError, match="beta must be finite"):
        li.luminosity_weight(-20.0, beta=beta)


@pytest.mark.parametrize("beta", [2.0, -2.0])
def test_luminosity_weight_exponent_clips_extreme_values(
    beta: float,
) -> None:
    """Tests that generalized luminosity weights remain numerically bounded."""
    result = li.luminosity_weight(
        np.array([-1000.0, 1000.0]),
        beta=beta,
    )

    expected = np.array([1.0e300, 1.0e-300])

    if beta < 0:
        expected = expected[::-1]

    np.testing.assert_allclose(result, expected, atol=0.0)


def test_luminosity_weight_default_exponent() -> None:
    """Tests that the default luminosity exponent preserves existing weights."""
    magnitudes = np.array([-24.0, -22.0, -20.0])

    np.testing.assert_array_equal(
        li.luminosity_weight(magnitudes),
        li.luminosity_weight(magnitudes, beta=1.0),
    )


def test_lf_weighted_average_luminosity_exponent() -> None:
    """Tests that luminosity exponents propagate through weighted averages."""
    result = li.lf_weighted_average(
        [0.1, 0.2],
        constant_lf,
        m_bright=-22.5,
        m_faint=-17.5,
        weight=li.luminosity_weight,
        weight_kwargs={"m_reference": -20.0, "beta": 2.0},
        n_m=4096,
    )

    expected = (100.0 - 0.01) / (4.0 * np.log(10.0))

    np.testing.assert_allclose(result, expected, rtol=1e-6)


def test_selection_fraction_returns_selected_over_total_density() -> None:
    """Tests that selection fraction returns selected density over total density."""
    result = li.selection_fraction(
        [0.1, 0.2],
        constant_lf,
        m_selected_bright=-22.0,
        m_selected_faint=-18.0,
        m_total_bright=-24.0,
        m_total_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([4.0 / 6.0, 4.0 / 6.0]))


def test_selection_fraction_supports_redshift_dependent_bounds() -> None:
    """Tests that selection fraction supports redshift-dependent windows."""
    result = li.selection_fraction(
        [0.1, 0.2, 0.3],
        constant_lf,
        m_selected_bright=np.array([-23.0, -22.0, -21.0]),
        m_selected_faint=-18.0,
        m_total_bright=-24.0,
        m_total_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([5.0 / 6.0, 4.0 / 6.0, 3.0 / 6.0]))


def test_selection_fraction_returns_zero_for_zero_total_density() -> None:
    """Tests that selection fraction is zero when total density is zero."""
    result = li.selection_fraction(
        [0.1, 0.2],
        zero_lf,
        m_selected_bright=-22.0,
        m_selected_faint=-18.0,
        m_total_bright=-24.0,
        m_total_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_cumulative_selection_function_brighter_than_threshold() -> None:
    """Tests that brighter-than selection equals cumulative over total density."""
    result = li.cumulative_selection_function(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-21.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.5, 0.5]))


def test_cumulative_selection_function_fainter_than_threshold() -> None:
    """Tests that fainter-than selection equals cumulative over total density."""
    result = li.cumulative_selection_function(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-21.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=False,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.5, 0.5]))


def test_cumulative_selection_function_is_one_for_faint_brighter_than_cut() -> None:
    """Tests that brighter-than selection is one for a cut past the faint bound."""
    result = li.cumulative_selection_function(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-17.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([1.0, 1.0]))


def test_cumulative_selection_function_is_zero_for_bright_brighter_than_cut() -> None:
    """Tests that brighter-than selection is zero for a cut past the bright bound."""
    result = li.cumulative_selection_function(
        [0.1, 0.2],
        constant_lf,
        m_threshold=-25.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_cumulative_selection_function_supports_array_thresholds() -> None:
    """Tests that cumulative selection supports redshift-dependent thresholds."""
    result = li.cumulative_selection_function(
        [0.1, 0.2, 0.3],
        constant_lf,
        m_threshold=np.array([-22.0, -21.0, -20.0]),
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([2.0 / 6.0, 3.0 / 6.0, 4.0 / 6.0]))


def test_cumulative_selection_function_returns_zero_for_zero_total_density() -> None:
    """Tests that cumulative selection is zero when total density is zero."""
    result = li.cumulative_selection_function(
        [0.1, 0.2],
        zero_lf,
        m_threshold=-21.0,
        m_bright=-24.0,
        m_faint=-18.0,
        brighter_than=True,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_private_bind_static_lf_wraps_redshift_independent_model() -> None:
    """Tests that static LF binding ignores redshift and preserves parameters."""

    def static_model(m_abs: np.ndarray, *, amplitude: float) -> np.ndarray:
        """Return a static constant LF."""
        return amplitude * np.ones_like(m_abs, dtype=float)

    lf = li._bind_static_lf(static_model, amplitude=3.0)

    result = li.integrated_number_density(
        [0.1, 0.2],
        lf,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([18.0, 18.0]))


def test_private_bind_lf_wraps_redshift_dependent_model() -> None:
    """Tests that LF binding passes redshift and preserves parameters."""

    def evolving_model(
        m_abs: np.ndarray,
        z: np.ndarray,
        *,
        amplitude: float,
    ) -> np.ndarray:
        """Return a redshift-dependent constant LF."""
        return amplitude * (1.0 + z) * np.ones_like(m_abs, dtype=float)

    lf = li._bind_lf(evolving_model, amplitude=2.0)

    result = li.integrated_number_density(
        [0.0, 1.0],
        lf,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([12.0, 24.0]))


def test_luminosity_weight_rejects_nonfinite_absolute_mag() -> None:
    """Tests that luminosity weights reject non-finite magnitudes."""
    with pytest.raises(
        ValueError, match="absolute_mag contains NaN or infinite values"
    ):
        li.luminosity_weight([0.0, np.nan, 1.0])


def test_luminosity_weight_clips_extreme_values() -> None:
    """Tests that luminosity weights are clipped to finite numerical bounds."""
    result = li.luminosity_weight(np.array([-1000.0, 1000.0]))

    np.testing.assert_allclose(result, np.array([1.0e300, 1.0e-300]))


def test_lf_weighted_integral_accepts_scalar_weight_output() -> None:
    """Tests that scalar weight outputs broadcast over the LF grid."""

    def weight(m_abs: np.ndarray, z: np.ndarray) -> float:
        return 2.0

    result = li.lf_weighted_integral(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=weight,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([12.0, 12.0]))


def test_selection_weighted_number_density_rejects_negative_selection() -> None:
    """Tests that negative selection values are rejected."""

    def selection(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        return -np.ones_like(m_abs, dtype=float)

    with pytest.raises(ValueError, match="selection must lie between 0 and 1"):
        li.selection_weighted_number_density(
            [0.1, 0.2],
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            selection=selection,
        )


def test_integrated_number_density_window_rejects_duplicate_faint_bounds() -> None:
    """Tests that absolute and apparent faint bounds cannot both be supplied."""
    with pytest.raises(
        ValueError,
        match="Provide only one of m_faint or apparent_m_faint",
    ):
        li.integrated_number_density(
            0.1,
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            apparent_m_faint=22.0,
        )


def test_integrated_number_density_window_rejects_nonpositive_luminosity_distance() -> (
    None
):
    """Tests that apparent bounds reject non-positive luminosity distances."""

    def luminosity_distance_mpc(z: np.ndarray) -> np.ndarray:
        return np.zeros_like(z, dtype=float)

    with pytest.raises(
        ValueError,
        match="luminosity_distance_mpc must be positive",
    ):
        li.integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_bright=18.0,
            m_faint=-18.0,
            luminosity_distance_mpc=luminosity_distance_mpc,
        )


def test_integrated_number_density_window_rejects_nonfinite_k_correction() -> None:
    """Tests that non-finite k-corrections are rejected."""

    def luminosity_distance_mpc(z: np.ndarray) -> np.ndarray:
        return 10.0 * np.ones_like(z, dtype=float)

    def k_correction(z: np.ndarray) -> np.ndarray:
        return np.full_like(z, np.nan, dtype=float)

    with pytest.raises(
        ValueError, match="k_correction contains NaN or infinite values"
    ):
        li.integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_bright=18.0,
            m_faint=-18.0,
            luminosity_distance_mpc=luminosity_distance_mpc,
            k_correction=k_correction,
        )


@pytest.mark.parametrize(
    "magnitudes",
    [
        -20.0,
        [-24.0, -22.0, -20.0, -18.0],
        np.array([[-24.0, -22.0], [-20.0, -18.0]]),
        np.array([-2000.0, 0.0, 2000.0]),
    ],
)
@pytest.mark.parametrize("m_reference", [0.0, -20.5, 10.0])
def test_luminosity_weight_matches_photometry(
    magnitudes,
    m_reference,
) -> None:
    """Tests that consistent results are obtained from LF and photometric luminosity weights."""
    from lfkit.photometry import luminosity_ratio

    result = li.luminosity_weight(
        magnitudes,
        m_reference=m_reference,
    )
    expected = luminosity_ratio(
        magnitudes,
        reference_magnitude=m_reference,
    )

    np.testing.assert_array_equal(result, expected)


def test_luminosity_weight_is_independent_of_redshift() -> None:
    """Tests that relative luminosity weights are independent of redshift."""
    magnitudes = np.array([-24.0, -22.0, -20.0])

    result = li.luminosity_weight(
        magnitudes,
        np.array([0.1, 0.5, 1.0]),
        m_reference=-20.5,
    )
    expected = li.luminosity_weight(
        magnitudes,
        m_reference=-20.5,
    )

    np.testing.assert_array_equal(result, expected)


@pytest.mark.parametrize("weight", [-2.0, -1.0, 0.0, 0.5, 1.0, 2.0])
def test_weighted_integral_numerical_weight(weight) -> None:
    """Tests that the implementation correctly handles number density with constant numerical weights."""
    from lfkit.models import schechter

    z = np.linspace(0.1, 2.0, 10)
    kwargs = {
        "m_bright": -24.0,
        "m_faint": -18.0,
        "lf_kwargs": {
            "phi_star": 1e-3,
            "m_star": -20.5,
            "alpha": -1.1,
        },
    }

    expected = li.integrated_number_density(z, schechter, **kwargs)

    result = li.lf_weighted_integral(
        z,
        schechter,
        weight=weight,
        **kwargs,
    )

    np.testing.assert_allclose(result, weight * expected)


def test_weighted_integral_array_weights() -> None:
    """Tests that the implementation correctly handles redshift-dependent numerical weights."""
    from lfkit.models import schechter

    z = np.linspace(0.1, 2.0, 10)
    weights = np.linspace(0.1, 1.0, z.size)

    kwargs = {
        "m_bright": -24.0,
        "m_faint": -18.0,
        "lf_kwargs": {
            "phi_star": 1e-3,
            "m_star": -20.5,
            "alpha": -1.1,
        },
    }

    expected = li.integrated_number_density(z, schechter, **kwargs)

    result = li.lf_weighted_integral(
        z,
        schechter,
        weight=weights,
        **kwargs,
    )

    np.testing.assert_allclose(result, weights * expected)


@pytest.mark.parametrize("m_reference", [-20.5, 0.0, 5.0])
def test_weighted_integral_luminosity_kwargs(m_reference) -> None:
    """Tests that the implementation correctly handles luminosity weighting with a reference magnitude."""
    from lfkit.models import schechter

    z = np.linspace(0.1, 2.0, 10)
    kwargs = {
        "m_bright": -24.0,
        "m_faint": -18.0,
        "lf_kwargs": {
            "phi_star": 1e-3,
            "m_star": -20.5,
            "alpha": -1.1,
        },
    }

    result = li.lf_weighted_integral(
        z,
        schechter,
        weight=li.luminosity_weight,
        weight_kwargs={"m_reference": m_reference},
        **kwargs,
    )

    expected = li.integrated_luminosity_density(
        z,
        schechter,
        m_reference=m_reference,
        **kwargs,
    )

    np.testing.assert_allclose(result, expected)


def test_selection_weighted_density_kwargs() -> None:
    """Tests that the implementation correctly handles parameterized selection weights."""
    from lfkit.models import schechter

    def selection(magnitude, redshift, *, fraction):
        """Return a constant selection fraction."""
        return fraction

    z = np.linspace(0.1, 2.0, 10)
    kwargs = {
        "m_bright": -24.0,
        "m_faint": -18.0,
        "lf_kwargs": {
            "phi_star": 1e-3,
            "m_star": -20.5,
            "alpha": -1.1,
        },
    }

    result = li.selection_weighted_number_density(
        z,
        schechter,
        selection=selection,
        selection_kwargs={"fraction": 0.75},
        **kwargs,
    )

    expected = li.integrated_number_density(z, schechter, **kwargs)

    np.testing.assert_allclose(result, 0.75 * expected)


@pytest.mark.parametrize("weight", [np.nan, np.inf, -np.inf])
def test_weighted_integral_invalid_numerical_weight(weight) -> None:
    """Tests that the implementation rejects invalid ordinary LF weights."""
    from lfkit.models import schechter

    with pytest.raises(ValueError):
        li.lf_weighted_integral(
            0.5,
            schechter,
            m_bright=-24.0,
            m_faint=-18.0,
            weight=weight,
            lf_kwargs={
                "phi_star": 1e-3,
                "m_star": -20.5,
                "alpha": -1.1,
            },
        )


def test_weighted_integral_rejects_numerical_weight_kwargs() -> None:
    """Tests that the implementation rejects callable arguments for numerical weights."""
    from lfkit.models import schechter

    with pytest.raises(TypeError, match="requires a callable"):
        li.lf_weighted_integral(
            0.5,
            schechter,
            m_bright=-24.0,
            m_faint=-18.0,
            weight=0.5,
            weight_kwargs={"amplitude": 2.0},
            lf_kwargs={
                "phi_star": 1e-3,
                "m_star": -20.5,
                "alpha": -1.1,
            },
        )


def test_smooth_magnitude_selection_matches_logistic() -> None:
    """Tests that the implementation correctly handles the selection probability against the logistic expression."""
    magnitude = np.linspace(-24.0, -14.0, 100)
    m_limit = -19.0
    width = 0.35

    expected = 1.0 / (1.0 + np.exp((magnitude - m_limit) / width))

    result = li.smooth_magnitude_selection(
        magnitude,
        m_limit=m_limit,
        width=width,
    )

    np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize("m_limit", [-22.0, -19.0, -16.0])
@pytest.mark.parametrize("width", [0.01, 0.35, 2.0])
def test_smooth_magnitude_selection_midpoint(
    m_limit,
    width,
) -> None:
    """Tests that the implementation correctly handles the selection probability at the limiting magnitude."""
    result = li.smooth_magnitude_selection(
        m_limit,
        m_limit=m_limit,
        width=width,
    )

    assert result == pytest.approx(0.5)


def test_smooth_magnitude_selection_monotonicity() -> None:
    """Tests that the implementation correctly handles decreasing selection probability towards faint magnitudes."""
    magnitude = np.linspace(-24.0, -14.0, 100)

    result = li.smooth_magnitude_selection(
        magnitude,
        m_limit=-19.0,
    )

    assert np.all(np.diff(result) <= 0.0)
    assert np.all((result >= 0.0) & (result <= 1.0))


def test_smooth_magnitude_selection_extreme_magnitudes() -> None:
    """Tests that the implementation correctly handles selection probabilities far from the limiting magnitude."""
    result = li.smooth_magnitude_selection(
        [-2000.0, -19.0, 2000.0],
        m_limit=-19.0,
        width=0.01,
    )

    np.testing.assert_array_equal(result, [1.0, 0.5, 0.0])


def test_smooth_magnitude_selection_array_thresholds() -> None:
    """Tests that the implementation correctly handles numerical conditioning-dependent magnitude thresholds."""
    magnitude = np.linspace(-24.0, -14.0, 100)[None, :]
    z = np.linspace(0.1, 2.0, 20)[:, None]
    m_limit = -18.5 - 1.2 * z

    result = li.smooth_magnitude_selection(
        magnitude,
        z,
        m_limit=m_limit,
        width=0.35,
    )

    expected = 1.0 / (1.0 + np.exp((magnitude - m_limit) / 0.35))

    assert result.shape == (20, 100)
    np.testing.assert_allclose(result, expected)


def test_smooth_magnitude_selection_array_widths() -> None:
    """Tests that the implementation correctly handles conditioning-dependent selection widths."""
    magnitude = np.linspace(-24.0, -14.0, 100)[None, :]
    z = np.linspace(0.1, 2.0, 20)[:, None]
    width = 0.1 + 0.2 * z

    result = li.smooth_magnitude_selection(
        magnitude,
        z,
        m_limit=-19.0,
        width=width,
    )

    expected = 1.0 / (1.0 + np.exp((magnitude + 19.0) / width))

    np.testing.assert_allclose(result, expected)


def test_smooth_magnitude_selection_callable_threshold() -> None:
    """Tests that the implementation correctly handles callable magnitude thresholds."""

    def threshold(z):
        """Return a redshift-dependent limiting magnitude."""
        return -18.5 - 1.2 * z

    z = np.linspace(0.1, 2.0, 20)
    magnitude = np.full_like(z, -19.0)

    result = li.smooth_magnitude_selection(
        magnitude,
        z,
        m_limit=threshold,
    )

    expected = li.smooth_magnitude_selection(
        magnitude,
        z,
        m_limit=threshold(z),
    )

    np.testing.assert_allclose(result, expected)


def test_smooth_magnitude_selection_declarative_threshold() -> None:
    """Tests that the implementation correctly handles named parameter models for limiting magnitudes."""
    magnitude = np.linspace(-24.0, -14.0, 100)[None, :]
    z = np.linspace(0.1, 2.0, 20)[:, None]

    config = {
        "model": "linear",
        "intercept": -18.5,
        "slope": -1.2,
    }

    result = li.smooth_magnitude_selection(
        magnitude,
        z,
        m_limit=config,
    )

    expected = li.smooth_magnitude_selection(
        magnitude,
        z,
        m_limit=-18.5 - 1.2 * z,
    )

    np.testing.assert_allclose(result, expected)

    assert config == {
        "model": "linear",
        "intercept": -18.5,
        "slope": -1.2,
    }


@pytest.mark.parametrize("width", [0.0, -0.1, np.nan, np.inf])
def test_smooth_magnitude_selection_invalid_width(width) -> None:
    """Tests that the implementation rejects invalid selection widths."""
    with pytest.raises(ValueError, match="width"):
        li.smooth_magnitude_selection(
            -19.0,
            m_limit=-19.0,
            width=width,
        )


@pytest.mark.parametrize("m_limit", [np.nan, np.inf, -np.inf])
def test_smooth_magnitude_selection_invalid_threshold(m_limit) -> None:
    """Tests that the implementation rejects non-finite limiting magnitudes."""
    with pytest.raises(ValueError, match="m_limit"):
        li.smooth_magnitude_selection(
            -19.0,
            m_limit=m_limit,
        )


@pytest.mark.parametrize("magnitude", [np.nan, np.inf, -np.inf])
def test_smooth_magnitude_selection_invalid_magnitude(
    magnitude,
) -> None:
    """Tests that the implementation rejects non-finite absolute magnitudes."""
    with pytest.raises(ValueError, match="absolute_mag"):
        li.smooth_magnitude_selection(
            magnitude,
            m_limit=-19.0,
        )


def test_smooth_magnitude_selection_requires_condition() -> None:
    """Tests that the implementation correctly handles conditioning requirements for named threshold models."""
    with pytest.raises(ValueError, match="conditioning variable"):
        li.smooth_magnitude_selection(
            -19.0,
            m_limit={
                "model": "linear",
                "intercept": -18.5,
                "slope": -1.2,
            },
        )


def test_smooth_magnitude_selection_callable_requires_condition() -> None:
    """Tests that the implementation correctly handles conditioning requirements for callable thresholds."""

    def threshold(z):
        """Return a redshift-dependent limiting magnitude."""
        return -18.5 - z

    with pytest.raises(ValueError, match="conditioning variable"):
        li.smooth_magnitude_selection(
            -19.0,
            m_limit=threshold,
        )


def test_smooth_magnitude_selection_public_export() -> None:
    """Tests that the implementation correctly handles the public selection function interface."""
    from lfkit.lf import smooth_magnitude_selection

    assert smooth_magnitude_selection is li.smooth_magnitude_selection


@pytest.mark.parametrize("width", [0.01, 0.35, 1.0])
def test_smooth_selection_integral_analytic(width) -> None:
    """Tests that the implementation correctly handles smooth selection against an analytical integral."""

    def constant_lf(magnitude):
        """Return a constant luminosity function."""
        return np.ones_like(magnitude)

    result = li.selection_weighted_number_density(
        np.linspace(0.1, 2.0, 10),
        constant_lf,
        selection=li.smooth_magnitude_selection,
        selection_kwargs={
            "m_limit": -20.0,
            "width": width,
        },
        m_bright=-24.0,
        m_faint=-16.0,
        n_m=1000,
    )

    np.testing.assert_allclose(
        result,
        4.0,
        rtol=1e-12,
        atol=1e-12,
    )


def test_smooth_selection_integral_declarative_threshold() -> None:
    """Tests that the implementation correctly handles selected galaxy densities with evolving magnitude limits."""
    from lfkit.models import schechter

    z = np.linspace(0.1, 2.0, 20)
    magnitude = np.linspace(-24.0, -14.0, 1000)

    lf_kwargs = {
        "phi_star": 1e-3,
        "m_star": -20.5,
        "alpha": -1.1,
    }

    result = li.selection_weighted_number_density(
        z,
        schechter,
        lf_kwargs=lf_kwargs,
        selection=li.smooth_magnitude_selection,
        selection_kwargs={
            "m_limit": {
                "model": "linear",
                "intercept": -18.5,
                "slope": -1.2,
            },
            "width": 0.35,
        },
        m_bright=-24.0,
        m_faint=-14.0,
        n_m=1000,
    )

    m_limit = -18.5 - 1.2 * z[:, None]

    selection = 1.0 / (1.0 + np.exp((magnitude[None, :] - m_limit) / 0.35))

    phi = schechter(magnitude, **lf_kwargs)

    expected = np.trapezoid(
        selection * phi,
        x=magnitude,
        axis=-1,
    )

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.parametrize("selection", [0.0, 0.25, 0.5, 1.0])
def test_selection_probability_bounds(selection) -> None:
    """Tests that valid selection probabilities scale the number density."""
    result = li.selection_weighted_number_density(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        selection=selection,
    )

    np.testing.assert_allclose(result, 6.0 * selection)


@pytest.mark.parametrize("selection", [-0.1, 1.1, 2.0])
def test_selection_rejects_invalid_probabilities(selection) -> None:
    """Tests that selection probabilities outside the unit interval are rejected."""
    with pytest.raises(ValueError, match="must lie between 0 and 1"):
        li.selection_weighted_number_density(
            [0.1, 0.2],
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            selection=selection,
        )


@pytest.mark.parametrize("selection", [np.nan, np.inf, -np.inf])
def test_selection_rejects_nonfinite_probabilities(selection) -> None:
    """Tests that non-finite selection probabilities are rejected."""
    with pytest.raises(ValueError, match="selection"):
        li.selection_weighted_number_density(
            0.5,
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            selection=selection,
        )


def test_signed_magnitude_dependent_weight() -> None:
    """Tests that signed magnitude-dependent weights give the expected integral."""

    def weight(magnitude, redshift):
        """Return a weight that changes sign within the integration range."""
        return magnitude + 22.0

    result = li.lf_weighted_integral(
        [0.1, 0.2],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=weight,
    )

    np.testing.assert_allclose(result, 6.0)


def test_signed_array_weights() -> None:
    """Tests that signed numerical weights broadcast across redshift."""
    weights = np.array([-2.0, 0.0, 3.0])

    result = li.lf_weighted_integral(
        [0.1, 0.2, 0.3],
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=weights,
    )

    np.testing.assert_allclose(result, 6.0 * weights)


def test_weighted_integral_rejects_none() -> None:
    """Tests that a required weight cannot be None."""
    with pytest.raises(TypeError, match="weight"):
        li.lf_weighted_integral(
            0.5,
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            weight=None,
        )


def test_selection_rejects_none() -> None:
    """Tests that a required selection probability cannot be None."""
    with pytest.raises(TypeError, match="selection"):
        li.selection_weighted_number_density(
            0.5,
            constant_lf,
            m_bright=-24.0,
            m_faint=-18.0,
            selection=None,
        )


@pytest.mark.parametrize(
    "selected_bright, selected_faint",
    [
        (-25.0, -20.0),
        (-22.0, -17.0),
        (-25.0, -17.0),
        (-28.0, -25.0),
        (-17.0, -15.0),
    ],
)
def test_selection_fraction_rejects_outside_windows(
    selected_bright,
    selected_faint,
) -> None:
    """Tests that nonempty selected windows must lie within the total window."""
    with pytest.raises(ValueError, match="must lie within"):
        li.selection_fraction(
            0.5,
            constant_lf,
            m_selected_bright=selected_bright,
            m_selected_faint=selected_faint,
            m_total_bright=-24.0,
            m_total_faint=-18.0,
        )


def test_selection_fraction_rejects_outside_array_window() -> None:
    """Tests that containment is enforced for every redshift-dependent window."""
    with pytest.raises(ValueError, match="must lie within"):
        li.selection_fraction(
            [0.1, 0.2, 0.3],
            constant_lf,
            m_selected_bright=[-23.0, -25.0, -21.0],
            m_selected_faint=-18.0,
            m_total_bright=-24.0,
            m_total_faint=-18.0,
        )


@pytest.mark.parametrize(
    "selected_bright, selected_faint",
    [
        (-20.0, -20.0),
        (-18.0, -22.0),
        (-26.0, -26.0),
        (-16.0, -16.0),
    ],
)
def test_selection_fraction_empty_windows(
    selected_bright,
    selected_faint,
) -> None:
    """Tests that empty selected magnitude windows return zero."""
    result = li.selection_fraction(
        [0.1, 0.2],
        constant_lf,
        m_selected_bright=selected_bright,
        m_selected_faint=selected_faint,
        m_total_bright=-24.0,
        m_total_faint=-18.0,
    )

    np.testing.assert_array_equal(result, [0.0, 0.0])


def test_selection_fraction_identical_windows() -> None:
    """Tests that identical nonempty magnitude windows give unit fractions."""
    result = li.selection_fraction(
        [0.1, 0.2],
        linear_magnitude_lf,
        m_selected_bright=-24.0,
        m_selected_faint=-18.0,
        m_total_bright=-24.0,
        m_total_faint=-18.0,
    )

    np.testing.assert_allclose(result, 1.0)


def test_selection_fraction_variable_total_windows() -> None:
    """Tests that selection fractions support varying parent magnitude windows."""
    result = li.selection_fraction(
        [0.1, 0.2, 0.3],
        constant_lf,
        m_selected_bright=-22.0,
        m_selected_faint=-20.0,
        m_total_bright=[-24.0, -23.0, -22.0],
        m_total_faint=-18.0,
    )

    np.testing.assert_allclose(
        result,
        [2.0 / 6.0, 2.0 / 5.0, 2.0 / 4.0],
    )


@pytest.mark.parametrize("weight", [-3.0, 0.0, 3.0])
def test_lf_weighted_average_constant_weight(weight: float) -> None:
    """Tests that constant signed weights are recovered after normalization."""
    result = li.lf_weighted_average(
        [0.1, 0.2],
        double_lf,
        m_bright=-24.0,
        m_faint=[-18.0, -20.0],
        weight=weight,
    )

    np.testing.assert_allclose(result, [weight, weight])


def test_lf_weighted_average_magnitude_weight() -> None:
    """Tests that magnitude-dependent weights are correctly normalized."""

    def weight(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        return m_abs + 25.0

    result = li.lf_weighted_average(
        0.1,
        constant_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=weight,
    )

    assert result == pytest.approx(4.0)


def test_lf_weighted_average_zero_density() -> None:
    """Tests that weighted averages are zero for zero number density."""
    result = li.lf_weighted_average(
        [0.1, 0.2],
        zero_lf,
        m_bright=-24.0,
        m_faint=-18.0,
        weight=3.0,
    )

    np.testing.assert_allclose(result, [0.0, 0.0])


@pytest.mark.parametrize("configuration", ["numerical", "callable", "declarative"])
def test_smooth_magnitude_selection_parameter_configuration(configuration):
    """Tests that selection parameters support equivalent configurations."""
    z = np.linspace(0.1, 2.0, 20)
    magnitude = np.linspace(-23.0, -17.0, 20)

    limit_kwargs = {"intercept": -20.0, "slope": -0.5}
    width_kwargs = {"intercept": 0.3, "slope": 0.1}

    if configuration == "numerical":
        kwargs = {
            "m_limit": -20.0 - 0.5 * z,
            "width": 0.3 + 0.1 * z,
        }
    elif configuration == "callable":
        kwargs = {
            "m_limit": linear,
            "m_limit_kwargs": limit_kwargs,
            "width": linear,
            "width_kwargs": width_kwargs,
        }
    else:
        kwargs = {
            "m_limit": {"model": "linear", **limit_kwargs},
            "width": {"model": "linear", **width_kwargs},
        }

    result = li.smooth_magnitude_selection(magnitude, z, **kwargs)

    limit = -20.0 - 0.5 * z
    width = 0.3 + 0.1 * z
    expected = 1.0 / (1.0 + np.exp((magnitude - limit) / width))

    np.testing.assert_allclose(result, expected)


@pytest.mark.parametrize("parameter", ["m_limit", "width"])
def test_smooth_magnitude_selection_rejects_conflicting_configuration(parameter):
    """Tests that declarative parameters reject separate callable kwargs."""
    kwargs = {"m_limit": -20.0, "width": 0.35}
    kwargs[parameter] = {
        "model": "linear",
        "intercept": 1.0,
        "slope": 0.1,
    }
    kwargs[f"{parameter}_kwargs"] = {"slope": 0.2}

    with pytest.raises(TypeError, match=f"{parameter}_kwargs cannot be used"):
        li.smooth_magnitude_selection(-20.0, 0.5, **kwargs)


@pytest.mark.parametrize("parameter", ["m_limit", "width"])
def test_smooth_magnitude_selection_rejects_numerical_parameter_kwargs(parameter):
    """Tests that numerical selection parameters reject callable kwargs."""
    kwargs = {"m_limit": -20.0, "width": 0.35}
    kwargs[f"{parameter}_kwargs"] = {"slope": 0.2}

    with pytest.raises(TypeError, match="requires a callable parameter"):
        li.smooth_magnitude_selection(-20.0, 0.5, **kwargs)


def test_smooth_magnitude_selection_rejects_nonpositive_evolving_width():
    """Tests that evolving selection widths must remain positive."""
    with pytest.raises(ValueError, match="width must be positive"):
        li.smooth_magnitude_selection(
            -20.0,
            np.array([0.0, 1.0]),
            m_limit=-20.0,
            width=linear,
            width_kwargs={"intercept": 0.3, "slope": -0.5},
        )


@pytest.mark.parametrize(
    ("bounds", "expected_calls"),
    [
        ({"m_bright": -24.0, "m_faint": -16.0}, 0),
        ({"m_bright": -24.0, "apparent_m_faint": 24.5}, 1),
        ({"apparent_m_bright": 16.0, "m_faint": -16.0}, 1),
        ({"apparent_m_bright": 16.0, "apparent_m_faint": 24.5}, 1),
    ],
)
def test_integrated_number_density_reuses_magnitude_conversion_parameters(
    bounds, expected_calls
):
    """Tests that distance and corrections are evaluated only when needed."""
    z = np.linspace(0.1, 1.5, 100)

    distance = Mock(wraps=linear)
    k_correction = Mock(wraps=linear)
    e_correction = Mock(wraps=linear)

    result = li.integrated_number_density(
        z,
        schechter,
        **bounds,
        luminosity_distance_mpc=distance,
        luminosity_distance_kwargs={
            "intercept": 100.0,
            "slope": 4000.0,
        },
        k_correction=k_correction,
        k_correction_kwargs={"intercept": 0.0, "slope": 0.5},
        e_correction=e_correction,
        e_correction_kwargs={"intercept": 0.0, "slope": -0.3},
        lf_kwargs={
            "phi_star": 1e-3,
            "m_star": -21.0,
            "alpha": -1.1,
        },
    )

    assert distance.call_count == expected_calls
    assert k_correction.call_count == expected_calls
    assert e_correction.call_count == expected_calls
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)
