"""Unit tests for the ``lfkit.lf.fractions``."""

from __future__ import annotations

import numpy as np
import pytest

from lfkit.lf.fractions import (
    blue_fraction,
    complement_fraction,
    fraction,
    population_densities,
    red_blue,
    red_fraction,
)


def test_fraction_returns_constant_ratio() -> None:
    """Tests that LF fractions recover a constant normalization ratio."""

    def total_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def red_lf(absolute_mag, z):
        return 0.35 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    z = np.array([0.1, 0.5, 1.0])

    frac = fraction(
        z,
        red_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(frac, 0.35, rtol=1.0e-12, atol=1.0e-12)


def test_red_fraction_returns_expected_ratio() -> None:
    """Tests that the red fraction helper returns the expected LF ratio."""

    def total_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def red_lf(absolute_mag, z):
        return 0.6 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    z = np.array([0.2, 0.4, 0.8])

    frac = red_fraction(
        z,
        red_lf,
        total_lf,
        m_bright=-24.0,
        m_faint=-19.0,
        n_m=128,
    )

    np.testing.assert_allclose(frac, 0.6, rtol=1.0e-12, atol=1.0e-12)


def test_blue_fraction_returns_expected_ratio() -> None:
    """Tests that the blue fraction helper returns the expected LF ratio."""

    def total_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def blue_lf(absolute_mag, z):
        return 0.4 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    z = np.array([0.2, 0.4, 0.8])

    frac = blue_fraction(
        z,
        blue_lf,
        total_lf,
        m_bright=-24.0,
        m_faint=-19.0,
        n_m=128,
    )

    np.testing.assert_allclose(frac, 0.4, rtol=1.0e-12, atol=1.0e-12)


def test_fraction_returns_zero_for_zero_total_density() -> None:
    """Tests that zero total population density gives zero fraction."""

    def population_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def total_lf(absolute_mag, z):
        return np.zeros_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    z = np.array([0.1, 0.5])

    frac = fraction(
        z,
        population_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(frac, np.zeros_like(z), rtol=0.0, atol=0.0)


def test_red_fraction_accepts_scalar_redshift() -> None:
    """Tests that scalar redshift input is accepted."""

    def total_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def red_lf(absolute_mag, z):
        return 0.25 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    frac = red_fraction(
        0.5,
        red_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(frac, 0.25, rtol=1.0e-12, atol=1.0e-12)


def test_red_blue_return_expected_ratios() -> None:
    """Tests that red and blue fractions use the combined population density."""

    def red_lf(absolute_mag, z):
        return 0.25 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    def blue_lf(absolute_mag, z):
        return 0.75 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    z = np.array([0.1, 0.5, 1.0])

    f_red, f_blue = red_blue(
        z,
        red_lf,
        blue_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(f_red, 0.25, rtol=1.0e-12, atol=1.0e-12)
    np.testing.assert_allclose(f_blue, 0.75, rtol=1.0e-12, atol=1.0e-12)


def test_red_blue_zero_for_zero_total() -> None:
    """Tests that red and blue fractions are zero when red plus blue is zero."""

    def red_lf(absolute_mag, z):
        return np.zeros_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def blue_lf(absolute_mag, z):
        return np.zeros_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    z = np.array([0.1, 0.5])

    f_red, f_blue = red_blue(
        z,
        red_lf,
        blue_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(f_red, np.zeros_like(z), rtol=0.0, atol=0.0)
    np.testing.assert_allclose(f_blue, np.zeros_like(z), rtol=0.0, atol=0.0)


def test_complement_fraction_returns_expected_value() -> None:
    """Tests that complement fractions return one minus the LF ratio."""

    def total_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def red_lf(absolute_mag, z):
        return 0.6 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    z = np.array([0.2, 0.4, 0.8])

    frac = complement_fraction(
        z,
        red_lf,
        total_lf,
        m_bright=-24.0,
        m_faint=-19.0,
        n_m=128,
    )

    np.testing.assert_allclose(frac, 0.4, rtol=1.0e-12, atol=1.0e-12)


def test_population_densities_returns_expected_values() -> None:
    """Tests that population densities return both densities and their sum."""

    def red_lf(absolute_mag, z):
        return 0.25 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    def blue_lf(absolute_mag, z):
        return 0.75 * np.ones_like(
            np.broadcast_arrays(absolute_mag, z)[0],
            dtype=float,
        )

    z = np.array([0.1, 0.5, 1.0])

    red_density, blue_density, total_density = population_densities(
        z,
        red_lf,
        blue_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    expected_width = 5.0

    np.testing.assert_allclose(red_density, 0.25 * expected_width)
    np.testing.assert_allclose(blue_density, 0.75 * expected_width)
    np.testing.assert_allclose(total_density, expected_width)


def test_fraction_tracks_redshift_dependence() -> None:
    """Tests that LF fractions can vary with redshift."""

    def population_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (0.2 + 0.1 * z) * np.ones_like(absolute_mag, dtype=float)

    def total_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return np.ones_like(absolute_mag, dtype=float)

    z = np.array([0.0, 0.5, 1.0])

    frac = fraction(
        z,
        population_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    expected = 0.2 + 0.1 * z

    np.testing.assert_allclose(frac, expected, rtol=1.0e-12, atol=1.0e-12)


def test_fraction_tracks_magnitude_limit_dependence() -> None:
    """Tests that LF fractions respond to the chosen magnitude range."""

    def population_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return absolute_mag + 24.0

    def total_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return np.ones_like(absolute_mag, dtype=float)

    z = 0.5

    bright_selection = fraction(
        z,
        population_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-21.0,
        n_m=512,
    )

    faint_selection = fraction(
        z,
        population_lf,
        total_lf,
        m_bright=-21.0,
        m_faint=-18.0,
        n_m=512,
    )

    assert faint_selection > bright_selection

    np.testing.assert_allclose(
        bright_selection,
        2.0,
        rtol=1.0e-4,
        atol=1.0e-4,
    )
    np.testing.assert_allclose(
        faint_selection,
        4.5,
        rtol=1.0e-4,
        atol=1.0e-4,
    )


def test_complement_fraction_matches_one_minus_fraction() -> None:
    """Tests that complement fractions are the complement of the LF ratio."""

    def total_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    def selected_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (0.3 + 0.2 * z) * np.ones_like(absolute_mag, dtype=float)

    z = np.array([0.0, 0.5, 1.0])

    f_population = fraction(
        z,
        selected_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    complement = complement_fraction(
        z,
        selected_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(
        complement,
        1.0 - f_population,
        rtol=1.0e-12,
        atol=1.0e-12,
    )


def test_red_blue_fractions_sum_to_one_for_nonzero_total() -> None:
    """Tests that red and blue fractions sum to one when total density is nonzero."""

    def red_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (0.2 + 0.1 * z) * np.ones_like(absolute_mag, dtype=float)

    def blue_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (0.8 - 0.1 * z) * np.ones_like(absolute_mag, dtype=float)

    z = np.array([0.0, 0.5, 1.0])

    f_red, f_blue = red_blue(
        z,
        red_lf,
        blue_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(
        f_red + f_blue,
        np.ones_like(z),
        rtol=1.0e-12,
        atol=1.0e-12,
    )


def test_population_densities_are_consistent_with_fraction() -> None:
    """Tests that density ratios agree with the fraction helper."""

    def red_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (0.2 + 0.1 * z) * np.ones_like(absolute_mag, dtype=float)

    def total_lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    z = np.array([0.0, 0.5, 1.0])

    f_population = fraction(
        z,
        red_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    red_density, total_density, combined_density = population_densities(
        z,
        red_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    np.testing.assert_allclose(
        red_density / total_density,
        f_population,
        rtol=1.0e-12,
        atol=1.0e-12,
    )
    np.testing.assert_allclose(
        combined_density,
        red_density + total_density,
        rtol=1.0e-12,
        atol=1.0e-12,
    )


def test_fraction_returns_finite_array() -> None:
    """Tests that array inputs return finite fraction values."""

    def population_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (0.4 + 0.05 * z) * np.ones_like(absolute_mag, dtype=float)

    def total_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (1.0 + 0.1 * z) * np.ones_like(absolute_mag, dtype=float)

    z = np.linspace(0.0, 1.0, 5)

    f_population = fraction(
        z,
        population_lf,
        total_lf,
        m_bright=-23.0,
        m_faint=-18.0,
        n_m=128,
    )

    assert f_population.shape == z.shape
    assert np.all(np.isfinite(f_population))


def test_fraction_rejects_invalid_magnitude_range() -> None:
    """Tests that the bright magnitude bound must be smaller than the faint bound."""

    def lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    with pytest.raises(ValueError, match="m_faint must be larger than m_bright"):
        fraction(
            0.5,
            lf,
            lf,
            m_bright=-18.0,
            m_faint=-23.0,
            n_m=128,
        )


def test_fraction_rejects_equal_magnitude_bounds() -> None:
    """Tests that equal bright and faint magnitude bounds are rejected."""

    def lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    with pytest.raises(ValueError, match="m_faint must be larger than m_bright"):
        fraction(
            0.5,
            lf,
            lf,
            m_bright=-20.0,
            m_faint=-20.0,
            n_m=128,
        )


def test_fraction_rejects_nonfinite_magnitude_bounds() -> None:
    """Tests that non finite magnitude bounds are rejected."""

    def lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    with pytest.raises(ValueError, match="m_bright must be finite"):
        fraction(
            0.5,
            lf,
            lf,
            m_bright=np.nan,
            m_faint=-18.0,
            n_m=128,
        )

    with pytest.raises(ValueError, match="m_faint must be finite"):
        fraction(
            0.5,
            lf,
            lf,
            m_bright=-23.0,
            m_faint=np.inf,
            n_m=128,
        )


def test_population_densities_rejects_invalid_magnitude_range() -> None:
    """Tests that population densities validate magnitude bounds."""

    def lf(absolute_mag, z):
        return np.ones_like(np.broadcast_arrays(absolute_mag, z)[0], dtype=float)

    with pytest.raises(ValueError, match="m_faint must be larger than m_bright"):
        population_densities(
            0.5,
            lf,
            lf,
            m_bright=-18.0,
            m_faint=-23.0,
            n_m=128,
        )


@pytest.mark.parametrize("population_amplitude", [0.0, 1.0])
@pytest.mark.parametrize("z", [0.5, np.array([0.1, 0.5, 1.0])])
def test_complement_fraction_returns_zero_for_zero_total_density(
    population_amplitude,
    z,
) -> None:
    """Tests that complement fractions are zero when total density is zero."""

    def population_lf(absolute_mag, z):
        shape = np.broadcast_arrays(absolute_mag, z)[0]
        return population_amplitude * np.ones_like(shape, dtype=float)

    def total_lf(absolute_mag, z):
        shape = np.broadcast_arrays(absolute_mag, z)[0]
        return np.zeros_like(shape, dtype=float)

    result = complement_fraction(
        z,
        population_lf,
        total_lf,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    assert result.shape == np.asarray(z).shape
    np.testing.assert_array_equal(result, np.zeros_like(z, dtype=float))


def test_complement_fraction_handles_mixed_total_densities() -> None:
    """Tests that complement fractions handle mixed positive and zero densities."""

    def total_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return np.where(z > 0.5, 1.0, 0.0)

    def population_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return np.where(z > 0.5, 0.3, 0.0)

    z = np.array([0.1, 0.5, 0.8, 1.0])

    result = complement_fraction(
        z,
        population_lf,
        total_lf,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(
        result,
        [0.0, 0.0, 0.7, 0.7],
        rtol=1.0e-12,
        atol=1.0e-12,
    )


@pytest.mark.parametrize(
    ("population_amplitude", "expected"),
    [
        (0.0, 1.0),
        (0.3, 0.7),
        (1.0, 0.0),
        (1.5, -0.5),
    ],
)
def test_complement_fraction_preserves_unclipped_ratios(
    population_amplitude,
    expected,
) -> None:
    """Tests that complement fractions preserve the underlying density ratio."""

    def total_lf(absolute_mag, z):
        shape = np.broadcast_arrays(absolute_mag, z)[0]
        return np.ones_like(shape, dtype=float)

    def population_lf(absolute_mag, z):
        shape = np.broadcast_arrays(absolute_mag, z)[0]
        return population_amplitude * np.ones_like(shape, dtype=float)

    result = complement_fraction(
        0.5,
        population_lf,
        total_lf,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(
        result,
        expected,
        rtol=1.0e-12,
        atol=1.0e-12,
    )


def test_complement_fraction_accepts_variable_magnitude_bounds() -> None:
    """Tests that complement fractions support variable magnitude bounds."""

    def total_lf(absolute_mag, z):
        shape = np.broadcast_arrays(absolute_mag, z)[0]
        return np.ones_like(shape, dtype=float)

    def population_lf(absolute_mag, z):
        absolute_mag, z = np.broadcast_arrays(absolute_mag, z)
        return (absolute_mag + 24.0) / 10.0

    result = complement_fraction(
        0.5,
        population_lf,
        total_lf,
        m_bright=-24.0,
        m_faint=np.array([-22.0, -20.0, -18.0]),
    )

    np.testing.assert_allclose(
        result,
        [0.9, 0.8, 0.7],
        rtol=1.0e-12,
        atol=1.0e-12,
    )


def test_complement_fraction_accepts_independent_model_parameters() -> None:
    """Tests that complement fractions accept independent LF parameter dictionaries."""

    def lf(absolute_mag, z, *, amplitude):
        shape = np.broadcast_arrays(absolute_mag, z)[0]
        return amplitude * np.ones_like(shape, dtype=float)

    result = complement_fraction(
        np.array([0.1, 0.5, 1.0]),
        lf,
        lf,
        population_lf_kwargs={"amplitude": 0.3},
        total_lf_kwargs={"amplitude": 1.0},
        m_bright=-24.0,
        m_faint=-18.0,
    )

    np.testing.assert_allclose(
        result,
        0.7,
        rtol=1.0e-12,
        atol=1.0e-12,
    )
