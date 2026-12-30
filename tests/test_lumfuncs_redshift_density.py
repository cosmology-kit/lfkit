"""Unit tests for LF-weighted redshift density utilities."""

import numpy as np
import pytest

import lfkit.lf.redshift_density as lfrd
from lfkit.lf import integrated_number_density
from lfkit.models import schechter
from lfkit.parameters import linear

M_LIM = 26.0
M_BRIGHT = -5.0


def constant_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a constant luminosity function."""
    return np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def double_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a constant luminosity function with amplitude two."""
    return 2.0 * np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def zero_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a zero luminosity function."""
    return np.zeros_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def constant_luminosity_distance(z: np.ndarray) -> np.ndarray:
    """Return a constant positive luminosity distance in Mpc."""
    return np.full_like(z, 10.0, dtype=float)


def linear_luminosity_distance(z: np.ndarray) -> np.ndarray:
    """Return a simple positive luminosity distance in Mpc."""
    return 10.0 * (1.0 + np.asarray(z, dtype=float))


def constant_volume_weight(z: np.ndarray) -> np.ndarray:
    """Return a constant non-negative volume weight."""
    return np.ones_like(z, dtype=float)


def linear_volume_weight(z: np.ndarray) -> np.ndarray:
    """Return a simple redshift-dependent volume weight."""
    return 1.0 + np.asarray(z, dtype=float)


def expected_absolute_magnitude_limit(
    m_lim: float,
    luminosity_distance_mpc: np.ndarray,
    *,
    k_correction: float | np.ndarray = 0.0,
    e_correction: float | np.ndarray = 0.0,
) -> np.ndarray:
    """Return the expected absolute magnitude limit for test inputs."""
    return (
        m_lim
        - 5.0 * np.log10(luminosity_distance_mpc)
        - 25.0
        - k_correction
        - e_correction
    )


def test_integrated_number_density_integrates_to_absolute_magnitude_limit() -> None:
    """Tests that the implementation correctly handles LF integration to the apparent magnitude-implied absolute limit."""
    result = integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
    )

    np.testing.assert_allclose(result, np.array([1.0, 1.0]))


def test_integrated_number_density_preserves_lf_amplitude() -> None:
    """Tests that LF amplitude is preserved in the redshift-density integral."""
    result = integrated_number_density(
        [0.1, 0.2],
        double_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
    )

    np.testing.assert_allclose(result, np.array([2.0, 2.0]))


def test_integrated_number_density_accepts_scalar_redshift() -> None:
    """Tests that LF-integrated number density accepts scalar redshift input."""
    result = integrated_number_density(
        0.1,
        constant_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
    )

    assert result.shape == ()
    assert result == pytest.approx(1.0)


def test_integrated_number_density_uses_luminosity_distance_function() -> None:
    """Tests that the luminosity-distance callable changes the magnitude limit."""
    z = np.array([0.0, 0.5])
    luminosity_distance = linear_luminosity_distance(z)
    m_faint = expected_absolute_magnitude_limit(M_LIM, luminosity_distance)

    result = integrated_number_density(
        z,
        constant_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=linear_luminosity_distance,
    )

    np.testing.assert_allclose(result, m_faint - M_BRIGHT)


def test_integrated_number_density_applies_k_correction() -> None:
    """Tests that k-corrections shift the absolute magnitude limit."""
    result = integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        k_correction=0.5,
    )

    np.testing.assert_allclose(result, np.array([0.5, 0.5]))


def test_integrated_number_density_applies_evolution_correction() -> None:
    """Tests that evolution corrections shift the absolute magnitude limit."""
    result = integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        e_correction=0.5,
    )

    np.testing.assert_allclose(result, np.array([0.5, 0.5]))


def test_integrated_number_density_accepts_array_corrections() -> None:
    """Tests that redshift-dependent corrections are applied elementwise."""
    result = integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        k_correction=np.array([0.0, 0.5]),
        e_correction=np.array([0.0, 1.0]),
    )

    np.testing.assert_allclose(result, np.array([1.0, 0.0]))


def test_integrated_number_density_returns_zero_when_limit_is_too_bright() -> None:
    """Tests that the LF integral is zero when the faint limit is too bright."""
    result = integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        apparent_m_faint=20.0,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_integrated_number_density_rejects_negative_redshift() -> None:
    """Tests that negative redshifts are rejected."""
    with pytest.raises(ValueError, match="Redshift z must be >= 0"):
        integrated_number_density(
            [-0.1, 0.2],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
        )


def test_integrated_number_density_rejects_nonfinite_m_lim() -> None:
    """Tests that non-finite apparent magnitude limits are rejected."""
    with pytest.raises(
        ValueError, match="apparent_m_faint contains NaN or infinite values"
    ):
        integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_faint=np.inf,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
        )


def test_integrated_number_density_rejects_nonfinite_m_bright() -> None:
    """Tests that non-finite bright magnitude bounds are rejected."""
    with pytest.raises(ValueError, match="m_bright contains NaN or infinite values"):
        integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=np.nan,
            luminosity_distance_mpc=constant_luminosity_distance,
        )


def test_integrated_number_density_rejects_nonpositive_luminosity_distance() -> None:
    """Tests that luminosity-distance callables must return positive values."""

    def bad_luminosity_distance(z: np.ndarray) -> np.ndarray:
        """Return invalid luminosity distances."""
        return np.zeros_like(z, dtype=float)

    with pytest.raises(ValueError, match="positive"):
        integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=bad_luminosity_distance,
        )


def test_integrated_number_density_rejects_nonfinite_luminosity_distance() -> None:
    """Tests that luminosity-distance callables must return finite values."""

    def bad_luminosity_distance(z: np.ndarray) -> np.ndarray:
        """Return non-finite luminosity distances."""
        return np.full_like(z, np.nan, dtype=float)

    with pytest.raises(ValueError, match="finite"):
        integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=bad_luminosity_distance,
        )


def test_integrated_number_density_rejects_bad_correction_shape() -> None:
    """Tests that corrections must broadcast to the redshift shape."""
    with pytest.raises(
        ValueError,
        match="k_correction must return values broadcastable to shape",
    ):
        integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
            k_correction=np.array([0.0, 0.1, 0.2]),
        )


def test_integrated_number_density_rejects_nonfinite_correction() -> None:
    """Tests that corrections must be finite."""
    with pytest.raises(ValueError, match="e_correction contains NaN"):
        integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
            e_correction=np.array([0.0, np.nan]),
        )


def test_lf_weighted_redshift_density_returns_unnormalized_density() -> None:
    """Tests that the implementation correctly handles unnormalized LF-weighted redshift density."""
    result = lfrd.lf_weighted_redshift_density(
        [0.0, 1.0],
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        volume_weight=linear_volume_weight,
        normalize=False,
    )

    np.testing.assert_allclose(result, np.array([1.0, 2.0]))


def test_lf_weighted_redshift_density_normalizes_density() -> None:
    """Tests that the implementation correctly handles normalized LF-weighted redshift density."""
    result = lfrd.lf_weighted_redshift_density(
        [0.0, 1.0],
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        volume_weight=linear_volume_weight,
        normalize=True,
    )

    np.testing.assert_allclose(result, np.array([2.0 / 3.0, 4.0 / 3.0]))
    assert np.trapezoid(result, x=np.array([0.0, 1.0])) == pytest.approx(1.0)


def test_lf_weighted_redshift_density_normalizes_on_multi_point_grid() -> None:
    """Tests that the implementation correctly handles normalization on a multi-point redshift grid."""
    z = np.array([0.0, 0.5, 1.0])

    result = lfrd.lf_weighted_redshift_density(
        z,
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        volume_weight=linear_volume_weight,
        normalize=True,
    )

    assert np.trapezoid(result, x=z) == pytest.approx(1.0)


def test_lf_weighted_redshift_density_accepts_scalar_redshift_without_normalizing() -> (
    None
):
    """Tests that the implementation correctly handles scalar redshift input when normalization is disabled."""
    result = lfrd.lf_weighted_redshift_density(
        0.1,
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        volume_weight=constant_volume_weight,
        normalize=False,
    )

    assert result.shape == ()
    assert result == pytest.approx(1.0)


def test_lf_weighted_redshift_density_rejects_scalar_redshift_when_normalizing() -> (
    None
):
    """Tests that scalar redshift input cannot be normalized."""
    with pytest.raises(ValueError, match="at least one dimensional"):
        lfrd.lf_weighted_redshift_density(
            0.1,
            constant_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            n_m=64,
            luminosity_distance_mpc=constant_luminosity_distance,
            volume_weight=constant_volume_weight,
            normalize=True,
        )


def test_lf_weighted_redshift_density_rejects_negative_redshift() -> None:
    """Tests that weighted redshift density rejects negative redshifts."""
    with pytest.raises(ValueError, match="Redshift z must be >= 0"):
        lfrd.lf_weighted_redshift_density(
            [-0.1, 0.2],
            constant_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
            volume_weight=constant_volume_weight,
        )


def test_lf_weighted_redshift_density_rejects_negative_volume_weight() -> None:
    """Tests that volume weights must be non-negative."""

    def bad_volume_weight(z: np.ndarray) -> np.ndarray:
        """Return negative volume weights."""
        return -np.ones_like(z, dtype=float)

    with pytest.raises(ValueError, match="non-negative"):
        lfrd.lf_weighted_redshift_density(
            [0.1, 0.2],
            constant_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
            volume_weight=bad_volume_weight,
            normalize=False,
        )


def test_lf_weighted_redshift_density_rejects_nonfinite_volume_weight() -> None:
    """Tests that volume weights must be finite."""

    def bad_volume_weight(z: np.ndarray) -> np.ndarray:
        """Return non-finite volume weights."""
        return np.full_like(z, np.nan, dtype=float)

    with pytest.raises(ValueError, match="finite"):
        lfrd.lf_weighted_redshift_density(
            [0.1, 0.2],
            constant_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
            volume_weight=bad_volume_weight,
            normalize=False,
        )


def test_lf_weighted_redshift_density_rejects_zero_normalization() -> None:
    """Tests that normalization rejects zero-integral redshift densities."""
    with pytest.raises(
        ValueError,
        match="Cannot normalize LF-weighted redshift density",
    ):
        lfrd.lf_weighted_redshift_density(
            [0.0, 1.0],
            zero_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            n_m=64,
            luminosity_distance_mpc=constant_luminosity_distance,
            volume_weight=constant_volume_weight,
            normalize=True,
        )


def test_lf_weighted_redshift_density_forwards_corrections_to_lf_density() -> None:
    """Tests that weighted redshift density forwards magnitude corrections."""
    result = lfrd.lf_weighted_redshift_density(
        [0.0, 1.0],
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        n_m=64,
        luminosity_distance_mpc=constant_luminosity_distance,
        volume_weight=constant_volume_weight,
        k_correction=np.array([0.0, 0.5]),
        e_correction=np.array([0.0, 1.0]),
        normalize=False,
    )

    np.testing.assert_allclose(result, np.array([1.0, 0.0]))


def test_lf_weighted_redshift_density_multiplies_lf_density_by_volume_weight(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that LF density is multiplied by the volume-weight callable."""
    monkeypatch.setattr(
        lfrd,
        "integrated_number_density",
        lambda *args, **kwargs: np.array([2.0, 3.0]),
    )

    result = lfrd.lf_weighted_redshift_density(
        [0.0, 1.0],
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        luminosity_distance_mpc=constant_luminosity_distance,
        volume_weight=linear_volume_weight,
        normalize=False,
    )

    np.testing.assert_allclose(result, np.array([2.0, 6.0]))


def test_integrated_number_density_rejects_nonfinite_redshift() -> None:
    """Tests that non-finite redshifts are rejected."""
    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        integrated_number_density(
            [0.1, np.nan],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
        )


def test_lf_weighted_redshift_density_rejects_nonfinite_redshift() -> None:
    """Tests that weighted redshift density rejects non-finite redshifts."""
    with pytest.raises(ValueError, match="z contains NaN or infinite values"):
        lfrd.lf_weighted_redshift_density(
            [0.1, np.inf],
            constant_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
            volume_weight=constant_volume_weight,
            normalize=False,
        )


def test_lf_weighted_redshift_density_rejects_zero_volume_weight_normalization() -> (
    None
):
    """Tests that normalization rejects zero volume-weight density."""

    def zero_volume_weight(z: np.ndarray) -> np.ndarray:
        return np.zeros_like(z, dtype=float)

    with pytest.raises(
        ValueError,
        match="Cannot normalize LF-weighted redshift density",
    ):
        lfrd.lf_weighted_redshift_density(
            [0.0, 1.0],
            constant_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=constant_luminosity_distance,
            volume_weight=zero_volume_weight,
            normalize=True,
        )


@pytest.mark.parametrize("distance", [10.0, [10.0, 10.0]])
def test_integrated_density_accepts_numerical_distance(distance) -> None:
    """Tests that the implementation correctly handles numerical luminosity distance inputs."""
    result = integrated_number_density(
        [0.1, 0.2],
        constant_lf,
        apparent_m_faint=M_LIM,
        m_bright=M_BRIGHT,
        luminosity_distance_mpc=distance,
    )

    np.testing.assert_allclose(result, [1.0, 1.0])


def test_integrated_density_distance_array_matches_callable() -> None:
    """Tests that equivalent results are obtained from tabulated and callable distances."""
    z = np.linspace(0.1, 0.5, 50)

    kwargs = {
        "apparent_m_faint": M_LIM,
        "m_bright": M_BRIGHT,
    }

    expected = integrated_number_density(
        z,
        constant_lf,
        luminosity_distance_mpc=linear_luminosity_distance,
        **kwargs,
    )

    result = integrated_number_density(
        z,
        constant_lf,
        luminosity_distance_mpc=linear_luminosity_distance(z),
        **kwargs,
    )

    np.testing.assert_allclose(result, expected, rtol=1e-12)


@pytest.mark.parametrize("weight", [2.0, [2.0, 2.0]])
def test_weighted_density_accepts_numerical_weights(weight) -> None:
    """Tests that the implementation correctly handles numerical redshift weights."""
    result = lfrd.lf_weighted_redshift_density(
        [0.1, 0.2],
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        luminosity_distance_mpc=10.0,
        volume_weight=weight,
        normalize=False,
    )

    np.testing.assert_allclose(result, [2.0, 2.0])


@pytest.mark.parametrize("normalize", [True, False])
def test_weighted_density_arrays_match_callables(normalize: bool) -> None:
    """Tests that equivalent results are obtained from numerical and callable cosmological inputs."""
    z = np.linspace(0.1, 0.5, 50)

    kwargs = {
        "m_lim": M_LIM,
        "m_bright": M_BRIGHT,
        "normalize": normalize,
    }

    expected = lfrd.lf_weighted_redshift_density(
        z,
        constant_lf,
        luminosity_distance_mpc=linear_luminosity_distance,
        volume_weight=linear_volume_weight,
        **kwargs,
    )

    result = lfrd.lf_weighted_redshift_density(
        z,
        constant_lf,
        luminosity_distance_mpc=linear_luminosity_distance(z),
        volume_weight=linear_volume_weight(z),
        **kwargs,
    )

    np.testing.assert_allclose(result, expected, rtol=1e-12)


@pytest.mark.parametrize("distance", [0.0, -1.0, np.nan, np.inf])
def test_integrated_density_rejects_invalid_numerical_distance(distance) -> None:
    """Tests that the implementation correctly handles the physical domain of numerical luminosity distances."""
    with pytest.raises(ValueError):
        integrated_number_density(
            [0.1, 0.2],
            constant_lf,
            apparent_m_faint=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=distance,
        )


@pytest.mark.parametrize("weight", [-1.0, np.nan, np.inf])
def test_weighted_density_rejects_invalid_numerical_weight(weight) -> None:
    """Tests that the implementation correctly handles the physical domain of numerical volume weights."""
    with pytest.raises(ValueError):
        lfrd.lf_weighted_redshift_density(
            [0.1, 0.2],
            constant_lf,
            m_lim=M_LIM,
            m_bright=M_BRIGHT,
            luminosity_distance_mpc=10.0,
            volume_weight=weight,
            normalize=False,
        )


def test_weighted_density_normalizes_with_unit_weight() -> None:
    """Tests that the implementation correctly handles normalized magnitude selection without volume weighting."""
    z = np.linspace(0.1, 0.5, 50)

    result = lfrd.lf_weighted_redshift_density(
        z,
        constant_lf,
        m_lim=M_LIM,
        m_bright=M_BRIGHT,
        luminosity_distance_mpc=10.0,
        volume_weight=1.0,
        normalize=True,
    )

    np.testing.assert_allclose(result, 1.0 / (z[-1] - z[0]))
    assert np.trapezoid(result, x=z) == pytest.approx(1.0)


def test_weighted_density_with_astropy_cosmology() -> None:
    """Tests that the implementation correctly handles LF redshift density with physical cosmological distances."""
    from astropy.cosmology import Planck18

    from lfkit.cosmology import (
        differential_comoving_volume,
        luminosity_distance_mpc,
    )

    z = np.linspace(0.05, 1.5, 200)

    distance = luminosity_distance_mpc(Planck18, z)
    volume = differential_comoving_volume(Planck18, z)

    result = lfrd.lf_weighted_redshift_density(
        z,
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        luminosity_distance_mpc=distance,
        volume_weight=volume,
        normalize=False,
    )

    m_faint = expected_absolute_magnitude_limit(24.5, distance)
    expected = np.maximum(m_faint + 24.0, 0.0) * volume

    assert result.shape == z.shape
    assert np.all(np.isfinite(result))
    assert np.all(result >= 0.0)

    np.testing.assert_allclose(result, expected, rtol=1e-12)


@pytest.mark.parametrize("normalize", [True, False])
def test_callable_corrections_match_arrays(normalize: bool) -> None:
    """Tests that callable and tabulated magnitude corrections give equivalent redshift densities."""
    from lfkit.parameters import linear

    z = np.linspace(0.1, 0.5, 50)

    def k_correction(redshift):
        """Return a positive redshift-dependent k-correction."""
        return linear(redshift, intercept=0.0, slope=0.5)

    def e_correction(redshift):
        """Return a negative redshift-dependent evolution correction."""
        return linear(redshift, intercept=0.0, slope=-0.3)

    kwargs = {
        "m_lim": M_LIM,
        "m_bright": M_BRIGHT,
        "luminosity_distance_mpc": 10.0,
        "volume_weight": 1.0,
        "normalize": normalize,
    }

    result = lfrd.lf_weighted_redshift_density(
        z,
        constant_lf,
        k_correction=k_correction,
        e_correction=e_correction,
        **kwargs,
    )

    expected = lfrd.lf_weighted_redshift_density(
        z,
        constant_lf,
        k_correction=k_correction(z),
        e_correction=e_correction(z),
        **kwargs,
    )

    np.testing.assert_allclose(result, expected, rtol=1e-12)


@pytest.mark.parametrize("normalize", [False, True])
def test_redshift_density_configured_callables(normalize):
    """Tests that distance, correction and volume kwargs are forwarded."""
    z = np.linspace(0.1, 1.5, 100)

    lf_kwargs = {
        "phi_star": 1e-3,
        "m_star": -21.0,
        "alpha": -1.1,
    }

    common = {
        "m_bright": -24.0,
        "m_lim": 24.5,
        "lf_kwargs": lf_kwargs,
        "normalize": normalize,
    }

    expected = lfrd.lf_weighted_redshift_density(
        z,
        schechter,
        luminosity_distance_mpc=100.0 + 4000.0 * z,
        volume_weight=1000.0 + 5000.0 * z,
        k_correction=0.5 * z,
        e_correction=-0.3 * z,
        **common,
    )

    result = lfrd.lf_weighted_redshift_density(
        z,
        schechter,
        luminosity_distance_mpc=linear,
        luminosity_distance_kwargs={
            "intercept": 100.0,
            "slope": 4000.0,
        },
        volume_weight=linear,
        volume_weight_kwargs={
            "intercept": 1000.0,
            "slope": 5000.0,
        },
        k_correction=linear,
        k_correction_kwargs={"intercept": 0.0, "slope": 0.5},
        e_correction=linear,
        e_correction_kwargs={"intercept": 0.0, "slope": -0.3},
        **common,
    )

    np.testing.assert_allclose(result, expected)

    if normalize:
        np.testing.assert_allclose(np.trapezoid(result, x=z), 1.0)
