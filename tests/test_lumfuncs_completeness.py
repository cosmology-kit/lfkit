"""Unit tests for catalog completeness."""

from unittest.mock import Mock

import numpy as np
import pytest

import lfkit.lf.completeness as cc


def constant_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a constant luminosity function."""
    return np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def double_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return a constant luminosity function with amplitude two."""
    return 2.0 * np.ones_like(np.broadcast_arrays(m_abs, z)[0], dtype=float)


def test_absolute_magnitude_limit_calls_absolute_magnitude(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that absolute magnitude limits are delegated to magnitude conversion."""
    calls = {}

    def fake_absolute_magnitude(
        cosmo_obj: object,
        z: np.ndarray,
        apparent_mag: float,
        *,
        h: float | None = None,
        k_correction: float | np.ndarray | None = None,
        e_correction: float | np.ndarray | None = None,
    ) -> np.ndarray:
        calls["cosmo_obj"] = cosmo_obj
        calls["z"] = z
        calls["apparent_mag"] = apparent_mag
        calls["h"] = h
        calls["k_correction"] = k_correction
        calls["e_correction"] = e_correction
        return np.array([-20.0, -19.0])

    monkeypatch.setattr(cc, "absolute_magnitude", fake_absolute_magnitude)

    cosmo_obj = object()
    result = cc.absolute_magnitude_limit(
        cosmo_obj,
        [0.1, 0.2],
        m_lim=24.5,
        h=0.7,
        k_correction=0.1,
        e_correction=0.2,
    )

    np.testing.assert_allclose(result, np.array([-20.0, -19.0]))
    assert calls["cosmo_obj"] is cosmo_obj
    np.testing.assert_allclose(calls["z"], np.array([0.1, 0.2]))
    assert calls["apparent_mag"] == pytest.approx(24.5)
    assert calls["h"] == pytest.approx(0.7)
    assert calls["k_correction"] == pytest.approx(0.1)
    assert calls["e_correction"] == pytest.approx(0.2)


def test_absolute_magnitude_limit_rejects_negative_redshift() -> None:
    """Tests that negative redshifts are rejected."""
    with pytest.raises(ValueError, match="Redshift z must be >= 0"):
        cc.absolute_magnitude_limit(object(), [-0.1, 0.2], m_lim=24.5)


def test_absolute_magnitude_limit_rejects_nonfinite_m_lim() -> None:
    """Tests that non-finite apparent magnitude limits are rejected."""
    with pytest.raises(ValueError, match="m_lim must be finite"):
        cc.absolute_magnitude_limit(object(), [0.1, 0.2], m_lim=np.inf)


def test_observed_number_density_integrates_to_catalog_limit(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that observed density integrates from bright bound to catalog limit."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    result = cc.observed_number_density(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([3.0, 5.0]))


def test_observed_number_density_clips_catalog_limit_to_faint_bound(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that observed density clips limits fainter than the LF range."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-17.0, -16.0]),
    )

    result = cc.observed_number_density(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=30.0,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_observed_number_density_returns_zero_when_limit_is_too_bright(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that observed density is zero when the catalog limit is too bright."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-25.0, -26.0]),
    )

    result = cc.observed_number_density(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=10.0,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_missing_number_density_integrates_from_catalog_limit(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that missing density integrates from catalog limit to faint bound."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    result = cc.missing_number_density(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([3.0, 1.0]))


def test_missing_number_density_clips_catalog_limit_to_bright_bound(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that missing density clips limits brighter than the LF range."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-25.0, -26.0]),
    )

    result = cc.missing_number_density(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=10.0,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([6.0, 6.0]))


def test_missing_number_density_returns_zero_when_limit_is_too_faint(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that missing density is zero when the catalog reaches the faint bound."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-17.0, -16.0]),
    )

    result = cc.missing_number_density(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=30.0,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_observed_number_density_rejects_invalid_magnitude_range() -> None:
    """Tests that observed density rejects invalid LF magnitude bounds."""
    with pytest.raises(ValueError, match="m_faint must be larger than m_bright"):
        cc.observed_number_density(
            object(),
            [0.1, 0.2],
            constant_lf,
            m_lim=24.5,
            m_bright=-18.0,
            m_faint=-24.0,
        )


def test_missing_number_density_rejects_invalid_magnitude_range() -> None:
    """Tests that missing density rejects invalid LF magnitude bounds."""
    with pytest.raises(ValueError, match="m_faint must be larger than m_bright"):
        cc.missing_number_density(
            object(),
            [0.1, 0.2],
            constant_lf,
            m_lim=24.5,
            m_bright=-18.0,
            m_faint=-24.0,
        )


def test_catalog_fraction_returns_observed_fraction(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that catalog completeness returns observed over total density."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    result = cc.catalog_fraction(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.5, 5.0 / 6.0]))


def test_out_of_catalog_fraction_returns_missing_fraction(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that out-of-catalog fraction returns missing over total density."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    result = cc.out_of_catalog_fraction(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.5, 1.0 / 6.0]))


def test_observed_number_density_accepts_scalar_redshift(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that observed density accepts scalar redshift input."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.asarray(-21.0),
    )

    result = cc.observed_number_density(
        object(),
        0.1,
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    assert result.shape == ()
    assert result == pytest.approx(3.0)


def test_catalog_fraction_returns_zero_for_zero_total_density(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that completeness is zero when total density is zero."""

    def zero_lf(m_abs: np.ndarray, z: np.ndarray) -> np.ndarray:
        return np.zeros_like(m_abs, dtype=float)

    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    result = cc.catalog_fraction(
        object(),
        [0.1, 0.2],
        zero_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(result, np.array([0.0, 0.0]))


def test_completeness_and_out_of_catalog_fractions_sum_to_one(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that completeness and out-of-catalog fractions are complementary."""
    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    completeness = cc.catalog_fraction(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )
    missing = cc.out_of_catalog_fraction(
        object(),
        [0.1, 0.2],
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=64,
    )

    np.testing.assert_allclose(completeness + missing, np.ones(2))


def test_observed_number_density_uses_internal_lf_integral(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that observed density calls the generic LF integral internally."""
    calls = {}

    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    def fake_integrated_number_density(
        z: np.ndarray,
        lf: object,
        *,
        m_bright: float | np.ndarray,
        m_faint: float | np.ndarray,
        n_m: int,
        lf_kwargs: dict | None = None,
    ) -> np.ndarray:
        calls["z"] = z
        calls["lf"] = lf
        calls["m_bright"] = m_bright
        calls["m_faint"] = m_faint
        calls["n_m"] = n_m
        return np.array([10.0, 20.0])

    monkeypatch.setattr(
        cc, "_integrated_number_density", fake_integrated_number_density
    )

    result = cc.observed_number_density(
        object(),
        [0.1, 0.2],
        double_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=123,
    )

    np.testing.assert_allclose(result, np.array([10.0, 20.0]))
    np.testing.assert_allclose(calls["z"], np.array([0.1, 0.2]))
    assert calls["lf"] is double_lf
    assert calls["m_bright"] == pytest.approx(-24.0)
    np.testing.assert_allclose(calls["m_faint"], np.array([-21.0, -19.0]))
    assert calls["n_m"] == 123


def test_missing_number_density_uses_internal_lf_integral(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that missing density calls the generic LF integral internally."""
    calls = {}

    monkeypatch.setattr(
        cc,
        "absolute_magnitude_limit",
        lambda *args, **kwargs: np.array([-21.0, -19.0]),
    )

    def fake_integrated_number_density(
        z: np.ndarray,
        lf: object,
        *,
        m_bright: float | np.ndarray,
        m_faint: float | np.ndarray,
        n_m: int,
        lf_kwargs: dict | None = None,
    ) -> np.ndarray:
        calls["z"] = z
        calls["lf"] = lf
        calls["m_bright"] = m_bright
        calls["m_faint"] = m_faint
        calls["n_m"] = n_m
        return np.array([30.0, 40.0])

    monkeypatch.setattr(
        cc, "_integrated_number_density", fake_integrated_number_density
    )

    result = cc.missing_number_density(
        object(),
        [0.1, 0.2],
        double_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
        n_m=321,
    )

    np.testing.assert_allclose(result, np.array([30.0, 40.0]))
    np.testing.assert_allclose(calls["z"], np.array([0.1, 0.2]))
    assert calls["lf"] is double_lf
    np.testing.assert_allclose(calls["m_bright"], np.array([-21.0, -19.0]))
    assert calls["m_faint"] == pytest.approx(-18.0)
    assert calls["n_m"] == 321


def test_absolute_magnitude_limit_defaults_to_physical_magnitudes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that omitted h preserves physical absolute magnitudes."""
    calls = {}

    def fake_absolute_magnitude(
        cosmo_obj: object,
        z: np.ndarray,
        apparent_mag: float,
        *,
        h: float | None = None,
        k_correction: float | np.ndarray | None = None,
        e_correction: float | np.ndarray | None = None,
    ) -> np.ndarray:
        calls["h"] = h
        return np.array([-20.0, -19.0])

    monkeypatch.setattr(cc, "absolute_magnitude", fake_absolute_magnitude)

    cosmo_obj = {"h": 0.68}

    result = cc.absolute_magnitude_limit(
        cosmo_obj,
        [0.1, 0.2],
        m_lim=24.5,
    )

    np.testing.assert_allclose(result, np.array([-20.0, -19.0]))
    assert calls["h"] is None


def test_absolute_magnitude_limit_explicit_h_overrides_cosmology(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that explicit h is used instead of cosmo_obj['h']."""
    calls = {}

    def fake_absolute_magnitude(
        cosmo_obj: object,
        z: np.ndarray,
        apparent_mag: float,
        *,
        h: float | None = None,
        k_correction: float | np.ndarray | None = None,
        e_correction: float | np.ndarray | None = None,
    ) -> np.ndarray:
        calls["h"] = h
        return np.array([-20.0, -19.0])

    monkeypatch.setattr(cc, "absolute_magnitude", fake_absolute_magnitude)

    cosmo_obj = {"h": 0.68}

    cc.absolute_magnitude_limit(
        cosmo_obj,
        [0.1, 0.2],
        m_lim=24.5,
        h=0.72,
    )

    assert calls["h"] == pytest.approx(0.72)


@pytest.mark.parametrize("h", [np.inf, -np.inf, np.nan, 0.0, -0.7])
def test_absolute_magnitude_limit_rejects_invalid_h(cosmology, h):
    """Tests that invalid explicit Hubble parameters are rejected."""
    with pytest.raises(ValueError, match="h must be finite"):
        cc.absolute_magnitude_limit(
            cosmology,
            [0.1, 0.2],
            m_lim=24.5,
            h=h,
        )


def test_absolute_magnitude_limit_with_cosmology(cosmology):
    """Tests that catalog magnitude limits support both magnitude conventions."""
    from lfkit.cosmology import (
        dimensionless_hubble_parameter,
        luminosity_distance_mpc,
    )
    from lfkit.lf import absolute_magnitude_limit

    z = np.array([0.1, 0.5, 1.0])
    m_lim = 24.0

    h = dimensionless_hubble_parameter(cosmology)
    distance = luminosity_distance_mpc(cosmology, z)

    expected_physical = m_lim - 5.0 * np.log10(distance) - 25.0
    expected_scaled = expected_physical - 5.0 * np.log10(h)

    np.testing.assert_allclose(
        absolute_magnitude_limit(cosmology, z, m_lim=m_lim),
        expected_physical,
        rtol=1e-12,
    )

    np.testing.assert_allclose(
        absolute_magnitude_limit(cosmology, z, m_lim=m_lim, h=1.0),
        expected_physical,
        rtol=1e-12,
    )

    np.testing.assert_allclose(
        absolute_magnitude_limit(cosmology, z, m_lim=m_lim, h=h),
        expected_scaled,
        rtol=1e-12,
    )


@pytest.mark.parametrize(
    ("observed", "missing", "expected_obs", "expected_miss"),
    [
        (10.0, 0.0, 1.0, 0.0),
        (0.0, 10.0, 0.0, 1.0),
        (8.0, 2.0, 0.8, 0.2),
        (2.0, 8.0, 0.2, 0.8),
        (0.0, 0.0, 0.0, 0.0),
    ],
)
def test_catalog_fraction_population_limits(
    monkeypatch,
    observed,
    missing,
    expected_obs,
    expected_miss,
) -> None:
    """Tests that catalog fractions handle all population limits consistently."""
    monkeypatch.setattr(
        cc,
        "_catalog_densities",
        Mock(return_value=(np.asarray(observed), np.asarray(missing))),
    )

    kwargs = {
        "m_lim": 24.5,
        "m_bright": -24.0,
        "m_faint": -18.0,
    }

    f_obs = cc.catalog_fraction(object(), 0.1, constant_lf, **kwargs)
    f_miss = cc.out_of_catalog_fraction(object(), 0.1, constant_lf, **kwargs)

    assert f_obs.shape == ()
    assert f_miss.shape == ()

    assert f_obs == pytest.approx(expected_obs)
    assert f_miss == pytest.approx(expected_miss)


def test_catalog_fractions_mixed_population_densities(
    monkeypatch,
) -> None:
    """Tests that catalog fractions handle mixed empty and nonempty populations."""
    observed = np.array([0.0, 10.0, 0.0, 8.0, 2.0])
    missing = np.array([0.0, 0.0, 10.0, 2.0, 8.0])

    monkeypatch.setattr(
        cc,
        "_catalog_densities",
        Mock(return_value=(observed, missing)),
    )

    z = np.linspace(0.1, 1.0, 5)

    kwargs = {
        "m_lim": 24.5,
        "m_bright": -24.0,
        "m_faint": -18.0,
    }

    f_obs = cc.catalog_fraction(object(), z, constant_lf, **kwargs)
    f_miss = cc.out_of_catalog_fraction(object(), z, constant_lf, **kwargs)

    np.testing.assert_allclose(f_obs, [0.0, 1.0, 0.0, 0.8, 0.2])
    np.testing.assert_allclose(f_miss, [0.0, 0.0, 1.0, 0.2, 0.8])
    np.testing.assert_allclose(f_obs + f_miss, [0.0, 1.0, 1.0, 1.0, 1.0])


@pytest.mark.parametrize(
    ("fraction_function", "expected"),
    [
        (cc.catalog_fraction, 2.0 / 3.0),
        (cc.out_of_catalog_fraction, 1.0 / 3.0),
    ],
)
def test_catalog_fraction_reuses_magnitude_limit(
    monkeypatch,
    fraction_function,
    expected,
):
    """Tests that catalog fractions evaluate the magnitude limit only once."""
    magnitude_limit = Mock(return_value=np.asarray(-20.0))
    monkeypatch.setattr(cc, "absolute_magnitude_limit", magnitude_limit)

    result = fraction_function(
        object(),
        0.5,
        constant_lf,
        m_lim=24.5,
        m_bright=-24.0,
        m_faint=-18.0,
    )

    magnitude_limit.assert_called_once()
    np.testing.assert_allclose(result, expected, rtol=1e-12)
