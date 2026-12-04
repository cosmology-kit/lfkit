"""Unit tests for ``lfkit.corrections.poggianti1997``."""

from __future__ import annotations

import numpy as np
import pytest

from lfkit.corrections.poggianti1997 import (
    available_pairs,
    describe_poggianti1997_available,
    load_poggianti1997_tables,
    make_ecorr_interpolator,
    make_kcorr_interpolator,
    poggianti1997_lookback_time_gyr,
    poggianti1997_time_since_bb_gyr,
    poggianti1997_to_accelerating_redshift,
)


def test_available_pairs_returns_mapping_with_lists(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that available_pairs returns a dict of band -> list of SED labels."""
    import lfkit.corrections.poggianti1997 as mod

    # Minimal structured array: only needs to exist; parsing is mocked.
    tab = np.array([(0.0,)], dtype=[("z", "f8")])

    # Pretend the table contains two bands and two SEDs
    monkeypatch.setattr(
        mod, "available_from_table", lambda _tab: (["r", "i"], ["E", "Sa"])
    )

    # Make extract_series succeed only for a subset so we test filtering
    def _fake_extract_series(_tab, *, band, sed, min_points=5):
        if (band, sed) in {("r", "E"), ("i", "Sa")}:
            z = np.array([0.0, 0.1, 0.2], float)
            y = np.array([0.0, 0.1, 0.2], float)
            return z, y
        raise ValueError("nope")

    monkeypatch.setattr(mod, "extract_series", _fake_extract_series)

    out = available_pairs(tab, min_points=3)

    assert out == {"r": ["E"], "i": ["Sa"]}
    assert isinstance(out, dict)
    assert all(isinstance(v, list) for v in out.values())


def test_describe_poggianti1997_available_has_expected_keys(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that describe_poggianti1997_available returns dict with kcorr/ecorr keys."""
    # Fake tables + I/O so we don't depend on packaged data paths in unit tests.
    fake = np.array([(0.0, 0.0)], dtype=[("z", "f8"), ("r_E", "f8")])

    def _fake_load(*args, **kwargs):
        return fake

    def _fake_available(tab):
        return (["r"], ["E"])

    import lfkit.corrections.poggianti1997 as mod

    monkeypatch.setattr(mod, "load_packaged_csv", _fake_load)
    monkeypatch.setattr(mod, "available_from_table", _fake_available)

    out = describe_poggianti1997_available()
    assert set(out.keys()) == {"kcorr", "ecorr"}
    assert set(out["kcorr"].keys()) == {"bands", "seds"}
    assert set(out["ecorr"].keys()) == {"bands", "seds"}


def test_load_poggianti1997_tables_calls_extract_series(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that load_poggianti1997_tables returns four arrays from extract_series."""
    fake_tab = np.array([(0.0, 0.0)], dtype=[("z", "f8"), ("r_E", "f8")])
    z = np.array([0.0, 0.1, 0.2], float)
    yk = np.array([0.0, 0.2, 0.5], float)
    ye = np.array([0.0, -0.1, -0.2], float)

    def _fake_load(*args, **kwargs):
        return fake_tab

    calls = {"n": 0}

    def _fake_extract(tab, *, band, sed, min_points=5):
        calls["n"] += 1
        if calls["n"] == 1:
            return z, yk
        return z, ye

    import lfkit.corrections.poggianti1997 as mod

    monkeypatch.setattr(mod, "load_packaged_csv", _fake_load)
    monkeypatch.setattr(mod, "extract_series", _fake_extract)

    z_k, kcorr, z_e, ecorr = load_poggianti1997_tables(band="r", sed="E")
    assert np.allclose(z_k, z)
    assert np.allclose(kcorr, yk)
    assert np.allclose(z_e, z)
    assert np.allclose(ecorr, ye)


def test_poggianti1997_time_since_bb_gyr_is_finite_and_nonnegative_at_z0() -> None:
    """Tests that poggianti1997_time_since_bb_gyr returns finite values and is nonnegative at z=0."""
    t0 = poggianti1997_time_since_bb_gyr(0.0)
    assert np.all(np.isfinite(t0))
    assert np.all(t0 >= 0.0)


def test_poggianti1997_lookback_time_gyr_is_zero_at_z0() -> None:
    """Tests that poggianti1997_lookback_time_gyr returns zero at z=0."""
    tlb0 = poggianti1997_lookback_time_gyr(0.0)
    assert np.allclose(tlb0, 0.0)


def test_poggianti1997_to_accelerating_redshift_calls_inversion(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that poggianti1997_to_accelerating_redshift delegates through z_from_lookback_time."""
    import lfkit.corrections.poggianti1997 as mod

    def _fake_pog_tlb(z):
        z = np.asarray(z, float)
        return 1.0 + 0.0 * z

    def _fake_z_from(_cosmo, t, *, zmax, nz):
        t = np.asarray(t, float)
        return np.full_like(t, 0.123)

    monkeypatch.setattr(mod, "poggianti1997_lookback_time_gyr", _fake_pog_tlb)
    monkeypatch.setattr(mod, "z_from_lookback_time", _fake_z_from)

    z = poggianti1997_to_accelerating_redshift(np.array([0.0, 0.5]), cosmo_obj=object())
    assert np.allclose(z, 0.123)


def test_make_kcorr_interpolator_anchors_zero_and_is_callable() -> None:
    """Tests that make_kcorr_interpolator anchors k(0)=0 and returns a callable interpolator."""
    z_k = np.array([0.1, 0.2, 0.3], float)
    k = np.array([0.2, 0.5, 0.9], float)

    K = make_kcorr_interpolator(z_k, k, method="linear", extrapolate=True, tail=False)
    assert callable(K)
    assert np.allclose(float(K(0.0)), 0.0)


def test_make_kcorr_interpolator_appends_tail_when_requested() -> None:
    """Tests that make_kcorr_interpolator appends a linear tail to z_end when enabled."""
    z_k = np.array([0.1, 0.2, 0.3], float)
    k = np.array([0.2, 0.5, 0.9], float)

    K = make_kcorr_interpolator(
        z_k, k, method="linear", extrapolate=True, z_end=2.0, tail=True
    )
    assert np.isfinite(float(K(2.0)))


def test_make_kcorr_interpolator_raises_on_nonincreasing_tail_slope(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that make_kcorr_interpolator raises ValueError when tail slope cannot be formed."""
    import lfkit.corrections.poggianti1997 as mod

    # Return a "prepared" grid whose last three z values are equal -> dz=0 in tail slope calc
    def _bad_prep(z, y):
        z = np.array([0.0, 0.1, 0.1, 0.1], float)
        y = np.array([0.0, 0.2, 0.2, 0.2], float)
        return z, y

    monkeypatch.setattr(mod, "prep_strictly_increasing_xy", _bad_prep)

    z_k = np.array([0.1, 0.1, 0.1], float)
    k = np.array([0.2, 0.2, 0.2], float)

    with pytest.raises(ValueError, match="Non-increasing z near the tail"):
        make_kcorr_interpolator(
            z_k, k, method="linear", extrapolate=True, z_end=2.0, tail=True
        )


def test_make_ecorr_interpolator_original_z_does_not_require_cosmo(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that make_ecorr_interpolator works without cosmology when original_z is True."""
    import lfkit.corrections.poggianti1997 as mod

    # Ensure we would notice if mapping was called.
    monkeypatch.setattr(
        mod,
        "poggianti1997_to_accelerating_redshift",
        lambda *a, **k: (_ for _ in ()).throw(RuntimeError("called")),
    )

    z_e = np.array([0.1, 0.2, 0.3], float)
    e = np.array([-0.1, -0.2, -0.3], float)
    E = make_ecorr_interpolator(
        z_e, e, original_z=True, method="linear", extrapolate=True
    )
    assert callable(E)
    assert np.allclose(float(E(0.0)), 0.0)


def test_make_ecorr_interpolator_remaps_when_original_z_false(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tests that make_ecorr_interpolator remaps z_e through lookback-time matching when requested."""
    import lfkit.corrections.poggianti1997 as mod

    def _fake_map(z, *, cosmo_obj, zmax, nz):
        z = np.asarray(z, float)
        return z + 0.5

    monkeypatch.setattr(mod, "poggianti1997_to_accelerating_redshift", _fake_map)

    z_e = np.array([0.1, 0.2, 0.3], float)
    e = np.array([-0.1, -0.2, -0.3], float)
    E = make_ecorr_interpolator(
        z_e,
        e,
        original_z=False,
        cosmo=object(),
        zmap_zmax=5.0,
        zmap_nz=256,
        method="linear",
        extrapolate=True,
    )
    assert callable(E)
    assert np.isfinite(float(E(0.25)))


def test_poggianti1997_remapping_preserves_lookback_time(cosmology):
    """Tests that Poggianti redshift remapping preserves physical lookback time."""
    from lfkit.cosmology.times import lookback_time_gyr

    z_original = np.array([0.0, 0.1, 0.3, 0.5, 1.0])

    z_mapped = poggianti1997_to_accelerating_redshift(
        z_original,
        cosmo_obj=cosmology,
    )

    np.testing.assert_allclose(
        lookback_time_gyr(cosmology, z_mapped),
        poggianti1997_lookback_time_gyr(z_original),
        rtol=1e-5,
        atol=1e-4,
    )

    assert z_mapped.shape == z_original.shape
    assert z_mapped[0] == 0.0
    assert np.all(np.diff(z_mapped) > 0.0)


def test_make_ecorr_interpolator_default_cosmology():
    """Tests that default evolution remapping uses the expected flat LambdaCDM cosmology."""
    from astropy.cosmology import FlatLambdaCDM

    cosmology = FlatLambdaCDM(
        H0=67.0,
        Om0=0.30,
        Ob0=0.05,
        Tcmb0=2.7255,
        Neff=3.044,
        m_nu=0.0,
    )

    z_e = np.array([0.1, 0.3, 0.5, 1.0])
    ecorr = np.array([0.1, 0.3, 0.6, 1.2])
    z_eval = np.linspace(0.0, 1.0, 100)

    default = make_ecorr_interpolator(
        z_e,
        ecorr,
        original_z=False,
    )

    explicit = make_ecorr_interpolator(
        z_e,
        ecorr,
        original_z=False,
        cosmo=cosmology,
    )

    np.testing.assert_allclose(
        default(z_eval),
        explicit(z_eval),
        rtol=1e-12,
        atol=1e-12,
    )


@pytest.mark.parametrize("method", ["linear", "pchip", "akima"])
@pytest.mark.parametrize("extrapolate", [True, False])
def test_kcorr_tail_preserves_tabulated_interpolation(method, extrapolate):
    """Tests that the high-redshift tail preserves interpolation within the tabulated domain."""
    z = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    k = np.array([0.1, 0.4, 0.5, 0.9, 1.1])

    with_tail = make_kcorr_interpolator(
        z,
        k,
        method=method,
        extrapolate=extrapolate,
        tail=True,
    )

    without_tail = make_kcorr_interpolator(
        z,
        k,
        method=method,
        extrapolate=extrapolate,
        tail=False,
    )

    z_eval = np.linspace(0.0, z[-1], 1001)

    np.testing.assert_allclose(
        with_tail(z_eval),
        without_tail(z_eval),
        rtol=0.0,
        atol=1e-14,
    )

    np.testing.assert_allclose(
        with_tail(z),
        k,
        rtol=0.0,
        atol=1e-14,
    )


@pytest.mark.parametrize("method", ["linear", "pchip", "akima"])
@pytest.mark.parametrize("extrapolate", [True, False])
def test_kcorr_tail_preserves_linear_extension(method, extrapolate):
    """Tests that the high-redshift tail follows the original linear slope."""
    z = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    k = np.array([0.1, 0.4, 0.5, 0.9, 1.1])
    z_end = 2.0

    correction = make_kcorr_interpolator(
        z,
        k,
        method=method,
        extrapolate=extrapolate,
        tail=True,
        z_end=z_end,
    )

    slope = (k[-1] - k[-3]) / (z[-1] - z[-3])
    z_eval = np.linspace(z[-1], z_end, 101)
    expected = k[-1] + slope * (z_eval - z[-1])

    np.testing.assert_allclose(
        correction(z_eval),
        expected,
        rtol=0.0,
        atol=1e-14,
    )

    beyond = z_end + 1.0

    if extrapolate:
        assert correction(beyond) == pytest.approx(k[-1] + slope * (beyond - z[-1]))
    elif method == "linear":
        assert correction(beyond) == pytest.approx(expected[-1])
    else:
        assert np.isnan(correction(beyond))
