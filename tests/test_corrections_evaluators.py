"""Tests for functional photometric correction evaluators."""

import numpy as np
import pytest

import lfkit.corrections.evaluators as ev
import lfkit.corrections.kcorrect_from_color as backend


def test_k_e_ke_shapes_and_types():
    """Tests that k-, e-, and combined corrections evaluate correctly."""
    z = np.array([0.1, 0.3, 0.5])
    k_func = lambda x: 2.0 * np.asarray(x)
    e_func = lambda x: -np.asarray(x)

    np.testing.assert_allclose(ev.evaluate_k_correction(z, k_func), 2.0 * z)
    np.testing.assert_allclose(ev.evaluate_e_correction(z, e_func), -z)
    np.testing.assert_allclose(ev.evaluate_ke_correction(z, k_func, e_func), z)


def test_e_none_returns_zeros_like_input():
    """Tests that missing evolution corrections evaluate to zero."""
    z = np.array([0.1, 0.2])

    np.testing.assert_allclose(ev.evaluate_e_correction(z), np.zeros_like(z))
    np.testing.assert_allclose(ev.evaluate_ke_correction(z, lambda x: np.asarray(x)), z)


def test_poggianti_e_model_none_is_zero(monkeypatch):
    """Tests that disabling Poggianti evolution returns zero corrections."""
    monkeypatch.setattr(
        ev.pogg,
        "load_poggianti1997_tables",
        lambda **kwargs: (
            [0.0, 1.0],
            [0.0, 1.0],
            [0.0, 1.0],
            [0.0, 1.0],
        ),
    )
    monkeypatch.setattr(
        ev.pogg,
        "make_kcorr_interpolator",
        lambda *args, **kwargs: lambda z: np.asarray(z, dtype=float),
    )

    k_func, e_func = ev.make_poggianti_corrections(
        band="V",
        gal_type="E",
        e_model="none",
    )

    np.testing.assert_allclose(k_func([0.5]), [0.5])
    np.testing.assert_allclose(e_func([0.5]), [0.0])


def test_poggianti_rejects_unknown_e_model(monkeypatch):
    """Tests that unsupported Poggianti evolution models are rejected."""
    monkeypatch.setattr(
        ev.pogg,
        "load_poggianti1997_tables",
        lambda **kwargs: ([0.0], [0.0], [0.0], [0.0]),
    )
    monkeypatch.setattr(
        ev.pogg,
        "make_kcorr_interpolator",
        lambda *args, **kwargs: lambda z: np.asarray(z),
    )

    with pytest.raises(ValueError, match="e_model"):
        ev.make_poggianti_corrections(
            band="V",
            gal_type="E",
            e_model="parametric",
        )


def test_poggianti_wires_meta_and_interpolators(monkeypatch):
    """Tests that Poggianti callables and metadata are constructed correctly."""
    monkeypatch.setattr(
        ev.pogg,
        "load_poggianti1997_tables",
        lambda **kwargs: (
            [0.0, 1.0],
            [0.0, 1.0],
            [0.0, 1.0],
            [0.0, 1.0],
        ),
    )
    monkeypatch.setattr(
        ev.pogg,
        "make_kcorr_interpolator",
        lambda *args, **kwargs: lambda z: np.asarray(z, dtype=float),
    )
    monkeypatch.setattr(
        ev.pogg,
        "make_ecorr_interpolator",
        lambda *args, **kwargs: lambda z: -0.5 * np.asarray(z, dtype=float),
    )

    k_func, e_func, metadata = ev.make_poggianti_corrections(
        band="V",
        gal_type="E",
        method="pchip",
        extrapolate=True,
        return_metadata=True,
    )

    np.testing.assert_allclose(k_func([0.5]), [0.5])
    np.testing.assert_allclose(e_func([0.5]), [-0.25])
    assert metadata["k_backend"] == "poggianti1997"
    assert metadata["e_backend"] == "poggianti"
    assert metadata["band"] == "V"
    assert metadata["gal_type"] == "E"


def test_kcorrect_uses_default_grid_when_z_grid_is_none(monkeypatch):
    """Tests that kcorrect uses the original default redshift grid."""
    observed = {}

    def fake_backend(**kwargs):
        observed.update(kwargs)
        return np.array([0.0, 1.0]), np.array([0.0, 1.0])

    monkeypatch.setattr(backend, "kcorrect_from_bandcolor", fake_backend)

    k_func = ev.make_kcorrect_correction(
        response_out="sdss_r0",
        color=("sdss_g0", "sdss_r0"),
        color_value=0.7,
    )

    assert observed["z"].size == 4001
    np.testing.assert_allclose(k_func([0.5]), [0.5])


@pytest.mark.parametrize(
    "z_grid",
    [
        [0.0, np.nan, 1.0],
        [0.0, 0.0, 1.0],
    ],
)
def test_kcorrect_validates_z_grid(z_grid):
    """Tests that invalid redshift grids are rejected."""
    with pytest.raises(ValueError):
        ev.make_kcorrect_correction(
            z_grid=z_grid,
            response_out="sdss_r0",
            color=("sdss_g0", "sdss_r0"),
            color_value=0.7,
        )


def test_kcorrect_calls_backend_with_expected_kwargs(monkeypatch):
    """Tests that kcorrect forwards the expected backend arguments."""
    observed = {}

    def fake_backend(**kwargs):
        observed.update(kwargs)
        return np.array([0.0, 1.0]), np.array([0.0, 1.0])

    monkeypatch.setattr(backend, "kcorrect_from_bandcolor", fake_backend)

    k_func, metadata = ev.make_kcorrect_correction(
        response_out="sdss_r0",
        color=("sdss_g0", "sdss_r0"),
        color_value=0.7,
        z_phot=0.3,
        return_metadata=True,
    )

    assert observed["response_out"] == "sdss_r0"
    assert observed["color"] == ("sdss_g0", "sdss_r0")
    assert observed["color_value"] == 0.7
    assert observed["z_phot"] == 0.3
    assert metadata["k_backend"] == "kcorrect_bandcolor"

    np.testing.assert_allclose(k_func([0.5]), [0.5])
