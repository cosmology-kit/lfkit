"""Unit tests for ``lfkit.corrections.kcorrect_grid``."""

from __future__ import annotations

import numpy as np
import pytest

import lfkit.corrections.kcorrect_grids as grid


class DummyKC:
    """Simple fake kcorrect backend."""

    def __init__(self, nband=2, nt=3):
        self.nband = nband
        self.templates = type("T", (), {})()
        self.templates.restframe_flux = np.zeros((nt, 10))

    def kcorrect(self, redshift, coeffs, **kw):
        # deterministic fake k(z)
        return np.full(self.nband, redshift)


def test_compute_k_table_validates_z():
    """Tests that compute_k_table rejects invalid z grids."""
    kc = DummyKC()

    with pytest.raises(ValueError):
        grid.compute_k_table(
            kc=kc,
            z_grid=np.array([1.0]),
            coeffs_by_anchor={"a": np.ones(3)},
        )

    with pytest.raises(ValueError):
        grid.compute_k_table(
            kc=kc,
            z_grid=np.array([0.0, np.nan]),
            coeffs_by_anchor={"a": np.ones(3)},
        )


def test_compute_k_table_basic_behavior():
    """Tests that compute_k_table returns expected shape per anchor."""
    kc = DummyKC()

    z = np.linspace(0, 1, 4)
    coeffs = {"a": np.ones(3)}

    out = grid.compute_k_table(
        kc=kc,
        z_grid=z,
        coeffs_by_anchor=coeffs,
    )

    assert "a" in out
    assert out["a"].shape == (len(z), kc.nband)


def test_compute_k_table_anchor_z0_normalizes_at_zero():
    """Tests that anchor_z0 subtracts the correction at zero redshift."""
    kc = DummyKC()

    z = np.array([0.0, 1.0, 2.0])
    coeffs = {"a": np.ones(3)}

    out = grid.compute_k_table(
        kc=kc,
        z_grid=z,
        coeffs_by_anchor=coeffs,
        anchor_z0=True,
    )

    assert np.allclose(out["a"][0], 0.0)


def test_compute_k_table_multiple_anchors():
    """Tests that compute_k_table handles multiple anchor labels."""
    kc = DummyKC()

    z = np.linspace(0, 1, 5)

    coeffs = {
        "red": np.ones(3),
        "blue": np.ones(3),
    }

    out = grid.compute_k_table(
        kc=kc,
        z_grid=z,
        coeffs_by_anchor=coeffs,
    )

    assert set(out.keys()) == {"red", "blue"}


def test_build_kcorr_grid_package_calls_backend(monkeypatch):
    """Tests that build_kcorr_grid_package calls build_kcorrect."""
    kc = DummyKC()

    monkeypatch.setattr(grid, "build_kcorrect", lambda **kw: kc)

    z = np.linspace(0, 1, 4)

    pkg = grid.build_kcorr_grid_package(
        responses_in=["r"],
        responses_out=None,
        responses_map=None,
        coeffs_by_anchor={"a": np.ones(3)},
        z_grid=z,
    )

    assert pkg["z"].shape == z.shape
    assert "a" in pkg["K"]
    assert pkg["responses_out"] == ["r"]


def test_build_kcorr_grid_package_validates_coeff_shape(monkeypatch):
    """Tests that coefficient shape mismatch raises."""
    kc = DummyKC()

    monkeypatch.setattr(grid, "build_kcorrect", lambda **kw: kc)

    with pytest.raises(ValueError):
        grid.build_kcorr_grid_package(
            responses_in=["r"],
            responses_out=None,
            responses_map=None,
            coeffs_by_anchor={"a": np.ones(2)},  # wrong length
            z_grid=np.linspace(0, 1, 4),
        )


def test_build_kcorr_grid_package_rejects_negative_coeffs(monkeypatch):
    """Tests that negative coefficients are rejected."""
    kc = DummyKC()

    monkeypatch.setattr(grid, "build_kcorrect", lambda **kw: kc)

    with pytest.raises(ValueError):
        grid.build_kcorr_grid_package(
            responses_in=["r"],
            responses_out=None,
            responses_map=None,
            coeffs_by_anchor={"a": np.array([-1.0, 1.0, 1.0])},
            z_grid=np.linspace(0, 1, 4),
        )


def test_kcorr_interpolators_basic(monkeypatch):
    """Tests that kcorr_interpolators builds interpolators for valid data."""
    z = np.linspace(0, 1, 4)

    pkg = {
        "z": z,
        "responses_out": ["r", "i"],
        "anchors": ["a"],
        "K": {
            "a": np.vstack([z, z]).T,
        },
    }

    def fake_interp(x, y, **kw):
        return ("interp", x, y)

    monkeypatch.setattr(grid, "build_1d_interpolator", fake_interp)

    out = grid.kcorr_interpolators(pkg)

    assert "a" in out
    assert "r" in out["a"]
    assert out["a"]["r"][0] == "interp"


def test_kcorr_interpolators_returns_none_if_too_few_points(monkeypatch):
    """Tests that interpolator is None when fewer than two finite points."""
    z = np.array([0.0, 1.0])

    pkg = {
        "z": z,
        "responses_out": ["r"],
        "anchors": ["a"],
        "K": {
            "a": np.array([[np.nan], [np.nan]]),
        },
    }

    out = grid.kcorr_interpolators(pkg)

    assert out["a"]["r"] is None


def test_kcorr_interpolators_shape_mismatch():
    """Tests that mismatched shapes raise ValueError."""
    z = np.linspace(0, 1, 3)

    pkg = {
        "z": z,
        "responses_out": ["r"],
        "anchors": ["a"],
        "K": {
            "a": np.zeros((2, 1)),  # wrong Nz
        },
    }

    with pytest.raises(ValueError):
        grid.kcorr_interpolators(pkg)


@pytest.mark.parametrize("band_shift", [None, 0.0, 0.1, 0.3])
@pytest.mark.parametrize("anchor_z0", [False, True])
def test_compute_k_table_grid_independence(band_shift, anchor_z0) -> None:
    """Tests that multiband corrections are independent of the evaluation grid."""

    class OffsetKC(DummyKC):
        def kcorrect(self, redshift, coeffs, band_shift=None):
            shift = 0.0 if band_shift is None else band_shift
            offsets = np.array([0.3, -0.7]) + shift
            slopes = np.array([1.0, 2.0])
            return offsets + slopes * redshift

    kc = OffsetKC()

    z_full = np.linspace(0.0, 2.0, 21)
    z_sub = z_full[5:]

    kwargs = {
        "kc": kc,
        "coeffs_by_anchor": {"a": np.ones(3)},
        "band_shift": band_shift,
        "anchor_z0": anchor_z0,
    }

    full = grid.compute_k_table(z_grid=z_full, **kwargs)["a"]
    sub = grid.compute_k_table(z_grid=z_sub, **kwargs)["a"]

    np.testing.assert_allclose(sub, full[5:])

    expected = z_full[:, None] * np.array([1.0, 2.0])

    if not anchor_z0:
        shift = 0.0 if band_shift is None else band_shift
        expected += np.array([0.3, -0.7]) + shift

    np.testing.assert_allclose(full, expected)


def test_compute_k_table_rejects_nonfinite_reference() -> None:
    """Tests that anchored correction grids reject non-finite reference values."""

    class NonfiniteKC(DummyKC):
        def kcorrect(self, redshift, coeffs, **kwargs):
            if redshift == 0.0:
                return np.array([0.0, np.nan])
            return np.array([redshift, 2.0 * redshift])

    with pytest.raises(ValueError, match="Non-finite k"):
        grid.compute_k_table(
            kc=NonfiniteKC(),
            z_grid=np.linspace(0.1, 1.0, 10),
            coeffs_by_anchor={"a": np.ones(3)},
            anchor_z0=True,
        )


@pytest.mark.parametrize("anchor_z0", [False, True])
def test_grid_package_preserves_normalization(monkeypatch, anchor_z0) -> None:
    """Tests that grid packages preserve the requested normalization convention."""
    from unittest.mock import Mock

    class OffsetKC(DummyKC):
        def kcorrect(self, redshift, coeffs, **kwargs):
            return np.array([redshift + 0.5])

    monkeypatch.setattr(
        grid,
        "build_kcorrect",
        Mock(return_value=OffsetKC(nband=1)),
    )

    z = np.linspace(0.0, 1.0, 10)

    pkg = grid.build_kcorr_grid_package(
        responses_in=["r"],
        responses_out=None,
        responses_map=None,
        coeffs_by_anchor={"a": np.ones(3)},
        z_grid=z,
        anchor_z0=anchor_z0,
    )

    expected = z if anchor_z0 else z + 0.5

    assert pkg["meta"]["anchor_z0"] is anchor_z0
    np.testing.assert_allclose(pkg["K"]["a"][:, 0], expected)
