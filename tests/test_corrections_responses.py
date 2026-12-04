"""Unit tests for ``lfkit.corrections.responses``."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from lfkit.corrections import (
    list_available_responses,
    write_kcorrect_response,
)


def test_write_kcorrect_response_rejects_non_1d_arrays(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response raises ValueError for non-1D inputs."""
    wave = np.zeros((2, 5))
    thr = np.zeros(10)

    with pytest.raises(ValueError):
        write_kcorrect_response(
            name="kids_r",
            wave_angst=wave,
            throughput=thr,
            out_dir=tmp_path,
        )


def test_write_kcorrect_response_rejects_length_mismatch(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response raises ValueError when array lengths differ."""
    wave = np.linspace(4000, 8000, 10)
    thr = np.linspace(0, 1, 11)

    with pytest.raises(ValueError):
        write_kcorrect_response(
            name="kids_r",
            wave_angst=wave,
            throughput=thr,
            out_dir=tmp_path,
        )


def test_write_kcorrect_response_rejects_too_few_points(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response raises ValueError for curves with <10 samples."""
    wave = np.linspace(4000, 8000, 9)
    thr = np.linspace(0, 1, 9)

    with pytest.raises(ValueError):
        write_kcorrect_response(
            name="kids_r",
            wave_angst=wave,
            throughput=thr,
            out_dir=tmp_path,
        )


def test_write_kcorrect_response_writes_dat_file(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response writes a .dat file to the output directory."""
    wave = np.linspace(4000, 8000, 10)
    thr = np.linspace(0, 1, 10)

    name = write_kcorrect_response(
        name="kids_r",
        wave_angst=wave,
        throughput=thr,
        out_dir=tmp_path,
        normalize=True,
    )

    assert name == "kids_r"
    out_path = tmp_path / "kids_r.dat"
    assert out_path.exists()
    assert out_path.stat().st_size > 0


def test_write_kcorrect_response_sorts_wavelengths(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response sorts the output by increasing wavelength."""
    wave = np.array([6000, 5000, 7000, 4000, 8000, 4500, 6500, 5500, 7500, 8500], float)
    thr = np.linspace(0, 1, wave.size)

    write_kcorrect_response(
        name="kids_r",
        wave_angst=wave,
        throughput=thr,
        out_dir=tmp_path,
        normalize=False,
    )

    table = Table.read(
        tmp_path / "kids_r.dat",
        format="ascii.fixed_width",
    )
    arr = np.column_stack([table["lambda"], table["pass"]])
    w_out = arr[:, 0]
    assert np.all(w_out[1:] >= w_out[:-1])


def test_write_kcorrect_response_clips_negative_throughput(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response clips negative throughput values to zero."""
    wave = np.linspace(4000, 8000, 10)
    thr = np.array([0.1, -0.2, 0.3, -1.0, 0.5, 0.6, -0.1, 0.8, 0.9, 1.0], float)

    write_kcorrect_response(
        name="kids_r",
        wave_angst=wave,
        throughput=thr,
        out_dir=tmp_path,
        normalize=False,
    )

    table = Table.read(
        tmp_path / "kids_r.dat",
        format="ascii.fixed_width",
    )
    arr = np.column_stack([table["lambda"], table["pass"]])
    thr_out = arr[:, 1]
    assert np.all(thr_out >= 0.0)


def test_write_kcorrect_response_normalizes_to_unity_max(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response normalizes throughput so max equals one when enabled."""
    wave = np.linspace(4000, 8000, 10)
    thr = np.linspace(0, 5, 10)

    write_kcorrect_response(
        name="kids_r",
        wave_angst=wave,
        throughput=thr,
        out_dir=tmp_path,
        normalize=True,
    )

    table = Table.read(
        tmp_path / "kids_r.dat",
        format="ascii.fixed_width",
    )
    arr = np.column_stack([table["lambda"], table["pass"]])
    thr_out = arr[:, 1]
    assert np.isclose(float(np.max(thr_out)), 1.0)


def test_write_kcorrect_response_does_not_normalize_when_disabled(
    tmp_path: Path,
) -> None:
    """Tests that write_kcorrect_response leaves throughput scale unchanged when normalize is False."""
    wave = np.linspace(4000, 8000, 10)
    thr = np.linspace(0, 5, 10)

    write_kcorrect_response(
        name="kids_r",
        wave_angst=wave,
        throughput=thr,
        out_dir=tmp_path,
        normalize=False,
    )

    table = Table.read(
        tmp_path / "kids_r.dat",
        format="ascii.fixed_width",
    )
    arr = np.column_stack([table["lambda"], table["pass"]])
    thr_out = arr[:, 1]
    assert np.isclose(float(np.max(thr_out)), float(np.max(thr)))


def test_write_kcorrect_response_creates_nested_out_dir(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response creates parent directories for out_dir."""
    out_dir = tmp_path / "a" / "b" / "c"
    wave = np.linspace(4000, 8000, 10)
    thr = np.linspace(0, 1, 10)

    write_kcorrect_response(
        name="kids_r",
        wave_angst=wave,
        throughput=thr,
        out_dir=out_dir,
        normalize=True,
    )

    assert (out_dir / "kids_r.dat").exists()


def test_write_kcorrect_response_writes_two_columns(tmp_path: Path) -> None:
    """Tests that write_kcorrect_response writes exactly two numeric columns."""
    wave = np.linspace(4000, 8000, 10)
    thr = np.linspace(0, 1, 10)

    write_kcorrect_response(
        name="kids_r",
        wave_angst=wave,
        throughput=thr,
        out_dir=tmp_path,
        normalize=True,
    )

    table = Table.read(
        tmp_path / "kids_r.dat",
        format="ascii.fixed_width",
    )
    arr = np.column_stack([table["lambda"], table["pass"]])
    assert arr.ndim == 2
    assert arr.shape[1] == 2


@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_write_response_nonfinite_wavelength(tmp_path, value):
    """Tests that nonfinite wavelengths are rejected."""
    wave = np.linspace(4000.0, 8000.0, 20)
    wave[5] = value

    with pytest.raises(ValueError, match="Wavelengths must be finite"):
        write_kcorrect_response(
            name="test_r",
            wave_angst=wave,
            throughput=np.ones_like(wave),
            out_dir=tmp_path,
        )


@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_write_response_nonfinite_throughput(tmp_path, value):
    """Tests that nonfinite throughput values are rejected."""
    wave = np.linspace(4000.0, 8000.0, 20)
    throughput = np.ones_like(wave)
    throughput[5] = value

    with pytest.raises(ValueError, match="Throughput must be finite"):
        write_kcorrect_response(
            name="test_r",
            wave_angst=wave,
            throughput=throughput,
            out_dir=tmp_path,
        )


@pytest.mark.parametrize("value", [0.0, -100.0])
def test_write_response_nonpositive_wavelength(tmp_path, value):
    """Tests that nonpositive wavelengths are rejected."""
    wave = np.linspace(4000.0, 8000.0, 20)
    wave[5] = value

    with pytest.raises(ValueError, match="Wavelengths must be positive"):
        write_kcorrect_response(
            name="test_r",
            wave_angst=wave,
            throughput=np.ones_like(wave),
            out_dir=tmp_path,
        )


def test_write_response_duplicate_wavelength(tmp_path):
    """Tests that duplicate wavelength samples are rejected."""
    wave = np.linspace(4000.0, 8000.0, 20)
    wave[5] = wave[4]

    with pytest.raises(ValueError, match="Wavelengths must be unique"):
        write_kcorrect_response(
            name="test_r",
            wave_angst=wave,
            throughput=np.ones_like(wave),
            out_dir=tmp_path,
        )


@pytest.mark.parametrize("value", [0.0, -1.0])
@pytest.mark.parametrize("normalize", [True, False])
def test_write_response_zero_transmission(tmp_path, value, normalize):
    """Tests that responses without positive transmission are rejected."""
    wave = np.linspace(4000.0, 8000.0, 20)

    with pytest.raises(ValueError, match="positive throughput"):
        write_kcorrect_response(
            name="test_r",
            wave_angst=wave,
            throughput=np.full_like(wave, value),
            out_dir=tmp_path,
            normalize=normalize,
        )


def test_write_response_invalidates_listing_cache(tmp_path):
    """Tests that newly written responses appear in cached directory listings."""
    assert list_available_responses(tmp_path) == []

    wave = np.linspace(4000.0, 8000.0, 20)

    write_kcorrect_response(
        name="test_r",
        wave_angst=wave,
        throughput=np.ones_like(wave),
        out_dir=tmp_path,
    )

    assert list_available_responses(tmp_path) == ["test_r"]


@pytest.mark.parametrize("normalize", [True, False])
def test_write_response_backend_roundtrip(tmp_path, normalize):
    """Tests that written response files are readable by the kcorrect backend."""
    response_module = pytest.importorskip("kcorrect.response")

    wave = np.linspace(4000.0, 8000.0, 101)
    throughput = 0.8 * np.exp(-0.5 * ((wave - 6000.0) / 400.0) ** 2)

    write_kcorrect_response(
        name="test_r",
        wave_angst=wave,
        throughput=throughput,
        out_dir=tmp_path,
        normalize=normalize,
    )

    restored = response_module.Response(filename=str(tmp_path / "test_r.dat"))

    expected = throughput / throughput.max() if normalize else throughput

    np.testing.assert_allclose(restored.wave, wave)
    np.testing.assert_allclose(restored.response, expected)

    assert np.isfinite(restored.lambda_eff)


def test_list_available_responses_includes_packaged(tmp_path, monkeypatch):
    """Tests that default response discovery includes packaged and native filters."""
    from lfkit.corrections import responses

    wave = np.linspace(4000.0, 8000.0, 101)

    write_kcorrect_response(
        name="lfkit_test_packaged_r",
        wave_angst=wave,
        throughput=np.ones_like(wave),
        out_dir=tmp_path,
    )

    monkeypatch.setattr(
        responses,
        "_packaged_response_dir",
        lambda: tmp_path,
    )

    available = list_available_responses()

    assert "lfkit_test_packaged_r" in available
    assert "sdss_r0" in available
    assert available == sorted(set(available))


def test_explicit_response_listing_remains_local(tmp_path, monkeypatch):
    """Tests that explicit directory listings exclude packaged and native filters."""
    from lfkit.corrections import responses

    packaged = tmp_path / "packaged"
    custom = tmp_path / "custom"

    wave = np.linspace(4000.0, 8000.0, 101)

    for directory, name in (
        (packaged, "packaged_r"),
        (custom, "custom_r"),
    ):
        write_kcorrect_response(
            name=name,
            wave_angst=wave,
            throughput=np.ones_like(wave),
            out_dir=directory,
        )

    monkeypatch.setattr(
        responses,
        "_packaged_response_dir",
        lambda: packaged,
    )

    assert list_available_responses(custom) == ["custom_r"]


def test_missing_packaged_response_directory(tmp_path, monkeypatch):
    """Tests that native response discovery works without packaged responses."""
    from lfkit.corrections import responses

    monkeypatch.setattr(
        responses,
        "_packaged_response_dir",
        lambda: tmp_path / "missing",
    )

    assert "sdss_r0" in list_available_responses()
