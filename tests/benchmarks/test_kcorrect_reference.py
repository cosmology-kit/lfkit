"""Regression benchmarks for historical packaged k-correction grids."""

from importlib import resources
from importlib.metadata import version

import numpy as np
import pytest

from lfkit.corrections import (
    build_kcorr_grid_package,
    build_kcorrect,
    load_kcorr_package,
)
from lfkit.photometry import mag_to_maggies


@pytest.mark.benchmark
@pytest.mark.parametrize(
    ("filterset", "reference_band", "n_bands"),
    [
        ("bessell", "bessell_V", 5),
        ("decam", "decam_r", 6),
        ("sdss", "sdss_r0", 5),
        ("subaru_suprimecam", "subaru_suprimecam_r", 8),
    ],
)
def test_historical_kcorrect_grid(filterset, reference_band, n_bands):
    """Tests that historical k-correction grids remain numerically reproducible."""
    pytest.importorskip("kcorrect")

    filename = f"kcorrect__{filterset}__z0.0000_4.0__Nz801__bsnone.npz"

    resource = (
        resources.files("lfkit")
        .joinpath("data")
        .joinpath("kcorrect")
        .joinpath("grids")
        .joinpath(filename)
    )

    with resources.as_file(resource) as path:
        reference = load_kcorr_package(path)

    responses = reference["responses_in"]
    z = np.linspace(0.0, 4.0, 801)

    assert len(responses) == n_bands
    assert reference["responses_out"] == responses
    assert reference["responses_map"] == responses
    assert reference["anchors"] == ["E", "Im", "Sbc"]
    assert reference["meta"]["backend"] == "kcorrect"
    assert reference["meta"]["band_shift"] is None
    assert reference["meta"]["nredshift"] == 8000

    np.testing.assert_array_equal(reference["z"], z)

    fitter = build_kcorrect(
        responses_in=responses,
        responses_out=responses,
        responses_map=responses,
        redshift_range=(0.0, 2.0),
        nredshift=4000,
    )

    reference_index = responses.index(reference_band)
    band_indices = np.arange(n_bands)

    # Historical phenomenological color anchors.
    # These labels do not identify unique physical galaxy SEDs.
    colors = {
        "E": 0.8,
        "Sbc": 0.4,
        "Im": 0.1,
    }

    coeffs_by_anchor = {}

    for label, color in colors.items():
        magnitudes = 20.0 + (reference_index - band_indices) * color

        maggies = mag_to_maggies(magnitudes)
        ivar = np.full(n_bands, 1e20)

        coeffs_by_anchor[label] = fitter.fit_coeffs(
            redshift=0.1,
            maggies=maggies,
            ivar=ivar,
        )

    reproduced = build_kcorr_grid_package(
        responses_in=responses,
        responses_out=responses,
        responses_map=responses,
        coeffs_by_anchor=coeffs_by_anchor,
        z_grid=z,
        band_shift=None,
        redshift_range=(0.0, 4.0),
        nredshift=8000,
        anchor_z0=True,
    )

    assert reproduced["anchors"] == reference["anchors"]
    assert reproduced["meta"]["anchor_z0"] is True
    assert reproduced["meta"]["backend_redshift_range"] == (0.0, 4.0)

    np.testing.assert_array_equal(reproduced["z"], reference["z"])

    backend_version = version("kcorrect")

    for label in reference["anchors"]:
        actual = reproduced["K"][label]
        expected = reference["K"][label]

        assert actual.shape == expected.shape == (801, n_bands)
        assert np.all(np.isfinite(actual))

        np.testing.assert_allclose(
            actual[0],
            0.0,
            rtol=0.0,
            atol=1e-12,
        )

        np.testing.assert_allclose(
            actual,
            expected,
            rtol=0.0,
            atol=5e-6,
            err_msg=(f"{filterset}, anchor={label}, kcorrect={backend_version}"),
        )
