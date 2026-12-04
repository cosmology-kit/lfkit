"""Unit tests for ``lfkit.lf.models.non_parametric``."""

from __future__ import annotations

import numpy as np
import pytest

from lfkit.models import (
    binned_lf,
    conditional_binned_lf,
    conditional_tabulated_lf,
    tabulated_lf,
)

MAG_GRID = np.array([-24.0, -22.0, -20.0, -18.0])
PHI_GRID = np.array([1.0e-5, 5.0e-4, 1.0e-3, 2.0e-4])

MAG_EDGES = np.array([-24.0, -22.0, -20.0, -18.0])
PHI_BINS = np.array([1.0e-5, 5.0e-4, 1.0e-3])

CONDITION_GRID = np.array([0.1, 0.5, 1.0])
CONDITION_EDGES = np.array([0.1, 0.5, 1.0, 1.5])


PHI_2D_GRID = np.array(
    [
        [1.0e-5, 5.0e-4, 1.0e-3, 2.0e-4],
        [2.0e-5, 6.0e-4, 1.1e-3, 3.0e-4],
        [3.0e-5, 7.0e-4, 1.2e-3, 4.0e-4],
    ]
)

PHI_2D_BINS = np.array(
    [
        [1.0e-5, 5.0e-4, 1.0e-3],
        [2.0e-5, 6.0e-4, 1.1e-3],
        [3.0e-5, 7.0e-4, 1.2e-3],
    ]
)


def test_tabulated_lf_interpolates_linearly() -> None:
    """Tests that tabulated_lf linearly interpolates between grid values."""
    result = tabulated_lf(
        -21.0,
        magnitude_grid=MAG_GRID,
        phi_grid=PHI_GRID,
    )

    assert np.asarray(result).shape == ()
    assert result == pytest.approx(7.5e-4)


def test_tabulated_lf_accepts_array_input() -> None:
    """Tests that tabulated_lf preserves array input shape."""
    absolute_mag = np.array([-23.0, -21.0, -19.0])

    result = tabulated_lf(
        absolute_mag,
        magnitude_grid=MAG_GRID,
        phi_grid=PHI_GRID,
    )

    assert result.shape == absolute_mag.shape
    np.testing.assert_allclose(result, np.array([2.55e-4, 7.5e-4, 6.0e-4]))


def test_tabulated_lf_uses_fill_value_outside_grid() -> None:
    """Tests that tabulated_lf returns fill_value outside the magnitude grid."""
    result = tabulated_lf(
        np.array([-25.0, -21.0, -17.0]),
        magnitude_grid=MAG_GRID,
        phi_grid=PHI_GRID,
        fill_value=9.0,
    )

    np.testing.assert_allclose(result, np.array([9.0, 7.5e-4, 9.0]))


def test_tabulated_lf_interpolates_in_log_phi() -> None:
    """Tests that tabulated_lf can interpolate in log10(phi)."""
    result = tabulated_lf(
        -21.0,
        magnitude_grid=np.array([-22.0, -20.0]),
        phi_grid=np.array([1.0e-4, 1.0e-2]),
        log_phi=True,
    )

    assert result == pytest.approx(1.0e-3)


def test_tabulated_lf_log_phi_zero_fill_value_outside_grid() -> None:
    """Tests that log interpolation supports zero fill_value."""
    result = tabulated_lf(
        np.array([-25.0, -21.0]),
        magnitude_grid=np.array([-22.0, -20.0]),
        phi_grid=np.array([1.0e-4, 1.0e-2]),
        fill_value=0.0,
        log_phi=True,
    )

    np.testing.assert_allclose(result, np.array([0.0, 1.0e-3]))


def test_tabulated_lf_rejects_negative_fill_value() -> None:
    """Tests that tabulated_lf rejects negative fill_value."""
    with pytest.raises(ValueError, match="fill_value must be non-negative"):
        tabulated_lf(
            -21.0,
            magnitude_grid=MAG_GRID,
            phi_grid=PHI_GRID,
            fill_value=-1.0,
        )


def test_tabulated_lf_rejects_nonfinite_fill_value() -> None:
    """Tests that tabulated_lf rejects non-finite fill_value."""
    with pytest.raises(ValueError, match="fill_value must be finite"):
        tabulated_lf(
            -21.0,
            magnitude_grid=MAG_GRID,
            phi_grid=PHI_GRID,
            fill_value=np.inf,
        )


def test_tabulated_lf_rejects_nonpositive_values_for_log_phi() -> None:
    """Tests that log interpolation requires positive LF values."""
    with pytest.raises(ValueError, match="phi_grid must be positive"):
        tabulated_lf(
            -21.0,
            magnitude_grid=MAG_GRID,
            phi_grid=np.array([1.0e-5, 0.0, 1.0e-3, 2.0e-4]),
            log_phi=True,
        )


def test_tabulated_lf_rejects_mismatched_grid_lengths() -> None:
    """Tests that tabulated_lf rejects mismatched grid and value lengths."""
    with pytest.raises(ValueError, match="magnitude_grid and phi_grid"):
        tabulated_lf(
            -21.0,
            magnitude_grid=MAG_GRID,
            phi_grid=np.array([1.0, 2.0]),
        )


def test_binned_lf_returns_piecewise_constant_values() -> None:
    """Tests that binned_lf returns the value assigned to each bin."""
    result = binned_lf(
        np.array([-23.0, -21.0, -19.0]),
        magnitude_bin_edges=MAG_EDGES,
        phi_bin_values=PHI_BINS,
    )

    np.testing.assert_allclose(result, PHI_BINS)


def test_binned_lf_uses_fill_value_outside_bins() -> None:
    """Tests that binned_lf returns fill_value outside the bin range."""
    result = binned_lf(
        np.array([-25.0, -23.0, -17.0]),
        magnitude_bin_edges=MAG_EDGES,
        phi_bin_values=PHI_BINS,
        fill_value=7.0,
    )

    np.testing.assert_allclose(result, np.array([7.0, 1.0e-5, 7.0]))


def test_binned_lf_treats_upper_edge_as_outside() -> None:
    """Tests that the final bin edge is treated as outside the binned range."""
    result = binned_lf(
        np.array([-24.0, -18.0]),
        magnitude_bin_edges=MAG_EDGES,
        phi_bin_values=PHI_BINS,
        fill_value=9.0,
    )

    np.testing.assert_allclose(result, np.array([1.0e-5, 9.0]))


def test_binned_lf_rejects_negative_fill_value() -> None:
    """Tests that binned_lf rejects negative fill_value."""
    with pytest.raises(ValueError, match="fill_value must be non-negative"):
        binned_lf(
            -21.0,
            magnitude_bin_edges=MAG_EDGES,
            phi_bin_values=PHI_BINS,
            fill_value=-1.0,
        )


def test_binned_lf_rejects_nonfinite_fill_value() -> None:
    """Tests that binned_lf rejects non-finite fill_value."""
    with pytest.raises(ValueError, match="fill_value must be finite"):
        binned_lf(
            -21.0,
            magnitude_bin_edges=MAG_EDGES,
            phi_bin_values=PHI_BINS,
            fill_value=np.nan,
        )


def test_binned_lf_rejects_wrong_number_of_bin_values() -> None:
    """Tests that binned_lf requires one fewer value than bin edges."""
    with pytest.raises(ValueError, match="magnitude_bin_edges must have one more"):
        binned_lf(
            -21.0,
            magnitude_bin_edges=MAG_EDGES,
            phi_bin_values=np.array([1.0, 2.0]),
        )


def test_conditional_tabulated_lf_interpolates_in_magnitude_and_condition() -> None:
    """Tests that conditional_tabulated_lf performs bilinear interpolation."""
    result = conditional_tabulated_lf(
        -21.0,
        0.3,
        magnitude_grid=MAG_GRID,
        condition_grid=CONDITION_GRID,
        phi_grid=PHI_2D_GRID,
    )

    assert np.asarray(result).shape == ()
    assert result == pytest.approx(8.0e-4)


def test_conditional_tabulated_lf_accepts_broadcastable_inputs() -> None:
    """Tests that conditional_tabulated_lf broadcasts magnitude and condition."""
    result = conditional_tabulated_lf(
        np.array([-21.0, -21.0]),
        0.3,
        magnitude_grid=MAG_GRID,
        condition_grid=CONDITION_GRID,
        phi_grid=PHI_2D_GRID,
    )

    assert result.shape == (2,)
    np.testing.assert_allclose(result, np.array([8.0e-4, 8.0e-4]))


def test_conditional_tabulated_lf_uses_fill_value_outside_grid() -> None:
    """Tests that conditional_tabulated_lf fills outside magnitude or condition grid."""
    result = conditional_tabulated_lf(
        np.array([-25.0, -21.0, -21.0]),
        np.array([0.3, 2.0, 0.3]),
        magnitude_grid=MAG_GRID,
        condition_grid=CONDITION_GRID,
        phi_grid=PHI_2D_GRID,
        fill_value=4.0,
    )

    np.testing.assert_allclose(result, np.array([4.0, 4.0, 8.0e-4]))


def test_conditional_tabulated_lf_interpolates_in_log_phi() -> None:
    """Tests that conditional_tabulated_lf supports log interpolation."""
    result = conditional_tabulated_lf(
        -21.0,
        0.3,
        magnitude_grid=np.array([-22.0, -20.0]),
        condition_grid=np.array([0.1, 0.5]),
        phi_grid=np.array([[1.0e-4, 1.0e-2], [1.0e-3, 1.0e-1]]),
        log_phi=True,
    )

    assert result == pytest.approx(np.sqrt(1.0e-3 * 1.0e-2))


def test_conditional_tabulated_lf_rejects_wrong_phi_grid_shape() -> None:
    """Tests that conditional_tabulated_lf validates phi_grid shape."""
    with pytest.raises(ValueError, match=r"phi_grid must have shape"):
        conditional_tabulated_lf(
            -21.0,
            0.3,
            magnitude_grid=MAG_GRID,
            condition_grid=CONDITION_GRID,
            phi_grid=np.ones((2, 4)),
        )


def test_conditional_binned_lf_returns_piecewise_constant_values() -> None:
    """Tests that conditional_binned_lf returns values from magnitude-condition bins."""
    result = conditional_binned_lf(
        np.array([-23.0, -21.0, -19.0]),
        np.array([0.2, 0.7, 1.2]),
        magnitude_bin_edges=MAG_EDGES,
        condition_bin_edges=CONDITION_EDGES,
        phi_bin_values=PHI_2D_BINS,
    )

    np.testing.assert_allclose(result, np.array([1.0e-5, 6.0e-4, 1.2e-3]))


def test_conditional_binned_lf_uses_fill_value_outside_bins() -> None:
    """Tests that conditional_binned_lf fills outside magnitude or condition bins."""
    result = conditional_binned_lf(
        np.array([-25.0, -21.0, -21.0]),
        np.array([0.2, 2.0, 0.7]),
        magnitude_bin_edges=MAG_EDGES,
        condition_bin_edges=CONDITION_EDGES,
        phi_bin_values=PHI_2D_BINS,
        fill_value=8.0,
    )

    np.testing.assert_allclose(result, np.array([8.0, 8.0, 6.0e-4]))


def test_conditional_binned_lf_rejects_wrong_phi_bin_shape() -> None:
    """Tests that conditional_binned_lf validates phi_bin_values shape."""
    with pytest.raises(ValueError, match=r"phi_bin_values must have shape"):
        conditional_binned_lf(
            -21.0,
            0.7,
            magnitude_bin_edges=MAG_EDGES,
            condition_bin_edges=CONDITION_EDGES,
            phi_bin_values=np.ones((2, 3)),
        )


@pytest.mark.parametrize(
    ("scale", "offset"),
    [
        (1.0, 0.0),
        (1000.0, 0.0),
        (10.0, 12.0),
        (1.0, -2.0),
    ],
)
def test_conditional_tabulated_lf_arbitrary_coordinates(
    scale: float,
    offset: float,
) -> None:
    """Tests that interpolation supports arbitrary conditioning coordinates."""
    result = conditional_tabulated_lf(
        -21.0,
        0.3 * scale + offset,
        magnitude_grid=MAG_GRID,
        condition_grid=CONDITION_GRID * scale + offset,
        phi_grid=PHI_2D_GRID,
    )

    assert result == pytest.approx(8.0e-4)


@pytest.mark.parametrize(
    ("scale", "offset"),
    [
        (1.0, 0.0),
        (1000.0, 0.0),
        (10.0, 12.0),
        (1.0, -2.0),
    ],
)
def test_conditional_binned_lf_arbitrary_coordinates(
    scale: float,
    offset: float,
) -> None:
    """Tests that conditional bins support arbitrary conditioning coordinates."""
    result = conditional_binned_lf(
        [-23.0, -21.0, -19.0],
        np.array([0.2, 0.7, 1.2]) * scale + offset,
        magnitude_bin_edges=MAG_EDGES,
        condition_bin_edges=CONDITION_EDGES * scale + offset,
        phi_bin_values=PHI_2D_BINS,
    )

    np.testing.assert_allclose(
        result,
        [1.0e-5, 6.0e-4, 1.2e-3],
    )


@pytest.mark.parametrize("log_phi", [False, True])
def test_conditional_tabulated_lf_recovers_grid(
    log_phi: bool,
) -> None:
    """Tests that conditional interpolation recovers the supplied grid values."""
    result = conditional_tabulated_lf(
        MAG_GRID[None, :],
        CONDITION_GRID[:, None],
        magnitude_grid=MAG_GRID,
        condition_grid=CONDITION_GRID,
        phi_grid=PHI_2D_GRID,
        log_phi=log_phi,
    )

    assert result.shape == PHI_2D_GRID.shape
    np.testing.assert_allclose(result, PHI_2D_GRID)


def test_conditional_binned_lf_recovers_grid() -> None:
    """Tests that conditional bins recover all supplied bin values."""
    magnitude = 0.5 * (MAG_EDGES[:-1] + MAG_EDGES[1:])
    condition = 0.5 * (CONDITION_EDGES[:-1] + CONDITION_EDGES[1:])

    result = conditional_binned_lf(
        magnitude[None, :],
        condition[:, None],
        magnitude_bin_edges=MAG_EDGES,
        condition_bin_edges=CONDITION_EDGES,
        phi_bin_values=PHI_2D_BINS,
    )

    assert result.shape == PHI_2D_BINS.shape
    np.testing.assert_allclose(result, PHI_2D_BINS)


def test_conditional_binned_lf_boundary_convention() -> None:
    """Tests that conditional bins are left-inclusive and right-exclusive."""
    result = conditional_binned_lf(
        [-24.0, -22.0, -18.0, -21.0],
        [0.1, 0.5, 0.7, 1.5],
        magnitude_bin_edges=MAG_EDGES,
        condition_bin_edges=CONDITION_EDGES,
        phi_bin_values=PHI_2D_BINS,
        fill_value=9.0,
    )

    np.testing.assert_allclose(
        result,
        [1.0e-5, 6.0e-4, 9.0, 9.0],
    )


@pytest.mark.parametrize("fill_value", [0.0, 1.0e-6])
def test_conditional_tabulated_lf_logarithmic_fill(
    fill_value: float,
) -> None:
    """Tests that logarithmic interpolation preserves out-of-range fill values."""
    result = conditional_tabulated_lf(
        [-25.0, -21.0],
        [0.3, 2.0],
        magnitude_grid=MAG_GRID,
        condition_grid=CONDITION_GRID,
        phi_grid=PHI_2D_GRID,
        fill_value=fill_value,
        log_phi=True,
    )

    np.testing.assert_allclose(
        result,
        [fill_value, fill_value],
        atol=0.0,
    )


@pytest.mark.parametrize("fill_value", [-1.0, np.nan, np.inf])
def test_conditional_tabulated_lf_rejects_invalid_fill(
    fill_value: float,
) -> None:
    """Tests that conditional interpolation rejects invalid fill values."""
    with pytest.raises(ValueError, match="fill_value"):
        conditional_tabulated_lf(
            -21.0,
            0.3,
            magnitude_grid=MAG_GRID,
            condition_grid=CONDITION_GRID,
            phi_grid=PHI_2D_GRID,
            fill_value=fill_value,
        )


@pytest.mark.parametrize("fill_value", [-1.0, np.nan, np.inf])
def test_conditional_binned_lf_rejects_invalid_fill(
    fill_value: float,
) -> None:
    """Tests that conditional bins reject invalid fill values."""
    with pytest.raises(ValueError, match="fill_value"):
        conditional_binned_lf(
            -21.0,
            0.3,
            magnitude_bin_edges=MAG_EDGES,
            condition_bin_edges=CONDITION_EDGES,
            phi_bin_values=PHI_2D_BINS,
            fill_value=fill_value,
        )


@pytest.mark.parametrize("value", [0.0, -1.0])
def test_conditional_tabulated_lf_rejects_nonpositive_log_values(
    value: float,
) -> None:
    """Tests that logarithmic interpolation requires positive LF values."""
    phi = PHI_2D_GRID.copy()
    phi[0, 0] = value

    with pytest.raises(ValueError, match="phi_grid must be positive"):
        conditional_tabulated_lf(
            -21.0,
            0.3,
            magnitude_grid=MAG_GRID,
            condition_grid=CONDITION_GRID,
            phi_grid=phi,
            log_phi=True,
        )
