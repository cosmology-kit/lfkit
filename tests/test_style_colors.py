"""Tests for the LFKit color palettes and colormaps."""

import numpy as np
import pytest
from matplotlib.colors import is_color_like

from lfkit.style import (
    cmap,
    cmap_discrete,
    get_colors,
    norm,
    palette,
    pastelize,
)


def test_default_palette():
    """Tests that the default palette contains five valid colors."""
    assert len(palette) == 5
    assert all(is_color_like(color) for color in palette)
    assert palette == get_colors(5)


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
@pytest.mark.parametrize("n", [1, 2, 5, 10, 256])
def test_get_colors(n, scheme):
    """Tests that each scheme returns the requested number of colors."""
    colors = get_colors(n, scheme=scheme)

    assert len(colors) == n
    assert all(is_color_like(color) for color in colors)
    assert all(isinstance(color, str) for color in colors)


def test_default_scheme():
    """Tests that the default color scheme is red."""
    assert get_colors(5) == get_colors(5, scheme="red")


def test_red_scheme():
    """Tests that the red scheme samples the warm colormap range."""
    expected = get_colors(5, cmap_range=(0.0, 0.2))

    assert get_colors(5, scheme="red") == expected


def test_blue_scheme():
    """Tests that the blue scheme samples the cool colormap range."""
    expected = get_colors(5, cmap_range=(0.8, 1.0))

    assert get_colors(5, scheme="blue") == expected


def test_distinct_color_schemes():
    """Tests that the red and blue schemes contain distinct colors."""
    red = get_colors(5, scheme="red")
    blue = get_colors(5, scheme="blue")

    assert set(red).isdisjoint(blue)


@pytest.mark.parametrize("n", [2, 4, 6, 10])
def test_combined_scheme_even(n):
    """Tests that even combined palettes contain equal color groups."""
    red = get_colors(n // 2, scheme="red")
    blue = get_colors(n // 2, scheme="blue")

    assert get_colors(n, scheme="both") == red + blue


@pytest.mark.parametrize("n", [3, 5, 7, 11])
def test_combined_scheme_odd(n):
    """Tests that odd combined palettes contain one additional red color."""
    red = get_colors((n + 1) // 2, scheme="red")
    blue = get_colors(n // 2, scheme="blue")

    assert get_colors(n, scheme="both") == red + blue


def test_combined_scheme_single_color():
    """Tests that a single combined color belongs to the red scheme."""
    assert get_colors(1, scheme="both") == get_colors(1, scheme="red")


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
@pytest.mark.parametrize("alpha", [0.0, 0.5, 0.9])
def test_get_colors_alpha(scheme, alpha):
    """Tests that custom opacity produces RGBA colors."""
    colors = get_colors(5, scheme=scheme, alpha=alpha)

    assert all(len(color) == 4 for color in colors)
    assert all(color[3] == alpha for color in colors)


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
def test_get_colors_opaque(scheme):
    """Tests that full opacity produces hexadecimal colors."""
    colors = get_colors(5, scheme=scheme, alpha=1.0)

    assert all(isinstance(color, str) for color in colors)
    assert all(color.startswith("#") for color in colors)


def test_get_colors_range():
    """Tests that colors can be sampled from restricted ranges."""
    red = get_colors(3, cmap_range=(0.0, 0.2))
    blue = get_colors(3, cmap_range=(0.8, 1.0))

    assert len(red) == len(blue) == 3
    assert set(red).isdisjoint(blue)


def test_get_colors_constant_range():
    """Tests that identical range limits produce identical colors."""
    colors = get_colors(5, cmap_range=(0.5, 0.5))

    assert len(colors) == 5
    assert len(set(colors)) == 1


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
def test_custom_range_overrides_scheme(scheme):
    """Tests that an explicit colormap range overrides the scheme."""
    expected = get_colors(5, cmap_range=(0.3, 0.7))

    assert (
        get_colors(
            5,
            scheme=scheme,
            cmap_range=(0.3, 0.7),
        )
        == expected
    )


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
@pytest.mark.parametrize("amount", [0.0, 0.25, 1.0])
def test_get_colors_pastel(scheme, amount):
    """Tests that pastelization is applied to each color scheme."""
    colors = get_colors(5, scheme=scheme)
    expected = [pastelize(color, amount) for color in colors]

    assert (
        get_colors(
            5,
            scheme=scheme,
            pastel_amount=amount,
        )
        == expected
    )


def test_get_colors_pastel_and_alpha():
    """Tests that pastelization and opacity can be applied together."""
    colors = get_colors(
        5,
        scheme="both",
        pastel_amount=1.0,
        alpha=0.5,
    )

    assert colors == [(1.0, 1.0, 1.0, 0.5)] * 5


@pytest.mark.parametrize("n", [0, -1])
def test_invalid_number_of_colors(n):
    """Tests that nonpositive color counts are rejected."""
    with pytest.raises(ValueError, match="n must be positive"):
        get_colors(n)


@pytest.mark.parametrize("scheme", ["green", "purple", "", "RED"])
def test_invalid_scheme(scheme):
    """Tests that unsupported color schemes are rejected."""
    with pytest.raises(ValueError, match="scheme"):
        get_colors(5, scheme=scheme)


@pytest.mark.parametrize("amount", [-0.1, 1.1])
def test_invalid_pastel_amount(amount):
    """Tests that invalid pastel amounts are rejected."""
    with pytest.raises(ValueError, match="pastel_amount"):
        get_colors(5, pastel_amount=amount)


@pytest.mark.parametrize("alpha", [-0.1, 1.1])
def test_invalid_alpha(alpha):
    """Tests that invalid opacity values are rejected."""
    with pytest.raises(ValueError, match="alpha"):
        get_colors(5, alpha=alpha)


@pytest.mark.parametrize(
    "cmap_range",
    [(-0.1, 1.0), (0.0, 1.1), (0.8, 0.2)],
)
def test_invalid_cmap_range(cmap_range):
    """Tests that invalid colormap ranges are rejected."""
    with pytest.raises(ValueError, match="cmap_range"):
        get_colors(5, cmap_range=cmap_range)


def test_pastelize_zero():
    """Tests that zero pastelization preserves the original color."""
    assert pastelize("#000000", 0.0) == "#000000"


def test_pastelize_one():
    """Tests that full pastelization produces white."""
    assert pastelize("#000000", 1.0) == "#ffffff"


def test_pastelize_midpoint():
    """Tests that partial pastelization blends a color with white."""
    assert pastelize("#000000", 0.5) == "#808080"


@pytest.mark.parametrize("amount", [-0.1, 1.1])
def test_pastelize_invalid_amount(amount):
    """Tests that invalid blending amounts are rejected."""
    with pytest.raises(ValueError, match="amount"):
        pastelize("#000000", amount)


def test_continuous_colormap():
    """Tests that the continuous colormap spans the full Guppy range."""
    assert cmap.name == "lfkit_colors"
    assert cmap.N == 256
    assert list(cmap.colors) == get_colors(
        256,
        cmap_range=(0.0, 1.0),
    )


def test_discrete_colormap():
    """Tests that the discrete colormap matches the default palette."""
    assert cmap_discrete.name == "lfkit_colors_discrete"
    assert cmap_discrete.N == len(palette)
    assert list(cmap_discrete.colors) == palette


def test_normalization():
    """Tests that normalization matches the discrete palette."""
    np.testing.assert_array_equal(
        norm.boundaries,
        np.arange(len(palette) + 1),
    )
    np.testing.assert_array_equal(
        norm(np.arange(len(palette)) + 0.5),
        np.arange(len(palette)),
    )
