"""Define the LFKit color palettes and Matplotlib colormaps."""

from typing import Literal

import cmasher as cmr
import numpy as np
from matplotlib.colors import (
    BoundaryNorm,
    ListedColormap,
    to_hex,
    to_rgb,
    to_rgba,
)

__all__ = [
    "cmap",
    "cmap_discrete",
    "get_colors",
    "norm",
    "palette",
    "pastelize",
]

_PASTEL_AMOUNT = 0.0
_N_COLORS = 5
_RED_RANGE = (0.0, 0.2)
_BLUE_RANGE = (0.8, 1.0)
_FULL_RANGE = (0.0, 1.0)
_BASE_CMAP = cmr.guppy


def pastelize(color: str, amount: float) -> str:
    """Blend a color with white to produce a pastel shade.

    Args:
        color: Matplotlib-compatible color string.
        amount: Fraction of white to mix in, between 0 and 1.

    Returns:
        Hexadecimal color string.

    Raises:
        ValueError: If amount is outside the interval [0, 1].
    """
    if not 0.0 <= amount <= 1.0:
        raise ValueError("amount must lie between 0 and 1.")

    rgb = np.asarray(to_rgb(color))
    pastel = (1.0 - amount) * rgb + amount

    return to_hex(pastel)


def get_colors(
    n: int,
    *,
    scheme: Literal["red", "blue", "both"] = "red",
    pastel_amount: float = _PASTEL_AMOUNT,
    alpha: float = 1.0,
    cmap_range: tuple[float, float] | None = None,
) -> list[str] | list[tuple[float, float, float, float]]:
    """Sample colors from the LFKit color palette.

    Args:
        n: Number of colors.
        scheme: Color scheme. Use "red" for warm colors, "blue"
            for cool colors, or "both" for a combination of warm
            and cool colors.
        pastel_amount: Fraction of white mixed into each color,
            between 0 and 1.
        alpha: Color opacity between 0 and 1.
        cmap_range: Custom lower and upper sampling limits within
            the base colormap. If provided, overrides the color
            scheme.

    Returns:
        List of hexadecimal color strings if alpha is 1, otherwise
        a list of RGBA tuples.

    Raises:
        ValueError: If n is not positive, scheme is unsupported,
            pastel_amount or alpha is outside the interval [0, 1],
            or cmap_range is invalid.
    """
    if n < 1:
        raise ValueError("n must be positive.")

    if scheme not in ("red", "blue", "both"):
        raise ValueError("scheme must be 'red', 'blue', or 'both'.")

    if not 0.0 <= pastel_amount <= 1.0:
        raise ValueError("pastel_amount must lie between 0 and 1.")

    if not 0.0 <= alpha <= 1.0:
        raise ValueError("alpha must lie between 0 and 1.")

    if cmap_range is not None:
        lower, upper = cmap_range

        if not 0.0 <= lower <= upper <= 1.0:
            raise ValueError("cmap_range must satisfy 0 <= lower <= upper <= 1.")

        positions = np.linspace(lower, upper, n)

    elif scheme == "both":
        n_red = (n + 1) // 2
        n_blue = n // 2

        positions = np.concatenate(
            (
                np.linspace(*_RED_RANGE, n_red),
                np.linspace(*_BLUE_RANGE, n_blue),
            )
        )

    else:
        lower, upper = _RED_RANGE if scheme == "red" else _BLUE_RANGE
        positions = np.linspace(lower, upper, n)

    colors = [
        pastelize(to_hex(_BASE_CMAP(position)), pastel_amount) for position in positions
    ]

    if alpha == 1.0:
        return colors

    return [to_rgba(color, alpha) for color in colors]


palette = get_colors(_N_COLORS)

cmap = ListedColormap(
    get_colors(256, cmap_range=_FULL_RANGE),
    name="lfkit_colors",
)

cmap_discrete = ListedColormap(
    palette,
    name="lfkit_colors_discrete",
)

norm = BoundaryNorm(
    np.arange(len(palette) + 1),
    cmap_discrete.N,
)
