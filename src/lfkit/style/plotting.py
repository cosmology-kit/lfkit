"""Configure the default LFKit plotting style."""

from typing import Literal

import matplotlib as mpl
from cycler import cycler

from lfkit.style.colors import get_colors

__all__ = ["apply_style"]

_RCPARAMS = {
    # Fonts
    "font.family": "sans-serif",
    "font.size": 13,
    "mathtext.fontset": "dejavusans",
    # Axes
    "axes.labelsize": 15,
    "axes.titlesize": 17,
    "axes.linewidth": 1.2,
    "axes.grid": False,
    "axes.spines.top": True,
    "axes.spines.right": True,
    # Tick labels
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    # Tick direction
    "xtick.direction": "in",
    "ytick.direction": "in",
    # Tick positions
    "xtick.bottom": True,
    "xtick.top": True,
    "ytick.left": True,
    "ytick.right": True,
    # Minor ticks
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    # Major tick dimensions
    "xtick.major.size": 6,
    "ytick.major.size": 6,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
    # Minor tick dimensions
    "xtick.minor.size": 3,
    "ytick.minor.size": 3,
    "xtick.minor.width": 1.0,
    "ytick.minor.width": 1.0,
    # Lines
    "lines.linewidth": 3.0,
    "lines.markersize": 6.0,
    # Legends
    "legend.fontsize": 15,
    "legend.title_fontsize": 15,
    "legend.frameon": True,
    "legend.loc": "best",
    # Figures
    "figure.figsize": (7.0, 5.0),
    "figure.dpi": 100,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    # Saved figures
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
}


def apply_style(
    *,
    scheme: Literal["red", "blue", "both"] = "red",
    n_colors: int = 5,
    pastel_amount: float = 0.0,
) -> None:
    """Apply the LFKit plotting style to Matplotlib.

    Configure font sizes, axis properties, tick appearance, line
    widths, legends, figure settings, and the default color cycle.

    The style applies to subsequently created Matplotlib figures
    and axes.

    Args:
        scheme: Color scheme used for the default color cycle.
            Use "red" for warm colors, "blue" for cool colors,
            or "both" for a combination of warm and cool colors.
        n_colors: Number of colors in the default color cycle.
        pastel_amount: Fraction of white mixed into each color,
            between 0 and 1.

    Raises:
        ValueError: If the color scheme is unsupported, n_colors
            is not positive, or pastel_amount is outside the
            interval [0, 1].
    """
    colors = get_colors(
        n_colors,
        scheme=scheme,
        pastel_amount=pastel_amount,
    )

    mpl.rcParams.update(_RCPARAMS)
    mpl.rcParams["axes.prop_cycle"] = cycler(color=colors)
