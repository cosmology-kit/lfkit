"""Tests for the LFKit Matplotlib plotting style."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.colors import to_hex

from lfkit.style import apply_style, get_colors


def test_apply_style_returns_none():
    """Tests that applying the plotting style returns None."""
    with mpl.rc_context():
        assert apply_style() is None


def test_font_settings():
    """Tests that the plotting style configures font properties."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams["font.family"] == ["sans-serif"]
        assert mpl.rcParams["font.size"] == 13
        assert mpl.rcParams["mathtext.fontset"] == "dejavusans"
        assert mpl.rcParams["axes.labelsize"] == 15
        assert mpl.rcParams["axes.titlesize"] == 17
        assert mpl.rcParams["xtick.labelsize"] == 13
        assert mpl.rcParams["ytick.labelsize"] == 13


def test_axes_settings():
    """Tests that the plotting style configures axis properties."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams["axes.linewidth"] == 1.2
        assert not mpl.rcParams["axes.grid"]
        assert mpl.rcParams["axes.spines.top"]
        assert mpl.rcParams["axes.spines.right"]


@pytest.mark.parametrize("axis", ["x", "y"])
def test_tick_direction(axis):
    """Tests that major and minor ticks point inward."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams[f"{axis}tick.direction"] == "in"


def test_tick_positions():
    """Tests that ticks are enabled on all four sides."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams["xtick.bottom"]
        assert mpl.rcParams["xtick.top"]
        assert mpl.rcParams["ytick.left"]
        assert mpl.rcParams["ytick.right"]


@pytest.mark.parametrize("axis", ["x", "y"])
def test_minor_ticks(axis):
    """Tests that minor ticks are enabled on both axes."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams[f"{axis}tick.minor.visible"]


@pytest.mark.parametrize("axis", ["x", "y"])
def test_tick_dimensions(axis):
    """Tests that major and minor tick dimensions are configured."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams[f"{axis}tick.major.size"] == 6
        assert mpl.rcParams[f"{axis}tick.major.width"] == 1.2
        assert mpl.rcParams[f"{axis}tick.minor.size"] == 3
        assert mpl.rcParams[f"{axis}tick.minor.width"] == 1.0


def test_line_settings():
    """Tests that line widths and marker sizes are configured."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams["lines.linewidth"] == 3.0
        assert mpl.rcParams["lines.markersize"] == 6.0


def test_legend_settings():
    """Tests that the plotting style configures legend properties."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams["legend.fontsize"] == 15
        assert mpl.rcParams["legend.title_fontsize"] == 15
        assert mpl.rcParams["legend.frameon"]
        assert mpl.rcParams["legend.loc"] == "best"


def test_figure_settings():
    """Tests that the plotting style configures figure properties."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams["figure.figsize"] == [7.0, 5.0]
        assert mpl.rcParams["figure.dpi"] == 100
        assert mpl.rcParams["figure.facecolor"] == "white"
        assert mpl.rcParams["axes.facecolor"] == "white"


def test_savefig_settings():
    """Tests that saved figures use the LFKit output settings."""
    with mpl.rc_context():
        apply_style()

        assert mpl.rcParams["savefig.dpi"] == 300
        assert mpl.rcParams["savefig.bbox"] == "tight"
        assert mpl.rcParams["savefig.facecolor"] == "white"


def test_default_color_cycle():
    """Tests that the default color cycle contains five red colors."""
    with mpl.rc_context():
        apply_style()

        colors = mpl.rcParams["axes.prop_cycle"].by_key()["color"]

        assert colors == get_colors(5, scheme="red")


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
@pytest.mark.parametrize("n_colors", [1, 3, 5, 10])
def test_color_cycle(scheme, n_colors):
    """Tests that the color cycle matches the requested color scheme."""
    with mpl.rc_context():
        apply_style(scheme=scheme, n_colors=n_colors)

        colors = mpl.rcParams["axes.prop_cycle"].by_key()["color"]

        assert colors == get_colors(n_colors, scheme=scheme)


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
@pytest.mark.parametrize("amount", [0.0, 0.25, 1.0])
def test_pastel_color_cycle(scheme, amount):
    """Tests that the color cycle supports pastelization."""
    with mpl.rc_context():
        apply_style(
            scheme=scheme,
            n_colors=5,
            pastel_amount=amount,
        )

        colors = mpl.rcParams["axes.prop_cycle"].by_key()["color"]

        assert colors == get_colors(
            5,
            scheme=scheme,
            pastel_amount=amount,
        )


def test_repeated_style_application():
    """Tests that applying another style replaces the color cycle."""
    with mpl.rc_context():
        apply_style(scheme="red", n_colors=3)

        assert mpl.rcParams["axes.prop_cycle"].by_key()["color"] == (
            get_colors(3, scheme="red")
        )

        apply_style(scheme="blue", n_colors=5)

        assert mpl.rcParams["axes.prop_cycle"].by_key()["color"] == (
            get_colors(5, scheme="blue")
        )


@pytest.mark.parametrize("scheme", ["red", "blue", "both"])
def test_plot_color_cycle(scheme):
    """Tests that plotted lines use the configured color cycle."""
    with mpl.rc_context():
        apply_style(scheme=scheme, n_colors=3)

        fig, ax = plt.subplots()

        try:
            x = np.linspace(0.0, 1.0, 10)

            lines = [ax.plot(x, x**power)[0] for power in range(1, 4)]

            colors = [to_hex(line.get_color()) for line in lines]

            assert colors == get_colors(3, scheme=scheme)
        finally:
            plt.close(fig)


def test_plot_font_sizes():
    """Tests that new plots inherit the configured font sizes."""
    with mpl.rc_context():
        apply_style()

        fig, ax = plt.subplots()

        try:
            ax.set_xlabel("Magnitude")
            ax.set_ylabel("Number density")
            ax.set_title("Luminosity function")

            ax.plot([0, 1], [0, 1], label="Model")
            legend = ax.legend()

            assert ax.xaxis.label.get_fontsize() == 15
            assert ax.yaxis.label.get_fontsize() == 15
            assert ax.title.get_fontsize() == 17
            assert ax.get_xticklabels()[0].get_fontsize() == 13
            assert ax.get_yticklabels()[0].get_fontsize() == 13
            assert legend.get_texts()[0].get_fontsize() == 15
        finally:
            plt.close(fig)


def test_plot_line_width():
    """Tests that new plotted lines inherit the configured line width."""
    with mpl.rc_context():
        apply_style()

        fig, ax = plt.subplots()

        try:
            line = ax.plot([0, 1], [0, 1])[0]

            assert line.get_linewidth() == 3.0
        finally:
            plt.close(fig)


def test_explicit_plot_overrides():
    """Tests that explicit plot settings override the LFKit defaults."""
    with mpl.rc_context():
        apply_style()

        fig, ax = plt.subplots(figsize=(10, 4))

        try:
            line = ax.plot(
                [0, 1],
                [0, 1],
                color="black",
                linewidth=2,
            )[0]

            ax.set_xlabel("Magnitude", fontsize=20)

            np.testing.assert_allclose(
                fig.get_size_inches(),
                [10, 4],
            )

            assert line.get_linewidth() == 2
            assert to_hex(line.get_color()) == "#000000"
            assert ax.xaxis.label.get_fontsize() == 20
        finally:
            plt.close(fig)


def test_style_context_restoration():
    """Tests that Matplotlib restores settings after a style context."""
    original = mpl.rcParams.copy()

    with mpl.rc_context():
        apply_style(scheme="blue", n_colors=3)

    assert mpl.rcParams == original


@pytest.mark.parametrize("scheme", ["green", "", "RED"])
def test_invalid_style_scheme(scheme):
    """Tests that unsupported plotting color schemes are rejected."""
    with mpl.rc_context():
        with pytest.raises(ValueError, match="scheme"):
            apply_style(scheme=scheme)


@pytest.mark.parametrize("n_colors", [0, -1])
def test_invalid_style_color_count(n_colors):
    """Tests that nonpositive plotting color counts are rejected."""
    with mpl.rc_context():
        with pytest.raises(ValueError, match="n must be positive"):
            apply_style(n_colors=n_colors)


@pytest.mark.parametrize("amount", [-0.1, 1.1])
def test_invalid_style_pastel_amount(amount):
    """Tests that invalid plotting pastel amounts are rejected."""
    with mpl.rc_context():
        with pytest.raises(ValueError, match="pastel_amount"):
            apply_style(pastel_amount=amount)


def test_invalid_style_preserves_settings():
    """Tests that invalid style arguments leave Matplotlib unchanged."""
    with mpl.rc_context():
        original = mpl.rcParams.copy()

        with pytest.raises(ValueError, match="scheme"):
            apply_style(scheme="invalid")

        assert mpl.rcParams == original
