"""Colors, font and style shared by all the figures."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap

from chromattice.model.genome import CHROMOSOMES

EXP, SIM, NEXT_BEST = "#257de0", "#f47230", "#f9b998"
INK, GREY, LIGHT_GREY, GRID = "#191919", "#9c9c9c", "#c4c4c4", "#e4e4e4"
# Empty bins (bad = NaN) are light grey
EMPTY = "#efefef"
HIC = plt.colormaps["YlOrBr"].with_extremes(bad=EMPTY)  # yellow = few
BLUE_RED = LinearSegmentedColormap.from_list(
    "blue_red", ["#1757ac", "#257de0", EMPTY, "#ec4647", "#a82a2b"]
).with_extremes(bad=EMPTY)

WIDTH = 7.2  # inches (183 mm): the full width of a journal page


def find_font():
    """Arial, the font journals ask for. Where it is not installed,
    Liberation Sans, shipped here: free, each letter as wide as in Arial."""
    if "Arial" in font_manager.get_font_names():
        return "Arial"
    for file in (Path(__file__).parent / "fonts").glob("*.ttf"):
        font_manager.fontManager.addfont(file)
    return "Liberation Sans"


def set_style(plot_format):
    """Style and format (pdf or png) of the figures drawn from now on."""
    font = find_font()
    plt.rcParams.update({
        "font.family": font,
        "mathtext.fontset": "custom",
        "mathtext.rm": font,
        "mathtext.it": f"{font}:italic",
        "mathtext.bf": f"{font}:bold",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.linewidth": 0.6,
        "axes.edgecolor": GREY,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.labelcolor": INK,
        "ytick.labelcolor": INK,
        "lines.linewidth": 1.5,
        "pdf.fonttype": 42,  # text stays text in Illustrator
        "savefig.format": plot_format,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.01,
    })


def label_chromosomes(ax, chromosome):
    """Name the chromosomes along a map. chromosome: 0 to 15, of each bin."""
    names = list(CHROMOSOMES)
    first = np.searchsorted(chromosome, range(len(names) + 1))
    middle = (first[1:] + first[:-1]) / 2 - 0.5
    for x in first[1:-1] - 0.5:
        ax.axhline(x, color=GRID, lw=0.4)
        ax.axvline(x, color=GRID, lw=0.4)
    ax.set_xticks(middle, names, rotation=90, fontsize=6)
    ax.set_yticks(middle, names, fontsize=6)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)


def save(figure, folder, name):
    figure.savefig(folder / name)  # matplotlib adds .pdf or .png
    plt.close(figure)
