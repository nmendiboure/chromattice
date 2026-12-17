"""Colors and style shared by all the figures."""

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

EXP, SIM = "#257de0", "#f47230"
GRID, INK = "#e4e4e4", "#191919"
# Empty bins (bad = NaN) are light grey
HIC = plt.colormaps["YlOrBr"].with_extremes(bad="#efefef")  # yellow = few
BLUE_RED = LinearSegmentedColormap.from_list(
    "blue_red", ["#1757ac", "#257de0", "#efefef", "#ec4647", "#a82a2b"]
).with_extremes(bad="#efefef")


def set_style():
    plt.rcParams.update({
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.linewidth": 0.6,
        "axes.edgecolor": "#9c9c9c",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": INK,
        "lines.linewidth": 1.5,
        "pdf.fonttype": 42,  # text stays text in Illustrator
        "savefig.bbox": "tight",
        "savefig.dpi": 200,
    })


def save(figure, folder, name):
    figure.savefig(folder / f"{name}.pdf")
    plt.close(figure)
