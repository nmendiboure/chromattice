"""Look shared by the schemas: the font and colors of the figures."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from chromattice.plots import style as figures

BLUE, ORANGE, RED = figures.EXP, figures.SIM, "#ec4647"
INK, GREY, LIGHT = figures.INK, figures.GREY, "#cfcfcf"

font = figures.find_font()
plt.rcParams.update({
    # DejaVu Sans is for the few signs that Arial does not have
    "font.family": [font, "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": font,
    "font.size": 9.5,
    "text.color": INK,
    "svg.fonttype": "path",  # looks the same on every computer
    "svg.hashsalt": "chromattice",  # same drawing, same file
})


def save(figure, name):
    figure.savefig(f"img/{name}.svg", bbox_inches="tight", pad_inches=0.05,
                   metadata={"Date": None})
    plt.close(figure)
