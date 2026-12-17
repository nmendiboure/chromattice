"""Draw img/loops.svg, for docs/model.md: how cohesins make loops (the rule
of loops.py). Run from the repository root."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch

ORANGE, BLUE, INK, GREY, PEAK = (
    "#f47230", "#257de0", "#191919", "#9c9c9c", "#cfcfcf")
# Text is drawn as shapes: it looks the same without Carlito installed.
# DejaVu Sans is for the few signs that Carlito does not have.
plt.rcParams.update({"font.size": 10.5, "svg.fonttype": "path",
                     "font.family": ["Carlito", "DejaVu Sans"],
                     "mathtext.fontset": "custom", "mathtext.rm": "Carlito",
                     "text.color": INK})

# Scc1 peaks: place on the DNA and height
PEAKS = {"A": (1.0, 1.0), "b": (3.6, 0.30), "c": (5.6, 0.38),
         "D": (8.0, 1.1), "E": (10.2, 0.7)}
X = {name: x for name, (x, _) in PEAKS.items()}


def dna(ax, barriers, title, note):
    """The DNA as a line and its peaks, each one a barrier or not."""
    for name, (x, height) in PEAKS.items():
        s = np.linspace(x - 0.5, x + 0.5, 40)
        ax.fill_between(s, height * np.exp(-((s - x) / 0.16) ** 2),
                        color=PEAK, lw=0, zorder=1)
        ax.plot(x, 0, "s", ms=8, color=INK, zorder=5,
                mfc=INK if name in barriers else "white", mew=1.3)
        ax.text(x, -0.3, name, ha="center", va="top", fontsize=9.5)
    ax.plot([0, 11], [0, 0], color=INK, lw=2, zorder=2)
    ax.set_xlim(-0.1, 11.1)
    ax.set_ylim(-0.9, 2.9)
    finish(ax, title, note)


def finish(ax, title, note):
    ax.axis("off")
    ax.set_title(title, fontsize=11.5, fontweight="bold", loc="left")
    ax.text(0, -0.02, note, transform=ax.transAxes, va="top", fontsize=10)


def loop(ax, start, end, height, color):
    t = np.linspace(0, np.pi, 100)
    middle, half = (X[start] + X[end]) / 2, (X[end] - X[start]) / 2
    ax.plot(middle - half * np.cos(t), height * np.sin(t), color=color,
            lw=2, zorder=3)


def land(ax, x, start, end):
    """A cohesin landed at x slides to two barriers."""
    ax.plot(x, 0, "o", ms=8, mfc="white", mec=ORANGE, mew=1.6, zorder=6)
    for tip, side in ((X[start] + 0.2, -0.2), (X[end] - 0.2, 0.2)):
        ax.add_patch(FancyArrowPatch(
            (x + side, 0), (tip, 0), arrowstyle="-|>", lw=1.6,
            mutation_scale=11, color=ORANGE, shrinkA=0, shrinkB=0, zorder=5))


def circle(x, y, radius, start, end):
    """Points of a circle, from one angle to another (degrees)."""
    t = np.radians(np.linspace(start, end, 80))
    return np.column_stack([x + radius * np.cos(t), y + radius * np.sin(t)])


figure, axes = plt.subplots(2, 2, figsize=(9, 4.7))
figure.subplots_adjust(hspace=0.6, wspace=0.12)

ax = axes[0, 0]
dna(ax, "ADE", "1. Each nucleus draws its barriers",
    "A barrier is an Scc1 peak (grey) where a cohesin is already\n"
    "bound. High peaks are drawn more often than low ones.")
ax.plot(2.2, 2.2, "s", ms=8, color=INK)
ax.text(2.55, 2.2, "barrier", va="center", fontsize=10)
ax.plot(4.8, 2.2, "s", ms=8, mfc="white", mec=INK, mew=1.3)
ax.text(5.15, 2.2, "not a barrier in this nucleus", va="center", fontsize=10)

ax = axes[0, 1]
dna(ax, "ADE", "2. A cohesin lands anywhere, and slides",
    "It slides both ways until a barrier stops it.\n"
    "Here it passes b and c, which are not barriers.")
land(ax, 4.6, "A", "D")
loop(ax, "A", "D", 2.5, ORANGE)
loop(ax, "D", "E", 1.4, BLUE)
ax.text(9.1, 1.6, "another\ncohesin", ha="center", fontsize=9)

ax = axes[1, 0]
dna(ax, "AcD", "3. Another nucleus, other loops",
    "Here c is a barrier too, so the loops are smaller.\n"
    "Loops sit side by side, never crossed.")
loop(ax, "A", "c", 2.0, ORANGE)
loop(ax, "c", "D", 1.4, BLUE)

ax = axes[1, 1]
big = circle(0, 1.05, 1, 260, -80)        # A to D, clockwise
small = circle(0.265, -0.477, 0.55, 100, 420)  # D to E
tail_in = np.array([[-3.2, 0.25], [-1.6, -0.1]])
tail_out = np.array([[1.9, -0.15], [3.2, 0.2]])
path = np.vstack([tail_in, big, small, tail_out])
ax.plot(*path.T, color=INK, lw=2, zorder=2, solid_joinstyle="round")
a, d, e = big[0], big[-1], small[-1]
for start, end, color in ((a, d, ORANGE), (d, e, BLUE)):
    ax.plot(*np.array([start, end]).T, color=color, lw=4, zorder=4)
for (x, y), name, dx, dy in ((a, "A", -0.42, -0.3), (d, "D", 0, 0.32),
                             (e, "E", 0.35, 0.22)):
    ax.plot(x, y, "s", ms=6, color=INK, zorder=5)
    ax.text(x + dx, y + dy, name, fontsize=9.5, ha="center", va="center")
ax.set_xlim(-3.3, 5.1)
ax.set_ylim(-1.1, 2.3)
ax.set_aspect("equal")
finish(ax, "4. The first nucleus, in 3D",
       "Each cohesin that slid is a spring between its two barriers:\n"
       "the DNA between them makes a loop.")

figure.savefig("img/loops.svg", bbox_inches="tight", pad_inches=0.05)
