"""Draw img/mc_move.svg, metropolis.svg and pivot.svg, for
docs/monte_carlo.md. Run from the repository root.

Beads sit on a flat slice of the grid: one plane of the FCC lattice, where
each site has 6 neighbours (12 in 3D).
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

OUT, EXT = "img", "svg"
ORANGE, BLUE, INK, GRID, RED, GREY = "#f47230", "#257de0", "#191919", "#d6d6d6", "#ec4647", "#9c9c9c"
# Text is drawn as shapes: it looks the same without Carlito installed.
# DejaVu Sans is for the few signs that Carlito does not have.
plt.rcParams.update({"font.size": 10.5, "svg.fonttype": "path",
                     "font.family": ["Carlito", "DejaVu Sans"],
                     "mathtext.fontset": "custom", "mathtext.rm": "Carlito",
                     "text.color": INK})
H = np.sqrt(3) / 2


def xy(a, b):                      # triangular grid: a flat slice of FCC
    return np.array([a + b / 2, b * H])


def grid(ax, xlim, ylim):
    for a in range(-8, 12):
        for b in range(-6, 8):
            x, y = xy(a, b)
            if xlim[0] <= x <= xlim[1] and ylim[0] <= y <= ylim[1]:
                ax.plot(x, y, "o", ms=2.5, color=GRID, zorder=0)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_aspect("equal"); ax.axis("off")


def chain(ax, sites, color=INK, lw=2, ms=11, alpha=1, ls="-", face=None):
    p = np.array([xy(*s) for s in sites])
    ax.plot(*p.T, ls, color=color, lw=lw, alpha=alpha, zorder=1)
    ax.plot(*p.T, "o", ms=ms, color=face or color, mec=color, alpha=alpha, zorder=2)
    return p


def bead(ax, s, color, ms=11, face=None, z=3):
    x, y = xy(*s)
    ax.plot(x, y, "o", ms=ms, color=face or color, mec=color, mew=1.5, zorder=z)


def arrow(ax, a, b, color=ORANGE):
    ax.add_patch(FancyArrowPatch(xy(*a), xy(*b), arrowstyle="-|>", mutation_scale=10,
                                 color=color, lw=1.3, shrinkA=7, shrinkB=7,
                                 connectionstyle="arc3,rad=-0.3", zorder=4))


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.{EXT}", bbox_inches="tight", pad_inches=0.05,
                dpi=110)


# 1. One try: a bead jumps, its two chain neighbours do not move
main = [(-3, 0), (-2, 0), (-1, 0), (0, 0), (0, 1), (1, 1), (2, 0)]
k, good, bad = 3, (-1, 1), (1, 0)
lims = (-3.5, 2.6), (-1.0, 1.6)
fig, axes = plt.subplots(1, 3, figsize=(9, 2.2))
titles = ["1. Draw a bead", "2. Draw a jump", "3. Accept or refuse"]
notes = ["at random, among all the beads",
         "it must stay next to its two\nneighbours, on a free site",
         "Metropolis rule, from the\nenergy change ΔE"]
for n, ax in enumerate(axes):
    grid(ax, *lims)
    ax.set_title(titles[n], fontsize=10.5)
    ax.text(0.5, -0.05, notes[n], transform=ax.transAxes, ha="center",
            va="top", fontsize=9.5)
    sites = list(main)
    if n == 2:
        sites[k] = good
        chain(ax, main[k - 1:k + 2], color=GREY, lw=1, ms=8, alpha=0.6,
              ls="--", face="white")
    chain(ax, sites)
    bead(ax, sites[k], ORANGE)
ax = axes[1]
bead(ax, good, ORANGE, face="white")
ax.text(*xy(*good) + [-0.3, 0.05], "✓", color=ORANGE, fontsize=12.5,
        ha="right", va="center")
x, y = xy(*bad)
ax.plot(x, y, "x", ms=9, mew=2, color=RED, zorder=5)
ax.text(x, y - 0.3, "too far", color=RED,
        fontsize=8.5, va="top", ha="center")
arrow(axes[1], (0, 0), good)
arrow(axes[2], (0, 0), good)
save(fig, "mc_move")
plt.close(fig)

# 2. Metropolis rule
fig, ax = plt.subplots(figsize=(4.2, 2.4))
d = np.linspace(-2, 5, 400)
p = np.where(d <= 0, 1, np.exp(-d))
ax.fill_between(d, p, color=ORANGE, alpha=0.12, lw=0)
ax.plot(d, p, color=ORANGE, lw=2)
for v in (1, 3):
    ax.plot(v, np.exp(-v), "o", color=ORANGE, ms=5)
    ax.annotate(f"{v} kT: {np.exp(-v):.0%}", (v, np.exp(-v)), xytext=(8, 8),
                textcoords="offset points", fontsize=9.5)
ax.text(-1.8, 0.78, "goes down:\nalways", fontsize=9.5)
ax.text(1.3, 0.62, "goes up: sometimes,\nwith chance e$^{-ΔE}$", fontsize=9.5)
ax.axvline(0, color=GREY, lw=0.8)
ax.set_xlim(-2, 5); ax.set_ylim(0, 1.2)
ax.set_xlabel("ΔE = energy after − energy before (kT)")
ax.set_ylabel("chance to accept")
ax.set_yticks([0, 0.5, 1], ["0", "50 %", "100 %"])
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save(fig, "metropolis")
plt.close(fig)

# 3. Pivot: the end of the chain turns as a whole around one bead
before = [(-3, 0), (-2, 0), (-1, 0), (0, 0), (1, 0), (2, 0), (2, 1), (3, 1)]
k = 3                                      # pivot

def turn(s, c):                             # 60 degrees around c, on the grid
    a, b = s[0] - c[0], s[1] - c[1]
    return (c[0] - b, c[1] + a + b)

after = before[:k + 1] + [turn(s, before[k]) for s in before[k + 1:]]
lims = (-3.6, 3.9), (-0.8, 4.0)
fig, axes = plt.subplots(1, 2, figsize=(7, 2.6))
for ax, sites, title in zip(axes, (before, after),
                            ("Before", "After: the end turned around the pivot")):
    grid(ax, *lims)
    ax.set_title(title, fontsize=10.5)
    if sites is after:
        chain(ax, before[k:], color=GREY, lw=1, ms=8, alpha=0.5, ls="--", face="white")
    chain(ax, sites[:k + 1])
    chain(ax, sites[k:], color=ORANGE)
    bead(ax, sites[k], INK, ms=13)
for ax in axes:
    ax.text(*xy(*before[k]) + [0, -0.62], "pivot", fontsize=9.5, ha="center")
figure_note = ("The end keeps its shape, only the angle at the pivot changes. "
               "Accepted by the same Metropolis rule.")
fig.text(0.5, 0.0, figure_note, ha="center", fontsize=9.5)
save(fig, "pivot")
plt.close(fig)
