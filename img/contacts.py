"""Draw img/contacts.svg: which neighbours on the grid count as contacts.
Run from the repository root."""

import itertools

import numpy as np
from matplotlib.patches import Circle, Polygon
from style import BLUE, INK, LIGHT, ORANGE, plt, save

CAPTURE = 1.55  # capture radius, in bead widths: layers 1 and 2
VIEW = np.radians(22), np.radians(20)  # turned to the side, seen from above

# FCC sites around one bead, in half cube sides. Two neighbours are at
# sqrt(2), the width of a bead
sites = np.array([s for s in itertools.product(range(-2, 3), repeat=3)
                  if sum(s) % 2 == 0], float)
layer = (sites ** 2).sum(axis=1) / 2  # = (distance in bead widths) squared
# Same sites, seen from the cut: along it, towards us, up
x, y, z = sites.T
along, front, up = (x + y) / np.sqrt(2), (x - y) / np.sqrt(2), z
on_cut = np.isclose(front, 0)


def project(along, front, up):
    """Place on the drawing, and depth (larger = closer to us)."""
    side, above = VIEW
    depth = front * np.cos(side) - along * np.sin(side)
    return (along * np.cos(side) + front * np.sin(side),
            up * np.cos(above) - depth * np.sin(above),
            depth * np.cos(above) + up * np.sin(above))


def bead(ax, x, y, k, order, number):
    color = (ORANGE if layer[k] == 0
             else BLUE if layer[k] <= CAPTURE ** 2 else LIGHT)
    ax.add_patch(Circle((x, y), np.sqrt(0.5), fc=color, ec="white", lw=0.8,
                        zorder=order))
    if number and 1 <= layer[k] <= 4:
        ax.text(x, y, f"{layer[k]:.0f}", ha="center", va="center",
                color=INK if color == LIGHT else "white", zorder=order)


def cube(ax, shown, number):
    """The beads in 3D, from the farthest, and the outline of the cut."""
    px, py, depth = project(along, front, up)
    for order, k in enumerate(np.argsort(depth), 1):
        if shown[k]:
            bead(ax, px[k], py[k], k, order, number and on_cut[k])
    a, b = 2 * np.sqrt(2) + 0.75, 2.75
    corners = np.array([(-a, -b), (a, -b), (a, b), (-a, b)]).T
    px, py, _ = project(corners[0], 0, corners[1])
    ax.add_patch(Polygon(np.c_[px, py], fill=False, ec=INK, lw=1.2, ls="--",
                         zorder=100))


fig, axes = plt.subplots(1, 3, figsize=(9, 3.4), layout="constrained")
cube(axes[0], np.full(len(sites), True), number=False)
cube(axes[1], front < 0.01, number=True)
for k in np.flatnonzero(on_cut):
    bead(axes[2], along[k], up[k], k, 1, number=True)
axes[2].add_patch(Circle((0, 0), CAPTURE * np.sqrt(2), fill=False, ec=INK,
                         lw=1.5, zorder=100))
for ax, title in zip(axes, ("1. The grid, all sites filled",
                            "2. Without the front half",
                            "3. The cut, seen from the front")):
    ax.set_title(title, fontsize=10.5, fontweight="bold")
    ax.set_xlim(-3.7, 3.7)
    ax.set_ylim(-3.7, 3.7)
    ax.set_aspect("equal")
    ax.axis("off")
fig.supxlabel(
    "Orange: one bead. Blue: in contact with it, their centre is within the "
    "capture radius (circle; a sphere in 3D). Grey: too far.\n"
    "Numbers: layers of neighbours, at 1, 1.41, 1.73 and 2 bead widths. "
    "In 3D they have 12, 6, 24 and 12 sites.", fontsize=8.5)
save(fig, "contacts")
