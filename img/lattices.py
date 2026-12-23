"""Draw img/lattices.svg, for docs/model.md. Run from the repository root."""

import itertools

import numpy as np
from style import GREY, LIGHT, ORANGE, plt, save

corners = np.array(list(itertools.product((0, 1), repeat=3)), float)
faces = np.array([[.5, .5, 0], [.5, .5, 1], [.5, 0, .5], [.5, 1, .5],
                  [0, .5, .5], [1, .5, .5]])
center = np.array([[.5, .5, .5]])
cases = [
    ("Simple cubic: 6 neighbours", corners, np.array([0, 0, 0.]),
     [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    ("BCC: 8 neighbours", np.vstack([corners, center]), np.array([.5, .5, .5]),
     corners - .5),
    ("FCC (chromattice): 12 neighbours", np.vstack([corners, faces]),
     np.array([.5, .5, 0]),
     [[.5, 0, .5], [-.5, 0, .5], [0, .5, .5], [0, -.5, .5],
      [.5, .5, 0], [-.5, -.5, 0], [.5, -.5, 0], [-.5, .5, 0]]),
]
fig = plt.figure(figsize=(9, 3.2))
for k, (title, sites, origin, bonds) in enumerate(cases, 1):
    ax = fig.add_subplot(1, 3, k, projection="3d")
    for a, b in itertools.combinations(corners, 2):
        if np.abs(a - b).sum() == 1:
            ax.plot(*zip(a, b), color=LIGHT, lw=0.8)
    ax.scatter(*sites.T, s=40, color=GREY, depthshade=False)
    for v in bonds:
        end = origin + np.array(v)
        ax.plot(*zip(origin, end), color=ORANGE, lw=2)
    ax.scatter(*origin, s=70, color=ORANGE, depthshade=False)
    ax.set_title(title)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(18, -60)
    ax.set_axis_off()
fig.text(0.5, 0.02, "Orange: one site and the bonds to its neighbours that this "
         "cube shows (the others are in the next cubes).", ha="center",
         fontsize=8.5)
save(fig, "lattices")
