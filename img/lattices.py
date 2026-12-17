"""Draw img/lattices.svg, for docs/model.md. Run from the repository root."""
import itertools, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

corners = np.array(list(itertools.product((0, 1), repeat=3)), float)
faces = np.array([[.5, .5, 0], [.5, .5, 1], [.5, 0, .5], [.5, 1, .5], [0, .5, .5], [1, .5, .5]])
center = np.array([[.5, .5, .5]])
cases = [
    ("Simple cubic: 6 neighbours", corners, np.array([0, 0, 0.]),
     [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    ("BCC: 8 neighbours", np.vstack([corners, center]), np.array([.5, .5, .5]),
     corners - .5),
    ("FCC (chromattice): 12 neighbours", np.vstack([corners, faces]), np.array([.5, .5, 0]),
     [[.5, 0, .5], [-.5, 0, .5], [0, .5, .5], [0, -.5, .5], [.5, .5, 0], [-.5, -.5, 0],
      [.5, -.5, 0], [-.5, .5, 0]]),
]
# Text is drawn as shapes: it looks the same without Carlito installed.
# DejaVu Sans is for the few signs that Carlito does not have.
plt.rcParams.update({"font.size": 10.5, "svg.fonttype": "path",
                     "font.family": ["Carlito", "DejaVu Sans"],
                     "mathtext.fontset": "custom", "mathtext.rm": "Carlito"})
fig = plt.figure(figsize=(9, 3.2))
for k, (title, sites, origin, bonds) in enumerate(cases, 1):
    ax = fig.add_subplot(1, 3, k, projection="3d")
    for a, b in itertools.combinations(corners, 2):
        if np.abs(a - b).sum() == 1:
            ax.plot(*zip(a, b), color="#c8c8c8", lw=0.8)
    ax.scatter(*sites.T, s=40, color="#9c9c9c", depthshade=False)
    for v in bonds:
        end = origin + np.array(v)
        ax.plot(*zip(origin, end), color="#f47230", lw=2)
    ax.scatter(*origin, s=70, color="#f47230", depthshade=False)
    ax.set_title(title)
    ax.set_box_aspect((1, 1, 1)); ax.view_init(18, -60); ax.set_axis_off()
fig.text(0.5, 0.02, "Orange: one site and the bonds to its neighbours that this cube shows "
         "(the others are in the next cubes).", ha="center", fontsize=9.5)
fig.savefig("img/lattices.svg", bbox_inches="tight")
