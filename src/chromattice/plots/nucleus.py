"""Figure of one nucleus: how far apart are its chromosomes?"""

import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.distance import cdist

from chromattice.plots.style import HIC, label_chromosomes, save, set_style

BIN_KB = 10


def distance_map(path):
    """Mean distance (nm) between 10 kb bins (their first bead), over the
    frames of a nucleus,
    and the chromosome of each bin."""
    with h5py.File(path) as file:
        positions = file["positions"][:] * file.attrs["nm_per_unit"]
        chromosome = file["chromosome"][:]
        bin_ = file["start_bp"][:] // (BIN_KB * 1000)
    # First bead of each bin
    new = np.diff(chromosome, prepend=-1) != 0
    first = np.flatnonzero(new | (np.diff(bin_, prepend=-1) != 0))
    positions = positions[:, first]
    return (np.mean([cdist(xyz, xyz) for xyz in positions], axis=0),
            chromosome[first])


def plot_nucleus(path, plot_format="pdf"):
    """Draw the map in plots/, next to the nucleus. Return this folder."""
    distance, chromosome = distance_map(path)
    folder = path.parent / "plots"
    folder.mkdir(exist_ok=True)
    set_style(plot_format)
    figure, ax = plt.subplots(figsize=(4.6, 3.8), layout="constrained")
    image = ax.imshow(distance, cmap=HIC.reversed(), interpolation="none")
    label_chromosomes(ax, chromosome)
    ax.set_title(path.stem)
    bar = figure.colorbar(image, shrink=0.8)
    bar.set_label("Mean distance (nm)")
    bar.outline.set_visible(False)
    save(figure, folder, path.stem)
    return folder
