"""Cohesin loops, drawn at random for each nucleus before the simulation.

Cohesins land anywhere on the DNA, then slide on both sides until a site
where another cohesin blocks them. The possible sites are the Scc1 peaks of
a real experiment (resources/scc1_peaks.tsv), but each cell only uses some
of them.
"""

import numpy as np
import pandas as pd

from chromattice.model.genome import CHROMOSOMES
from chromattice.records.files import RESOURCES

PEAKS_FILE = RESOURCES / "scc1_peaks.tsv"
MIN_SIZE = 3  # beads


def site_heights(genome, bead_bp):
    """Height of the Scc1 peak on each bead, 0 if there is none."""
    peaks = pd.read_csv(PEAKS_FILE, sep="\t", comment="#")
    names = list(CHROMOSOMES)
    chromosome = np.array([names.index(name) for name in peaks["chromosome"]])
    bead = genome.first[chromosome] + peaks["position"] // bead_bp

    heights = np.zeros(len(genome.chain))
    np.maximum.at(heights, bead, peaks["height"])  # highest peak of the bead
    return heights


def draw_loops(genome, bead_bp, config, rng):
    """Return the pairs of beads held together by a cohesin."""
    n_beads = len(genome.chain)
    heights = site_heights(genome, bead_bp)

    # Sites used in this cell: high peaks have more chances
    sites = np.flatnonzero(heights)
    active = np.sort(rng.choice(
        sites, round(config["active_sites"] * len(sites)), replace=False,
        p=heights[sites] / heights[sites].sum(),
    ))

    # Each cohesin joins the active sites on its left and on its right.
    # If several land between the same two sites, they make one loop only.
    n_cohesins = round(config["cohesins_per_mb"] * n_beads * bead_bp / 1e6)
    landing = rng.integers(n_beads, size=n_cohesins)
    right = np.unique(np.searchsorted(active, landing))
    right = right[(right > 0) & (right < len(active))]
    # Stop one bead before the right site: the next loop may start there
    loops = np.stack([active[right - 1], active[right] - 1], axis=1)

    start, end = loops.T
    same_chain = genome.chain[start] == genome.chain[end + 1]
    return loops[same_chain & (end - start >= MIN_SIZE)]
