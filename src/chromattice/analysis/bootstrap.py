"""Noise of a result: how much would it change with other nuclei?

Bootstrap: draw as many nuclei as there are, with replacement (some come
twice, some never), add up their contacts, measure again. The spread of the
results over the draws is the noise. Whole nuclei are drawn, not frames:
frames of one nucleus look alike.
"""

import numpy as np
from scipy.sparse import csr_array

from chromattice.model.genome import CHROMOSOMES

N_DRAWS = 30  # gives the noise to within 1 / sqrt(2 * 30) = 13 %


def bin_starts(resolution):
    """First bin of each chromosome, and the number of bins at the end."""
    n_bins = [-(-length // resolution) for length, _ in CHROMOSOMES.values()]
    return np.concatenate([[0], np.cumsum(n_bins)])


def stack_nuclei(nuclei, chromosome, start_bp, resolution):
    """Contacts between bins, one row per nucleus.

    nuclei: (pair of beads, count) of each, from hic.find_contacts.
    chromosome, start_bp: of each bead.
    A pair of bins (i <= j) is the column i * n_bins + j.
    """
    first = bin_starts(resolution)
    n_beads, n_bins = len(chromosome), first[-1]
    bead_bin = first[chromosome] + start_bp // resolution
    rows, columns, counts = [], [], []
    for row, (pair, count) in enumerate(nuclei):
        columns.append(bead_bin[pair // n_beads] * n_bins
                       + bead_bin[pair % n_beads])
        counts.append(count)
        rows.append(np.full(len(pair), row))
    contacts = csr_array(
        (np.concatenate(counts).astype(float),
         (np.concatenate(rows), np.concatenate(columns))),
        shape=(len(rows), n_bins ** 2))
    contacts.sum_duplicates()
    return contacts


def add_up(contacts, weight=None):
    """Map of all these nuclei, each counted `weight` times (default: 1)."""
    if weight is None:
        weight = np.ones(contacts.shape[0])
    n_bins = round(contacts.shape[1] ** 0.5)
    m = (weight @ contacts).reshape(n_bins, n_bins)  # i <= j only
    return m + np.triu(m, 1).T


def draw_maps(contacts):
    """N_DRAWS maps, each of nuclei drawn with replacement."""
    rng = np.random.default_rng(0)  # same data = same noise
    n = contacts.shape[0]
    for _ in range(N_DRAWS):
        drawn = rng.integers(n, size=n)
        yield add_up(contacts, np.bincount(drawn, minlength=n).astype(float))
