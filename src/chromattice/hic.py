"""Hi-C map of the simulated nuclei: how often are two beads in contact?"""

import tempfile
from itertools import repeat
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from chromattice.files import read_config
from chromattice.genome import CHROMOSOMES
from chromattice.pool import make_pool
from chromattice.trace import code_version, list_nuclei, now

# Bin sizes of the .mcool, in bp (only the multiples of the bead size)
RESOLUTIONS = (4_000, 5_000, 10_000, 20_000, 40_000)


def find_contacts(positions, contact_nm):
    """List the contacts of one nucleus, and in how many frames they exist.

    positions: in nm, (frames, beads, 3).
    A pair of beads (i, j) is written as a single number: i * n_beads + j.
    """
    n_beads = positions.shape[1]
    pairs = []
    for xyz in positions:
        i, j = cKDTree(xyz).query_pairs(contact_nm, output_type="ndarray").T
        pairs.append(i * n_beads + j)
    return np.unique(np.concatenate(pairs), return_counts=True)


def count_contacts(path, contact_nm):
    """Same, from the file of the nucleus."""
    with h5py.File(path) as file:
        positions = file["positions"][:] * file.attrs["nm_per_unit"]
    return find_contacts(positions, contact_nm)


def make_hic(folder, output, contact_nm, workers):
    """Add up the contacts of all the nuclei of a folder, save as .mcool."""
    paths, signature = list_nuclei(folder)
    print(f"Hi-C map of {len(paths)} nuclei", flush=True)

    config = read_config(paths[0])
    bead_bp = config["bead_bp"]
    sizes = pd.Series({f"chr{k}": length for k, (length, _)
                       in enumerate(CHROMOSOMES.values(), 1)})
    bins = cooler.binnify(sizes, bead_bp)  # 1 bin = 1 bead
    n_beads = len(bins)

    total = np.zeros(n_beads ** 2, np.int32)
    with make_pool(workers) as pool:
        results = pool.map(count_contacts, paths, repeat(contact_nm))
        for pair, count in results:
            total[pair] += count

    pair = np.flatnonzero(total)
    pixels = pd.DataFrame({
        "bin1_id": pair // n_beads,
        "bin2_id": pair % n_beads,
        "count": total[pair],
    })

    # Written in the map, for `compare`
    info = {"nuclei": len(paths), "frames": config["production"]["frames"],
            "contact_nm": contact_nm, "signature": signature,
            "made": f"{now()}, {code_version()}"}
    resolutions = [bead_bp] + [r for r in RESOLUTIONS
                               if r > bead_bp and r % bead_bp == 0]
    with tempfile.TemporaryDirectory() as tmp:
        base = str(Path(tmp, "base.cool"))
        cooler.create_cooler(base, bins, pixels, metadata=info)
        cooler.zoomify_cooler(base, str(output), resolutions,
                              chunksize=10_000_000)

    # Store the ICE weights too, for other programs (HiGlass...)
    for r in resolutions:
        cooler.balance_cooler(cooler.Cooler(f"{output}::resolutions/{r}"),
                              store=True)
