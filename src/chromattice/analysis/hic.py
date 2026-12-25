"""Hi-C map of the simulated nuclei: how often are two beads in contact?"""

import tempfile
from itertools import repeat
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from chromattice.model.genome import CHROMOSOMES
from chromattice.model.lattice import BEAD
from chromattice.records.files import read_config
from chromattice.records.trace import code_version, list_nuclei, now
from chromattice.run.pool import make_pool

# Bin sizes of the .mcool, in bp (only the multiples of the bead size)
RESOLUTIONS = (4_000, 5_000, 10_000, 20_000, 40_000)


def count_layers(contact_beads):
    """Layers of neighbours on the grid within this distance. Layer k is at
    sqrt(k) beads (true up to k = 13)."""
    return int(contact_beads ** 2 + 1e-6)


def find_contacts(positions, contact_beads):
    """List the contacts of one nucleus, and in how many frames they exist.

    positions: on the grid, as in the files, (frames, beads, 3).
    contact_beads: in bead widths, and not in nm. The width of a bead depends
    on the density: the same nm would reach more or fewer neighbours.
    A pair of beads (i, j) is written as a single number: i * n_beads + j.
    """
    n_beads = positions.shape[1]
    pairs = []
    reach = contact_beads * BEAD + 1e-6  # a layer right at the limit counts
    for xyz in positions:
        i, j = cKDTree(xyz).query_pairs(reach, output_type="ndarray").T
        pairs.append(i * n_beads + j)
    return np.unique(np.concatenate(pairs), return_counts=True)


def count_contacts(path, contact_beads):
    """Same, from the file of the nucleus."""
    with h5py.File(path) as file:
        return find_contacts(file["positions"][:], contact_beads)


def nuclei_path(hic_path):
    """data/x/hic.mcool -> data/x/hic_nuclei.h5"""
    return hic_path.with_name("hic_nuclei.h5")


def save_nuclei(paths, output, contact_beads, signature, made, workers):
    """Write the contacts of each nucleus, one by one, and add them up.

    Those already in the file are kept, if they were counted the same way:
    after adding nuclei to the folder, only the new ones are counted.
    """
    unfinished = output.with_suffix(".part")
    with h5py.File(unfinished, "w") as new:
        new.attrs.update({"signature": signature, "made": made,
                          "contact_beads": contact_beads})
        if output.exists():
            with h5py.File(output) as old:
                if (old.attrs["signature"] == signature
                        and old.attrs.get("contact_beads") == contact_beads):
                    for path in paths:
                        if path.stem in old:
                            old.copy(path.stem, new)
        todo = [path for path in paths if path.stem not in new]
        print(f"  contacts of {len(paths) - len(todo)} nuclei already "
              f"counted, {len(todo)} to count", flush=True)
        with make_pool(workers) as pool:
            results = pool.map(count_contacts, todo, repeat(contact_beads))
            for path, (pair, count) in zip(todo, results):
                group = new.create_group(path.stem)
                for name, values, dtype in (("pair", pair, np.uint32),
                                            ("count", count, np.uint16)):
                    group.create_dataset(name, data=values.astype(dtype),
                                         compression="gzip", shuffle=True)
    unfinished.rename(output)


def read_nuclei(path):
    """Contacts of each nucleus: [(pair of beads, count), ...]"""
    with h5py.File(path) as file:
        return [(group["pair"][:].astype(np.int64), group["count"][:])
                for group in file.values()]


def make_hic(folder, output, contact_beads, workers):
    """Save the contacts of the nuclei of a folder: added up (.mcool), and
    nucleus by nucleus (hic_nuclei.h5), to know the noise."""
    paths, signature = list_nuclei(folder)
    print(f"Hi-C map of {len(paths)} nuclei", flush=True)

    config = read_config(paths[0])
    bead_bp = config["bead_bp"]
    with h5py.File(paths[0]) as file:
        contact_nm = round(float(contact_beads * file.attrs["bead_nm"]), 1)
    sizes = pd.Series({f"chr{k}": length for k, (length, _)
                       in enumerate(CHROMOSOMES.values(), 1)})
    bins = cooler.binnify(sizes, bead_bp)  # 1 bin = 1 bead
    n_beads = len(bins)

    made = f"{now()}, {code_version()}"
    save_nuclei(paths, nuclei_path(output), contact_beads, signature, made,
                workers)
    total = np.zeros(n_beads ** 2, np.int32)
    for pair, count in read_nuclei(nuclei_path(output)):
        total[pair] += count

    pair = np.flatnonzero(total)
    pixels = pd.DataFrame({
        "bin1_id": pair // n_beads,
        "bin2_id": pair % n_beads,
        "count": total[pair],
    })

    # Written in the map, for `compare`
    info = {"nuclei": len(paths), "frames": config["production"]["frames"],
            "bead_bp": bead_bp, "contact_beads": contact_beads,
            "contact_layers": count_layers(contact_beads),
            "contact_nm": contact_nm,
            "signature": signature, "made": made}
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
