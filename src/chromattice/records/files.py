"""Result files: HDF5 to store a nucleus, GSD to look at it in OVITO."""

from pathlib import Path

import h5py
import numpy as np
import yaml

from chromattice import __version__
from chromattice.model.genome import CHROMOSOMES, TYPE_NAMES
from chromattice.model.lattice import BEAD
from chromattice.records.trace import code_version

# At the root of the repository: needs an editable install (`uv sync`)
RESOURCES = Path(__file__).parents[3] / "resources"


SETTINGS = {"bead_bp", "nucleus", "chromatin", "loops", "nucleolus",
            "centromeres", "telomeres", "warmup", "production"}


def load_config(path):
    """Settings of a YAML file of configs/."""
    config = yaml.safe_load(path.read_text())
    wrong = SETTINGS ^ config.keys()
    if wrong:
        raise ValueError(f"{path}: missing or unknown settings: "
                         f"{', '.join(sorted(wrong))}")
    return config


def nucleus_path(folder, seed):
    return folder / f"nucleus_{seed:04d}.h5"


def create_h5(path, config, seed, genome, lattice, geometry, loops):
    """Create the file and write all that does not change over time."""
    n_beads = len(genome.chromosome)
    file = h5py.File(path, "w")

    # Positions are saved in lattice units: small integers, 1 byte each.
    # position in nm = position * nm_per_unit
    if lattice.half > 127:
        raise ValueError("Nucleus too large: positions do not fit in 1 byte")
    file.create_dataset(
        "positions", (config["production"]["frames"], n_beads, 3), np.int8,
        chunks=(1, n_beads, 3), compression="gzip",
    )
    file["chromosome"] = genome.chromosome  # 0 to 15
    file["chain"] = genome.chain            # chromosome XII is cut in two
    file["start_bp"] = genome.start_bp
    file["bead_type"] = genome.bead_type    # see type_names
    file["loops"] = loops                   # pairs of beads

    bead_nm = geometry.bead_nm
    file.attrs.update({
        "version": __version__,
        "code": code_version(),
        "seed": seed,
        "config": yaml.safe_dump(config, sort_keys=False),
        "chromosome_names": list(CHROMOSOMES),
        "type_names": TYPE_NAMES,
        "bead_nm": bead_nm,
        "nm_per_unit": bead_nm / BEAD,
        "radius_nm": geometry.radius * bead_nm,
        "spb_nm": geometry.spb * bead_nm,
        # Nucleolus = the nucleus minus this ball
        "chromatin_center_nm": geometry.chromatin_center * bead_nm,
        "chromatin_radius_nm": geometry.chromatin_radius * bead_nm,
    })
    return file


def read_config(path):
    """Settings used to simulate a nucleus."""
    with h5py.File(path) as file:
        return yaml.safe_load(file.attrs["config"])


def export_gsd(h5_path, gsd_path):
    """Convert a result to GSD. Lengths are in nm."""
    import gsd.hoomd

    with h5py.File(h5_path) as file:
        positions = file["positions"][:] * file.attrs["nm_per_unit"]
        chromosome = file["chromosome"][:]
        chain = file["chain"][:]
        bead_type = file["bead_type"][:]
        loops = file["loops"][:]
        type_names = list(file.attrs["type_names"])
        bead_nm = file.attrs["bead_nm"]
        spb = file.attrs["spb_nm"]
        box = 2.2 * file.attrs["radius_nm"]

    # Draw a bond between consecutive beads of the same chain
    i = np.flatnonzero(chain[:-1] == chain[1:])
    chain_bonds = np.stack([i, i + 1], axis=1)
    bonds = np.concatenate([chain_bonds, loops])

    # The SPB does not exist in the simulation, add it for the eyes
    frame = gsd.hoomd.Frame()
    frame.configuration.box = [box, box, box, 0, 0, 0]
    frame.particles.N = len(chromosome) + 1
    frame.particles.types = type_names + ["spb"]
    frame.particles.typeid = np.append(bead_type, len(type_names))
    frame.particles.diameter = np.append(
        np.full(len(chromosome), bead_nm), 3 * bead_nm
    )
    # Chromosome number (1 to 16), to color the beads by "Charge" in OVITO
    frame.particles.charge = np.append(chromosome + 1, 0)
    frame.bonds.N = len(bonds)
    frame.bonds.types = ["chain", "loop"]
    frame.bonds.typeid = np.repeat([0, 1], [len(chain_bonds), len(loops)])
    frame.bonds.group = bonds

    with gsd.hoomd.open(gsd_path, "w") as out:
        for step, xyz in enumerate(positions):
            frame.configuration.step = step
            frame.particles.position = np.vstack([xyz, spb])
            out.append(frame)
