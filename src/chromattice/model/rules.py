"""Where each type of bead may go: nucleus, nucleolus, SPB, telomeres.

Everything becomes one table: site_energy[bead type, site], in kT.
0 = free, infinite = forbidden. To add a rule, add it to this table.
All lengths here are in beads (1 bead = bead_nm nanometers).
"""

from dataclasses import dataclass

import numpy as np

from chromattice.model.genome import CENTROMERE, DNA, RDNA, TELOMERE, TYPE_NAMES
from chromattice.model.lattice import BEAD


@dataclass
class Geometry:
    bead_nm: float
    radius: float
    spb: np.ndarray
    nucleolus_center: np.ndarray
    nucleolus_axes: np.ndarray


def bead_size_nm(config, n_beads):
    """Bead diameter such that N beads fill `density` of the nucleus.

    density = N * bead^3 / (2 * radius)^3
    """
    diameter = 2 * config["nucleus"]["radius_nm"]
    return diameter * (config["nucleus"]["density"] / n_beads) ** (1 / 3)


def make_geometry(config, lattice, bead_nm):
    radius = config["nucleus"]["radius_nm"] / bead_nm
    cfg = config["nucleolus"]
    center = np.array([cfg["position"] * radius, 0, 0])
    shape = np.array(cfg["shape"])

    # Inflate the ellipsoid until it holds the wanted share of the nucleus
    xyz = lattice.xyz / BEAD
    xyz = xyz[np.linalg.norm(xyz, axis=1) <= radius]
    distance = np.linalg.norm((xyz - center) / shape, axis=1)
    axes = shape * np.quantile(distance, cfg["volume_fraction"])

    # The SPB faces the nucleolus
    spb = np.array([-config["centromeres"]["spb_position"] * radius, 0, 0])
    return Geometry(bead_nm, radius, spb, center, axes)


def make_site_energy(config, lattice, geometry):
    xyz = lattice.xyz / BEAD
    r = np.linalg.norm(xyz, axis=1)
    # 1 on the surface of the nucleolus, less inside, more outside
    nucleolus = np.linalg.norm(
        (xyz - geometry.nucleolus_center) / geometry.nucleolus_axes, axis=1
    )

    def keep_at(distance, target, cfg):
        """Spring that pulls back beads too far from the target distance."""
        gap = np.abs(distance - target)
        gap = np.maximum(gap - cfg["tolerance_nm"] / geometry.bead_nm, 0)
        return 0.5 * cfg["spring_kt"] * gap ** 2

    energy = np.zeros((len(TYPE_NAMES), lattice.n_sites), np.float32)

    cfg = config["centromeres"]
    energy[CENTROMERE] = keep_at(
        np.linalg.norm(xyz - geometry.spb, axis=1),
        cfg["spb_distance_nm"] / geometry.bead_nm,
        cfg,
    )
    cfg = config["telomeres"]
    energy[TELOMERE] = keep_at(r, cfg["position"] * geometry.radius, cfg)

    pull = config["nucleolus"]["rdna_pull_kt"]
    energy[RDNA] = pull * np.maximum(nucleolus - 1, 0)

    # Forbidden sites
    for bead_type in (DNA, CENTROMERE, TELOMERE):
        energy[bead_type, nucleolus < 1] = np.inf
    energy[:, r > geometry.radius] = np.inf
    energy[:, lattice.xyz.sum(axis=1) % 2 == 1] = np.inf  # not a fcc site
    return energy
