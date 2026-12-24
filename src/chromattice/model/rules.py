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
    chromatin_center: np.ndarray  # ball that holds the chromatin: the rest
    chromatin_radius: float       # of the nucleus is the nucleolus


def bead_size_nm(config, n_beads):
    """Bead diameter such that N beads fill `density` of the nucleus.

    density = N * bead^3 / (2 * radius)^3
    """
    diameter = 2 * config["nucleus"]["radius_nm"]
    return diameter * (config["nucleus"]["density"] / n_beads) ** (1 / 3)


def find_chromatin_ball(volume_fraction, wall_fraction):
    """The nucleolus is a crescent: the nucleus minus a ball of chromatin.

    The crescent covers `wall_fraction` of the wall, up to an edge: a circle.
    The ball goes through this circle and bulges into the crescent, just
    enough to leave it its volume. Return the position of its center on the
    SPB-nucleolus axis, and its radius. Lengths are in nucleus radii.
    """
    edge = 1 - 2 * wall_fraction  # position of the circle on the axis
    circle2 = 1 - edge ** 2       # its radius, squared
    # Volumes / (pi / 6): nucleus beyond the circle = crescent + bulge, and
    # a bulge of height h has a volume of h^3 + 3 circle2 h
    beyond = 2 * (1 - edge) ** 2 * (2 + edge)
    bulge = beyond - 8 * volume_fraction
    if bulge <= 0:
        raise ValueError("nucleolus: too large for a crescent on this share "
                         "of the wall, raise wall_fraction")
    roots = np.roots([1, 0, 3 * circle2, -bulge])
    height = roots[np.argmin(abs(roots.imag))].real  # the only real one
    radius = (circle2 + height ** 2) / (2 * height)
    return edge + height - radius, radius


def make_geometry(config, bead_nm):
    radius = config["nucleus"]["radius_nm"] / bead_nm
    cfg = config["nucleolus"]
    center, ball_radius = find_chromatin_ball(cfg["volume_fraction"],
                                              cfg["wall_fraction"])
    # The SPB faces the nucleolus
    spb = np.array([-config["centromeres"]["spb_position"] * radius, 0, 0])
    return Geometry(bead_nm, radius, spb, np.array([center * radius, 0, 0]),
                    ball_radius * radius)


def make_site_energy(config, lattice, geometry):
    xyz = lattice.xyz / BEAD
    r = np.linalg.norm(xyz, axis=1)
    # How far from the nucleolus, negative inside
    to_nucleolus = geometry.chromatin_radius - np.linalg.norm(
        xyz - geometry.chromatin_center, axis=1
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
    energy[RDNA] = pull * np.maximum(to_nucleolus, 0) / geometry.radius

    # Forbidden sites
    for bead_type in (DNA, CENTROMERE, TELOMERE):
        energy[bead_type, to_nucleolus < 0] = np.inf
    energy[:, r > geometry.radius] = np.inf
    energy[:, lattice.xyz.sum(axis=1) % 2 == 1] = np.inf  # not a fcc site
    return energy
