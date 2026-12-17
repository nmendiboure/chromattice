"""The grid on which the beads move (face-centered cubic, "fcc").

Each site has 12 neighbours, all at the same distance: one bead.
Sites are the integer points (x, y, z) whose sum x + y + z is even. In these
units two neighbours are sqrt(2) apart, so 1 bead = sqrt(2) lattice units.
"""

from collections import defaultdict
from itertools import permutations, product
from math import ceil

import numpy as np

BEAD = np.sqrt(2)

# The 13 possible bonds between two consecutive beads of a chain:
# 0 = both on the same site, 1 to 12 = on neighbouring sites.
BONDS = np.array(
    [(0, 0, 0)]
    + [v for v in product((-1, 0, 1), repeat=3) if v.count(0) == 1]
)
N_BONDS = len(BONDS)

# Fake bond before the first bead and after the last bead of a chain.
CHAIN_END = N_BONDS


class Lattice:
    """Cubic box of sites around the nucleus. Each site has a number."""

    def __init__(self, radius):
        self.half = ceil(radius * BEAD) + 2  # radius is in beads
        self.size = 2 * self.half
        self.n_sites = self.size ** 3
        # Site number = xyz @ strides (shifted so that it starts at 0)
        self.strides = np.array([self.size ** 2, self.size, 1])
        # Following a bond = adding bond_step to the site number
        self.bond_step = BONDS @ self.strides

        grid = np.indices((self.size,) * 3).reshape(3, -1).T
        self.xyz = (grid - self.half).astype(np.int8)  # of every site

    def site(self, xyz):
        return (np.asarray(xyz) + self.half) @ self.strides


# Moves of the beads

def list_moves():
    """List the moves of a bead, knowing its bonds (before, after).

    The neighbours in the chain do not move, so the sum of the two bonds must
    stay the same. A bead at a chain end only has one bond: all are possible.
    """
    same_sum = defaultdict(list)
    for a, b in product(range(N_BONDS), repeat=2):
        same_sum[tuple(BONDS[a] + BONDS[b])].append((a, b))

    moves = np.zeros((N_BONDS + 1, N_BONDS + 1, N_BONDS, 2), np.int8)
    n_moves = np.zeros((N_BONDS + 1, N_BONDS + 1), np.int8)
    for before, after in product(range(N_BONDS + 1), repeat=2):
        if before == CHAIN_END:
            options = [(CHAIN_END, b) for b in range(N_BONDS)]
        elif after == CHAIN_END:
            options = [(a, CHAIN_END) for a in range(N_BONDS)]
        else:
            options = same_sum[tuple(BONDS[before] + BONDS[after])]
        moves[before, after, :len(options)] = options
        n_moves[before, after] = len(options)
    return moves, n_moves


MOVES, N_MOVES = list_moves()


def list_symmetries():
    """The 47 rotations and mirrors of a cube, besides doing nothing.

    They swap the axes and flip their signs: the grid stays the same grid.
    bond_map[g, b] = bond b once turned by symmetry g.
    """
    symmetries = []
    for axes in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            matrix = np.eye(3, dtype=int)[list(axes)] * np.array(signs)[:, None]
            if not (matrix == np.eye(3)).all():
                symmetries.append(matrix)
    symmetries = np.array(symmetries)

    index = {tuple(b): k for k, b in enumerate(BONDS)}
    bond_map = np.full((len(symmetries), N_BONDS + 1), CHAIN_END, np.int8)
    for g, matrix in enumerate(symmetries):
        bond_map[g, :N_BONDS] = [index[tuple(matrix @ b)] for b in BONDS]
    return symmetries, bond_map


SYMMETRIES, BOND_MAP = list_symmetries()


# Bending of the chain

def bending_energies(stiffness):
    """Energy (kT) of each pair of consecutive bonds: 0 when aligned."""
    bends = stiffness * (1 - BONDS @ BONDS.T / 2)
    # A bond of length 0 has no angle: give it the average over all angles.
    bends[0, :] = bends[:, 0] = -np.log(np.exp(-bends[1:, 1:]).mean())

    energies = np.zeros((N_BONDS + 1, N_BONDS + 1))  # 0 at chain ends
    energies[:N_BONDS, :N_BONDS] = bends
    return energies
