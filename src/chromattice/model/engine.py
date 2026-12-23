"""The Monte-Carlo engine: beads move at random, following the rules."""

from math import exp, inf, sqrt
from typing import NamedTuple

import numpy as np
from numba import njit

from chromattice.model.genome import TELOMERE
from chromattice.model.lattice import (
    BEAD, BOND_MAP, CHAIN_END, MOVES, N_MOVES, SYMMETRIES,
)

TELOMERE_REACH = 1.6  # beads (60 nm at 2 kb)
# Cost (kT) of two beads on one site, at the start and at the end of the
# tightening (see soften). Then it is forbidden.
SOFT_OVERLAP, HARD_OVERLAP = 0.1, 30


class Nucleus(NamedTuple):
    """Everything the engine needs. The first 3 arrays change at each move."""
    site: np.ndarray           # where each bead is
    bond: np.ndarray           # bond[i] links bead i-1 to bead i
    occupancy: np.ndarray      # number of beads on each site
    bead_type: np.ndarray
    partner: np.ndarray        # other end of the cohesin loop, -1 if none
    mobility: np.ndarray       # share of the moves a bead may try, 0 to 1
    telomeres: np.ndarray
    site_energy: np.ndarray    # see rules.py
    bending: np.ndarray        # see lattice.py
    bond_step: np.ndarray
    site_xyz: np.ndarray
    telomere_attraction: float
    loop_spring: float
    overlap: float             # cost of two beads on one site, inf = forbidden


def make_nucleus(sites, genome, lattice, site_energy, bending,
                 telomere_attraction, loops=(), loop_spring=5,
                 telomere_mobility=1, subtelomere_beads=0):
    site = np.array(sites, np.int32)

    # CHAIN_END between two chains, and twice at the very end so that
    # the engine can always read bond[i + 2].
    bond_of_step = {step: b for b, step in enumerate(lattice.bond_step)}
    bond = np.full(len(site) + 2, CHAIN_END, np.int8)
    bond[1:len(site)] = [bond_of_step.get(step, CHAIN_END)
                         for step in np.diff(site)]
    new_chain = np.flatnonzero(np.diff(genome.chain)) + 1
    bond[new_chain] = CHAIN_END

    occupancy = np.bincount(site, minlength=lattice.n_sites).astype(np.int8)

    partner = np.full(len(site), -1, np.int32)
    for a, b in loops:
        partner[a], partner[b] = b, a

    # Chromosome ends are tied to big anchors of the nuclear envelope: they
    # move less often. Same rate both ways, so the average shape does not
    # change, only the speed.
    bead = np.arange(len(site))
    chromosome = genome.chromosome
    to_end = np.minimum(bead - genome.first[chromosome],
                        genome.last[chromosome] - bead)
    mobility = np.where(to_end <= subtelomere_beads, telomere_mobility, 1.0)

    return Nucleus(
        site=site,
        bond=bond,
        occupancy=occupancy,
        bead_type=genome.bead_type.astype(np.int8),
        partner=partner,
        mobility=mobility,
        telomeres=np.flatnonzero(genome.bead_type == TELOMERE),
        site_energy=site_energy,
        bending=bending,
        bond_step=lattice.bond_step.astype(np.int32),
        site_xyz=lattice.xyz,
        telomere_attraction=float(telomere_attraction),
        loop_spring=float(loop_spring),
        overlap=inf,
    )


def soften(nucleus, strength):
    """Same nucleus with softer rules, for the warmup. Strength: 0 to 1.

    0 = telomeres free, chains may overlap. 1 = telomeres held, overlaps
    almost impossible. The positions are shared with the original: a move
    here is a move there.
    """
    energy = nucleus.site_energy.copy()
    row = energy[TELOMERE]
    allowed = np.isfinite(row)
    row[allowed] *= strength
    return nucleus._replace(
        site_energy=energy,
        telomere_attraction=strength * nucleus.telomere_attraction,
        mobility=np.ones_like(nucleus.mobility),
        overlap=SOFT_OVERLAP * (HARD_OVERLAP / SOFT_OVERLAP) ** strength,
    )


def count_overlaps(nucleus):
    """Beads on a taken site, besides neighbours of the same chain."""
    count = nucleus.occupancy.astype(int)
    return (count[count > 1] - 1).sum() - (nucleus.bond == 0).sum()


# Energy

@njit(inline="always")
def distance(site_a, site_b, site_xyz):
    """Distance between two sites, in beads."""
    d2 = 0
    for k in range(3):
        d2 += (int(site_xyz[site_a, k]) - int(site_xyz[site_b, k])) ** 2
    return sqrt(d2) / BEAD


@njit
def pair_energy(i, site_i, nucleus):
    """Energy of bead i with its distant partners, if it were on site_i."""
    site, site_xyz = nucleus.site, nucleus.site_xyz
    energy = 0.0

    # Telomeres close to each other attract each other
    if nucleus.bead_type[i] == TELOMERE:
        for j in nucleus.telomeres:
            if j != i and distance(site_i, site[j], site_xyz) < TELOMERE_REACH:
                energy -= nucleus.telomere_attraction

    # Cohesin loop: a spring, at rest when the two beads are neighbours.
    # Beyond 3 beads the force stays constant, or far beads would freeze.
    j = nucleus.partner[i]
    if j >= 0:
        stretch = distance(site_i, site[j], site_xyz) - 1
        if 0 < stretch <= 3:
            energy += 0.5 * nucleus.loop_spring * stretch ** 2
        elif stretch > 3:
            energy += nucleus.loop_spring * (3 * stretch - 4.5)
    return energy


# Moves

@njit
def run_steps(n_steps, nucleus, rng):
    """Run n_steps. 1 step = N tries, N being the number of beads.

    Returns the share of tries that were accepted.
    """
    (site, bond, occupancy, bead_type, partner, mobility, _, site_energy,
     bending, bond_step, _, _, _, overlap) = nucleus
    n_beads = len(site)
    soft = overlap < inf
    accepted = 0

    for _ in range(n_steps * n_beads):
        # One random number is enough to draw a bead (integer part)
        # and one of its possible moves (decimal part).
        x = rng.random() * n_beads
        i = int(x)
        x -= i
        if mobility[i] < 1 and rng.random() >= mobility[i]:
            continue

        before, after = bond[i], bond[i + 1]
        option = int(x * N_MOVES[before, after])
        new_before = MOVES[before, after, option, 0]
        new_after = MOVES[before, after, option, 1]

        old = site[i]
        if before != CHAIN_END:
            new = site[i - 1] + bond_step[new_before]
        else:
            new = site[i + 1] - bond_step[new_after]
        if new == old:
            continue

        # One bead per site, except two neighbours of the same chain:
        # a bond equal to 0 means that bead i joins one of its neighbours.
        n_there = occupancy[new]
        joins = new_before == 0 or new_after == 0
        if not soft and (n_there > 1 or (n_there == 1 and not joins)):
            continue

        kind = bead_type[i]
        delta = site_energy[kind, new] - site_energy[kind, old]
        if soft:  # other beads on the site, neighbours in the chain excepted
            others = n_there - (new_before == 0) - (new_after == 0)
            others -= occupancy[old] - 1 - (before == 0) - (after == 0)
            delta += overlap * others

        # Moving bead i changes 3 angles: at beads i-1, i and i+1.
        # At a chain end the missing angles are worth 0.
        b, c = bond[i - 1], bond[i + 2]
        delta += (bending[b, new_before] - bending[b, before]
                  + bending[new_before, new_after] - bending[before, after]
                  + bending[new_after, c] - bending[after, c])

        if kind == TELOMERE or partner[i] >= 0:
            delta += pair_energy(i, new, nucleus)
            delta -= pair_energy(i, old, nucleus)

        # Metropolis rule: always go down in energy, sometimes go up.
        # On a forbidden site delta is infinite and exp(-delta) is 0.
        if delta > 0 and rng.random() >= exp(-delta):
            continue

        site[i] = new
        bond[i] = new_before
        bond[i + 1] = new_after
        occupancy[old] -= 1
        occupancy[new] += 1
        accepted += 1

    return accepted / max(n_steps * n_beads, 1)


@njit
def pivot_moves(n_tries, nucleus, rng):
    """Turn the end of a chain as a whole, around one of its beads.

    The end is turned or mirrored like a cube: it keeps its shape, only the
    bend at the pivot changes. Much faster than bead by bead to turn the
    arms, but not a real motion: only for the warmup.
    Returns the share of tries that were accepted.
    """
    (site, bond, occupancy, bead_type, partner, _, _, site_energy,
     bending, bond_step, _, _, _, overlap) = nucleus
    n_beads = len(site)
    soft = overlap < inf
    old_site = site.copy()
    new_site = site.copy()
    accepted = 0

    for _ in range(n_tries):
        k = int(rng.random() * n_beads)  # the pivot, it does not move
        g = int(rng.random() * len(SYMMETRIES))
        # The moving end: from k + 1 to the chain end, or from the chain
        # start to k - 1. Bonds a to b are turned; bond[k] links k-1 to k.
        forward = rng.random() < 0.5
        if forward:
            if bond[k + 1] == CHAIN_END:
                continue
            first = last = k + 1
            while bond[last + 1] != CHAIN_END:
                last += 1
            a, b = k + 1, last
        else:
            if bond[k] == CHAIN_END:
                continue
            first = k - 1
            while bond[first] != CHAIN_END:
                first -= 1
            last = k - 1
            a, b = first + 1, k

        # New sites and their cost, from the pivot outwards along the bonds
        delta = 0.0
        new = site[k]
        for m in range(last - first + 1):
            if forward:
                i = k + 1 + m
                new += bond_step[BOND_MAP[g, bond[i]]]
            else:
                i = k - 1 - m
                new -= bond_step[BOND_MAP[g, bond[i + 1]]]
            energy = site_energy[bead_type[i], new]
            if energy == inf:
                delta = inf
                break
            new_site[i] = new
            delta += energy - site_energy[bead_type[i], site[i]]
        if delta == inf:
            continue

        # Only the angle at the pivot changes
        before, after = bond[k], bond[k + 1]
        if forward:
            delta += bending[before, BOND_MAP[g, after]]
        else:
            delta += bending[BOND_MAP[g, before], after]
        delta -= bending[before, after]

        # New sites must be free, or cost more if the rules are soft. Two
        # neighbours on one site (bond 0) stay together, that is allowed.
        for i in range(first, last + 1):
            occupancy[site[i]] -= 1
        free = True
        for i in range(first, last + 1):
            to_pivot = bond[i] if forward else bond[i + 1]
            if soft:
                delta += overlap * (occupancy[new_site[i]]
                                    - occupancy[site[i]])
            elif to_pivot != 0 and occupancy[new_site[i]] != 0:
                free = False
                break

        if free:
            # Loops and telomeres reaching beads that do not move
            for i in range(first, last + 1):
                if bead_type[i] == TELOMERE or partner[i] >= 0:
                    delta -= pair_energy(i, site[i], nucleus)
            for i in range(first, last + 1):
                site[i] = new_site[i]
            for i in range(first, last + 1):
                if bead_type[i] == TELOMERE or partner[i] >= 0:
                    delta += pair_energy(i, site[i], nucleus)
            if delta > 0 and rng.random() >= exp(-delta):
                free = False
                for i in range(first, last + 1):
                    site[i] = old_site[i]

        if not free:
            for i in range(first, last + 1):
                occupancy[site[i]] += 1
            continue
        for i in range(first, last + 1):
            occupancy[site[i]] += 1
            old_site[i] = site[i]
        for i in range(a, b + 1):
            bond[i] = BOND_MAP[g, bond[i]]
        accepted += 1

    return accepted / max(n_tries, 1)
