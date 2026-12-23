"""Check the building blocks: genome, moves, Monte-Carlo engine."""

import numpy as np
import pytest

from chromattice.model import engine
from chromattice.model.genome import CENTROMERE, DNA, RDNA, TELOMERE, Genome
from chromattice.model.genome import make_genome
from chromattice.model.lattice import (
    BONDS, CHAIN_END, MOVES, N_BONDS, N_MOVES, Lattice, bending_energies,
)


def small_nucleus(n_beads, stiffness, loops=(), telomere_mobility=1,
                  subtelomere_beads=0):
    """One short chain, alone in a big empty nucleus. Its ends are
    telomeres, but here they feel nothing special."""
    lattice = Lattice(radius=15)
    bead_type = np.full(n_beads, DNA)
    bead_type[[0, -1]] = TELOMERE
    genome = Genome(
        chromosome=np.zeros(n_beads, int),
        chain=np.zeros(n_beads, int),
        start_bp=np.arange(n_beads),
        bead_type=bead_type,
        first=np.array([0]),
        last=np.array([n_beads - 1]),
        centromere=np.array([0]),
    )
    r = np.linalg.norm(lattice.xyz, axis=1)
    site_energy = np.where(r < lattice.half - 2, 0, np.inf)
    site_energy = np.tile(site_energy, (4, 1)).astype(np.float32)
    # Zigzag centered on the nucleus (x + y + z stays even)
    shift = 2 * (n_beads // 4)
    sites = [lattice.site((i - shift, i % 2, 0)) for i in range(n_beads)]
    nucleus = engine.make_nucleus(
        sites, genome, lattice, site_energy, bending_energies(stiffness),
        telomere_attraction=0, loops=loops,
        telomere_mobility=telomere_mobility,
        subtelomere_beads=subtelomere_beads,
    )
    return nucleus, lattice


def test_genome_at_2kb():
    genome = make_genome(2000)
    count = np.bincount(genome.bead_type)
    assert len(genome.chromosome) == 6045
    assert count[CENTROMERE] == 16
    assert count[TELOMERE] == 32
    assert count[RDNA] == 10


def test_chromosome_12_is_cut_in_the_rdna():
    genome = make_genome(2000)
    cut = np.flatnonzero((np.diff(genome.chain) == 1)
                         & (np.diff(genome.chromosome) == 0))
    assert len(cut) == 1
    assert genome.chromosome[cut[0]] == 11
    assert (genome.bead_type[cut[0]:cut[0] + 2] == RDNA).all()


def test_moves_do_not_break_bonds():
    for before in range(N_BONDS):
        for after in range(N_BONDS):
            moves = MOVES[before, after, :N_MOVES[before, after]]
            total = BONDS[moves[:, 0]] + BONDS[moves[:, 1]]
            assert (total == BONDS[before] + BONDS[after]).all()


@pytest.mark.parametrize("telomere_mobility", [1, 0.3])
def test_engine_follows_boltzmann(telomere_mobility):
    """A chain of 3 beads is small enough to know the exact answer.

    Each pair of bonds must appear with a probability ~ exp(-energy).
    Slower telomeres must not change it.
    """
    stiffness = 1.84
    energy = bending_energies(stiffness)[:N_BONDS, :N_BONDS]
    expected = np.exp(-energy)
    total = BONDS[:, None] + BONDS[None, :]
    expected[(total == 0).all(axis=2)] = 0  # beads 1 and 3 would overlap
    expected /= expected.sum()

    nucleus, _ = small_nucleus(3, stiffness,
                               telomere_mobility=telomere_mobility)
    rng = np.random.default_rng(0)
    n_samples = 200_000
    observed = np.zeros_like(expected)
    for _ in range(n_samples):
        engine.run_steps(3, nucleus, rng)
        observed[nucleus.bond[1], nucleus.bond[2]] += 1
    observed /= n_samples

    assert nucleus.bond[0] == nucleus.bond[3] == CHAIN_END
    assert np.abs(observed - expected).max() < 0.002


def test_loop_brings_two_beads_together():
    distance = {}
    for loops in ((), [(0, 39)]):
        nucleus, lattice = small_nucleus(40, 1.84, loops)
        rng = np.random.default_rng(0)
        engine.run_steps(20_000, nucleus, rng)
        d = []
        for _ in range(500):
            engine.run_steps(100, nucleus, rng)
            d.append(engine.distance(
                nucleus.site[0], nucleus.site[39], nucleus.site_xyz))
        distance[len(loops)] = np.mean(d)
    assert distance[1] < 2 < 4 < distance[0]


@pytest.mark.parametrize("subtelomere_beads", [0, 2])
def test_still_chromosome_ends_never_move(subtelomere_beads):
    nucleus, _ = small_nucleus(12, 1.84, telomere_mobility=0,
                               subtelomere_beads=subtelomere_beads)
    n = subtelomere_beads + 1
    still = np.r_[:n, 12 - n:12]
    middle = np.r_[n:12 - n]
    before = nucleus.site.copy()
    engine.run_steps(1000, nucleus, np.random.default_rng(0))
    assert (nucleus.site[still] == before[still]).all()
    assert (nucleus.site[middle] != before[middle]).any()


def far_beads_share_a_site(nucleus):
    """True if two beads that do not follow each other share a site."""
    order = np.argsort(nucleus.site, kind="stable")
    same = np.diff(nucleus.site[order]) == 0
    return bool(np.any(same & (np.diff(order) != 1)))


def test_soft_rules():
    nucleus, _ = small_nucleus(10, 1.84, telomere_mobility=0.1,
                               subtelomere_beads=2)
    nucleus.site_energy[TELOMERE] += 3  # a pull on the telomeres
    nucleus = nucleus._replace(telomere_attraction=2.0)

    loose = engine.soften(nucleus, 0.25)
    finite = np.isfinite(nucleus.site_energy[TELOMERE])
    assert np.allclose(loose.site_energy[TELOMERE][finite], 0.75)
    assert np.isinf(loose.site_energy[TELOMERE][~finite]).all()
    assert (loose.site_energy[DNA] == nucleus.site_energy[DNA]).all()
    assert loose.telomere_attraction == 0.5
    assert (loose.mobility == 1).all() and nucleus.mobility.min() == 0.1

    assert nucleus.overlap == np.inf and loose.overlap < 1

    # Same beads: moves made with the loose nucleus are seen by the other
    engine.run_steps(100, loose, np.random.default_rng(0))
    assert loose.site is nucleus.site
    # Fully loose: forbidden sites stay forbidden (0 * inf would be nan)
    assert not np.isnan(engine.soften(nucleus, 0).site_energy).any()


def test_pivots_keep_the_chain_whole():
    nucleus, lattice = small_nucleus(40, 1.84, loops=[(5, 30)])
    rng = np.random.default_rng(0)
    shares = []
    for _ in range(200):
        engine.run_steps(5, nucleus, rng)
        shares.append(engine.pivot_moves(20, nucleus, rng))
    steps = np.diff(nucleus.site)
    assert (steps == lattice.bond_step[nucleus.bond[1:40]]).all()
    assert (nucleus.occupancy
            == np.bincount(nucleus.site, minlength=lattice.n_sites)).all()
    assert not far_beads_share_a_site(nucleus)
    assert 0.05 < np.mean(shares) < 0.95


@pytest.mark.parametrize("cost", [np.inf, 0.5])
def test_pivots_follow_boltzmann(cost):
    """4 beads: each set of 3 bonds must appear ~ exp(-energy).

    Overlaps are forbidden, or cost some energy when the rules are soft.
    """
    stiffness = 1.84
    bend = bending_energies(stiffness)[:N_BONDS, :N_BONDS]
    b1, b2, b3 = np.indices((N_BONDS,) * 3)
    p1, p2 = BONDS[b1], BONDS[b1] + BONDS[b2]
    p3 = p2 + BONDS[b3]
    overlaps = ((p2 == 0).all(-1) + (p3 == p1).all(-1).astype(int)
                + (p3 == 0).all(-1))
    expected = np.exp(-bend[b1, b2] - bend[b2, b3])
    expected *= np.exp(-cost) ** overlaps
    expected /= expected.sum()

    nucleus, _ = small_nucleus(4, stiffness)
    nucleus = nucleus._replace(overlap=cost)
    rng = np.random.default_rng(1)
    n_samples = 300_000
    observed = np.zeros_like(expected)
    for _ in range(n_samples):
        engine.run_steps(1, nucleus, rng)
        engine.pivot_moves(4, nucleus, rng)
        observed[tuple(nucleus.bond[1:4])] += 1
    observed /= n_samples
    assert np.abs(observed - expected).max() < 0.001
