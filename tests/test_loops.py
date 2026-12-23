"""Check the cohesin loops."""

import numpy as np
import pytest

from chromattice.model.genome import make_genome
from chromattice.model.loops import MIN_SIZE, draw_loops, site_heights

BEAD_BP = 2000
CONFIG = {"cohesins_per_mb": 25, "active_sites": 0.56}


@pytest.fixture(scope="module")
def genome():
    return make_genome(BEAD_BP)


def draw(genome, seed, **changes):
    rng = np.random.default_rng(seed)
    return draw_loops(genome, BEAD_BP, CONFIG | changes, rng)


def test_loops_join_scc1_sites(genome):
    is_site = site_heights(genome, BEAD_BP) > 0
    start, end = draw(genome, 0).T
    assert len(start) > 100
    assert is_site[start].all()
    assert is_site[end + 1].all()  # they stop one bead before
    assert (genome.chain[start] == genome.chain[end]).all()
    assert (end - start >= MIN_SIZE).all()


def test_loops_do_not_overlap(genome):
    start, end = draw(genome, 0).T
    assert (start[1:] > end[:-1]).all()


def test_each_nucleus_has_its_own_loops(genome):
    assert draw(genome, 0).tolist() == draw(genome, 0).tolist()
    assert draw(genome, 0).tolist() != draw(genome, 1).tolist()


def test_no_cohesin_no_loop(genome):
    assert len(draw(genome, 0, cohesins_per_mb=0)) == 0


def test_high_peaks_are_used_more_often(genome):
    heights = site_heights(genome, BEAD_BP)
    used = np.zeros(len(heights))
    for seed in range(50):
        used[draw(genome, seed)[:, 0]] += 1
    sites = np.flatnonzero(heights)
    order = sites[np.argsort(heights[sites])]
    n = len(order) // 4
    assert used[order[-n:]].sum() > 1.5 * used[order[:n]].sum()
