"""Starting position of the chromosomes."""

from pathlib import Path

import numpy as np
import yaml

from chromattice.model.genome import DNA
from chromattice.model.start import place_chromosomes
from chromattice.run.simulate import make_world

CONFIG = Path(__file__).parents[1] / "configs" / "g2m_2kb.yaml"


def test_a_trapped_arm_starts_again():
    # With this seed, the first try traps an arm against the wall
    config = yaml.safe_load(CONFIG.read_text())
    config["nucleus"]["density"] = 0.031
    genome, lattice, _, site_energy = make_world(config)
    allowed = np.isfinite(site_energy[DNA])
    sites = place_chromosomes(genome, lattice, allowed,
                              np.random.default_rng(19))
    assert len(sites) == len(genome.chromosome)
    assert len(set(sites)) == len(sites)
    assert allowed[sites].all()
