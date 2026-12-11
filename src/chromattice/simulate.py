"""Simulate one nucleus, from the settings to the result file."""

import time

import numpy as np

from chromattice import engine, rules
from chromattice.files import create_h5
from chromattice.genome import DNA, make_genome
from chromattice.lattice import Lattice, bending_energies
from chromattice.start import place_chromosomes


def simulate(config, seed, output):
    """Same config + same seed = same nucleus."""
    rng = np.random.default_rng(seed)

    genome = make_genome(config["bead_bp"])
    bead_nm = rules.bead_size_nm(config, len(genome.chromosome))
    lattice = Lattice(config["nucleus"]["radius_nm"] / bead_nm)
    geometry = rules.make_geometry(config, lattice, bead_nm)
    site_energy = rules.make_site_energy(config, lattice, geometry)

    allowed = np.isfinite(site_energy[DNA])
    sites = place_chromosomes(genome, lattice, allowed, rng)

    stiffness = config["chromatin"]["persistence_length_nm"] / bead_nm
    nucleus = engine.make_nucleus(
        sites, genome, lattice, site_energy, bending_energies(stiffness),
        config["telomeres"]["attraction_kt"],
    )

    run = config["run"]
    steps = run["steps_per_frame"]
    n_frames = run["frames"]
    n_warmup = run["warmup_steps"] // steps
    n_total = n_warmup + n_frames
    print(f"Nucleus {seed}: {len(sites)} beads of {bead_nm:.1f} nm")

    # Write under a temporary name: a file with its final name is complete
    output.parent.mkdir(parents=True, exist_ok=True)
    unfinished = output.with_suffix(".part")
    with create_h5(unfinished, config, seed, genome, lattice,
                   geometry) as file:
        engine.run_steps(0, nucleus, rng)  # compile before timing
        start = time.perf_counter()
        for k in range(n_total):
            accepted = engine.run_steps(steps, nucleus, rng)
            if k >= n_warmup:
                file["positions"][k - n_warmup] = lattice.xyz[nucleus.site]
            if (k + 1) % max(n_total // 10, 1) == 0:
                speed = (k + 1) * steps / (time.perf_counter() - start)
                print(f"  {(k + 1) / n_total:4.0%}  {speed:.0f} steps/s  "
                      f"{accepted:.0%} of moves accepted", flush=True)
    unfinished.rename(output)
