"""Simulate nuclei, from the settings to the result files."""

import time
from concurrent.futures import as_completed

import numpy as np

from chromattice import engine, rules
from chromattice.files import create_h5, nucleus_path, read_config
from chromattice.genome import DNA, make_genome
from chromattice.lattice import Lattice, bending_energies
from chromattice.loops import draw_loops
from chromattice.pool import make_pool
from chromattice.start import place_chromosomes


# The warmup goes by blocks of this many steps: beads one by one, then pivots.
# While the telomeres are tied back, each block pulls harder than the last.
WARMUP_BLOCK = 10_000


def check_config(config):
    """Refuse the old format, with everything in `run:`."""
    if "run" in config:
        raise ValueError(
            "`run:` is now split in `warmup:` and `production:`, "
            "see configs/g2m_2kb.yaml (equilibration_steps = warmup_steps "
            "- loose_steps - retie_steps)")


def cut_in_blocks(steps):
    """25 000 -> [10 000, 10 000, 5 000]"""
    full, rest = divmod(steps, WARMUP_BLOCK)
    return [WARMUP_BLOCK] * full + [rest] * (rest > 0)


def plan_warmup(warmup):
    """Blocks of the warmup: (steps, strength of the telomere rules).

    Strength: 0 = telomeres free, 1 = all the rules.
    """
    free = cut_in_blocks(warmup["free_telomeres_steps"])
    retie = cut_in_blocks(warmup["retie_telomeres_steps"])
    equilibration = cut_in_blocks(warmup["equilibration_steps"])
    return ([(steps, 0) for steps in free]
            + [(steps, k / len(retie)) for k, steps in enumerate(retie)]
            + [(steps, 1) for steps in equilibration])


def make_world(config):
    """Genome, grid and rules: all that the settings fix."""
    genome = make_genome(config["bead_bp"])
    bead_nm = rules.bead_size_nm(config, len(genome.chromosome))
    lattice = Lattice(config["nucleus"]["radius_nm"] / bead_nm)
    geometry = rules.make_geometry(config, lattice, bead_nm)
    site_energy = rules.make_site_energy(config, lattice, geometry)
    return genome, lattice, geometry, site_energy


def make_engine(config, genome, lattice, site_energy, sites, loops):
    return engine.make_nucleus(
        sites, genome, lattice, site_energy,
        bending_energies(config["chromatin"]["stiffness_kt"]),
        config["telomeres"]["attraction_kt"], loops,
        config["loops"]["spring_kt"],
        config["telomeres"].get("mobility", 1),
        round(config["telomeres"].get("slow_kb", 0) * 1000
              / config["bead_bp"]),
    )


def simulate(config, seed, output, verbose=True):
    """Simulate one nucleus. Same config + same seed = same nucleus."""
    check_config(config)
    rng = np.random.default_rng(seed)
    genome, lattice, geometry, site_energy = make_world(config)
    bead_nm = geometry.bead_nm

    allowed = np.isfinite(site_energy[DNA])
    sites = place_chromosomes(genome, lattice, allowed, rng)
    loops = draw_loops(genome, config["bead_bp"], config["loops"], rng)
    nucleus = make_engine(config, genome, lattice, site_energy, sites, loops)

    warmup = plan_warmup(config["warmup"])
    n_pivots = config["warmup"]["pivots_per_step"]
    n_frames = config["production"]["frames"]
    steps_per_frame = config["production"]["steps_per_frame"]
    n_total = sum(steps for steps, _ in warmup) + n_frames * steps_per_frame
    if verbose:
        print(f"Nucleus {seed}: {len(sites)} beads of {bead_nm:.1f} nm, "
              f"{len(loops)} loops")

    # Write under a temporary name: a file with its final name is complete
    output.parent.mkdir(parents=True, exist_ok=True)
    unfinished = output.with_suffix(".part")
    with create_h5(unfinished, config, seed, genome, lattice, geometry,
                   loops) as file:
        engine.run_steps(0, nucleus, rng)  # compile before timing
        start = time.perf_counter()
        done = 0

        def advance(steps, current):
            """Move the beads one by one, and print each 10 % done."""
            nonlocal done
            accepted = engine.run_steps(steps, current, rng)
            before, done = done, done + steps
            if verbose and 10 * done // n_total > 10 * before // n_total:
                speed = done / (time.perf_counter() - start)
                print(f"  {done / n_total:4.0%}  {speed:.0f} steps/s  "
                      f"{accepted:.0%} of moves accepted", flush=True)

        for steps, strength in warmup:
            # Telomeres let go at first, then tied back little by little:
            # held at the wall, the arms would keep their starting layout.
            current = nucleus
            if strength < 1:
                current = engine.loosen_telomeres(nucleus, strength)
            advance(steps, current)
            # Turn whole chain ends at once: the arms forget their starting
            # layout ~10x faster than bead by bead. They jump over other
            # chains, as if a topoisomerase let them through: bead by bead,
            # chains stay tangled for very long.
            engine.pivot_moves(steps * n_pivots, current, rng)

        for frame in range(n_frames):
            advance(steps_per_frame, nucleus)
            file["positions"][frame] = lattice.xyz[nucleus.site]
    unfinished.rename(output)


def simulate_many(config, n_nuclei, folder, workers):
    """Simulate nuclei 1 to n_nuclei in parallel. Return the failed ones.

    Nuclei do not depend on each other, so each one gets its own process.
    Those already in the folder are kept: to resume, just run it again.
    """
    check_config(config)
    todo = {}
    for seed in range(1, n_nuclei + 1):
        path = nucleus_path(folder, seed)
        if not path.exists():
            todo[seed] = path
        elif read_config(path) != config:
            # Never mix nuclei simulated with different settings
            raise ValueError(f"{path} was made with other settings: "
                             "delete it or use another folder")
    print(f"{n_nuclei - len(todo)} nuclei already done, "
          f"{len(todo)} to simulate, {workers} at a time", flush=True)

    failed = []
    start = time.perf_counter()
    with make_pool(workers) as pool:
        jobs = {
            pool.submit(simulate, config, seed, path, verbose=False): seed
            for seed, path in todo.items()
        }
        try:
            for done, job in enumerate(as_completed(jobs), 1):
                seed, error = jobs[job], job.exception()
                minutes = (time.perf_counter() - start) / 60
                print(f"  {done}/{len(todo)}  nucleus {seed}: "
                      f"{error or 'done'}  ({minutes:.1f} min)", flush=True)
                if error:
                    failed.append(seed)
        except KeyboardInterrupt:
            # Ctrl+C: without this, the pool would finish all the nuclei
            pool.terminate_workers()
            raise
    return failed
