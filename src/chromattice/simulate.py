"""Simulate nuclei, from the settings to the result files."""

import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from chromattice import engine, rules
from chromattice.files import create_h5, nucleus_path, read_config
from chromattice.genome import DNA, make_genome
from chromattice.lattice import Lattice, bending_energies
from chromattice.loops import draw_loops
from chromattice.start import place_chromosomes

# Start of the warmup: chains may cross each other, as if a topoisomerase
# let them through. The cost of an overlap rises from the first value to the
# second (kT), then overlaps are forbidden again. The last value must beat
# any gain from sharing a site (telomere attraction), or beads stay stuck.
OVERLAP_KT = (0.5, 20)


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
    rng = np.random.default_rng(seed)
    genome, lattice, geometry, site_energy = make_world(config)
    bead_nm = geometry.bead_nm

    allowed = np.isfinite(site_energy[DNA])
    sites = place_chromosomes(genome, lattice, allowed, rng)
    loops = draw_loops(genome, config["bead_bp"], config["loops"], rng)
    nucleus = make_engine(config, genome, lattice, site_energy, sites, loops)

    run = config["run"]
    steps = run["steps_per_frame"]
    n_frames = run["frames"]
    n_warmup = run["warmup_steps"] // steps
    n_crossing = run.get("crossing_steps", 0) // steps
    n_loose = run.get("loose_steps", 0) // steps
    n_retie = run.get("retie_steps", 0) // steps
    if max(n_crossing, n_loose + n_retie) > n_warmup:
        raise ValueError("crossing, loose and retie steps are parts of "
                         "warmup_steps")
    n_total = n_warmup + n_frames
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
        for k in range(n_total):
            overlap_kt = np.inf
            if k < n_crossing:
                # Geometric rise: most of the time is spent at a low cost
                low, high = OVERLAP_KT
                overlap_kt = low * (high / low) ** (k / max(n_crossing - 1, 1))
            # Telomeres let go at first, then tied back little by little:
            # held at the wall, the arms would keep their starting layout.
            current = nucleus
            if k < n_loose + n_retie:
                share = max(k - n_loose, 0) / max(n_retie, 1)
                current = engine.loosen_telomeres(nucleus, share)
            accepted = engine.run_steps(steps, current, rng, overlap_kt)
            if k >= n_warmup:
                file["positions"][k - n_warmup] = lattice.xyz[nucleus.site]
            if verbose and (k + 1) % max(n_total // 10, 1) == 0:
                speed = (k + 1) * steps / (time.perf_counter() - start)
                print(f"  {(k + 1) / n_total:4.0%}  {speed:.0f} steps/s  "
                      f"{accepted:.0%} of moves accepted", flush=True)
    unfinished.rename(output)


def simulate_many(config, n_nuclei, folder, workers):
    """Simulate nuclei 1 to n_nuclei in parallel. Return the failed ones.

    Nuclei do not depend on each other, so each one gets its own process.
    Those already in the folder are kept: to resume, just run it again.
    """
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
    with ProcessPoolExecutor(workers) as pool:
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
