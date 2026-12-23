"""Simulate nuclei, from the settings to the result files."""

import time
from functools import partial

import numpy as np
import yaml

from chromattice.model import engine, rules
from chromattice.model.genome import DNA, make_genome
from chromattice.model.lattice import Lattice, bending_energies
from chromattice.model.loops import draw_loops
from chromattice.model.start import place_chromosomes
from chromattice.records.files import create_h5, nucleus_path
from chromattice.records.trace import code_version, list_nuclei, now, signature
from chromattice.run.pool import run_jobs


# The warmup goes by blocks of this many steps: beads one by one, then pivots.
# While the nucleus is tightened, each block is stiffer than the last.
WARMUP_BLOCK = 2_000


def cut_in_blocks(steps):
    """5 000 -> [2 000, 2 000, 1 000]"""
    full, rest = divmod(steps, WARMUP_BLOCK)
    return [WARMUP_BLOCK] * full + [rest] * (rest > 0)


def plan_warmup(warmup):
    """Blocks of the warmup: (steps, strength of the rules).

    Strength: 0 = soft, 1 = almost rigid (see engine.soften), None = rigid.
    """
    soft = cut_in_blocks(warmup["soft_steps"])
    tighten = cut_in_blocks(warmup["tighten_steps"])
    rigid = cut_in_blocks(warmup["rigid_steps"])
    return ([(steps, 0) for steps in soft]
            + [(steps, k / len(tighten)) for k, steps in enumerate(tighten, 1)]
            + [(steps, None) for steps in rigid])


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
        config["telomeres"]["mobility"],
        round(config["telomeres"]["slow_kb"] * 1000 / config["bead_bp"]),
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
            # Soft rules at first, or the arms, held at the wall and stopped
            # by the other chains, would keep their starting layout.
            current = nucleus
            if strength is not None:
                current = engine.soften(nucleus, strength)
            advance(steps, current)
            # Turn whole chain ends at once: much faster than bead by bead
            # to mix the arms, but not a real motion.
            engine.pivot_moves(steps * n_pivots, current, rng)

        if engine.count_overlaps(nucleus):
            raise RuntimeError("Chains still overlap after the warmup: "
                               "add tighten_steps")

        for frame in range(n_frames):
            advance(steps_per_frame, nucleus)
            file["positions"][frame] = lattice.xyz[nucleus.site]
    unfinished.rename(output)


def simulate_many(config, n_nuclei, folder, workers):
    """Simulate nuclei 1 to n_nuclei in parallel. Return the failed ones.

    Those already in the folder are kept: to resume, or to add nuclei, just
    run it again. The folder also gets config.yaml, the settings, and
    batch.log, what each run did.
    """
    ours = signature(config)
    if any(folder.glob("nucleus_*.h5")):
        _, theirs = list_nuclei(folder)
        if theirs != ours:
            # Never mix nuclei simulated with different settings
            raise ValueError(
                f"The nuclei of {folder} were made with other settings, or "
                f"another version of chromattice (signature {theirs}, now "
                f"{ours}): use another folder")
    todo = {}
    for seed in range(1, n_nuclei + 1):
        path = nucleus_path(folder, seed)
        if not path.exists():
            todo[f"nucleus {seed}"] = (config, seed, path)

    folder.mkdir(parents=True, exist_ok=True)
    (folder / "config.yaml").write_text(
        f"# Settings of these nuclei, signature {ours}\n"
        + yaml.safe_dump(config, sort_keys=False))

    def log(text):
        print(text, flush=True)
        with open(folder / "batch.log", "a") as file:
            file.write(f"{now()}  {text}\n")

    log(f"Signature {ours}, {code_version()}")
    log(f"{n_nuclei} nuclei asked: {n_nuclei - len(todo)} already done, "
        f"{len(todo)} to simulate, {workers} at a time")
    try:
        return run_jobs(partial(simulate, verbose=False), todo, workers)
    finally:  # also after Ctrl+C
        log(f"{len(list(folder.glob('nucleus_*.h5')))} nuclei in the folder")
