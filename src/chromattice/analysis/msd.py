"""How long is one step, in seconds? Answer from the motion of loci.

Saved nuclei are restarted and a few loci are followed, with many frames.
Their mean square displacement (MSD) is compared with the one measured in
live cells (Herbert et al. 2017): the step duration that puts the simulated
curves on the measured ones is the answer.
"""

from itertools import repeat

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from chromattice.model import engine
from chromattice.model.genome import CHROMOSOMES, make_genome
from chromattice.plots.style import EXP, GRID, SIM, WIDTH, save, set_style
from chromattice.records.files import RESOURCES, read_config
from chromattice.records.trace import code_version, list_nuclei, now
from chromattice.run.pool import make_pool
from chromattice.run.simulate import make_engine, make_world

REFERENCE = RESOURCES / "herbert2017_msd.tsv"
# Gr4 is left out of the fit: it sits 20 kb from a telomere, and our
# telomeres slide along the wall much more freely than real ones.
FIT_LOCI = ("Gr1", "Gr2", "Gr3")


# Motion of the loci

def read_reference():
    return pd.read_csv(REFERENCE, sep="\t", comment="#")


def follow(path, beads, n_steps, every):
    """Restart a nucleus from its last frame and follow some beads.

    Returns their positions (um) every `every` steps: (frames, beads, 3).
    """
    config = read_config(path)
    genome, lattice, _, site_energy = make_world(config)
    with h5py.File(path) as file:
        xyz = file["positions"][-1].astype(int)
        loops = file["loops"][:]
        seed = file.attrs["seed"]
        um_per_unit = file.attrs["nm_per_unit"] / 1000

    nucleus = make_engine(config, genome, lattice, site_energy,
                          lattice.site(xyz), loops)
    rng = np.random.default_rng([seed, 1])  # other moves than the first run
    track = np.empty((n_steps // every + 1, len(beads), 3), np.int8)
    track[0] = xyz[beads]
    for k in range(1, len(track)):
        engine.run_steps(every, nucleus, rng)
        track[k] = lattice.xyz[nucleus.site[beads]]
    return track * um_per_unit


def msd_2d(track, lags):
    """MSD seen under a microscope, averaged over time: (lags, beads).

    An image keeps 2 of the 3 directions: on average MSD 2D = 2/3 MSD 3D.
    """
    return np.array([
        ((track[lag:] - track[:-lag]) ** 2).sum(axis=2).mean(axis=0)
        for lag in lags
    ]) * 2 / 3


# Comparison with the experiment

def fit_step(steps, msd, ref_time, ref_msd, ref_locus):
    """Step duration (s) that best puts the simulation on the measures.

    steps: (lags,), msd: (lags, loci); the measures are 3 columns, one row
    per point, ref_locus being the column of msd to compare with.
    Compared in log: a 10 % gap counts the same at 0.2 s and at 10 s.
    """
    shortest = ref_time.max() / steps[-1]
    longest = ref_time.min() / steps[0]
    if shortest > longest:
        raise ValueError("Run is too short to cover the measures: "
                         "add steps or lower --every")

    log_steps, log_msd = np.log(steps), np.log(msd)
    best, best_error = None, np.inf
    for step_s in np.geomspace(shortest, longest, 2000):
        x = np.log(ref_time / step_s)
        sim = [np.interp(x[k], log_steps, log_msd[:, locus])
               for k, locus in enumerate(ref_locus)]
        error = np.mean((np.array(sim) - np.log(ref_msd)) ** 2)
        if error < best_error:
            best, best_error = step_s, error
    return best


def exponent(time, msd, start, end):
    """Slope of the MSD in log-log between two times: MSD ~ t^exponent."""
    keep = (time >= start) & (time <= end)
    return np.polyfit(np.log(time[keep]), np.log(msd[keep]), 1)[0]


# Figure

def plot_msd(table, ref, loci, folder):
    figure, axes = plt.subplots(1, len(loci), figsize=(WIDTH, 2.3),
                                sharey=True, layout="constrained")
    for ax, (name, title) in zip(axes, loci.items()):
        measured = ref[ref.locus == name]
        ax.loglog(table.time_s, table[name], color=SIM, label="Simulation")
        ax.loglog(measured.time_s, measured.msd_um2, "o", color=EXP, ms=3,
                  label="Experiment")
        ax.set_title(title)
        ax.set_xlabel("Time (s)")
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("MSD 2D (µm²)")
    axes[0].legend(frameon=False)
    save(figure, folder, "msd")


# The whole measure

def measure_msd(folder, output, n_nuclei, n_steps, every, workers,
                plot_format="pdf"):
    """Follow the loci of the reference in n_nuclei saved nuclei."""
    paths, signature = list_nuclei(folder)
    paths = paths[:n_nuclei]
    print(f"Following {len(paths)} nuclei for {n_steps} steps", flush=True)

    # Bead of each measured locus
    bead_bp = read_config(paths[0])["bead_bp"]
    genome = make_genome(bead_bp)
    ref = read_reference()
    loci = ref.drop_duplicates("locus")
    chromosome = [list(CHROMOSOMES).index(c) for c in loci.chromosome]
    beads = genome.first[chromosome] + loci.position.to_numpy() // bead_bp

    with make_pool(workers) as pool:
        tracks = []
        for track in pool.map(follow, paths, repeat(beads), repeat(n_steps),
                              repeat(every)):
            tracks.append(track)
            print(f"  {len(tracks)}/{len(paths)} nuclei", flush=True)

    n_frames = len(tracks[0])
    lags = np.unique(np.geomspace(1, n_frames // 2, 60).astype(int))
    msd = np.mean([msd_2d(track, lags) for track in tracks], axis=0)
    steps = lags * every

    names = list(loci.locus)

    def fit(start, end):
        chosen = ref[ref.locus.isin(FIT_LOCI) & ref.time_s.between(start, end)]
        return fit_step(steps, msd, chosen.time_s.to_numpy(),
                        chosen.msd_um2.to_numpy(),
                        [names.index(name) for name in chosen.locus])

    # The simulated curves are less steep than the measured ones, so the
    # answer depends a bit on the time scale: give the short and long ones.
    t_min, t_max = ref.time_s.min(), ref.time_s.max()
    step_s = fit(t_min, t_max)
    short, long = fit(t_min, 3 * t_min), fit(t_max / 2, t_max)

    table = pd.DataFrame(msd, columns=names)
    table.insert(0, "steps", steps)
    table.insert(0, "time_s", steps * step_s)
    output.mkdir(parents=True, exist_ok=True)
    table.to_csv(output / "msd.csv", index=False, float_format="%.5g")

    # Title of each panel: distance to the centromere
    centromere_bp = CHROMOSOMES["IV"][1]
    titles = {name: f"{name}, {abs(pos - centromere_bp) // 1000} kb from CEN"
              for name, pos in zip(names, loci.position)}
    set_style(plot_format)
    plot_msd(table, ref, titles, output)

    lines = [f"# Simulation: {folder}, signature {signature}",
             f"# {len(paths)} nuclei followed for {n_steps} steps, one frame "
             f"every {every}",
             f"# Experiment: {REFERENCE.name}",
             f"# Measured: {now()}, {code_version()}", "",
             f"1 step = {step_s * 1000:.3g} ms "
             f"({len(paths)} nuclei, {', '.join(FIT_LOCI)}, "
             f"{t_min:g}-{t_max:g} s)",
             f"  {short * 1000:.3g} ms if fitted below {3 * t_min:g} s, "
             f"{long * 1000:.3g} ms above {t_max / 2:g} s",
             "Locus   sim/exp at 1 s   at 10 s   exponent sim   exp"]
    for name in names:
        measured = ref[ref.locus == name]
        time, value = measured.time_s.to_numpy(), measured.msd_um2.to_numpy()
        sim = np.interp(np.log(time), np.log(table.time_s), table[name])
        at_1, at_10 = (np.interp(np.log(t), np.log(time), sim / value)
                       for t in (1, t_max))
        lines.append(
            f"{name:6}  {at_1:14.2f}  {at_10:8.2f}  "
            f"{exponent(table.time_s, table[name], t_min, t_max):13.2f}  "
            f"{exponent(time, value, t_min, t_max):5.2f}")
    longest = table.time_s.iloc[-1]
    lines.append(f"After {longest:.0f} s: MSD 2D = "
                 + ", ".join(f"{table[n].iloc[-1]:.3f}" for n in names)
                 + " µm²")
    (output / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return step_s
