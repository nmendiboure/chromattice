"""Score a scan: compare each point with a real Hi-C map.

Each point is compared as `chromattice compare` does (compare.py).
Everything goes to <scan>/score/; docs/scoring.md says what each number
means.
"""

import tarfile
from functools import cache
from itertools import repeat

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from chromattice import compare
from chromattice.figures import (
    GREY, GRID, INK, LIGHT_GREY, NEXT_BEST, SIM, WIDTH, save, set_style,
)
from chromattice.genome import CHROMOSOMES
from chromattice.hic import find_contacts
from chromattice.pool import make_pool
from chromattice.scan import find_nuclei, open_tar, point_config
from chromattice.trace import code_version, now

# A ratio known better than 5 % does not weigh more than one known to 5 %
NOISE_FLOOR = 0.05


# Contacts of the simulated nuclei

def bin_starts(resolution):
    """First bin of each chromosome, and the number of bins at the end."""
    n_bins = [-(-length // resolution) for length, _ in CHROMOSOMES.values()]
    return np.concatenate([[0], np.cumsum(n_bins)])


def bin_table(resolution):
    """The bins, as compare.py wants them."""
    first = bin_starts(resolution)
    size = np.diff(first)
    return pd.DataFrame({
        "index": np.arange(first[-1]),
        "chrom": np.repeat([f"chr{k}" for k in range(1, 17)], size),
        "start": (np.arange(first[-1]) - np.repeat(first[:-1], size))
        * resolution,
    })


def bin_contacts(file, contact_nm, resolution):
    """Contacts of one nucleus between bins: (pair of bins, count).

    A pair of bins (i <= j) is written as one number: i * n_bins + j.
    file: path of a .h5, or the same file opened from a tar.
    """
    with h5py.File(file) as h5:
        positions = h5["positions"][:] * h5.attrs["nm_per_unit"]
        bead_bin = (bin_starts(resolution)[h5["chromosome"][:]]
                    + h5["start_bp"][:] // resolution)
    pair, count = find_contacts(positions, contact_nm)
    n_beads, n_bins = len(bead_bin), bin_starts(resolution)[-1]
    bins = bead_bin[pair // n_beads] * n_bins + bead_bin[pair % n_beads]
    total = np.bincount(bins, weights=count, minlength=n_bins ** 2)
    pair = np.flatnonzero(total)
    return pair, total[pair]


def read_point(folder, point, contact_nm, resolution):
    """Contacts of one point, as two (bins, bins) matrices: the 1st, 3rd,
    5th... nuclei, and the 2nd, 4th... And the number of nuclei."""
    n_bins = bin_starts(resolution)[-1]
    halves = np.zeros((2, n_bins * n_bins))
    with open_tar(folder, point) as tar:
        nuclei = find_nuclei(folder, point, tar)
        for k, seed in enumerate(sorted(nuclei)):
            file = nuclei[seed]
            if isinstance(file, tarfile.TarInfo):
                file = tar.extractfile(file)
            pair, count = bin_contacts(file, contact_nm, resolution)
            halves[k % 2, pair] += count
    m = halves.reshape(2, n_bins, n_bins)  # i <= j only
    m += np.triu(m, 1).transpose(0, 2, 1)
    return m[0], m[1], len(nuclei)


# Comparison with the experiment

@cache
def read_experiment(path, resolution):
    return compare.read_counts(path, resolution)


def measure(sim, experiment, resolution, viewpoint=None):
    """Ratios simulation / experiment of this map, and correlations.

    sim: (bins, bins) contacts of the nuclei, from read_point.
    viewpoint: (chromosome from 0, bp), to add how the genome looks from
    there (see compare.from_viewpoint).
    """
    bins = bin_table(resolution)
    exp, exp_bins = read_experiment(experiment, resolution)
    maps = compare.make_maps(sim, bins, exp, exp_bins, resolution)
    ratios, correlations = compare.find_ratios(maps)
    result = ratios | {f"correlation {name}": value
                       for name, value in correlations.items()}
    if viewpoint:
        correlation, gap = compare.from_viewpoint(maps, *viewpoint)
        result |= {"viewpoint correlation": correlation,
                   "viewpoint chromosome gap": gap}
    return result


def score_point(folder, point, experiment, contact_nm, resolution,
                viewpoint):
    """Ratios of one point, and log(odd half / even half) of each scored
    ratio."""
    sim_odd, sim_even, n = read_point(folder, point, contact_nm, resolution)
    if n < 2:
        return {"nuclei": n}, {}
    ratios = measure(sim_odd + sim_even, experiment, resolution, viewpoint)
    odd = measure(sim_odd, experiment, resolution)
    even = measure(sim_even, experiment, resolution)
    with np.errstate(divide="ignore", invalid="ignore"):
        halves = {name: np.log(odd[name] / even[name]) for name in odd
                  if not name.startswith("correlation")
                  and name != compare.NOT_SCORED}
    return {"nuclei": n} | ratios, halves


def find_noise(halves):
    """Noise of each ratio, in log (0.05 = 5 %), from log(odd / even).

    Each half has half of the nuclei: twice the variance of the whole, and
    the difference of two halves 4 times. So noise = rms(difference) / 2,
    over all the points. A ratio of 0 (no contact) is left out.
    """
    return np.sqrt((halves[np.isfinite(halves)] ** 2).mean()) / 2


def add_gaps(table, noise):
    """Add gap and gap_weighted: how far the ratios are from 1."""
    with np.errstate(divide="ignore"):
        off = np.log(table[noise.index]).abs()  # 0.1 = 10 % off
    weight = 1 / (noise ** 2 + NOISE_FLOOR ** 2)
    table["gap"] = off.mean(axis=1, skipna=False)
    table["gap_weighted"] = ((off * weight).sum(axis=1, skipna=False)
                             / weight.sum())
    return weight


# Figures, in <scan>/score/

def plot_noise(noise, folder):
    figure, ax = plt.subplots(figsize=(4.5, 3), layout="constrained")
    y = np.arange(len(noise))
    ax.barh(y, 100 * noise, color=SIM)
    ax.axvline(100 * NOISE_FLOOR, color=INK, lw=0.8, ls="--",
               label="below 5 %, all the ratios weigh the same")
    figure.legend(frameon=False, fontsize=7, loc="outside lower center")
    ax.set_yticks(y, noise.index)
    ax.invert_yaxis()
    ax.set_xlabel("Noise of the ratio (%)")
    ax.set_title("How much a ratio moves between two halves of the nuclei")
    save(figure, folder, "noise")


def plot_ratios(table, names, noise, folder):
    """Left: the ratios. Right: the two correlations. Every point in grey,
    the 10 best, the best one with its values."""
    low, high = 0.5, 1.8  # ratios beyond are drawn on the edge
    correlations = ["correlation same chromosome",
                    "correlation different chromosomes"]
    best = table.index[0]
    rng = np.random.default_rng(0)

    figure, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.9),
                                width_ratios=(len(names), 2.4),
                                layout="constrained")
    for ax, columns in zip(axes, (names, correlations)):
        x = np.arange(len(columns))
        values = table[columns].to_numpy(float)
        if ax is axes[0]:
            values = np.clip(values, low, high)
        dx = rng.uniform(-0.25, 0.25, values.shape)
        ax.scatter(x + dx, values, s=4, color=LIGHT_GREY, lw=0,
                   label="all the points")
        ax.scatter((x + dx)[1:10], values[1:10], s=12, color=NEXT_BEST, lw=0,
                   label="the next 9 best")
        ax.plot(x, values[0], "s", color=SIM, ms=6, mec="white", mew=0.8,
                zorder=4, label=f"best point ({best}), values on top")
        # Values of the best point, in a row above the frame
        for k, value in enumerate(table.loc[best, columns]):
            ax.text(k, 1.02, f"{value:.2f}", ha="center", va="bottom",
                    fontsize=7, transform=ax.get_xaxis_transform())
        ax.set_xticks(x, [name.removeprefix("correlation ")
                          for name in columns], rotation=45, ha="right",
                      rotation_mode="anchor")
        ax.set_xlim(-0.5, len(columns) - 0.5)
        ax.tick_params(axis="x", length=0)

    left, right = axes
    x = np.arange(len(names))
    left.axhspan(0.8, 1.2, color="#f3f3f3", lw=0, zorder=0)
    left.axhline(1, color=GREY, lw=0.8, zorder=1)
    # Noise of the ratios: the best point could move this much by chance
    ratio = np.clip(table.loc[best, names].to_numpy(float), low, high)
    spread = np.exp(noise[names].to_numpy())
    left.vlines(x, ratio / spread, ratio * spread, color=SIM, lw=1.5,
                zorder=3)
    left.set_yscale("log")
    left.set_ylim(low, high)
    left.set_yticks([0.5, 0.8, 1, 1.2, 1.5], ["0.5", "0.8", "1", "1.2", "1.5"])
    left.minorticks_off()
    left.set_ylabel("Simulation / experiment")
    left.set_title("Number of contacts (1 = as in real cells)", pad=16)
    right.set_ylim(0, 1)
    right.set_ylabel("Pearson correlation")
    right.set_title("Places of contacts", pad=16)
    right.grid(axis="y", color=GRID, lw=0.5)
    right.set_axisbelow(True)
    figure.legend(*left.get_legend_handles_labels(), frameon=False,
                  fontsize=7, loc="outside lower center", ncols=4)
    save(figure, folder, "ratios")


def plot_settings(table, parameters, folder):
    """gap_weighted of every point against each setting."""
    n = len(parameters)
    n_cols = min(n, 4)
    n_rows = -(-n // n_cols)
    figure, axes = plt.subplots(n_rows, n_cols, sharey=True,
                                figsize=(WIDTH / 4 * n_cols, 1.8 * n_rows),
                                layout="constrained", squeeze=False)
    best = table.index[0]
    for ax, (name, (low, high, scale)) in zip(axes.flat, parameters.items()):
        ax.scatter(table[name], table.gap_weighted, s=4, color=LIGHT_GREY,
                   lw=0)
        ax.scatter(table.loc[best, name], table.gap_weighted[best], s=25,
                   marker="s", color=SIM, zorder=3)
        if scale == "log":
            ax.set_xscale("log")
            ticks = [low, np.sqrt(low * high), high]
        else:
            ticks = [low, (low + high) / 2, high]
        labels = ax.set_xticks(ticks, [f"{v:.3g}" for v in ticks])
        for tick, side in zip(labels, ("left", "center", "right")):
            tick.label1.set_horizontalalignment(side)
        ax.minorticks_off()
        ax.set_xlim(low, high)
        ax.set_xlabel(name, fontsize=7)
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel("gap_weighted")
    figure.suptitle("Each point against each setting (lower = better). "
                    "Orange: best point")
    save(figure, folder, "settings")


# Best settings

def write_config(path, base, values, origin):
    """A config ready for `chromattice batch`: the base with these values."""
    config = point_config(base, {k: float(f"{v:.3g}")
                                 for k, v in values.items()})
    path.write_text(f"# Base config with the settings of {origin}\n"
                    + yaml.safe_dump(config, sort_keys=False))


# The whole scan

def score_scan(folder, experiment, workers, contact_nm, resolution,
               viewpoint=None, plot_format="pdf"):
    """Score every point of a scan, save tables, configs and figures."""
    settings = yaml.safe_load((folder / "scan.yaml").read_text())
    parameters = settings["parameters"]
    points = pd.read_csv(folder / "points.csv", index_col="point")
    output = folder / "score"
    output.mkdir(exist_ok=True)
    lines = [f"Scan {folder.name}: {len(points)} points, "
             f"contacts closer than {contact_nm} nm, bins of "
             f"{resolution} bp, compared with {experiment.name}",
             f"Scored: {now()}, {code_version()}"]
    print("\n".join(lines), flush=True)

    with make_pool(workers) as pool:
        results = list(pool.map(score_point, repeat(folder), points.index,
                                repeat(str(experiment)), repeat(contact_nm),
                                repeat(resolution), repeat(viewpoint)))
    table = points.join(pd.DataFrame([r for r, _ in results],
                                     index=points.index))
    halves = pd.DataFrame([h for _, h in results], index=points.index)
    if halves.empty:
        raise ValueError(f"No point of {folder} has 2 nuclei yet")
    names = list(halves.columns)  # the scored ratios
    noise = find_noise(halves)
    weight = add_gaps(table, noise)
    table = table.sort_values("gap_weighted")
    table.to_csv(output / "scores.csv", float_format="%.4g")
    pd.DataFrame({"noise": noise, "weight in gap_weighted":
                  weight / weight.sum()}).rename_axis("ratio").to_csv(
        output / "noise.csv", float_format="%.4g")

    lines += ["", "Noise of each ratio (how much it moves between two "
              "halves of the nuclei, 0.05 = 5 %):"]
    lines += [f"  {name:24s}{noise[name]:6.3f}" for name in names]
    columns = ["nuclei", "gap", "gap_weighted"]
    if viewpoint:
        columns += ["viewpoint correlation", "viewpoint chromosome gap"]
    lines += ["", "Best points (gap: 0 = perfect, 0.1 = 10 % off):",
              table[columns].head(10).to_string(float_format="%.3f")]

    best = table.index[0]
    write_config(output / "best_scanned.yaml", settings["base"],
                 points.loc[best], f"point {best} of {folder.name}")

    set_style(plot_format)
    plot_noise(noise, output)
    plot_ratios(table, names, noise, output)
    plot_settings(table, parameters, output)

    print("\n".join(lines[2:]))
    (output / "summary.txt").write_text("\n".join(lines) + "\n")
    return table
