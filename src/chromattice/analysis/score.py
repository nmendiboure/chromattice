"""Score a scan: compare each point with a real Hi-C map.

Each point is compared as `chromattice compare` does (compare.py).
Everything goes to <scan>/score/ by default; docs/scoring.md says what each
number means.
"""

import tarfile
from functools import cache
from itertools import repeat

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from chromattice.analysis import compare
from chromattice.analysis.bootstrap import add_up, bin_starts, stack_nuclei
from chromattice.analysis.hic import count_layers, find_contacts
from chromattice.plots.style import (
    GREY, GRID, INK, LIGHT_GREY, NEXT_BEST, SIM, WIDTH, save, set_style,
)
from chromattice.records.trace import code_version, now
from chromattice.run.pool import make_pool
from chromattice.run.scan import find_nuclei, open_tar, point_config

# A ratio known better than 5 % does not weigh more than one known to 5 %
NOISE_FLOOR = 0.05
N_BEST = 10  # points shown in the summary, with their noise


# Contacts of the simulated nuclei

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


def read_point(folder, point, contact_beads, resolution):
    """Contacts of one point between bins, one row per nucleus (see
    bootstrap.stack_nuclei). None below 2 nuclei: nothing to compare."""
    contacts = []
    with open_tar(folder, point) as tar:
        nuclei = find_nuclei(folder, point, tar)
        if len(nuclei) < 2:
            return None
        for seed in sorted(nuclei):
            file = nuclei[seed]
            if isinstance(file, tarfile.TarInfo):
                file = tar.extractfile(file)
            with h5py.File(file) as h5:
                contacts.append(find_contacts(h5["positions"][:],
                                              contact_beads))
                chromosome, start_bp = h5["chromosome"][:], h5["start_bp"][:]
    return stack_nuclei(contacts, chromosome, start_bp, resolution)


# Comparison with the experiment

@cache
def read_experiment(path, resolution):
    return compare.read_counts(path, resolution)


def measure(sim, experiment, resolution, viewpoint=None):
    """Ratios simulation / experiment of this map, and correlations.

    sim: (bins, bins) contacts of the nuclei.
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


def score_point(folder, point, experiment, contact_beads, resolution,
                viewpoint):
    """Ratios of one point, and log(odd half / even half) of each scored
    ratio."""
    contacts = read_point(folder, point, contact_beads, resolution)
    if contacts is None:
        return {}, {}
    ratios = measure(add_up(contacts), experiment, resolution, viewpoint)
    odd = measure(add_up(contacts[::2]), experiment, resolution)
    even = measure(add_up(contacts[1::2]), experiment, resolution)
    with np.errstate(divide="ignore", invalid="ignore"):
        halves = {name: np.log(odd[name] / even[name]) for name in odd
                  if not name.startswith("correlation")
                  and name != compare.NOT_SCORED}
    return {"nuclei": contacts.shape[0]} | ratios, halves


def resample_point(folder, point, experiment, contact_beads, resolution):
    """Ratios of one point with other nuclei, one row per draw."""
    contacts = read_point(folder, point, contact_beads, resolution)
    return compare.resample(contacts, bin_table(resolution),
                            *read_experiment(experiment, resolution),
                            resolution)


def find_noise(halves):
    """Noise of each ratio, in log (0.05 = 5 %), from log(odd / even).

    Each half has half of the nuclei: twice the variance of the whole, and
    the difference of two halves 4 times. So noise = rms(difference) / 2,
    over all the points. A ratio of 0 (no contact) is left out.
    """
    return np.sqrt((halves[np.isfinite(halves)] ** 2).mean()) / 2


def add_gaps(table, noise):
    """Add gap and gap_weighted: how far the ratios are from 1.
    Return the weight of each ratio."""
    with np.errstate(divide="ignore"):
        off = np.log(table[noise.index]).abs()  # 0.1 = 10 % off
    weight = 1 / (noise ** 2 + NOISE_FLOOR ** 2)
    table["gap"] = off.mean(axis=1, skipna=False)
    table["gap_weighted"] = ((off * weight).sum(axis=1, skipna=False)
                             / weight.sum())
    return weight


# Figures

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

def score_scan(folder, output, experiment, workers, contact_beads,
               resolution, viewpoint=None, plot_format="pdf"):
    """Score every point of a scan, save tables, configs and figures."""
    settings = yaml.safe_load((folder / "scan.yaml").read_text())
    parameters = settings["parameters"]
    points = pd.read_csv(folder / "points.csv", index_col="point")
    output.mkdir(parents=True, exist_ok=True)
    lines = [f"Scan {folder.name}: {len(points)} points, "
             f"contacts closer than {contact_beads} beads (layers of "
             f"neighbours: {count_layers(contact_beads)}), bins of "
             f"{resolution} bp, compared with {experiment.name}",
             f"Scored: {now()}, {code_version()}"]
    print("\n".join(lines), flush=True)

    with make_pool(workers) as pool:
        results = list(pool.map(score_point, repeat(folder), points.index,
                                repeat(str(experiment)), repeat(contact_beads),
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

    # Is the best point really the best, or lucky? See how much the gaps
    # move with other nuclei
    top = table.index[:N_BEST]
    top = top[table.nuclei[top] >= 2]
    with make_pool(workers) as pool:
        for point, draws in zip(top, pool.map(
                resample_point, repeat(folder), top, repeat(str(experiment)),
                repeat(contact_beads), repeat(resolution))):
            add_gaps(draws, noise)
            table.loc[point, "+/-"] = draws.gap_weighted.std()
    # Two gaps closer than 2 standard deviations of their difference
    margin = 2 * np.sqrt(2) * table["+/-"].median()
    n_tied = (table.gap_weighted < table.gap_weighted.iloc[0] + margin).sum()

    table.to_csv(output / "scores.csv", float_format="%.4g")
    pd.DataFrame({"noise": noise, "weight in gap_weighted":
                  weight / weight.sum()}).rename_axis("ratio").to_csv(
        output / "noise.csv", float_format="%.4g")

    lines += ["", "Noise of each ratio (how much it moves between two "
              "halves of the nuclei, 0.05 = 5 %):"]
    lines += [f"  {name:24s}{noise[name]:6.3f}" for name in names]
    columns = ["nuclei", "gap", "gap_weighted", "+/-"]
    if viewpoint:
        columns += ["viewpoint correlation", "viewpoint chromosome gap"]
    lines += ["", "Best points (gap: 0 = perfect, 0.1 = 10 % off):",
              table[columns].head(N_BEST).to_string(float_format="%.3f"), "",
              f"{n_tied} of the {len(points)} points are within {margin:.3f} "
              "of the best gap_weighted, itself included: too close to tell "
              "them apart with this number of nuclei"]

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
