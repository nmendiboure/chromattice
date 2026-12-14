"""Score a scan: compare each point with a real Hi-C map.

Each point is compared as `chromattice compare` does (compare.py). Then
the predicted model (model.py) guesses better settings. Everything goes to
<scan>/score/; docs/scoring.md says what each number means.
"""

import tarfile
from functools import cache
from itertools import repeat

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from matplotlib.colors import TwoSlopeNorm

from chromattice import compare
from chromattice.compare import BLUE_RED, EXP, GRID, INK, SIM, save, set_style
from chromattice.genome import CHROMOSOMES
from chromattice.hic import find_contacts
from chromattice.model import Model
from chromattice.pool import make_pool
from chromattice.scan import find_nuclei, from_unit, open_tar, point_config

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
    """Ratios of one point, and log(odd half / even half) of each ratio."""
    sim_odd, sim_even, n = read_point(folder, point, contact_nm, resolution)
    if n < 2:
        return {"nuclei": n}, {}
    ratios = measure(sim_odd + sim_even, experiment, resolution, viewpoint)
    odd = measure(sim_odd, experiment, resolution)
    even = measure(sim_even, experiment, resolution)
    with np.errstate(divide="ignore", invalid="ignore"):
        halves = {name: np.log(odd[name] / even[name]) for name in odd
                  if not name.startswith("correlation")}
    return {"nuclei": n} | ratios, halves


def read_viewpoint(text):
    """'V:116167' -> (4, 116167): chromosome counted from 0, bp."""
    name, bp = text.split(":")
    if name not in CHROMOSOMES:
        raise ValueError(f"{name}: chromosomes are {', '.join(CHROMOSOMES)}")
    return list(CHROMOSOMES).index(name), int(bp)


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


# The whole scan

def score_scan(folder, experiment, workers, contact_nm=60,
               resolution=10_000, viewpoint=None):
    """Score every point of a scan, save tables, configs and figures."""
    settings = yaml.safe_load((folder / "scan.yaml").read_text())
    parameters = settings["parameters"]
    points = pd.read_csv(folder / "points.csv", index_col="point")
    output = folder / "score"
    output.mkdir(exist_ok=True)
    lines = [f"Scan {folder.name}: {len(points)} points (point 0 = base "
             f"config), contacts closer than {contact_nm} nm, bins of "
             f"{resolution} bp, compared with {experiment.name}"]
    print(lines[0], flush=True)

    with make_pool(workers) as pool:
        results = list(pool.map(score_point, repeat(folder), points.index,
                                repeat(str(experiment)), repeat(contact_nm),
                                repeat(resolution), repeat(viewpoint)))
    table = points.join(pd.DataFrame([r for r, _ in results],
                                     index=points.index))
    halves = pd.DataFrame([h for _, h in results], index=points.index)
    if halves.empty:
        raise ValueError(f"No point of {folder} has 2 nuclei yet")
    names = list(halves.columns)  # the ratios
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
    rank = table.index.get_loc(0) + 1 if 0 in table.index else None
    lines += ["", "Best points (gap: 0 = perfect, 0.1 = 10 % off):",
              table[columns].head(10).to_string(float_format="%.3f")]
    if rank:
        lines += [f"Base config (point 0): rank {rank} of {len(table)}, "
                  f"gap_weighted {table.gap_weighted[0]:.3f}"]

    best = table.index[0]
    base_config = settings["base"]
    write_config(output / "best_scanned.yaml", base_config,
                 points.loc[best], f"point {best} of {folder.name}")

    set_style()
    plot_noise(noise, output)
    # The model needs more points than numbers to fit, with room to spare
    model = None
    if len(table) >= 3 * (1 + 2 * len(parameters)):
        model = Model(points.loc[table.index], table[names], parameters,
                      weight)
        lines += report_model(model, table, output, base_config,
                              folder.name, settings["nuclei"])
    else:
        lines += ["", "Too few points for the predicted model"]
    plot_ratios(table, names, model, output)
    plot_settings(table, parameters, model, output)

    text = "\n".join(lines)
    print("\n".join(lines[1:]))
    (output / "summary.txt").write_text(text + "\n")
    return table


def write_config(path, base, values, origin):
    """A config ready for `chromattice batch`: the base with these values."""
    config = point_config(base, {k: float(f"{v:.3g}")
                                 for k, v in values.items()})
    path.write_text(f"# Base config with the settings of {origin}\n"
                    + yaml.safe_dump(config, sort_keys=False))


def report_model(model, table, output, base, scan_name, n_nuclei):
    """Save what the predicted model says; return the lines to print."""
    parameters = model.parameters
    names = model.names

    effects = pd.DataFrame(model.effects(), index=list(parameters),
                           columns=names)
    effects.rename_axis("setting").to_csv(output / "effects.csv",
                                          float_format="%.1f")
    plot_effects(effects, output)

    checked = model.cross_check()
    miss = checked - model.log_ratio
    miss[~np.isfinite(miss)] = np.nan  # a ratio of 0 cannot be predicted
    error = pd.Series(np.sqrt(np.nanmean(miss ** 2, axis=0)), index=names)
    pd.DataFrame({"prediction error": error}).rename_axis("ratio").to_csv(
        output / "model_check.csv", float_format="%.4g")
    plot_check(model, checked, error, output)

    x = model.find_best()
    values = from_unit(x[None], parameters).iloc[0]
    predicted = np.exp(model.predict(x)[0])
    write_config(output / "best_predicted.yaml", base, values,
                 f"the predicted model of {scan_name}")
    table.attrs["predicted"] = pd.Series(predicted, index=names)
    table.attrs["predicted settings"] = values
    pd.DataFrame({"value": values}).rename_axis("setting").to_csv(
        output / "best_predicted.csv", float_format="%.4g")

    at_edge = [name for name, u in zip(parameters, x)
               if u < 0.02 or u > 0.98]
    lines = ["", "Predicted model (docs/scoring.md):",
             "  typical error of a predicted ratio (0.05 = 5 %):"]
    lines += [f"    {name:24s}{error[name]:6.3f}" for name in names]
    lines += ["  best predicted settings (best_predicted.yaml):"]
    lines += [f"    {name:30s}{value:8.3g}" for name, value in values.items()]
    lines += ["  their predicted ratios:"]
    lines += [f"    {name:24s}{r:6.2f}" for name, r in zip(names, predicted)]
    lines += [f"  predicted gap_weighted {model.gap_weighted(x)[0]:.3f}, "
              f"best scanned {table.gap_weighted.iloc[0]:.3f}"]
    if at_edge:
        lines += ["  at the edge of their range, widen it in the next scan: "
                  + ", ".join(at_edge)]
    lines += ["  To check it: chromattice batch -c "
              f"{output / 'best_predicted.yaml'} -n {n_nuclei}"]
    return lines


# Figures (PDF, in <scan>/score/)

def plot_noise(noise, folder):
    figure, ax = plt.subplots(figsize=(4.5, 3), layout="constrained")
    y = np.arange(len(noise))
    ax.barh(y, 100 * noise, color=SIM)
    ax.axvline(100 * NOISE_FLOOR, color=INK, lw=0.8, ls="--",
               label="5 %: below, all ratios weigh the same in gap_weighted")
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    ax.set_yticks(y, noise.index)
    ax.invert_yaxis()
    ax.set_xlabel("Noise of the ratio (%)")
    ax.set_title("How much a ratio moves between two halves of the nuclei")
    save(figure, folder, "noise")


def plot_ratios(table, names, model, folder):
    """Each ratio of every point (grey), the base, the best point and the
    best predicted settings. Ratios beyond 1/2 or 2 are drawn on the edge."""
    def edge(values):
        return np.clip(np.nan_to_num(np.asarray(values, float), nan=1,
                                     posinf=2, neginf=0.5), 0.5, 2)

    figure, ax = plt.subplots(figsize=(6.5, 3.6), layout="constrained")
    x = np.arange(len(names))
    rng = np.random.default_rng(0)
    jitter = rng.uniform(-0.25, 0.25, (len(table), len(names)))
    ax.axhspan(0.8, 1.2, color=GRID, lw=0)
    ax.axhline(1, color="#9c9c9c", lw=0.8)
    ax.scatter((x + jitter).ravel(), edge(table[names]).ravel(), s=3,
               color="#b9b9b9", lw=0, label="all the points")
    if 0 in table.index:
        ax.plot(x, edge(table.loc[0, names]), "o-", color=INK, ms=4,
                label="base config (point 0)")
    best = table.index[0]
    ax.plot(x, edge(table.loc[best, names]), "s-", color=SIM, ms=4,
            label=f"best point ({best})")
    if model is not None:
        ax.plot(x, edge(table.attrs["predicted"]), "^--", color=EXP, ms=4,
                label="best predicted (not simulated)")
    ax.set_xticks(x, names, rotation=45, ha="right")
    ax.set_yscale("log", base=2)
    ax.set_ylim(1 / 2, 2)
    ax.set_yticks([0.5, 0.8, 1, 1.25, 2], ["0.5", "0.8", "1", "1.25", "2"])
    ax.minorticks_off()
    ax.set_ylabel("Simulation / experiment")
    ax.set_title("Ratios of the points (grey band: within 20 %; beyond "
                 "the frame: drawn on its edge)")
    ax.legend(frameon=False, fontsize=7, loc="upper left", ncols=2)
    save(figure, folder, "ratios")


def plot_settings(table, parameters, model, folder):
    """gap_weighted of every point against each setting."""
    n = len(parameters)
    n_cols = min(n, 5)
    n_rows = -(-n // n_cols)
    figure, axes = plt.subplots(n_rows, n_cols, sharey=True,
                                figsize=(2.2 * n_cols, 2.1 * n_rows),
                                layout="constrained", squeeze=False)
    best = table.index[0]
    for ax, (name, (low, high, scale)) in zip(axes.flat, parameters.items()):
        ax.scatter(table[name], table.gap_weighted, s=4, color="#b9b9b9",
                   lw=0)
        if 0 in table.index:
            ax.scatter(table.loc[0, name], table.gap_weighted[0], s=25,
                       color=INK, zorder=3)
        ax.scatter(table.loc[best, name], table.gap_weighted[best], s=25,
                   marker="s", color=SIM, zorder=3)
        if model is not None:
            ax.axvline(table.attrs["predicted settings"][name], color=EXP,
                       ls="--", lw=1)
        if scale == "log":
            ax.set_xscale("log")
            ticks = [low, np.sqrt(low * high), high]
        else:
            ticks = [low, (low + high) / 2, high]
        ax.set_xticks(ticks, [f"{v:.3g}" for v in ticks])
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
                    "Black: base, orange: best point, blue: best predicted")
    save(figure, folder, "settings")


def plot_effects(effects, folder):
    figure, ax = plt.subplots(figsize=(7, 4.2), layout="constrained")
    image = ax.imshow(effects, cmap=BLUE_RED, norm=TwoSlopeNorm(0, -30, 30))
    ax.set_xticks(range(effects.shape[1]), effects.columns, rotation=45,
                  ha="right")
    ax.set_yticks(range(effects.shape[0]), effects.index)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    for i in range(effects.shape[0]):
        for j in range(effects.shape[1]):
            value = effects.iloc[i, j]
            if abs(value) >= 3:
                ax.text(j, i, f"{value:+.0f}", ha="center", va="center",
                        fontsize=6, color="white" if abs(value) > 20 else INK)
    ax.set_title("Change of each ratio (%) when a setting goes from the "
                 "bottom to the top of its range")
    bar = figure.colorbar(image, shrink=0.7, extend="both")
    bar.outline.set_visible(False)
    save(figure, folder, "effects")


def plot_check(model, checked, error, folder):
    """Measured ratio against the ratio predicted without that point."""
    names = model.names
    n_cols = 5
    n_rows = -(-len(names) // n_cols)
    figure, axes = plt.subplots(n_rows, n_cols,
                                figsize=(2.2 * n_cols, 2.2 * n_rows),
                                layout="constrained", squeeze=False)
    for k, (ax, name) in enumerate(zip(axes.flat, names)):
        measured = np.exp(model.log_ratio[:, k])
        predicted = np.exp(checked[:, k])
        ok = np.isfinite(measured) & np.isfinite(predicted) & (measured > 0)
        ax.scatter(predicted[ok], measured[ok], s=4, color=SIM, lw=0)
        low = min(predicted[ok].min(), measured[ok].min())
        high = max(predicted[ok].max(), measured[ok].max())
        ax.plot([low, high], [low, high], color=INK, lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(f"{name}\nerror {100 * error[name]:.0f} %", fontsize=7)
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
    for ax in axes.flat[len(names):]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("predicted")
    for ax in axes[:, 0]:
        ax.set_ylabel("measured")
    figure.suptitle("Predicted model checked on points it did not see "
                    "(on the line = right; log scales)")
    save(figure, folder, "model_check")
