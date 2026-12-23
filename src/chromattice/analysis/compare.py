"""Compare the simulated Hi-C map with an experimental one.

Everything is a ratio simulation / experiment. 1 = as many contacts as in
real cells, 2 = twice too many, 0.5 = half of them are missing. See
docs/scoring.md.
"""

from dataclasses import dataclass

import cooler
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

from chromattice.analysis.bootstrap import draw_maps, stack_nuclei
from chromattice.analysis.hic import nuclei_path, read_nuclei
from chromattice.model.genome import (
    CHROMOSOMES, RDNA_CHROMOSOME, RDNA_END, RDNA_START, make_genome,
)
from chromattice.plots.style import (
    BLUE_RED, EXP, GREY, GRID, HIC, INK, SIM, WIDTH, label_chromosomes, save,
    set_style,
)
from chromattice.records.trace import code_version, now

NAMES = list(CHROMOSOMES)
BANDS_KB = (10, 20, 40, 80, 160, 320, 640, 1500)
ARMS_KB = (160, 640)    # distances to compare the arms of a chromosome
SIDE_OF_RDNA = 100_000  # bp, to count the contacts across the rDNA
# In the tables only, not in the gaps nor in the figures: too few contacts,
# found in a few nuclei
NOT_SCORED = "across the rDNA"


@dataclass
class Maps:
    """The two balanced maps, and what we know about their bins."""
    sim: np.ndarray
    exp: np.ndarray
    good: np.ndarray        # False = bin without data, ignored everywhere
    chromosome: np.ndarray  # 0 to 15
    start: np.ndarray       # bp
    resolution: int


# The two maps

def read_counts(path, resolution):
    """Raw contacts between the 16 chromosomes, and their bins."""
    map_ = cooler.Cooler(f"{path}::resolutions/{resolution}")
    bins = map_.bins()[["chrom", "start"]][:]
    bins = bins[bins.chrom.isin(map_.chromnames[:len(NAMES)])]
    counts = map_.matrix(balance=False)[:len(bins), :len(bins)]
    return counts, bins.astype({"chrom": str}).reset_index()


def has_data(counts):
    """Find the bins with enough contacts (repeated DNA has almost none)."""
    total = counts.sum(axis=1) - np.diag(counts)
    return total > np.median(total) / 4


def balance(counts, good, n_rounds=200):
    """ICE: rescale the bins until they all have the same total, 1.

    In the experiment, some bins are easier to detect than others.
    """
    m = np.where(np.outer(good, good), counts, 0.0)
    # Remove the contacts inside a bin and between two neighbouring bins.
    # They are so many that they would hide everything else, and the
    # experiment does not measure them well.
    i, j = np.indices(m.shape, sparse=True)
    m[np.abs(i - j) < 2] = 0
    # Each round divides row i and column i by the square root of the
    # total of bin i. The factors are kept in a vector, and the matrix is
    # rescaled once at the end: balanced[i, j] = bias[i] * m[i, j] * bias[j]
    bias = np.ones(len(m))
    for _ in range(n_rounds):
        total = bias * (m @ bias)
        # Stop when all the totals are equal, to 1e-9 (often ~60 rounds)
        kept = total[good & (total > 0)]
        if len(kept) == 0:
            raise ValueError("Not enough contacts: simulate more nuclei")
        if np.ptp(kept) < 1e-9 * kept.mean():
            break
        # A bin left without contacts stays at 0
        bias /= np.sqrt(np.where(good & (total > 0), total, 1))
    return m * np.outer(bias, bias)


def make_maps(sim, bins, exp, exp_bins, resolution):
    # Keep the bins that exist in both maps (a short bin at the end of a
    # chromosome may be missing in one of them)
    bins = bins.merge(exp_bins, on=["chrom", "start"], suffixes=("", "_exp"))
    if bins.chrom.nunique() < len(NAMES):
        raise ValueError("Both maps need 16 chromosomes: chr1, chr2... chr16")
    sim = sim[np.ix_(bins["index"], bins["index"])]
    exp = exp[np.ix_(bins.index_exp, bins.index_exp)]
    chromosome = bins.chrom.str.removeprefix("chr").astype(int).to_numpy() - 1
    start = bins.start.to_numpy()

    in_rdna = ((chromosome == RDNA_CHROMOSOME) & (start < RDNA_END)
               & (start + resolution > RDNA_START))
    good = has_data(sim) & has_data(exp) & ~in_rdna
    return Maps(balance(sim, good), balance(exp, good), good, chromosome,
                start, resolution)


# Comparison

def find_arms(maps):
    """Arm of each bin: 0 before the centromere, 1 after, 2 after the rDNA
    (chromosome XII is cut there)."""
    centromere = np.array([c for _, c in CHROMOSOMES.values()])
    middle = maps.start + maps.resolution / 2
    arm = (middle > centromere[maps.chromosome]).astype(int)
    arm[(maps.chromosome == RDNA_CHROMOSOME) & (middle > RDNA_START)] = 2
    return arm


def find_ratios(maps):
    """Ratio simulation / experiment for each kind of contact."""
    i, j = np.triu_indices(len(maps.good), 1)
    keep = maps.good[i] & maps.good[j]
    i, j = i[keep], j[keep]
    sim, exp = maps.sim[i, j], maps.exp[i, j]
    cis = maps.chromosome[i] == maps.chromosome[j]  # same chromosome
    kb = (maps.start[j] - maps.start[i]) / 1000

    def ratio(chosen):
        total = exp[chosen].sum()
        return sim[chosen].sum() / total if total else np.nan

    ratios = {}
    for low, high in zip(BANDS_KB, BANDS_KB[1:]):
        if low * 1000 >= 2 * maps.resolution:  # see balance()
            ratios[f"{low} - {high} kb"] = ratio(
                cis & (kb >= low) & (kb < high))

    # A band mixes contacts inside an arm and between the two arms: too many
    # of one can hide too few of the other
    arm = find_arms(maps)
    far = cis & (kb >= ARMS_KB[0]) & (kb < ARMS_KB[1])
    ratios["inside an arm"] = ratio(far & (arm[i] == arm[j]))
    ratios["between the two arms"] = ratio(
        far & (arm[i] == 0) & (arm[j] == 1))
    ratios["different chromosomes"] = ratio(~cis)

    # Contacts between special bins
    is_cen = np.zeros(len(maps.good), bool)
    is_telo = is_cen.copy()
    for c, (_, centromere) in enumerate(CHROMOSOMES.values()):
        bins = np.flatnonzero((maps.chromosome == c) & maps.good)
        is_telo[bins[[0, -1]]] = True
        is_cen[(maps.chromosome == c) & (
            maps.start == centromere // maps.resolution * maps.resolution
        )] = True
    ratios["between centromeres"] = ratio(~cis & is_cen[i] & is_cen[j])
    ratios["between telomeres"] = ratio(~cis & is_telo[i] & is_telo[j])

    on_12 = maps.chromosome == RDNA_CHROMOSOME
    end = maps.start + maps.resolution
    left = on_12 & (end <= RDNA_START) & (end > RDNA_START - SIDE_OF_RDNA)
    right = on_12 & (maps.start >= RDNA_END) & (
        maps.start < RDNA_END + SIDE_OF_RDNA)
    ratios[NOT_SCORED] = ratio(left[i] & right[j])

    correlations = {
        "same chromosome": np.corrcoef(sim[cis], exp[cis])[0, 1],
        "different chromosomes": np.corrcoef(sim[~cis], exp[~cis])[0, 1],
    }
    return ratios, correlations


def from_viewpoint(maps, chromosome, position):
    """How the genome looks from one bin (e.g. a DNA break), on the other
    chromosomes. Return 2 numbers:
    - correlation of the contacts of this bin, bin by bin (1 = same peaks
      and troughs),
    - mean distance to 1 of the ratios per chromosome, in log (0 = each
      chromosome gets the right share of its contacts).
    """
    v = np.flatnonzero((maps.chromosome == chromosome)
                       & (maps.start == position // maps.resolution
                          * maps.resolution))
    if len(v) == 0 or not maps.good[v[0]]:
        return np.nan, np.nan  # a bin without data
    sim, exp = maps.sim[v[0]], maps.exp[v[0]]
    other = maps.good & (maps.chromosome != chromosome)
    correlation = np.corrcoef(sim[other], exp[other])[0, 1]

    # Sum of the contacts with each other chromosome
    rest = maps.chromosome[other]
    n = len(NAMES)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = (np.bincount(rest, sim[other], n)
                 / np.bincount(rest, exp[other], n))
        ratio = np.delete(ratio, chromosome)
        # nan: no contact in both maps, nothing to compare
        return correlation, np.nanmean(np.abs(np.log(ratio)))


# Noise

def resample(contacts, bins, exp, exp_bins, resolution):
    """Ratios and correlations of maps made with nuclei drawn at random
    (see bootstrap.py): one row per draw."""
    rows = []
    for sim in draw_maps(contacts):
        ratios, correlations = find_ratios(
            make_maps(sim, bins, exp, exp_bins, resolution))
        rows.append(ratios | {f"correlation {name}": value
                              for name, value in correlations.items()})
    return pd.DataFrame(rows)


def find_gap(ratios):
    """Mean |log(ratio)| of the scored ratios: 0 = perfect, 0.1 = 10 % off."""
    with np.errstate(divide="ignore"):
        return np.mean([abs(np.log(value)) for name, value in ratios.items()
                        if name != NOT_SCORED])


def read_contacts(sim_path, resolution):
    """Contacts nucleus by nucleus behind this map, None if not there."""
    path = nuclei_path(sim_path)
    if not path.exists():
        return None
    map_ = cooler.Cooler(f"{sim_path}::resolutions/{resolution}")
    info = map_.info.get("metadata") or {}
    with h5py.File(path) as file:
        if file.attrs["made"] != info.get("made"):  # not from the same `hic`
            return None
    genome = make_genome(info["bead_bp"])
    return stack_nuclei(read_nuclei(path), genome.chromosome,
                        genome.start_bp, resolution)


def contacts_by_distance(m, maps):
    """Mean contact at 2, 3, 4... bins of distance, on a chromosome."""
    i, j = np.nonzero(
        np.triu(np.outer(maps.good, maps.good), 1)
        & (maps.chromosome[:, None] == maps.chromosome)
    )
    total = np.bincount(j - i, weights=m[i, j])
    n_pairs = np.bincount(j - i)
    return total[2:] / np.maximum(n_pairs[2:], 1)


# Figures

def plot_maps(maps, folder):
    figure, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.7), layout="constrained")
    exp = maps.exp[maps.exp > 0]
    norm = LogNorm(*np.percentile(exp, [5, 99.5]), clip=True)
    for ax, m, title in zip(axes, (maps.exp, maps.sim),
                            ("Experiment", "Simulation")):
        m = np.where(np.outer(maps.good, maps.good), m, np.nan)
        # LogNorm cannot show 0: give it the lightest color
        image = ax.imshow(np.maximum(m, norm.vmin), norm=norm, cmap=HIC,
                          interpolation="none")
        ax.set_title(title)
        label_chromosomes(ax, maps.chromosome)
    bar = figure.colorbar(image, ax=axes, shrink=0.7, extend="both")
    bar.set_label("Contacts (balanced)")
    bar.outline.set_visible(False)
    save(figure, folder, "maps")


def plot_distance(maps, folder):
    exp = contacts_by_distance(maps.exp, maps)
    sim = contacts_by_distance(maps.sim, maps)
    kb = np.arange(2, len(exp) + 2) * maps.resolution / 1000
    # Very far apart, only one or two chromosomes are long enough
    show = (kb <= BANDS_KB[-1] * 2 / 3) & (exp > 0)

    figure, (top, bottom) = plt.subplots(
        2, 1, figsize=(4, 4.6), sharex=True, height_ratios=(2, 1),
        layout="constrained",
    )
    top.loglog(kb[show], exp[show], color=EXP, label="Experiment")
    top.loglog(kb[show], sim[show], color=SIM, label="Simulation")
    top.set_ylabel("Contacts (balanced)")
    top.legend(frameon=False)

    bottom.axhline(1, color=GREY, lw=0.8)
    bottom.semilogy(kb[show], sim[show] / exp[show], color=INK, base=2)
    bottom.set_ylim(1 / 4, 4)
    bottom.set_yticks([1 / 4, 1 / 2, 1, 2, 4], ["¼", "½", "1", "2", "4"])
    bottom.set_ylabel("Simulation / experiment")
    bottom.set_xlabel("Distance along the chromosome (kb)")
    ticks = [t for t in (10, 20, 50, 100, 200, 500, 1000) if t >= kb[0]]
    bottom.set_xticks(ticks, ticks)
    bottom.minorticks_off()
    for ax in (top, bottom):
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
    save(figure, folder, "distance")


def plot_chromosomes(maps, folder):
    """Ratio for each pair of chromosomes."""
    # in_chromosome[c, bin] = 1 if the bin is on chromosome c
    in_chromosome = np.eye(len(NAMES))[maps.chromosome].T
    sim, exp = (in_chromosome @ m @ in_chromosome.T
                for m in (maps.sim, maps.exp))
    ratio = np.divide(sim, exp, out=np.full_like(sim, np.nan),
                      where=(sim > 0) & (exp > 0))
    # The bar goes from the lowest to the highest ratio (at least 10 % around
    # 1). Same strength of color for 1.5 times too many and 1.5 times too few
    low = min(np.nanmin(ratio), 1 / 1.1)
    high = max(np.nanmax(ratio), 1.1)
    limit = max(high, 1 / low)

    figure, ax = plt.subplots(figsize=(4.6, 3.8), layout="constrained")
    image = ax.imshow(ratio, norm=LogNorm(1 / limit, limit), cmap=BLUE_RED)
    ax.set_xticks(range(len(NAMES)), NAMES, rotation=90)
    ax.set_yticks(range(len(NAMES)), NAMES)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    ax.set_title("Contacts in each pair of chromosomes")
    bar = figure.colorbar(image, shrink=0.8)
    bar.ax.set_ylim(low, high)
    bar.set_ticks([low, 1, high], labels=[f"{low:.2f}", "1", f"{high:.2f}"])
    bar.minorticks_off()
    bar.set_label("Simulation / experiment")
    bar.outline.set_visible(False)
    save(figure, folder, "chromosomes")


# The whole comparison

def describe(sim_path, exp_path, resolution):
    """What is compared, for the top of summary.txt."""
    map_ = cooler.Cooler(f"{sim_path}::resolutions/{resolution}")
    info = map_.info.get("metadata") or {}  # written by `chromattice hic`
    lines = [f"# Simulation: {sim_path}"]
    lines += [f"#   {key}: {value}" for key, value in info.items()]
    n_now = len(list(sim_path.parent.glob("nucleus_*.h5")))
    if n_now and n_now != info.get("nuclei"):
        lines += [f"# WARNING: the folder now has {n_now} nuclei, run "
                  "`chromattice hic` again to use them all"]
    return lines + [f"# Experiment: {exp_path}",
                    f"# Bins: {resolution} bp",
                    f"# Compared: {now()}, {code_version()}"]


def compare(sim_path, exp_path, folder, resolution, plot_format="pdf"):
    """Print the scores, save them with the figures."""
    sim, bins = read_counts(sim_path, resolution)
    exp, exp_bins = read_counts(exp_path, resolution)
    maps = make_maps(sim, bins, exp, exp_bins, resolution)
    ratios, correlations = find_ratios(maps)
    gap = find_gap(ratios)

    contacts = read_contacts(sim_path, resolution)
    noise = {}  # stays empty without the contacts of each nucleus
    if contacts is not None and contacts.shape[0] > 1:
        draws = resample(contacts, bins, exp, exp_bins, resolution)
        with np.errstate(divide="ignore", invalid="ignore"):
            noise = np.log(draws[list(ratios)]).std().to_dict()
        noise |= draws.filter(like="correlation ").std().to_dict()
        noise["gap"] = draws[list(ratios)].apply(find_gap, axis=1).std()
        # A perfect model with as many nuclei: only noise is left
        floor = (draws[list(ratios)] / ratios).apply(find_gap, axis=1).mean()

    lines = describe(sim_path, exp_path, resolution)
    if noise:
        lines += ["# +/-: 1 standard deviation, if other nuclei had been "
                  f"simulated ({len(draws)} draws)", ""]
    else:
        lines += ["# No +/-: run `chromattice hic` again, on 2 nuclei or "
                  "more", ""]
    lines += ["Simulation / experiment (1 = perfect)"]
    for name, value in ratios.items():
        lines += [f"  {name:24s}{value:6.2f}"
                  + (f"  +/- {100 * noise[name]:4.1f} %" if noise else "")
                  + ("  (not in the gap)" if name == NOT_SCORED else "")]
    lines += ["Correlation, Pearson (1 = perfect)"]
    for name, value in correlations.items():
        lines += [f"  {name:24s}{value:6.2f}"
                  + (f"  +/- {noise[f'correlation {name}']:.3f}"
                     if noise else "")]
    # Same gap as `chromattice score`
    lines += ["Gap (0 = perfect, 0.1 = 10 % off)",
              f"  {'this simulation':23s}{gap:7.3f}"
              + (f"  +/- {noise['gap']:.3f}" if noise else "")]
    if noise:
        lines += [f"  {'perfect model':23s}{floor:7.3f}  (only the noise of "
                  f"{contacts.shape[0]} nuclei)"]
    text = "\n".join(lines)
    print(text)

    folder.mkdir(parents=True, exist_ok=True)
    (folder / "summary.txt").write_text(text + "\n")
    set_style(plot_format)
    plot_maps(maps, folder)
    plot_distance(maps, folder)
    plot_chromosomes(maps, folder)
