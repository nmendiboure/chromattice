"""Search for the best settings: many settings x many nuclei, on a cluster.

The settings to try ("points") are drawn from a Sobol sequence: like random
draws, but they cover the space more evenly. All the points are simulated
with the same nuclei (seeds 1, 2, 3...): two points then differ by their
settings more than by luck.

Each nucleus is saved as by `batch`: point_0012/nucleus_0003.h5. Then
`pack` puts the nuclei of each point in one file, point_0012.tar: a few big
files are much faster to copy than many small ones.
"""

import copy
import os
import tarfile
import tempfile
import time
from concurrent.futures import as_completed
from contextlib import nullcontext
from functools import cache
from itertools import repeat
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import yaml
from scipy.stats import qmc

from chromattice import compare
from chromattice.files import nucleus_path
from chromattice.genome import CHROMOSOMES
from chromattice.hic import find_contacts
from chromattice.pool import make_pool
from chromattice.simulate import simulate

# Below this noise, a ratio is "good enough": 0.05 = 5 % off
NOISE_FLOOR = 0.05


def read_settings(path):
    """Scan settings, with the base config read in."""
    settings = yaml.safe_load(path.read_text())
    settings["base"] = yaml.safe_load(
        (path.parent / settings["base"]).read_text())
    return settings


def make_points(settings):
    """Table of the settings to try, one row per point.

    The same seed always gives the same points. Asking for more points
    later adds new ones after them: the first ones stay the same.
    """
    parameters = settings["parameters"]
    sobol = qmc.Sobol(len(parameters), scramble=True, seed=settings["seed"])
    u = sobol.random(settings["points"])  # between 0 and 1
    table = {}
    for k, (name, (low, high, scale)) in enumerate(parameters.items()):
        if scale == "log":
            # Each factor counts the same: 1 to 2 as much as 2 to 4
            values = low * (high / low) ** u[:, k]
        elif scale == "linear":
            values = low + (high - low) * u[:, k]
        else:
            raise ValueError(f"{name}: scale is linear or log, not {scale}")
        table[name] = [float(f"{v:.3g}") for v in values]  # easier to read
    return pd.DataFrame(table).rename_axis("point")


def point_config(base, values):
    """The base config, with the values of one point."""
    config = copy.deepcopy(base)
    for key, value in values.items():
        *path, last = key.split(".")  # "loops.spring_kt": section, name
        part = config
        for name in path:
            part = part[name]
        if last not in part:
            raise KeyError(f"{key} is not a setting of the base config")
        part[last] = float(value)
    return config


def write_atomic(path, text):
    """Several nodes may write the same file at once: never half of it."""
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
        f.write(text)
    os.replace(f.name, path)


def prepare_folder(settings, folder):
    """Save the settings and the points in the folder, or check them."""
    saved = folder / "scan.yaml"
    if saved.exists():
        old = yaml.safe_load(saved.read_text())
        # More points or more nuclei can be added later, nothing else
        for key in settings.keys() | old.keys():
            if key in ("points", "nuclei"):
                continue
            if settings.get(key) != old.get(key):
                raise ValueError(f"{folder} was made with another {key}: "
                                 "use another folder")

    points = make_points(settings)
    point_config(settings["base"], points.iloc[0])  # check the names
    folder.mkdir(parents=True, exist_ok=True)
    write_atomic(saved, yaml.safe_dump(settings, sort_keys=False))
    write_atomic(folder / "points.csv", points.to_csv())
    return points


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


def point_folder(folder, point):
    return folder / f"point_{point:04d}"


def seed_of(name):
    """'point_0012/nucleus_0003.h5' -> 3"""
    return int(Path(name).stem.removeprefix("nucleus_"))


def open_tar(folder, point):
    """The tar of this point, or nothing if not packed yet."""
    path = point_folder(folder, point).with_suffix(".tar")
    return tarfile.open(path) if path.exists() else nullcontext()


def find_nuclei(folder, point, tar):
    """Nuclei of this point, in its tar and in its folder: {seed: file}."""
    nuclei = {}
    if tar:
        nuclei = {seed_of(member.name): member
                  for member in tar.getmembers() if member.isfile()}
    for path in point_folder(folder, point).glob("nucleus_*.h5"):
        nuclei[seed_of(path.name)] = path  # newer than the tar
    return nuclei


def run_scan(settings_path, folder, shard, n_shards, workers):
    """Simulate this shard's part of the scan. Return the failed tasks.

    Task = one point x one nucleus. Finished tasks are kept: to resume,
    just run it again.
    """
    settings = read_settings(settings_path)
    points = prepare_folder(settings, folder)
    # Nucleus by nucleus: if a run stops, all the points still have the
    # same nuclei, and can be compared. Shard 0 does the first nuclei of
    # all the points, shard 1 the next ones...
    tasks = [(point, seed) for seed in range(1, settings["nuclei"] + 1)
             for point in points.index]
    tasks = tasks[len(tasks) * shard // n_shards:
                  len(tasks) * (shard + 1) // n_shards]
    done = set()
    for point in points.index:
        with open_tar(folder, point) as tar:
            done |= {(point, seed) for seed in find_nuclei(folder, point, tar)}
    todo = [task for task in tasks if task not in done]
    print(f"Shard {shard} of {n_shards}: {len(tasks)} tasks "
          f"({len(points)} points x {settings['nuclei']} nuclei in all), "
          f"{len(tasks) - len(todo)} already done, {workers} at a time",
          flush=True)

    failed = []
    start = time.perf_counter()
    with make_pool(workers) as pool:
        jobs = {}
        for point, seed in todo:
            path = nucleus_path(point_folder(folder, point), seed)
            config = point_config(settings["base"], points.loc[point])
            job = pool.submit(simulate, config, seed, path, verbose=False)
            jobs[job] = (point, seed)
        try:
            for done, job in enumerate(as_completed(jobs), 1):
                (point, seed), error = jobs[job], job.exception()
                minutes = (time.perf_counter() - start) / 60
                print(f"  {done}/{len(todo)}  point {point} nucleus {seed}: "
                      f"{error or 'done'}  ({minutes:.0f} min, "
                      f"{minutes * min(workers, len(todo)) / done:.1f} "
                      "min per nucleus)", flush=True)
                if error:
                    failed.append((point, seed))
        except KeyboardInterrupt:
            pool.terminate_workers()
            raise
    return failed


def pack_scan(folder):
    """Put the nuclei of each point in one tar, not compressed (the .h5
    already are). Nuclei already in the tar are kept."""
    points = sorted(path for path in folder.glob("point_*") if path.is_dir())
    for k, path in enumerate(points, 1):
        new = sorted(path.glob("nucleus_*.h5"))
        if not new:
            continue
        tar = path.with_suffix(".tar")
        unfinished = path.with_suffix(".part")
        names = {f"{path.name}/{h5.name}" for h5 in new}
        with tarfile.open(unfinished, "w") as out:
            if tar.exists():
                with tarfile.open(tar) as old:
                    for member in old.getmembers():
                        if member.name not in names:
                            out.addfile(member, old.extractfile(member))
            for h5 in new:
                out.add(h5, arcname=f"{path.name}/{h5.name}")
        unfinished.rename(tar)
        for h5 in new:
            h5.unlink()
        if not any(path.iterdir()):  # a nucleus still running stays
            path.rmdir()
        print(f"  {k}/{len(points)}  {tar.name}: {len(new)} nuclei added",
              flush=True)


# Scores

@cache
def read_experiment(path, resolution):
    return compare.read_counts(path, resolution)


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


def measure(sim, experiment, resolution, viewpoint=None):
    """Ratios simulation / experiment of this map, and correlations.

    sim: contacts of the nuclei, from read_contacts.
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
    """Ratios of one point, and how much they differ between two halves."""
    sim_odd, sim_even, n = read_point(folder, point, contact_nm, resolution)
    if n < 2:
        return {"nuclei": n}, {}
    ratios = measure(sim_odd + sim_even, experiment, resolution, viewpoint)
    odd = measure(sim_odd, experiment, resolution)
    even = measure(sim_even, experiment, resolution)
    with np.errstate(divide="ignore", invalid="ignore"):
        gap = {name: np.log(odd[name] / even[name]) for name in odd
               if not name.startswith("correlation")}
    return {"nuclei": n} | ratios, gap


def read_viewpoint(text):
    """'V:116167' -> (4, 116167): chromosome counted from 0, bp."""
    name, bp = text.split(":")
    if name not in CHROMOSOMES:
        raise ValueError(f"{name}: chromosomes are {', '.join(CHROMOSOMES)}")
    return list(CHROMOSOMES).index(name), int(bp)


def score_scan(folder, experiment, workers, contact_nm=60,
               resolution=10_000, viewpoint=None):
    """Score every point of a scan, best first. Save it as scores.csv."""
    points = pd.read_csv(folder / "points.csv", index_col="point")
    print(f"Scoring {len(points)} points: contacts closer than "
          f"{contact_nm} nm, bins of {resolution} bp", flush=True)
    with make_pool(workers) as pool:
        results = list(pool.map(score_point, repeat(folder), points.index,
                                repeat(str(experiment)), repeat(contact_nm),
                                repeat(resolution), repeat(viewpoint)))
    table = points.join(pd.DataFrame([r for r, _ in results],
                                     index=points.index))
    gaps = pd.DataFrame([g for _, g in results], index=points.index)
    if gaps.empty:
        raise ValueError(f"No point of {folder} has 2 nuclei yet")
    names = list(gaps.columns)  # the 10 ratios

    # Noise of a ratio, from the difference between two halves of the
    # nuclei, over all the points: halves have twice the variance of the
    # whole, their difference 4 times. In log: 0.05 = 5 %.
    # (A ratio of 0, without any contact, is left out.)
    noise = np.sqrt((gaps[np.isfinite(gaps)] ** 2).mean()) / 2
    with np.errstate(divide="ignore"):
        log_ratio = np.log(table[names]).abs()
    # Mean distance to 1, in log (0 = perfect, 0.1 = 10 % off)...
    table["gap"] = log_ratio.mean(axis=1, skipna=False)
    # ... and the same where noisy ratios count less
    weight = 1 / (noise ** 2 + NOISE_FLOOR ** 2)
    table["gap_weighted"] = ((log_ratio * weight).sum(axis=1, skipna=False)
                             / weight.sum())
    table = table.sort_values("gap_weighted")
    table.to_csv(folder / "scores.csv", float_format="%.4g")

    print("Noise of each ratio with these nuclei (log, 0.05 = 5 %):")
    for name in names:
        print(f"  {name:24s}{noise[name]:6.3f}")
    print("Best points (gap: 0 = perfect, 0.1 = 10 % off):")
    columns = ["nuclei", "gap", "gap_weighted"]
    if viewpoint:
        columns += ["viewpoint correlation", "viewpoint chromosome gap"]
    print(table[columns].head(10).to_string(float_format="%.3f"))
