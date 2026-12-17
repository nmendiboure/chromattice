"""Search for the best settings: many settings x many nuclei, on a cluster.

A "point" is one set of values of the settings that vary. Point 0 is the
base config itself; points 1, 2, 3... are drawn from a Sobol sequence: like
random draws, but they cover the ranges more evenly. All the points are
simulated with the same nuclei (seeds 1, 2, 3...): two points then differ
by their settings more than by luck.

Each nucleus is saved as by `batch`: point_0012/nucleus_0003.h5. Then
`pack` puts the nuclei of each point in one file, point_0012.tar: a few big
files are much faster to copy than many small ones. `chromattice score`
(score.py) compares the points with a real Hi-C map.
"""

import copy
import os
import tarfile
import tempfile
import time
from concurrent.futures import as_completed
from contextlib import nullcontext
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import qmc

from chromattice.files import nucleus_path
from chromattice.pool import make_pool
from chromattice.simulate import simulate


# Settings of the points

def read_settings(path):
    """Scan settings, with the base config read in."""
    settings = yaml.safe_load(path.read_text())
    settings["base"] = yaml.safe_load(
        (path.parent / settings["base"]).read_text())
    return settings


def to_unit(values, parameters):
    """Values of the settings -> place in their range, from 0 to 1.

    In log scale, each factor counts the same: 1 to 2 as much as 2 to 4.
    """
    u = {}
    for name, (low, high, scale) in parameters.items():
        if scale == "log":
            u[name] = np.log(values[name] / low) / np.log(high / low)
        elif scale == "linear":
            u[name] = (values[name] - low) / (high - low)
        else:
            raise ValueError(f"{name}: scale is linear or log, not {scale}")
    return pd.DataFrame(u)


def from_unit(u, parameters):
    """The reverse of to_unit. u: (points, settings), from 0 to 1."""
    values = {}
    for k, (name, (low, high, scale)) in enumerate(parameters.items()):
        if scale == "log":
            values[name] = low * (high / low) ** u[:, k]
        else:
            values[name] = low + (high - low) * u[:, k]
    return pd.DataFrame(values)


def base_values(base, parameters):
    """Values of the varied settings in the base config: point 0."""
    values = {}
    for key in parameters:
        part = base
        for name in key.split("."):
            part = part[name]
        values[key] = float(part)
    return pd.DataFrame(values, index=[0]).rename_axis("point")


def make_points(settings):
    """Table of the drawn settings, one row per point, from point 1.

    The same seed always gives the same points. Asking for more points
    later adds new ones after them: the first ones stay the same.
    """
    parameters = settings["parameters"]
    sobol = qmc.Sobol(len(parameters), scramble=True, seed=settings["seed"])
    points = from_unit(sobol.random(settings["points"]), parameters)
    points = points.map(lambda v: float(f"{v:.3g}"))  # easier to read
    points.index = range(1, len(points) + 1)
    return points.rename_axis("point")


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


# Folder of the scan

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

    parameters = settings["parameters"]
    try:
        base = base_values(settings["base"], parameters)
    except KeyError as error:
        raise KeyError(f"{error} is not a setting of the base config")
    points = pd.concat([base, make_points(settings)])
    folder.mkdir(parents=True, exist_ok=True)
    write_atomic(saved, yaml.safe_dump(settings, sort_keys=False))
    write_atomic(folder / "points.csv", points.to_csv())
    return points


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


# The whole scan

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
