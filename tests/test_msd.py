"""Locus motion and the duration of one step."""

from pathlib import Path

import h5py
import numpy as np
import pytest
import yaml

from chromattice.analysis.msd import (
    fit_step, follow, measure_msd, msd_2d, read_reference,
)
from chromattice.records.files import nucleus_path
from chromattice.run.simulate import simulate

CONFIG = Path(__file__).parents[1] / "configs" / "test.yaml"


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    folder = tmp_path_factory.mktemp("nuclei")
    config = yaml.safe_load(CONFIG.read_text())
    for seed in (1, 2):
        simulate(config, seed, nucleus_path(folder, seed), verbose=False)
    return folder


def test_msd_of_a_straight_walk():
    # 1 um per frame along x: MSD 3D = lag^2, seen in 2D = 2/3 of it
    track = np.zeros((20, 1, 3))
    track[:, 0, 0] = np.arange(20)
    lags = np.array([1, 2, 5])
    assert np.allclose(msd_2d(track, lags)[:, 0], 2 / 3 * lags ** 2)


def test_fit_finds_the_step_duration():
    # Simulation: MSD = 0.002 * steps^0.5. Measure: MSD = 0.02 * t^0.5.
    # They match when 1 step = (0.002 / 0.02)^2 = 0.01 s.
    steps = np.geomspace(1, 1e5, 50)
    msd = 0.002 * steps[:, None] ** 0.5
    time = np.array([0.5, 1, 2, 5, 10])
    step_s = fit_step(steps, msd, time, 0.02 * time ** 0.5,
                      np.zeros(len(time), int))
    assert step_s == pytest.approx(0.01, rel=0.01)


def test_fit_refuses_a_too_short_run():
    steps = np.array([10, 20, 40])
    with pytest.raises(ValueError):
        fit_step(steps, np.ones((3, 1)), np.array([0.5, 10.0]),
                 np.ones(2), [0, 0])


def test_reference_is_readable():
    ref = read_reference()
    assert set(ref.locus) == {"Gr1", "Gr2", "Gr3", "Gr4"}
    assert (ref.msd_um2 > 0).all()
    # MSD grows with time for each locus
    for _, locus in ref.groupby("locus"):
        assert np.all(np.diff(locus.msd_um2) > 0)


def test_restart_starts_from_the_last_frame(folder):
    path = nucleus_path(folder, 1)
    beads = np.array([0, 10, 100])
    track = follow(path, beads, n_steps=50, every=10)
    assert track.shape == (6, 3, 3)
    with h5py.File(path) as file:
        last = file["positions"][-1] * file.attrs["nm_per_unit"] / 1000
    assert np.allclose(track[0], last[beads])
    assert np.any(track[-1] != track[0])  # and the beads move


def test_measure_writes_the_results(folder):
    output = folder / "msd"
    step_s = measure_msd(folder, output, n_nuclei=2, n_steps=4000, every=2,
                         workers=2)
    assert 0 < step_s < 1
    for name in ("msd.csv", "msd.pdf", "summary.txt"):
        assert (output / name).exists()
