"""Check the Hi-C map and its comparison with another map."""

import shutil
from pathlib import Path

import cooler
import h5py
import numpy as np
import pytest
import yaml

from chromattice.compare import (
    balance, compare, find_arms, find_ratios, read_maps,
)
from chromattice.hic import make_hic
from chromattice.simulate import simulate_many

CONFIG = Path(__file__).parents[1] / "configs" / "test.yaml"
CONTACT_NM = 100


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    """Two small nuclei and their Hi-C map."""
    folder = tmp_path_factory.mktemp("data")
    config = yaml.safe_load(CONFIG.read_text())
    config["warmup"] = {
        "soft_steps": 0, "tighten_steps": 0,
        "rigid_steps": 1000, "pivots_per_step": 0}
    config["production"] = {"frames": 5, "steps_per_frame": 500}
    simulate_many(config, 2, folder, workers=2)
    make_hic(folder, folder / "hic.mcool", CONTACT_NM, workers=2)
    return folder


def test_contacts_are_the_close_beads(folder):
    """Compare with the simplest method: measure all the distances."""
    expected = 0
    for path in sorted(folder.glob("*.h5")):
        with h5py.File(path) as file:
            positions = file["positions"][:] * file.attrs["nm_per_unit"]
        for xyz in positions:
            d = np.linalg.norm(xyz[:, None] - xyz, axis=2)
            expected += (d <= CONTACT_NM).astype(int)
    np.fill_diagonal(expected, 0)

    map_ = cooler.Cooler(f"{folder}/hic.mcool::resolutions/10000")
    assert (map_.matrix(balance=False)[:] == expected).all()


def test_balance_removes_detection_bias():
    rng = np.random.default_rng(0)
    counts = rng.uniform(1, 10, (50, 50))
    counts += counts.T
    bias = rng.uniform(0.2, 1, 50)
    good = np.ones(50, bool)
    balanced = balance(counts, good)
    np.testing.assert_allclose(balanced.sum(axis=1), 1)
    np.testing.assert_allclose(
        balance(counts * np.outer(bias, bias), good), balanced)


def test_a_map_is_identical_to_itself(folder):
    path = folder / "hic.mcool"
    ratios, correlations = find_ratios(read_maps(path, path, 10_000))
    values = np.array(list(ratios.values()))
    np.testing.assert_allclose(values[np.isfinite(values)], 1)
    np.testing.assert_allclose(list(correlations.values()), 1)


def test_compare_writes_its_results(folder, tmp_path):
    path = folder / "hic.mcool"
    compare(path, path, tmp_path, 10_000)
    for name in ("summary.txt", "maps.pdf", "distance.pdf", "chromosomes.pdf"):
        assert (tmp_path / name).exists()
    summary = (tmp_path / "summary.txt").read_text()
    assert "nuclei: 2\n" in summary
    assert f"contact_nm: {CONTACT_NM}\n" in summary
    assert "WARNING" not in summary


def test_compare_warns_about_an_old_map(folder, tmp_path):
    for path in folder.iterdir():
        if path.is_file():
            shutil.copy(path, tmp_path)
    shutil.copy(folder / "nucleus_0001.h5", tmp_path / "nucleus_0003.h5")
    path = tmp_path / "hic.mcool"
    compare(path, path, tmp_path / "compare", 10_000)
    summary = (tmp_path / "compare" / "summary.txt").read_text()
    assert "WARNING: the folder now has 3 nuclei" in summary


def test_arms_are_split_at_the_centromere_and_the_rdna(folder):
    path = folder / "hic.mcool"
    maps = read_maps(path, path, 10_000)
    arm = find_arms(maps)
    one = maps.chromosome == 0  # centromere of I: 151 kb
    assert set(arm[one & (maps.start <= 140_000)]) == {0}
    assert set(arm[one & (maps.start >= 160_000)]) == {1}
    twelve = maps.chromosome == 11  # centromere 151 kb, rDNA 450-470 kb
    assert set(arm[twelve & (maps.start >= 160_000)
                   & (maps.start < 440_000)]) == {1}
    assert set(arm[twelve & (maps.start >= 470_000)]) == {2}
