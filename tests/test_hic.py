"""Check the Hi-C map and its comparison with another map."""

import shutil
from pathlib import Path

import cooler
import h5py
import numpy as np
import pytest
import yaml

from chromattice.analysis.bootstrap import add_up
from chromattice.analysis.compare import (
    balance, compare, find_arms, find_ratios, make_maps, read_contacts,
    read_counts,
)
from chromattice.analysis.hic import (
    count_contacts, count_layers, find_contacts, make_hic,
)
from chromattice.model.lattice import BEAD, Lattice
from chromattice.run.simulate import simulate_many

CONFIG = Path(__file__).parents[1] / "configs" / "test.yaml"
CONTACT_BEADS = 2.1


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
    make_hic(folder, folder / "hic.mcool", CONTACT_BEADS, workers=2)
    return folder


def test_contacts_are_the_close_beads(folder):
    """Compare with the simplest method: measure all the distances."""
    expected = 0
    for path in sorted(folder.glob("nucleus_*.h5")):
        with h5py.File(path) as file:
            positions = file["positions"][:] / BEAD
        for xyz in positions:
            d = np.linalg.norm(xyz[:, None] - xyz, axis=2)
            expected += (d <= CONTACT_BEADS).astype(int)
    np.fill_diagonal(expected, 0)

    map_ = cooler.Cooler(f"{folder}/hic.mcool::resolutions/10000")
    assert (map_.matrix(balance=False)[:] == expected).all()


@pytest.mark.parametrize("contact_beads, layers, sites", [
    (1, 1, 12), (1.2, 1, 12), (1.55, 2, 18), (1.85, 3, 42), (2, 4, 54),
    (2.1, 4, 54)])
def test_layers_of_neighbours(contact_beads, layers, sites):
    """The numbers of docs/scoring.md, on a full grid."""
    xyz = Lattice(4).xyz
    xyz = xyz[(xyz.sum(axis=1) % 2 == 0) & (np.abs(xyz) <= 4).all(axis=1)]
    center = np.flatnonzero((xyz == 0).all(axis=1))[0]
    pairs, _ = find_contacts(xyz[None], contact_beads)
    ends = np.concatenate(np.divmod(pairs, len(xyz)))
    assert (ends == center).sum() == sites
    assert count_layers(contact_beads) == layers


def test_contacts_do_not_depend_on_the_bead_size(folder, tmp_path):
    """Same places on the grid, wider beads: same contacts."""
    path = folder / "nucleus_0001.h5"
    wider = shutil.copy(path, tmp_path)
    with h5py.File(wider, "a") as file:
        for name in ("bead_nm", "nm_per_unit"):
            file.attrs[name] *= 1.2
    for a, b in zip(count_contacts(path, 1.55), count_contacts(wider, 1.55)):
        np.testing.assert_array_equal(a, b)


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
    counts = read_counts(path, 10_000)
    ratios, correlations = find_ratios(make_maps(*counts, *counts, 10_000))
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
    assert f"contact_beads: {CONTACT_BEADS}\n" in summary
    assert "WARNING" not in summary
    assert "+/-" in summary and "perfect model" in summary


def test_added_nuclei_are_counted_once(folder, tmp_path, capsys):
    """Same map in two times (1 nucleus, then 2) as all at once."""
    path = tmp_path / "hic.mcool"
    for seed in (1, 2):
        shutil.copy(folder / f"nucleus_000{seed}.h5", tmp_path)
        make_hic(tmp_path, path, CONTACT_BEADS, workers=1)
    assert "1 nuclei already counted, 1 to count" in capsys.readouterr().out
    at_once, bins = read_counts(folder / "hic.mcool", 10_000)
    assert (read_counts(path, 10_000)[0] == at_once).all()
    # Nucleus by nucleus, they add up to the map
    assert (add_up(read_contacts(path, 10_000)) == at_once).all()
    # Another contact distance: nothing is kept
    make_hic(tmp_path, path, 1.2, workers=1)
    assert "0 nuclei already counted" in capsys.readouterr().out


def test_no_noise_from_another_map(folder, tmp_path):
    """The contacts of each nucleus must come from the same `hic`."""
    shutil.copy(folder / "hic.mcool", tmp_path)
    path = tmp_path / "hic.mcool"
    assert read_contacts(path, 10_000) is None
    with h5py.File(tmp_path / "hic_nuclei.h5", "w") as file:
        file.attrs["made"] = "another day"
    assert read_contacts(path, 10_000) is None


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
    counts = read_counts(path, 10_000)
    maps = make_maps(*counts, *counts, 10_000)
    arm = find_arms(maps)
    one = maps.chromosome == 0  # centromere of I: 151 kb
    assert set(arm[one & (maps.start <= 140_000)]) == {0}
    assert set(arm[one & (maps.start >= 160_000)]) == {1}
    twelve = maps.chromosome == 11  # centromere 151 kb, rDNA 450-470 kb
    assert set(arm[twelve & (maps.start >= 160_000)
                   & (maps.start < 440_000)]) == {1}
    assert set(arm[twelve & (maps.start >= 470_000)]) == {2}
