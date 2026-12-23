"""Simulate small nuclei and check that every saved position is legal."""

from pathlib import Path

import gsd.hoomd
import h5py
import numpy as np
import pytest
import yaml

from chromattice.model.genome import CENTROMERE, RDNA, TELOMERE
from chromattice.records.files import export_gsd
from chromattice.run.simulate import plan_warmup, simulate

CONFIG = Path(__file__).parents[1] / "configs" / "test.yaml"


@pytest.fixture(scope="module")
def config():
    return yaml.safe_load(CONFIG.read_text())


@pytest.fixture(scope="module", params=[1, 2, 3])
def path(request, config, tmp_path_factory):
    path = tmp_path_factory.mktemp("data") / "nucleus.h5"
    simulate(config, request.param, path)
    return path


@pytest.fixture(scope="module")
def nucleus(path):
    """All that is in the file, positions in nm."""
    with h5py.File(path) as file:
        data = {name: file[name][:] for name in file} | dict(file.attrs)
    data["lattice"] = data["positions"].astype(int)
    data["positions"] = data["lattice"] * data["nm_per_unit"]
    return data


def test_all_frames_are_saved(nucleus, config):
    assert len(nucleus["positions"]) == config["production"]["frames"]
    assert (nucleus["positions"][0] != nucleus["positions"][-1]).any()


def test_chains_are_intact(nucleus):
    """Two consecutive beads are neighbours, or on the same site."""
    same = nucleus["chain"][:-1] == nucleus["chain"][1:]
    bonds = np.diff(nucleus["positions"], axis=1)[:, same]
    length = np.linalg.norm(bonds, axis=2) / nucleus["bead_nm"]
    assert (np.isclose(length, 0) | np.isclose(length, 1)).all()


def test_beads_do_not_overlap(nucleus):
    """At most 2 beads per site, and only if they are chain neighbours."""
    chain = nucleus["chain"]
    for xyz in nucleus["lattice"]:
        _, site, count = np.unique(
            xyz, axis=0, return_inverse=True, return_counts=True
        )
        assert count.max() <= 2
        # Sort the beads by site: two beads sharing one come together
        order = np.argsort(site, kind="stable")
        pairs = np.stack([order[:-1], order[1:]])
        a, b = pairs[:, site[pairs[0]] == site[pairs[1]]]
        assert (b - a == 1).all()
        assert (chain[a] == chain[b]).all()


def test_nothing_leaves_the_nucleus(nucleus):
    r = np.linalg.norm(nucleus["positions"], axis=2)
    assert (r <= nucleus["radius_nm"]).all()


def test_only_rdna_in_the_nucleolus(nucleus):
    q = np.linalg.norm(
        (nucleus["positions"] - nucleus["nucleolus_center_nm"])
        / nucleus["nucleolus_axes_nm"], axis=2,
    )
    is_rdna = nucleus["bead_type"] == RDNA
    assert (q[:, ~is_rdna] >= 1).all()
    assert q[:, is_rdna].mean() < 1.1  # at the surface, or inside


def test_centromeres_are_near_the_spb(nucleus, config):
    cen = nucleus["positions"][:, nucleus["bead_type"] == CENTROMERE]
    distance = np.linalg.norm(cen - nucleus["spb_nm"], axis=2)
    target = config["centromeres"]["spb_distance_nm"]
    assert cen.shape[1] == 16
    assert abs(distance.mean() - target) < 50
    assert distance.max() < target + 200


def test_telomeres_are_at_the_edge(nucleus):
    telo = nucleus["positions"][:, nucleus["bead_type"] == TELOMERE]
    r = np.linalg.norm(telo, axis=2) / nucleus["radius_nm"]
    assert telo.shape[1] == 32
    assert r.mean() > 0.9
    assert r.min() > 0.75


def test_loops_are_closed(nucleus):
    start, end = nucleus["loops"].T
    assert len(start) > 0
    vector = nucleus["positions"][:, start] - nucleus["positions"][:, end]
    distance = np.linalg.norm(vector, axis=2) / nucleus["bead_nm"]
    assert distance.mean() < 2


def test_warmup_phases_follow_each_other():
    assert plan_warmup({
        "soft_steps": 2000, "tighten_steps": 4000, "rigid_steps": 5000,
    }) == [(2000, 0), (2000, 0.5), (2000, 1),
           (2000, None), (2000, None), (1000, None)]


def test_overlaps_are_never_saved(config, tmp_path):
    """A nucleus not tightened is refused."""
    config = config | {"warmup": {
        "soft_steps": 2000, "tighten_steps": 0, "rigid_steps": 0,
        "pivots_per_step": 50}}
    path = tmp_path / "nucleus.h5"
    with pytest.raises(RuntimeError, match="still overlap"):
        simulate(config, 1, path)
    assert not path.exists()


def test_seed_decides_everything(config, tmp_path):
    config = config | {
        "warmup": config["warmup"] | {
            "soft_steps": 0, "tighten_steps": 0,
            "rigid_steps": 100},
        "production": {"frames": 2, "steps_per_frame": 100}}
    last = []
    for k, seed in enumerate((1, 1, 2)):
        path = tmp_path / f"{k}.h5"
        simulate(config, seed, path)
        with h5py.File(path) as file:
            last.append(file["positions"][-1])
    assert (last[0] == last[1]).all()
    assert (last[0] != last[2]).any()


def test_gsd_for_ovito(path, nucleus, tmp_path):
    out = tmp_path / "nucleus.gsd"
    export_gsd(path, out)
    n_beads = len(nucleus["chromosome"])
    with gsd.hoomd.open(out) as frames:
        assert len(frames) == len(nucleus["positions"])
        assert frames[-1].particles.N == n_beads + 1  # + the SPB
        n_loops = len(nucleus["loops"])
        assert frames[-1].bonds.N == n_beads - 17 + n_loops  # 17 chains
        np.testing.assert_allclose(
            frames[-1].particles.position[:-1], nucleus["positions"][-1],
            rtol=1e-5,
        )
