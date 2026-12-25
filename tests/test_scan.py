"""Check the search for the best settings."""

import argparse
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from chromattice.analysis.bootstrap import add_up
from chromattice.analysis.hic import make_hic
from chromattice.analysis.score import measure, read_point, score_scan
from chromattice.cli import read_contact, read_viewpoint
from chromattice.run.scan import (
    base_values, make_points, pack_scan, point_config, prepare_folder,
    read_settings, run_scan,
)
from chromattice.run.simulate import simulate_many

CONFIG = Path(__file__).parents[1] / "configs" / "test.yaml"
CONTACT_BEADS = 2.1


@pytest.fixture
def settings_path(tmp_path):
    """A tiny scan: base + 4 points, x 3 nuclei, very short runs."""
    base = yaml.safe_load(CONFIG.read_text())
    base["warmup"] = {
        "soft_steps": 0, "tighten_steps": 0,
        "rigid_steps": 0, "pivots_per_step": 0}
    base["production"] = {"frames": 2, "steps_per_frame": 100}
    (tmp_path / "base.yaml").write_text(yaml.safe_dump(base))
    settings = {
        "base": "base.yaml", "seed": 1, "points": 4, "nuclei": 3,
        "parameters": {
            "telomeres.attraction_kt": [0.5, 1.5, "linear"],
            "loops.cohesins_per_mb": [10, 40, "log"],
        },
    }
    path = tmp_path / "scan.yaml"
    path.write_text(yaml.safe_dump(settings))
    return path


def test_points_cover_the_ranges():
    settings = {"seed": 3, "points": 64, "parameters": {
        "a": [1, 2, "linear"], "b": [10, 1000, "log"]}}
    points = make_points(settings)
    assert points.a.between(1, 2).all()
    assert points.b.between(10, 1000).all()
    # log: as many points below 100 as above
    assert abs((points.b < 100).sum() - 32) <= 2
    assert make_points(settings).equals(points)  # same seed, same points


def test_more_points_keep_the_first_ones():
    settings = {"seed": 3, "points": 8, "parameters": {"a": [1, 2, "log"]}}
    first = make_points(settings)
    settings["points"] = 16
    assert make_points(settings).iloc[:8].equals(first)


def test_point_0_is_the_base_config(settings_path, tmp_path):
    settings = read_settings(settings_path)
    points = prepare_folder(settings, tmp_path / "out")
    assert list(points.index) == [0, 1, 2, 3, 4]
    assert points.loc[0, "telomeres.attraction_kt"] == (
        settings["base"]["telomeres"]["attraction_kt"])
    assert points.loc[0, "loops.cohesins_per_mb"] == (
        settings["base"]["loops"]["cohesins_per_mb"])


def test_viewpoint_is_read_from_text():
    assert read_viewpoint("V:116167") == (4, 116_167)
    with pytest.raises(ValueError):
        read_viewpoint("chr5:116167")


def test_contact_distance_is_in_beads():
    assert read_contact("1.55") == 1.55
    with pytest.raises(argparse.ArgumentTypeError, match="not in nm"):
        read_contact("60")


def test_point_config_changes_only_its_settings():
    base = yaml.safe_load(CONFIG.read_text())
    config = point_config(base, {"loops.spring_kt": 2})
    assert config["loops"]["spring_kt"] == 2
    assert base["loops"]["spring_kt"] != 2  # not touched
    with pytest.raises(ValueError, match="not a setting"):
        base_values(base, {"loops.spring": [1, 2, "log"]})


def test_shards_share_the_work(settings_path, tmp_path):
    folder = tmp_path / "out"
    assert run_scan(settings_path, folder, 0, 2, workers=2) == []
    done = sorted(folder.glob("point_*/*.h5"))
    assert len(done) == 8  # 15 tasks: 8 + 7
    date = done[0].stat().st_mtime_ns
    assert run_scan(settings_path, folder, 1, 2, workers=2) == []
    assert len(list(folder.glob("point_*/*.h5"))) == 15
    assert done[0].stat().st_mtime_ns == date  # kept, not redone


def test_added_nuclei_are_shared_too(settings_path, tmp_path):
    folder = tmp_path / "out"
    settings = yaml.safe_load(settings_path.read_text())
    for nuclei, shard, n_shards, expected in (
            (2, 0, 1, 10),   # 5 points x 2 nuclei
            (4, 0, 2, 15),   # 10 more: half for each shard
            (4, 1, 2, 20)):
        settings["nuclei"] = nuclei
        settings_path.write_text(yaml.safe_dump(settings))
        assert run_scan(settings_path, folder, shard, n_shards, 2) == []
        assert len(list(folder.glob("point_*/*.h5"))) == expected


def test_packed_nuclei_are_kept(settings_path, tmp_path):
    folder = tmp_path / "out"
    run_scan(settings_path, folder, 0, 2, workers=2)
    pack_scan(folder)
    assert not list(folder.glob("point_*/"))  # folders emptied
    with tarfile.open(folder / "point_0000.tar") as tar:
        assert tar.getnames() == ["point_0000/nucleus_0001.h5",
                                  "point_0000/nucleus_0003.h5"]
    # The nuclei in the tars are not done again
    run_scan(settings_path, folder, 0, 1, workers=2)
    assert len(list(folder.glob("point_*/*.h5"))) == 15 - 8
    pack_scan(folder)
    with tarfile.open(folder / "point_0000.tar") as tar:
        assert len(tar.getnames()) == 3


def test_settings_are_never_mixed(settings_path, tmp_path):
    folder = tmp_path / "out"
    run_scan(settings_path, folder, 0, 4, workers=1)
    settings = yaml.safe_load(settings_path.read_text())
    settings["seed"] = 2
    settings_path.write_text(yaml.safe_dump(settings))
    with pytest.raises(ValueError, match="another seed"):
        run_scan(settings_path, folder, 0, 4, workers=1)


def test_a_point_matches_its_own_map(settings_path, tmp_path):
    """Simulated again with `batch`, a point gives the same contacts."""
    folder = tmp_path / "out"
    run_scan(settings_path, folder, 0, 1, workers=2)
    settings = yaml.safe_load(settings_path.read_text())
    base = yaml.safe_load((tmp_path / "base.yaml").read_text())
    values = make_points(settings).loc[2]
    nuclei = tmp_path / "nuclei"
    simulate_many(point_config(base, values), 3, nuclei, workers=2)
    make_hic(nuclei, nuclei / "hic.mcool", CONTACT_BEADS, workers=2)

    pack_scan(folder)  # read from the tar from now on
    contacts = read_point(folder, 2, CONTACT_BEADS, 10_000)
    assert contacts.shape[0] == 3
    ratios = measure(add_up(contacts), str(nuclei / "hic.mcool"), 10_000,
                     viewpoint=(4, 116_167))
    # Seen from a place: same peaks (correlation 1), right share of each
    # chromosome (gap 0)
    assert ratios.pop("viewpoint correlation") == pytest.approx(1)
    gap = ratios.pop("viewpoint chromosome gap")
    assert gap == pytest.approx(0, abs=1e-9)
    values = np.array(list(ratios.values()))
    np.testing.assert_allclose(values[np.isfinite(values)], 1)

    output = tmp_path / "score_2.1"
    table = score_scan(folder, output, nuclei / "hic.mcool", workers=2,
                       contact_beads=CONTACT_BEADS, resolution=10_000,
                       viewpoint=(4, 116_167))
    assert len(table) == 5
    for name in ("scores.csv", "noise.csv", "summary.txt",
                 "best_scanned.yaml", "ratios.pdf", "settings.pdf"):
        assert (output / name).exists()
    assert (table["+/-"] > 0).any()  # a draw without contacts gives no noise
    # The rDNA ratio is in the table, but does not count in the gaps
    assert "across the rDNA" in table
    noise = pd.read_csv(output / "noise.csv", index_col="ratio")
    assert "across the rDNA" not in noise.index
