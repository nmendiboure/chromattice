"""Check that nuclei simulated in parallel are right, and kept."""

import os
import time
from pathlib import Path

import h5py
import pytest
import yaml

from chromattice.records.files import load_config, nucleus_path
from chromattice.records.trace import signature
from chromattice.run.pool import make_pool
from chromattice.run.simulate import simulate, simulate_many

CONFIG = Path(__file__).parents[1] / "configs" / "test.yaml"


@pytest.fixture
def config():
    config = yaml.safe_load(CONFIG.read_text())
    config["warmup"] = {
        "soft_steps": 0, "tighten_steps": 0,
        "rigid_steps": 0, "pivots_per_step": 0}
    config["production"] = {"frames": 2, "steps_per_frame": 100}
    return config


def positions(path):
    with h5py.File(path) as file:
        return file["positions"][:]


def test_parallel_gives_the_same_nuclei(config, tmp_path):
    assert simulate_many(config, 3, tmp_path, workers=2) == []
    for seed in (1, 2, 3):
        alone = tmp_path / "alone.h5"
        simulate(config, seed, alone, verbose=False)
        together = nucleus_path(tmp_path, seed)
        assert (positions(alone) == positions(together)).all()


def test_finished_nuclei_are_kept(config, tmp_path):
    simulate_many(config, 1, tmp_path, workers=1)
    first = nucleus_path(tmp_path, 1)
    date = first.stat().st_mtime_ns
    simulate_many(config, 2, tmp_path, workers=1)
    assert first.stat().st_mtime_ns == date
    assert nucleus_path(tmp_path, 2).exists()
    log = (tmp_path / "batch.log").read_text()
    assert log.count(f"Signature {signature(config)}") == 2
    assert "2 nuclei asked: 1 already done, 1 to simulate" in log
    assert log.endswith("2 nuclei in the folder\n")
    assert load_config(tmp_path / "config.yaml") == config


def test_signature_changes_only_with_the_results(config):
    first = signature(config)
    config = dict(reversed(config.items()))  # another order
    config["bead_bp"] = float(config["bead_bp"])
    assert signature(config) == first
    assert signature(config, "another version") != first
    config["nucleus"]["density"] *= 1.01
    assert signature(config) != first


def test_settings_are_never_mixed(config, tmp_path):
    simulate_many(config, 1, tmp_path, workers=1)
    config["nucleus"]["density"] = 0.05
    with pytest.raises(ValueError, match="other settings"):
        simulate_many(config, 2, tmp_path, workers=1)


def test_wrong_sections_are_refused(config, tmp_path):
    config["telomere"] = config.pop("telomeres")
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match="telomere, telomeres"):
        load_config(path)


def test_one_failure_does_not_stop_the_others(config, tmp_path):
    # A folder in the way: nucleus 1 cannot write its file
    nucleus_path(tmp_path, 1).with_suffix(".part").mkdir()
    assert simulate_many(config, 2, tmp_path, workers=1) == ["nucleus 1"]
    assert nucleus_path(tmp_path, 2).exists()


def test_one_worker_stays_in_this_process():
    """So that a debugger stops at breakpoints."""
    with make_pool(1) as pool:
        assert pool.submit(os.getpid).result() == os.getpid()
        assert list(pool.map(abs, [-1, 2])) == [1, 2]
        with pytest.raises(ZeroDivisionError):
            pool.submit(divmod, 1, 0).result()


def test_ctrl_c_stops_the_jobs():
    start = time.perf_counter()
    with pytest.raises(KeyboardInterrupt), make_pool(2) as pool:
        pool.submit(time.sleep, 60)
        raise KeyboardInterrupt
    assert time.perf_counter() - start < 30
