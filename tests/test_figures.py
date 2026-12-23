"""Font of the figures, and options to draw them."""

import h5py
import numpy as np
import pytest
from matplotlib import font_manager

from chromattice.cli import main
from chromattice.plots.nucleus import distance_map
from chromattice.plots.style import find_font


def test_font_is_found():
    font = find_font()
    assert font in ("Arial", "Liberation Sans")
    font_manager.findfont(font, fallback_to_default=False)  # or it raises


def test_replacement_without_arial(monkeypatch):
    monkeypatch.setattr(font_manager, "get_font_names", lambda: [])
    assert find_font() == "Liberation Sans"


def test_same_options_in_run_and_batch(tmp_path):
    config = ["-c", "configs/test.yaml"]
    main(["run", *config, "-o", str(tmp_path / "one" / "nucleus_0001.h5"),
          "-g", "--plot-format", "png"])  # a format alone turns the plot on
    main(["batch", *config, "-n", "2", "-w", "1", "-o", str(tmp_path / "many"),
          "-p", "1", "-g"])
    names = [{p.name for p in (tmp_path / d).rglob("*") if p.is_file()}
             for d in ("one", "many")]
    assert names[0] == {"nucleus_0001.h5", "nucleus_0001.gsd",
                        "nucleus_0001.png"}
    # 2 nuclei, 2 GSD, 1 figure, config.yaml, batch.log
    assert len(names[1]) == 7
    assert sum(name.endswith(".pdf") for name in names[1]) == 1


def test_mesh_fails_before_the_simulation(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))  # no Blender here
    with pytest.raises(SystemExit, match="Blender not found"):
        main(["run", "-c", "configs/test.yaml", "-m",
              "-o", str(tmp_path / "nucleus_0001.h5")])
    assert not list(tmp_path.glob("nucleus*"))


def test_distance_map(tmp_path):
    path = tmp_path / "nucleus_0001.h5"
    with h5py.File(path, "w") as file:
        # 2 frames, bins of 10 kb: beads 0-1, bead 2, bead 3 (chromosome II)
        x = np.array([[0, 1, 3, 7], [0, 1, 5, 7]])
        file["positions"] = np.stack([x, 0 * x, 0 * x], axis=2)
        file["chromosome"] = [0, 0, 0, 1]
        file["start_bp"] = [0, 5000, 10000, 10000]
        file.attrs["nm_per_unit"] = 10
    distance, chromosome = distance_map(path)
    assert list(chromosome) == [0, 0, 1]
    np.testing.assert_allclose(distance, [[0, 40, 70], [40, 0, 30],
                                          [70, 30, 0]])
