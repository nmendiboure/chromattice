"""3D pictures and movies."""

import shutil
from pathlib import Path

import h5py
import imageio_ffmpeg
import numpy as np
import pytest
import yaml
from PIL import Image

from chromattice.cli import main


@pytest.fixture(scope="module")
def nucleus(tmp_path_factory):
    path = tmp_path_factory.mktemp("render") / "nucleus_0001.h5"
    main(["run", "-c", "configs/test.yaml", "-o", str(path)])
    return path


def command(nucleus, **changes):
    """`render`, with a small picture and some settings changed."""
    style = yaml.safe_load(Path("configs/render.yaml").read_text())
    path = nucleus.parent / "render.yaml"
    path.write_text(yaml.safe_dump(style | {"width": 64} | changes))
    return ["render", "-i", str(nucleus), "-c", str(path)]


def test_pictures(nucleus):
    main(command(nucleus))
    main([*command(nucleus, dna="beads", color_by="chromosome"),
          "-f", "0", "--plot-format", "pdf"])
    plots = nucleus.parent / "plots"
    image = np.array(Image.open(plots / "nucleus_0001_3d.png"))
    assert image.shape == (64, 64, 3)
    assert (image[0, 0] == 255).all()  # white around the nucleus
    red, _, blue = image[32, 58].astype(int)  # nucleolus: yellow, on the right
    assert red > blue + 30
    assert (plots / "nucleus_0001_3d.pdf").read_bytes().startswith(b"%PDF")


def test_movie(nucleus):
    main([*command(nucleus), "-f", "all"])
    movie = nucleus.parent / "plots" / "nucleus_0001_3d.mp4"
    n_frames, _ = imageio_ffmpeg.count_frames_and_secs(str(movie))
    assert n_frames > 1


def test_nucleus_without_crescent(nucleus, tmp_path):
    old = tmp_path / nucleus.name
    shutil.copy(nucleus, old)
    with h5py.File(old, "a") as file:
        del file.attrs["chromatin_center_nm"]
    with pytest.raises(SystemExit, match="simulate it again"):
        main(command(old))


def test_mistakes(nucleus):
    with pytest.raises(SystemExit, match="no frame 9999"):
        main([*command(nucleus), "-f", "9999"])
    with pytest.raises(SystemExit, match="should be thread or beads"):
        main(command(nucleus, dna="bead"))
