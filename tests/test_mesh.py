"""The surfaces of the nucleus and nucleolus: right size and place."""

import shutil

import numpy as np
import pytest

from chromattice.plots.mesh import make_sphere, nucleolus_surface


@pytest.mark.skipif(not shutil.which("blender"), reason="needs Blender")
def test_sphere(tmp_path):
    path = tmp_path / "data" / "sphere.obj"
    make_sphere(1000, path)
    lines = path.read_text().splitlines()
    xyz = np.array([line.split()[1:] for line in lines
                    if line.startswith("v ")], float)
    assert len(xyz) == 256 * 127 + 2
    np.testing.assert_allclose(np.linalg.norm(xyz, axis=1), 1000, rtol=1e-5)
    np.testing.assert_allclose(xyz.mean(axis=0), 0, atol=0.01)
    assert [p.name for p in path.parent.iterdir()] == [path.name]  # no .mtl


def test_blender_missing(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError, match="Blender not found"):
        make_sphere(1000, tmp_path / "sphere.obj")


def test_nucleolus_is_closed_by_the_wall_and_the_chromatin():
    center, radius = -0.77, 1.26
    vertices, triangles = nucleolus_surface(center, radius)
    to_wall = 0.99 - np.linalg.norm(vertices, axis=1)
    to_ball = np.linalg.norm(vertices - [center, 0, 0], axis=1) - radius
    # Every vertex is on one of the two surfaces, and outside none
    np.testing.assert_allclose(np.minimum(to_wall, to_ball), 0, atol=1e-9)
    assert triangles.min() == 0 and triangles.max() == len(vertices) - 1
