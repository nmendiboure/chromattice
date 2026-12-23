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


def test_nucleolus_stays_in_the_nucleus():
    center, axes = np.array([0.55, 0, 0]), np.array([0.82, 0.72, 0.64])
    vertices, triangles = nucleolus_surface(center, axes)
    r = np.linalg.norm(vertices, axis=1)
    ellipsoid = np.linalg.norm((vertices - center) / axes, axis=1)
    # Every vertex is on one of the two surfaces, and outside none
    np.testing.assert_allclose(np.maximum(r / 0.99, ellipsoid), 1)
    assert triangles.min() == 0 and triangles.max() == len(vertices) - 1
