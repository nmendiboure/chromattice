"""Surfaces, in .obj files: the nucleus for OVITO, the nucleolus for `render`.

The sphere of the nucleus is made by Blender, the nucleolus here.
"""

import subprocess

import numpy as np

# Run by the Python of Blender: bpy cannot be installed in ours (3.14)
BLENDER_SCRIPT = """
import sys
import bpy

radius, path = sys.argv[sys.argv.index("--") + 1:]
bpy.ops.object.select_all(action="SELECT")
bpy.ops.object.delete(use_global=False)
bpy.ops.mesh.primitive_uv_sphere_add(
    segments=256, ring_count=128, radius=float(radius), location=(0, 0, 0),
)
bpy.ops.wm.obj_export(filepath=path, export_materials=False)
"""


def make_sphere(radius_nm, path):
    """Write a sphere around (0, 0, 0), in nm like the GSD files."""
    path.parent.mkdir(parents=True, exist_ok=True)
    command = [
        "blender", "--background", "--factory-startup",
        "--python-exit-code", "1", "--python-expr", BLENDER_SCRIPT,
        "--", str(radius_nm), str(path.resolve()),
    ]
    try:
        result = subprocess.run(command, capture_output=True, text=True)
    except FileNotFoundError:
        raise RuntimeError(
            "Blender not found: install it, `blender` must be in the PATH"
        ) from None
    if result.returncode != 0:
        raise RuntimeError(f"Blender failed:\n{result.stdout}{result.stderr}")


def nucleolus_surface(center, axes, n=128):
    """Nucleolus: the ellipsoid of the model, cut by the nuclear envelope.

    Seen from a point inside both, the surface is, in each direction, the
    closest of the two. Return the vertices and the triangles.
    """
    inside = 0.8 * center
    polar, around = np.meshgrid(np.linspace(0, np.pi, n),
                                np.linspace(0, 2 * np.pi, 2 * n),
                                indexing="ij")
    direction = np.stack([np.cos(polar), np.sin(polar) * np.cos(around),
                          np.sin(polar) * np.sin(around)], -1).reshape(-1, 3)

    def distance(middle, axes):
        """From `inside` to this ellipsoid: a t^2 + 2 b t + c = 0."""
        d, o = direction / axes, (inside - middle) / axes
        a, b, c = (d * d).sum(axis=1), d @ o, o @ o - 1
        return (-b + np.sqrt(b * b - a * c)) / a

    # 0.99: just under the envelope
    reach = np.minimum(distance(center, axes), distance(np.zeros(3), 0.99))
    i, j = np.meshgrid(np.arange(n - 1), np.arange(2 * n - 1), indexing="ij")
    k = (i * 2 * n + j).ravel()  # each small square = 2 triangles
    below = k + 2 * n
    triangles = np.concatenate([np.stack([k, below, k + 1], axis=1),
                                np.stack([k + 1, below, below + 1], axis=1)])
    return inside + reach[:, None] * direction, triangles


def make_nucleolus(center, axes, path):
    """Write the nucleolus. Lengths are in nucleus radii."""
    vertices, triangles = nucleolus_surface(center, axes)
    path.write_text(
        "".join(f"v {x:.5f} {y:.5f} {z:.5f}\n" for x, y, z in vertices)
        + "".join(f"f {i} {j} {k}\n" for i, j, k in triangles + 1))
