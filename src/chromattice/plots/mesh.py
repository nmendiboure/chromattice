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


def nucleolus_surface(center, radius, n=128):
    """Nucleolus: the nucleus minus the ball of chromatin, a crescent.

    `center`: of the ball, on the SPB-nucleolus axis (x). The outline is two
    arcs that meet at the edge of the crescent, turned around this axis.
    Return the vertices and the triangles.
    """
    wall = 0.99  # just under the surface of the nucleus
    edge = (wall ** 2 - radius ** 2 + center ** 2) / (2 * center)
    outer = np.linspace(0, np.arccos(edge / wall), n)
    inner = np.linspace(np.arccos((edge - center) / radius), 0, n)
    x = np.concatenate([wall * np.cos(outer),
                        center + radius * np.cos(inner)])
    from_axis = np.concatenate([wall * np.sin(outer), radius * np.sin(inner)])
    around = np.linspace(0, 2 * np.pi, 2 * n)[:, None]
    vertices = np.stack([np.broadcast_to(x, (2 * n, 2 * n)),
                         from_axis * np.cos(around),
                         from_axis * np.sin(around)], axis=-1).reshape(-1, 3)

    i, j = np.meshgrid(np.arange(2 * n - 1), np.arange(2 * n - 1),
                       indexing="ij")
    k = (i * 2 * n + j).ravel()  # each small square = 2 triangles
    below = k + 2 * n
    triangles = np.concatenate([np.stack([k, below, k + 1], axis=1),
                                np.stack([k + 1, below, below + 1], axis=1)])
    return vertices, triangles


def make_nucleolus(center, radius, path):
    """Write the nucleolus. Lengths are in nucleus radii."""
    vertices, triangles = nucleolus_surface(center, radius)
    path.write_text(
        "".join(f"v {x:.5f} {y:.5f} {z:.5f}\n" for x, y, z in vertices)
        + "".join(f"f {i} {j} {k}\n" for i, j, k in triangles + 1))
