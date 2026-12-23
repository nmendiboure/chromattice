"""3D picture or movie of a nucleus, for a paper or a talk.

Its look is in configs/render.yaml. Ray tracing by Mitsuba, installed with
`uv sync --extra render`. Lengths are in nucleus radii: the nucleus is a
sphere of radius 1.
"""

import tempfile
from pathlib import Path

import h5py
import numpy as np
from matplotlib.colors import hsv_to_rgb, to_rgb
from PIL import Image

from chromattice.model.genome import CHROMOSOMES, TYPE_NAMES
from chromattice.plots.mesh import make_nucleolus


# Materials and shapes, as Mitsuba wants them

def color(value):
    """'#rrggbb' or (r, g, b), as seen on a screen -> amount of light."""
    c = np.array(to_rgb(value))
    linear = np.where(c > 0.04045, ((c + 0.055) / 1.055) ** 2.4, c / 12.92)
    return {"type": "rgb", "value": linear.tolist()}


def solid(value):
    return {"type": "plastic", "diffuse_reflectance": color(value)}


def see_through(value, opacity):
    return {"type": "mask", "opacity": opacity, "bsdf": {
        "type": "twosided",
        "bsdf": {"type": "diffuse", "reflectance": color(value)}}}


def ball(center, diameter, material):
    return {"type": "sphere", "center": np.asarray(center, float).tolist(),
            "radius": float(diameter) / 2, "bsdf": material}


def add_chains(scene, xyz, bead_type, chromosome, chain, bead, style):
    """The chromosomes: a ball per bead, and tubes between for a thread."""
    for name in TYPE_NAMES:
        scene[name] = solid(style["colors"][name])
    for c in range(len(CHROMOSOMES)):
        # Golden ratio: two chromosomes that follow each other never look alike
        hue = c * 0.618 % 1
        scene[f"chromosome{c}"] = solid(
            hsv_to_rgb([hue, 0.55 + 0.2 * (c % 2), 0.95 - 0.2 * (c % 3 == 2)]))

    thread = style["dna"] == "thread"
    for i, here in enumerate(xyz):
        name = TYPE_NAMES[bead_type[i]]
        size, material = style["sizes"][name], name
        if name in ("dna", "rdna"):
            if thread:
                size = style["thread_size"]
            if style["color_by"] == "chromosome":
                material = f"chromosome{chromosome[i]}"
        material = {"type": "ref", "id": material}
        scene[f"bead{i}"] = ball(here, size * bead, material)
        # Two neighbours may share a site: no tube then
        if (thread and i + 1 < len(xyz) and chain[i] == chain[i + 1]
                and (here != xyz[i + 1]).any()):
            scene[f"tube{i}"] = {
                "type": "cylinder", "p0": here.tolist(),
                "p1": xyz[i + 1].tolist(),
                "radius": style["thread_size"] * bead / 2, "bsdf": material}


def draw(path, frame, style, rays, workers):
    """Picture of one frame: (width, width, 3), 0 to 255."""
    for name, choices in (("dna", ("thread", "beads")),
                          ("color_by", ("type", "chromosome"))):
        if style[name] not in choices:
            raise ValueError(f"{name}: {style[name]}, "
                             f"should be {' or '.join(choices)}")
    try:
        import drjit
        import mitsuba as mi
    except ImportError:
        raise RuntimeError("Mitsuba not found: run "
                           "`uv sync --extra render`") from None
    mi.set_variant("scalar_rgb")
    mi.set_log_level(mi.LogLevel.Error)
    drjit.set_thread_count(workers)
    from mitsuba import ScalarTransform4f as Transform

    with h5py.File(path) as file:
        n_frames = len(file["positions"])
        if not -n_frames <= frame < n_frames:
            raise ValueError(f"no frame {frame}: this nucleus has {n_frames}, "
                             "numbered from 0")
        radius = file.attrs["radius_nm"]
        xyz = file["positions"][frame] * file.attrs["nm_per_unit"] / radius
        beads = [file[name][:]
                 for name in ("bead_type", "chromosome", "chain")]
        bead, spb, center, axes = (
            file.attrs[name] / radius for name in
            ("bead_nm", "spb_nm", "nucleolus_center_nm", "nucleolus_axes_nm"))

    # At azimuth 0: SPB on the left, nucleolus on the right
    a, e = np.radians([style["view"]["azimuth"],
                       style["view"]["elevation"]])
    eye = 4 * np.array([np.sin(a) * np.cos(e), np.sin(e),
                        np.cos(a) * np.cos(e)])
    # The lamp turns with the eye: same light from everywhere
    right = np.array([np.cos(a), 0, -np.sin(a)])
    lamp = 1.3 * eye - 3 * right + np.array([0, 4, 0])

    def look_from(place):
        return Transform().look_at(origin=place.tolist(), target=[0, 0, 0],
                                   up=[0, 1, 0])

    width, colors, opacity = style["width"], style["colors"], style["opacity"]
    scene = {
        "type": "scene",
        "integrator": {"type": "path", "max_depth": 16,
                       "hide_emitters": True},
        "camera": {
            "type": "orthographic",
            "to_world": look_from(eye) @ Transform().scale(1.05),
            "film": {"type": "hdrfilm", "width": width, "height": width,
                     "pixel_format": "rgba"},
            "sampler": {"type": "independent", "sample_count": rays}},
        "sky": {"type": "constant",
                "radiance": {"type": "rgb", "value": 0.8}},
        "lamp": {"type": "rectangle",
                 "to_world": look_from(lamp) @ Transform().scale(1.6),
                 "emitter": {"type": "area",
                             "radiance": {"type": "rgb", "value": 9.0}}},
        "nucleus": ball([0, 0, 0], 2,
                        see_through(colors["nucleus"], opacity["nucleus"])),
        "spb": ball(spb, style["sizes"]["spb"] * bead, solid(colors["spb"])),
    }
    add_chains(scene, xyz, *beads, bead, style)
    with tempfile.TemporaryDirectory() as folder:
        mesh = Path(folder, "nucleolus.obj")
        make_nucleolus(center, axes, mesh)
        scene["nucleolus"] = {
            "type": "obj", "filename": str(mesh),
            "bsdf": see_through(colors["nucleolus"], opacity["nucleolus"])}
        image = np.array(mi.render(mi.load_dict(scene)))

    on_white = image[..., :3] + 1 - image[..., 3:]
    return np.array(mi.Bitmap(on_white.astype(np.float32)).convert(
        mi.Bitmap.PixelFormat.RGB, mi.Struct.Type.UInt8, srgb_gamma=True))


# Files

def render_picture(path, frame, style, output, workers):
    """One frame, in a .png or a .pdf."""
    output.parent.mkdir(parents=True, exist_ok=True)
    image = Image.fromarray(
        draw(path, frame, style, style["rays"]["picture"], workers))
    if output.suffix == ".pdf":
        image.save(output, resolution=300)
    else:
        image.save(output, dpi=(300, 300))


def render_movie(path, style, output, workers):
    """All the frames, in a .mp4."""
    try:
        import imageio_ffmpeg
    except ImportError:
        raise RuntimeError("imageio-ffmpeg not found: run "
                           "`uv sync --extra render`") from None
    with h5py.File(path) as file:
        n_frames = len(file["positions"])
    output.parent.mkdir(parents=True, exist_ok=True)
    size = style["width"]
    movie = imageio_ffmpeg.write_frames(str(output), (size, size),
                                        fps=style["movie_fps"], quality=8,
                                        macro_block_size=2)
    movie.send(None)  # opens the file
    for frame in range(n_frames):
        image = draw(path, frame, style, style["rays"]["movie"], workers)
        movie.send(image.tobytes())
        print(f"  {frame + 1}/{n_frames} frames", flush=True)
    movie.close()
