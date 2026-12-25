"""The `chromattice` command.

Each command is two functions: `run(args)` does the work, `add_run(commands)`
declares its options. They are in the order of `chromattice --help`.
"""

import argparse
import random
import sys
from pathlib import Path

from chromattice.model.genome import CHROMOSOMES
from chromattice.plots.mesh import make_sphere
from chromattice.records.files import export_gsd, load_config, nucleus_path
from chromattice.run.simulate import simulate, simulate_many

# The modules with pandas or matplotlib are imported only when used: they are
# slow to load


# Reading the arguments

def default_folder(config_path):
    return Path("data", config_path.stem)


def read_viewpoint(text):
    """'V:116167' -> (4, 116167): chromosome counted from 0, bp."""
    name, bp = text.split(":")
    if name not in CHROMOSOMES:
        raise ValueError(f"{name}: chromosomes are {', '.join(CHROMOSOMES)}")
    return list(CHROMOSOMES).index(name), int(bp)


# Options shared by several commands

WORKERS = 8  # default of -w


def add_config(cmd, text="YAML file, see configs/"):
    cmd.add_argument("-c", "--config", type=Path, required=True,
                     metavar="YAML", help=text)


def add_input(cmd, text, metavar="FOLDER"):
    cmd.add_argument("-i", "--input", type=Path, required=True,
                     metavar=metavar, help=text)


def add_output(cmd, default):
    cmd.add_argument("-o", "--output", type=Path, metavar="PATH",
                     help=f"default: {default}")


def add_experiment(cmd):
    cmd.add_argument("-e", "--experiment", type=Path, required=True,
                     metavar="MCOOL",
                     help="real Hi-C map, .mcool")


def read_contact(text):
    """Contact distance, in beads. Refuse 60, an old value in nm."""
    value = float(text)
    if not 1 <= value <= 3:
        raise argparse.ArgumentTypeError(
            f"{text}: in bead widths, from 1 to 3 (not in nm)")
    return value


def add_contact(cmd):
    cmd.add_argument("-d", "--contact-beads", type=read_contact,
                     default=1.55, metavar="BEADS",
                     help="two beads closer than this are in contact, in "
                     "bead widths (default: %(default)s)")


def add_resolution(cmd):
    cmd.add_argument("-r", "--resolution", type=int, default=10_000,
                     help="bin size (default: %(default)s bp)")


def add_workers(cmd, what):
    cmd.add_argument(
        "-w", "--workers", type=int, default=WORKERS, metavar="N",
        help=f"{what} at the same time, one per process. 1 = everything in "
        "this process (for a debugger). Default: %(default)s")


def add_ovito(cmd):
    cmd.add_argument("-g", "--gsd", action="store_true",
                     help="also write a GSD file for OVITO, as `export`")
    cmd.add_argument("-m", "--mesh", action="store_true",
                     help="also write the sphere of the nucleus, as `mesh` "
                     "(needs Blender)")


def add_plot_format(cmd, default="pdf", note="(default: pdf)"):
    cmd.add_argument("--plot-format", choices=("pdf", "png"), default=default,
                     help=f"format of the figures {note}")


# Simulate nuclei

def write_sphere(config, folder):
    make_sphere(config["nucleus"]["radius_nm"], folder / "sphere.obj")


def draw(paths, plot_format):
    from chromattice.plots.nucleus import plot_nucleus

    for path in paths:
        folder = plot_nucleus(path, plot_format)
    print(f"Figures in {folder}")


def run(args):
    folder = default_folder(args.config)
    output = args.output or nucleus_path(folder, args.seed)
    config = load_config(args.config)
    if args.mesh:  # first: without Blender, better to know it now
        write_sphere(config, output.parent)
    simulate(config, args.seed, output)
    print(f"Saved in {output}")
    if args.gsd:
        export_gsd(output, output.with_suffix(".gsd"))
    if args.plot or args.plot_format:
        draw([output], args.plot_format or "pdf")


def add_run(commands):
    cmd = commands.add_parser("run", help="simulate one nucleus")
    add_config(cmd)
    cmd.add_argument("-s", "--seed", type=int, default=1,
                     help="nucleus number: another seed, another nucleus "
                     "(default: %(default)s)")
    add_output(cmd, "data/<config>/nucleus_<seed>.h5")
    cmd.add_argument("-p", "--plot", action="store_true",
                     help="draw the distance map of this nucleus")
    add_plot_format(cmd, None, "(default: pdf); turns --plot on")
    add_ovito(cmd)
    cmd.set_defaults(function=run)


def batch(args):
    folder = args.output or default_folder(args.config)
    config = load_config(args.config)
    if args.mesh:
        write_sphere(config, folder)
    failed = simulate_many(config, args.nuclei, folder, args.workers)

    paths = [nucleus_path(folder, seed) for seed in range(1, args.nuclei + 1)]
    paths = [path for path in paths if path.exists()]  # not the failed ones
    if args.gsd:
        for path in paths:
            export_gsd(path, path.with_suffix(".gsd"))
    # Always the same ones: a batch run again does not pile up figures
    shown = random.Random(0).sample(paths, min(args.plot, len(paths)))
    if shown:
        draw(shown, args.plot_format)
    if failed:
        sys.exit(f"Failed: {', '.join(failed)}")
    print(f"Saved in {folder}")


def add_batch(commands):
    cmd = commands.add_parser("batch", help="simulate many nuclei")
    add_config(cmd)
    cmd.add_argument("-n", "--nuclei", type=int, required=True,
                     help="how many (seeds 1, 2, 3...)")
    add_output(cmd, "data/<config>/")
    add_workers(cmd, "nuclei")
    cmd.add_argument("-p", "--plot", type=int, default=3, metavar="N",
                     help="draw the distance map of N nuclei taken at random; "
                     "0 = none (default: %(default)s)")
    add_plot_format(cmd)
    add_ovito(cmd)
    cmd.set_defaults(function=batch)


# Show them in OVITO

def export(args):
    output = args.input.with_suffix(".gsd")
    export_gsd(args.input, output)
    print(f"Saved in {output}")


def add_export(commands):
    cmd = commands.add_parser("export", help="make a GSD file for OVITO")
    add_input(cmd, "HDF5 file made by `run` or `batch`", metavar="H5")
    cmd.set_defaults(function=export)


def mesh(args):
    radius_nm = load_config(args.config)["nucleus"]["radius_nm"]
    output = args.output or default_folder(args.config) / "sphere.obj"
    make_sphere(radius_nm, output)
    print(f"Saved in {output}")


def add_mesh(commands):
    cmd = commands.add_parser(
        "mesh", help="make the sphere of the nucleus for OVITO, with Blender")
    add_config(cmd, "YAML file, gives the radius of the nucleus")
    add_output(cmd, "data/<config>/sphere.obj")
    cmd.set_defaults(function=mesh)


def read_frame(text):
    return text if text == "all" else int(text)


def render(args):
    import yaml

    from chromattice.plots.render import render_movie, render_picture

    style = yaml.safe_load(args.config.read_text())
    name = f"{args.input.stem}_3d"
    movie = args.frame == "all"
    kind = "mp4" if movie else args.plot_format
    output = args.output or args.input.parent / "plots" / f"{name}.{kind}"
    if movie:
        render_movie(args.input, style, output, args.workers)
    else:
        render_picture(args.input, args.frame, style, output,
                       args.workers)
    print(f"Saved in {output}")


def add_render(commands):
    cmd = commands.add_parser(
        "render", help="draw a nucleus in 3D, picture or movie, for a paper "
        "or a talk")
    add_input(cmd, "HDF5 file made by `run` or `batch`", metavar="H5")
    add_config(cmd, "look of the picture, see configs/render.yaml")
    add_output(cmd, "plots/<nucleus>_3d.png next to it (.mp4 for a movie)")
    cmd.add_argument("-f", "--frame", type=read_frame, default=-1,
                     help="from 0, or `all` for a movie (default: the last)")
    cmd.add_argument("-w", "--workers", type=int, metavar="N",
                     default=WORKERS,
                     help="cores to use, all on the same frame "
                     "(default: %(default)s)")
    add_plot_format(cmd, "png", "(default: png)")
    cmd.set_defaults(function=render)


# Compare them with experiments

def hic(args):
    from chromattice.analysis.hic import make_hic

    output = args.input / "hic.mcool"
    make_hic(args.input, output, args.contact_beads, args.workers)
    print(f"Saved in {output}")


def add_hic(commands):
    cmd = commands.add_parser("hic", help="make the Hi-C map of the nuclei")
    add_input(cmd, "folder of the nuclei")
    add_contact(cmd)
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=hic)


def compare(args):
    from chromattice.analysis.compare import compare

    folder = args.input / "compare"
    compare(args.input / "hic.mcool", args.experiment, folder,
            args.resolution, args.plot_format)
    print(f"Saved in {folder}")


def add_compare(commands):
    cmd = commands.add_parser("compare",
                              help="compare this map with a real one")
    add_input(cmd, "folder of the nuclei, with its hic.mcool")
    add_experiment(cmd)
    add_resolution(cmd)
    add_plot_format(cmd)
    cmd.set_defaults(function=compare)


def msd(args):
    from chromattice.analysis.msd import measure_msd

    output = args.input / "msd"
    measure_msd(args.input, output, args.nuclei, args.steps, args.every,
                args.workers, args.plot_format)
    print(f"Saved in {output}")


def add_msd(commands):
    cmd = commands.add_parser(
        "msd", help="measure how long one step lasts, in seconds")
    add_input(cmd, "folder of the nuclei")
    cmd.add_argument("-n", "--nuclei", type=int, default=40,
                     help="how many to restart (default: %(default)s)")
    cmd.add_argument("--steps", type=int, default=200_000,
                     help="length of each restart (default: %(default)s)")
    cmd.add_argument("--every", type=int, default=50,
                     help="steps between two frames (default: %(default)s)")
    add_workers(cmd, "nuclei")
    add_plot_format(cmd)
    cmd.set_defaults(function=msd)


# Search for the best settings

def scan(args):
    from chromattice.run.scan import run_scan

    folder = args.output or default_folder(args.config)
    if not 0 <= args.shard < args.shards:
        sys.exit("--shard goes from 0 to --shards - 1")
    failed = run_scan(args.config, folder, args.shard, args.shards,
                      args.workers)
    if failed:
        sys.exit(f"Failed: {', '.join(failed)}")
    print(f"Saved in {folder}")


def add_scan(commands):
    cmd = commands.add_parser(
        "scan", help="try many settings, on many nuclei each")
    add_config(cmd, "scan YAML, see configs/scan.yaml")
    add_output(cmd, "data/<config>/")
    cmd.add_argument("--shard", type=int, default=0,
                     help="part done by this computer, from 0 "
                     "(default: %(default)s)")
    cmd.add_argument("--shards", type=int, default=1,
                     help="number of parts, one per computer "
                     "(default: %(default)s)")
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=scan)


def pack(args):
    from chromattice.run.scan import pack_scan

    pack_scan(args.input)
    print(f"Packed in {args.input}")


def add_pack(commands):
    cmd = commands.add_parser(
        "pack", help="put the nuclei of each point of a scan in one .tar")
    add_input(cmd, "folder made by `scan`")
    cmd.set_defaults(function=pack)


def score(args):
    from chromattice.analysis.score import score_scan

    viewpoint = args.viewpoint and read_viewpoint(args.viewpoint)
    output = args.output or args.input / "score"
    score_scan(args.input, output, args.experiment, args.workers,
               args.contact_beads, args.resolution, viewpoint,
               args.plot_format)
    print(f"Saved in {output}")


def add_score(commands):
    cmd = commands.add_parser(
        "score", help="compare each point of a scan with a real map and "
        "find the best settings (see docs/scoring.md)")
    add_input(cmd, "folder made by `scan`")
    add_output(cmd, "<scan>/score/")
    add_experiment(cmd)
    add_contact(cmd)
    add_resolution(cmd)
    cmd.add_argument("--viewpoint", help="also compare how the genome looks "
                     "from this place, e.g. V:116167 (the DNA break of "
                     "SHERPA)")
    add_workers(cmd, "points")
    add_plot_format(cmd)
    cmd.set_defaults(function=score)


# The command itself

def main(argv=None):
    parser = argparse.ArgumentParser(prog="chromattice")
    commands = parser.add_subparsers(required=True)
    for add_command in (add_run, add_batch, add_export, add_mesh, add_render,
                        add_hic, add_compare, add_msd, add_scan, add_pack,
                        add_score):
        add_command(commands)
    args = parser.parse_args(argv)
    try:
        args.function(args)
    except KeyboardInterrupt:
        sys.exit("\nStopped. `batch` and `scan` continue where they stopped: "
                 "run the same command again")
    except KeyError as error:
        sys.exit(f"Not found in the settings or in the map: {error}")
    except (OSError, ValueError, RuntimeError) as error:
        sys.exit(f"{type(error).__name__}: {error}")
