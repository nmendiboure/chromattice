"""The `chromattice` command."""

import argparse
import os
import sys
from pathlib import Path

import yaml

from chromattice.files import export_gsd, nucleus_path
from chromattice.mesh import make_sphere
from chromattice.simulate import simulate, simulate_many


def default_folder(config_path):
    return Path("data", config_path.stem)


def run(args):
    config = yaml.safe_load(args.config.read_text())
    output = args.output
    if output is None:
        output = nucleus_path(default_folder(args.config), args.seed)
    simulate(config, args.seed, output)
    print(f"Saved in {output}")


def batch(args):
    config = yaml.safe_load(args.config.read_text())
    folder = args.output or default_folder(args.config)
    try:
        failed = simulate_many(config, args.nuclei, folder, args.workers)
    except KeyboardInterrupt:
        sys.exit("\nStopped. Run the same command again to continue.")
    except ValueError as error:
        sys.exit(str(error))
    if failed:
        sys.exit(f"Failed nuclei: {failed}")
    print(f"Saved in {folder}")


def export(args):
    output = args.input.with_suffix(".gsd")
    export_gsd(args.input, output)
    print(f"Saved in {output}")


def mesh(args):
    config = yaml.safe_load(args.config.read_text())
    radius_nm = config["nucleus"]["radius_nm"]
    output = args.output or Path("ressources", f"sphere_{radius_nm}.obj")
    try:
        make_sphere(radius_nm, output)
    except RuntimeError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


# hic and compare import their module only when used: pandas is slow to load

def hic(args):
    from chromattice.hic import make_hic

    output = args.input / "hic.mcool"
    try:
        make_hic(args.input, output, args.contact_nm, args.workers)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


def compare(args):
    from chromattice.compare import compare

    folder = args.input / "compare"
    try:
        compare(args.input / "hic.mcool", args.experiment, folder,
                args.resolution)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
    print(f"Figures saved in {folder}")


def msd(args):
    from chromattice.msd import measure_msd

    output = args.input / "msd"
    try:
        measure_msd(args.input, output, args.nuclei, args.steps, args.every,
                    args.workers)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


def scan(args):
    from chromattice.scan import run_scan

    folder = args.output or default_folder(args.config)
    if not 0 <= args.shard < args.shards:
        sys.exit("--shard goes from 0 to --shards - 1")
    try:
        failed = run_scan(args.config, folder, args.shard, args.shards,
                          args.workers)
    except KeyboardInterrupt:
        sys.exit("\nStopped. Run the same command again to continue.")
    except (ValueError, KeyError) as error:
        sys.exit(str(error))
    if failed:
        sys.exit(f"Failed (point, nucleus): {failed}")
    print(f"Saved in {folder}")


def pack(args):
    from chromattice.scan import pack_scan

    pack_scan(args.input)
    print(f"Packed in {args.input}")


def score(args):
    from chromattice.score import read_viewpoint, score_scan

    try:
        viewpoint = args.viewpoint and read_viewpoint(args.viewpoint)
        score_scan(args.input, args.experiment, args.workers,
                   args.contact_nm, args.resolution, viewpoint)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
    print(f"Saved in {args.input / 'score'}")


def add_workers(cmd, what):
    cmd.add_argument(
        "-w", "--workers", type=int, default=os.process_cpu_count(),
        metavar="N",
        help=f"{what} at the same time, one per process. 1 = everything in "
        "this process (for a debugger). Default: %(default)s, all the "
        "logical cores (with hyperthreading)")


def main():
    parser = argparse.ArgumentParser(prog="chromattice")
    commands = parser.add_subparsers(required=True)

    cmd = commands.add_parser("run", help="simulate one nucleus")
    cmd.add_argument("-c", "--config", type=Path, required=True,
                     metavar="YAML",
                     help="YAML file, see configs/")
    cmd.add_argument("-s", "--seed", type=int, default=1,
                     help="nucleus number: another seed, another nucleus "
                     "(default: %(default)s)")
    cmd.add_argument("-o", "--output", type=Path, metavar="PATH",
                     help="default: data/<config>/nucleus_<seed>.h5")
    cmd.set_defaults(function=run)

    cmd = commands.add_parser("batch", help="simulate many nuclei")
    cmd.add_argument("-c", "--config", type=Path, required=True,
                     metavar="YAML",
                     help="YAML file, see configs/")
    cmd.add_argument("-n", "--nuclei", type=int, required=True,
                     help="how many (seeds 1, 2, 3...)")
    cmd.add_argument("-o", "--output", type=Path, metavar="PATH",
                     help="default: data/<config>/")
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=batch)

    cmd = commands.add_parser("export", help="make a GSD file for OVITO")
    cmd.add_argument("-i", "--input", type=Path, required=True,
                     metavar="H5", help="HDF5 file made by `run` or `batch`")
    cmd.set_defaults(function=export)

    cmd = commands.add_parser(
        "mesh", help="make the sphere of the nucleus for OVITO, with Blender")
    cmd.add_argument("-c", "--config", type=Path, required=True,
                     metavar="YAML",
                     help="YAML file, gives the radius of the nucleus")
    cmd.add_argument("-o", "--output", type=Path, metavar="PATH",
                     help="default: ressources/sphere_<radius in nm>.obj")
    cmd.set_defaults(function=mesh)

    cmd = commands.add_parser("hic", help="make the Hi-C map of the nuclei")
    cmd.add_argument("-i", "--input", type=Path, required=True,
                     metavar="FOLDER", help="folder of the nuclei")
    cmd.add_argument("-d", "--contact-nm", type=float, default=60,
                     help="two beads closer than this are in contact "
                     "(default: %(default)s nm)")
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=hic)

    cmd = commands.add_parser("compare",
                              help="compare this map with a real one")
    cmd.add_argument("-i", "--input", type=Path, required=True,
                     metavar="FOLDER",
                     help="folder of the nuclei, with its hic.mcool")
    cmd.add_argument("-e", "--experiment", type=Path, required=True,
                     metavar="MCOOL",
                     help="real Hi-C map, .mcool")
    cmd.add_argument("-r", "--resolution", type=int, default=10_000,
                     help="bin size (default: %(default)s bp)")
    cmd.set_defaults(function=compare)

    cmd = commands.add_parser(
        "msd", help="measure how long one step lasts, in seconds")
    cmd.add_argument("-i", "--input", type=Path, required=True,
                     metavar="FOLDER", help="folder of the nuclei")
    cmd.add_argument("-n", "--nuclei", type=int, default=40,
                     help="how many to restart (default: %(default)s)")
    cmd.add_argument("--steps", type=int, default=1_000_000,
                     help="length of each restart (default: %(default)s)")
    cmd.add_argument("--every", type=int, default=50,
                     help="steps between two frames (default: %(default)s)")
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=msd)

    cmd = commands.add_parser(
        "scan", help="try many settings, on many nuclei each")
    cmd.add_argument("-c", "--config", type=Path, required=True,
                     metavar="YAML",
                     help="scan YAML, see configs/scan.yaml")
    cmd.add_argument("-o", "--output", type=Path, metavar="PATH",
                     help="default: data/<config>/")
    cmd.add_argument("--shard", type=int, default=0,
                     help="part done by this computer, from 0 "
                     "(default: %(default)s)")
    cmd.add_argument("--shards", type=int, default=1,
                     help="number of parts, one per computer "
                     "(default: %(default)s)")
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=scan)

    cmd = commands.add_parser(
        "pack", help="put the nuclei of each point of a scan in one .tar")
    cmd.add_argument("-i", "--input", type=Path, required=True,
                     metavar="FOLDER", help="folder made by `scan`")
    cmd.set_defaults(function=pack)

    cmd = commands.add_parser(
        "score", help="compare each point of a scan with a real map and "
        "predict better settings, in <scan>/score/ (see docs/scoring.md)")
    cmd.add_argument("-i", "--input", type=Path, required=True,
                     metavar="FOLDER", help="folder made by `scan`")
    cmd.add_argument("-e", "--experiment", type=Path, required=True,
                     metavar="MCOOL",
                     help="real Hi-C map, .mcool")
    cmd.add_argument("-d", "--contact-nm", type=float, default=60,
                     help="two beads closer than this are in contact "
                     "(default: %(default)s nm)")
    cmd.add_argument("-r", "--resolution", type=int, default=10_000,
                     help="bin size (default: %(default)s bp)")
    cmd.add_argument("--viewpoint", help="also compare how the genome looks "
                     "from this place, e.g. V:116167 (the DNA break of "
                     "SHERPA)")
    add_workers(cmd, "points")
    cmd.set_defaults(function=score)

    args = parser.parse_args()
    args.function(args)
