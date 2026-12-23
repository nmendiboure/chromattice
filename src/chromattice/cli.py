"""The `chromattice` command.

Each command is two functions: `run(args)` does the work, `add_run(commands)`
declares its options. They are in the order of `chromattice --help`.
"""

import argparse
import os
import sys
from pathlib import Path

import yaml

from chromattice.files import export_gsd, nucleus_path
from chromattice.genome import CHROMOSOMES
from chromattice.mesh import make_sphere
from chromattice.simulate import simulate, simulate_many

# hic, compare, msd, scan, pack and score import their module only when
# used: pandas is slow to load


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


def add_contact_nm(cmd):
    cmd.add_argument("-d", "--contact-nm", type=float, default=60,
                     help="two beads closer than this are in contact "
                     "(default: %(default)s nm)")


def add_resolution(cmd):
    cmd.add_argument("-r", "--resolution", type=int, default=10_000,
                     help="bin size (default: %(default)s bp)")


def add_workers(cmd, what):
    cmd.add_argument(
        "-w", "--workers", type=int, default=os.process_cpu_count(),
        metavar="N",
        help=f"{what} at the same time, one per process. 1 = everything in "
        "this process (for a debugger). Default: %(default)s, all the "
        "logical cores (with hyperthreading)")


# Simulate nuclei

def run(args):
    config = yaml.safe_load(args.config.read_text())
    output = args.output
    if output is None:
        output = nucleus_path(default_folder(args.config), args.seed)
    try:
        simulate(config, args.seed, output)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


def add_run(commands):
    cmd = commands.add_parser("run", help="simulate one nucleus")
    add_config(cmd)
    cmd.add_argument("-s", "--seed", type=int, default=1,
                     help="nucleus number: another seed, another nucleus "
                     "(default: %(default)s)")
    add_output(cmd, "data/<config>/nucleus_<seed>.h5")
    cmd.set_defaults(function=run)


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


def add_batch(commands):
    cmd = commands.add_parser("batch", help="simulate many nuclei")
    add_config(cmd)
    cmd.add_argument("-n", "--nuclei", type=int, required=True,
                     help="how many (seeds 1, 2, 3...)")
    add_output(cmd, "data/<config>/")
    add_workers(cmd, "nuclei")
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
    config = yaml.safe_load(args.config.read_text())
    radius_nm = config["nucleus"]["radius_nm"]
    output = args.output or Path("ressources", f"sphere_{radius_nm}.obj")
    try:
        make_sphere(radius_nm, output)
    except RuntimeError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


def add_mesh(commands):
    cmd = commands.add_parser(
        "mesh", help="make the sphere of the nucleus for OVITO, with Blender")
    add_config(cmd, "YAML file, gives the radius of the nucleus")
    add_output(cmd, "ressources/sphere_<radius in nm>.obj")
    cmd.set_defaults(function=mesh)


# Compare them with experiments

def hic(args):
    from chromattice.hic import make_hic

    output = args.input / "hic.mcool"
    try:
        make_hic(args.input, output, args.contact_nm, args.workers)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


def add_hic(commands):
    cmd = commands.add_parser("hic", help="make the Hi-C map of the nuclei")
    add_input(cmd, "folder of the nuclei")
    add_contact_nm(cmd)
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=hic)


def compare(args):
    from chromattice.compare import compare

    folder = args.input / "compare"
    try:
        compare(args.input / "hic.mcool", args.experiment, folder,
                args.resolution)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
    print(f"Figures saved in {folder}")


def add_compare(commands):
    cmd = commands.add_parser("compare",
                              help="compare this map with a real one")
    add_input(cmd, "folder of the nuclei, with its hic.mcool")
    add_experiment(cmd)
    add_resolution(cmd)
    cmd.set_defaults(function=compare)


def msd(args):
    from chromattice.msd import measure_msd

    output = args.input / "msd"
    try:
        measure_msd(args.input, output, args.nuclei, args.steps, args.every,
                    args.workers)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


def add_msd(commands):
    cmd = commands.add_parser(
        "msd", help="measure how long one step lasts, in seconds")
    add_input(cmd, "folder of the nuclei")
    cmd.add_argument("-n", "--nuclei", type=int, default=40,
                     help="how many to restart (default: %(default)s)")
    cmd.add_argument("--steps", type=int, default=1_000_000,
                     help="length of each restart (default: %(default)s)")
    cmd.add_argument("--every", type=int, default=50,
                     help="steps between two frames (default: %(default)s)")
    add_workers(cmd, "nuclei")
    cmd.set_defaults(function=msd)


# Search for the best settings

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
    from chromattice.scan import pack_scan

    pack_scan(args.input)
    print(f"Packed in {args.input}")


def add_pack(commands):
    cmd = commands.add_parser(
        "pack", help="put the nuclei of each point of a scan in one .tar")
    add_input(cmd, "folder made by `scan`")
    cmd.set_defaults(function=pack)


def score(args):
    from chromattice.score import score_scan

    try:
        viewpoint = args.viewpoint and read_viewpoint(args.viewpoint)
        score_scan(args.input, args.experiment, args.workers,
                   args.contact_nm, args.resolution, viewpoint)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
    print(f"Saved in {args.input / 'score'}")


def add_score(commands):
    cmd = commands.add_parser(
        "score", help="compare each point of a scan with a real map and "
        "find the best settings, in <scan>/score/ (see docs/scoring.md)")
    add_input(cmd, "folder made by `scan`")
    add_experiment(cmd)
    add_contact_nm(cmd)
    add_resolution(cmd)
    cmd.add_argument("--viewpoint", help="also compare how the genome looks "
                     "from this place, e.g. V:116167 (the DNA break of "
                     "SHERPA)")
    add_workers(cmd, "points")
    cmd.set_defaults(function=score)


# The command itself

def main():
    parser = argparse.ArgumentParser(prog="chromattice")
    commands = parser.add_subparsers(required=True)
    for add_command in (add_run, add_batch, add_export, add_mesh, add_hic,
                        add_compare, add_msd, add_scan, add_pack, add_score):
        add_command(commands)
    args = parser.parse_args()
    args.function(args)
