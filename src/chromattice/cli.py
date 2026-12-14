"""The `chromattice` command."""

import argparse
import os
import sys
from pathlib import Path

import yaml

from chromattice.files import export_gsd, nucleus_path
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
    output = args.file.with_suffix(".gsd")
    export_gsd(args.file, output)
    print(f"Saved in {output}")


# hic and compare import their module only when used: pandas is slow to load

def hic(args):
    from chromattice.hic import make_hic

    output = args.folder / "hic.mcool"
    try:
        make_hic(args.folder, output, args.contact_nm, args.workers)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Saved in {output}")


def compare(args):
    from chromattice.compare import compare

    folder = args.folder / "compare"
    try:
        compare(args.folder / "hic.mcool", args.experiment, folder,
                args.resolution)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
    print(f"Figures saved in {folder}")


def msd(args):
    from chromattice.msd import measure_msd

    output = args.folder / "msd"
    try:
        measure_msd(args.folder, output, args.nuclei, args.steps, args.every,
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


def score(args):
    from chromattice.scan import read_viewpoint, score_scan

    try:
        viewpoint = args.viewpoint and read_viewpoint(args.viewpoint)
        score_scan(args.folder, args.experiment, args.workers, viewpoint)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
    print(f"Saved in {args.folder / 'scores.csv'}")


def main():
    parser = argparse.ArgumentParser(prog="chromattice")
    commands = parser.add_subparsers(required=True)

    cmd = commands.add_parser("run", help="simulate one nucleus")
    cmd.add_argument("config", type=Path, help="YAML file, see configs/")
    cmd.add_argument("--seed", type=int, default=1,
                     help="nucleus number: another seed, another nucleus")
    cmd.add_argument("--output", type=Path,
                     help="default: data/<config>/nucleus_<seed>.h5")
    cmd.set_defaults(function=run)

    cmd = commands.add_parser("batch", help="simulate many nuclei")
    cmd.add_argument("config", type=Path, help="YAML file, see configs/")
    cmd.add_argument("--nuclei", type=int, required=True,
                     help="how many (seeds 1, 2, 3...)")
    cmd.add_argument("--workers", type=int, default=os.process_cpu_count(),
                     help="nuclei at the same time (default: %(default)s, "
                     "the whole computer)")
    cmd.add_argument("--output", type=Path, help="default: data/<config>/")
    cmd.set_defaults(function=batch)

    cmd = commands.add_parser("export", help="make a GSD file for OVITO")
    cmd.add_argument("file", type=Path, help="HDF5 file made by `run`")
    cmd.set_defaults(function=export)

    cmd = commands.add_parser("hic", help="make the Hi-C map of the nuclei")
    cmd.add_argument("folder", type=Path, help="where the nuclei are")
    cmd.add_argument("--contact-nm", type=float, default=60,
                     help="two beads closer than this are in contact "
                     "(default: %(default)s nm)")
    cmd.add_argument("--workers", type=int, default=os.process_cpu_count())
    cmd.set_defaults(function=hic)

    cmd = commands.add_parser("compare",
                              help="compare this map with a real one")
    cmd.add_argument("folder", type=Path, help="where the nuclei are")
    cmd.add_argument("experiment", type=Path, help="real map, .mcool")
    cmd.add_argument("--resolution", type=int, default=10_000,
                     help="bin size (default: %(default)s bp)")
    cmd.set_defaults(function=compare)

    cmd = commands.add_parser(
        "msd", help="measure how long one step lasts, in seconds")
    cmd.add_argument("folder", type=Path, help="where the nuclei are")
    cmd.add_argument("--nuclei", type=int, default=40,
                     help="how many to restart (default: %(default)s)")
    cmd.add_argument("--steps", type=int, default=1_000_000,
                     help="length of each restart (default: %(default)s)")
    cmd.add_argument("--every", type=int, default=50,
                     help="steps between two frames (default: %(default)s)")
    cmd.add_argument("--workers", type=int, default=os.process_cpu_count())
    cmd.set_defaults(function=msd)

    cmd = commands.add_parser(
        "scan", help="try many settings, keep the contacts of each nucleus")
    cmd.add_argument("config", type=Path,
                     help="scan YAML, see configs/scan.yaml")
    cmd.add_argument("--shard", type=int, default=0,
                     help="part done by this computer, from 0 "
                     "(default: %(default)s)")
    cmd.add_argument("--shards", type=int, default=1,
                     help="number of parts, one per computer "
                     "(default: %(default)s)")
    cmd.add_argument("--workers", type=int, default=os.process_cpu_count(),
                     help="nuclei at the same time (default: %(default)s)")
    cmd.add_argument("--output", type=Path, help="default: data/<config>/")
    cmd.set_defaults(function=scan)

    cmd = commands.add_parser(
        "score", help="compare each point of a scan with a real map")
    cmd.add_argument("folder", type=Path, help="folder made by `scan`")
    cmd.add_argument("experiment", type=Path, help="real map, .mcool")
    cmd.add_argument("--viewpoint", help="also compare how the genome looks "
                     "from this place, e.g. V:116167 (the DNA break of "
                     "SHERPA)")
    cmd.add_argument("--workers", type=int, default=os.process_cpu_count())
    cmd.set_defaults(function=score)

    args = parser.parse_args()
    args.function(args)
