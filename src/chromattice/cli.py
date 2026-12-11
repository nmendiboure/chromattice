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

    args = parser.parse_args()
    args.function(args)
