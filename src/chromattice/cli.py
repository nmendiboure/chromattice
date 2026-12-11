"""The `chromattice` command."""

import argparse
from pathlib import Path

import yaml

from chromattice.files import export_gsd
from chromattice.simulate import simulate


def run(args):
    config = yaml.safe_load(args.config.read_text())
    output = args.output
    if output is None:
        output = Path("data", args.config.stem, f"nucleus_{args.seed:04d}.h5")
    simulate(config, args.seed, output)
    print(f"Saved in {output}")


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

    cmd = commands.add_parser("export", help="make a GSD file for OVITO")
    cmd.add_argument("file", type=Path, help="HDF5 file made by `run`")
    cmd.set_defaults(function=export)

    args = parser.parse_args()
    args.function(args)
