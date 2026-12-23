"""Where results come from: settings, version of the code, date."""

import hashlib
import json
import subprocess
from datetime import datetime
from functools import cache
from pathlib import Path

import h5py
import yaml

from chromattice import __version__


def signature(config, version=__version__):
    """Short code of the settings and of the version of chromattice.

    Same signature + same seed = same nucleus. Comments, order of the
    settings, 5 or 5.0: no effect. Raise __version__ when a change in the
    code changes the nuclei: old and new ones are then never mixed.
    """
    config = json.loads(json.dumps(config), parse_int=float)
    text = version + json.dumps(config, sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()[:12]


def read_signature(path):
    """Signature of a saved nucleus."""
    with h5py.File(path) as file:
        return signature(yaml.safe_load(file.attrs["config"]),
                         file.attrs["version"])


def list_nuclei(folder):
    """Nuclei of a folder, all with the same signature, and this signature."""
    paths = sorted(folder.glob("nucleus_*.h5"))
    if not paths:
        raise ValueError(f"No nucleus in {folder}")
    signatures = {read_signature(path) for path in paths}
    if len(signatures) > 1:
        raise ValueError(f"{folder} mixes nuclei with different settings: "
                         f"signatures {', '.join(sorted(signatures))}")
    return paths, signatures.pop()


@cache
def code_version():
    """Version and git commit, '+' if src/ has changes not committed."""
    git = ["git", "-C", str(Path(__file__).parents[1])]  # src/chromattice
    try:
        commit = subprocess.run([*git, "rev-parse", "--short", "HEAD"],
                                capture_output=True, text=True, check=True)
        changed = subprocess.run([*git, "diff", "--quiet", "HEAD", "--", "."],
                                 capture_output=True).returncode
    except (OSError, subprocess.CalledProcessError):
        return f"chromattice {__version__}"  # no git here
    return (f"chromattice {__version__}, commit {commit.stdout.strip()}"
            + "+" * bool(changed))


def now():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")
