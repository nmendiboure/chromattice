# chromattice

Simulates the 16 chromosomes of a budding yeast nucleus in 3D (G2/M), as
chains of beads that move at random on a grid, and compares their Hi-C map
with a real one.

| Documentation | |
|---|---|
| [docs/commands.md](docs/commands.md) | every command, its options, what it writes |
| [docs/model.md](docs/model.md) | the nucleus, the chromosomes, the energies |
| [docs/monte_carlo.md](docs/monte_carlo.md) | how beads move, from the start to the saved frames |
| [docs/scoring.md](docs/scoring.md) | reading the comparison with a real Hi-C map |
| [docs/msd.md](docs/msd.md) | how long one step lasts, in seconds |

## Install

You need Linux or macOS and
[uv](https://docs.astral.sh/uv/getting-started/installation/).

```bash
git clone https://github.com/nmendiboure/chromattice.git
cd chromattice
uv sync
source .venv/bin/activate
```

`uv sync` installs Python 3.14, chromattice, pytest and the exact versions
of `uv.lock` in `.venv/`. Run it again after a `git pull`. Without
activating `.venv`, put `uv run` in front of a command:
`uv run chromattice ...`.

Check that it works (a few seconds):

```bash
chromattice run -c configs/test.yaml
```

## First use

| Step | Command |
|---|---|
| 1. Simulate 100 nuclei | `chromattice batch -c configs/g2m_2kb.yaml -n 100` |
| 2. Make their Hi-C map | `chromattice hic -i data/g2m_2kb` |
| 3. Compare it with a real one | `chromattice compare -i data/g2m_2kb -e resources/hicmap/AD265_AD266_S288c_1kb.mcool` |
| 4. Look at a nucleus in [OVITO](https://www.ovito.org) | `chromattice export -i data/g2m_2kb/nucleus_0001.h5` |

The settings are in `configs/g2m_2kb.yaml`. All the commands:
[docs/commands.md](docs/commands.md).

## Dependencies

`pyproject.toml` gives the lowest versions chromattice accepts, `uv.lock`
the exact ones that get installed. Commit both when they change.

| Command | What it does |
|---|---|
| `uv add PACKAGE` | adds a dependency |
| `uv add --dev PACKAGE` | adds a tool for development only, like pytest |
| `uv lock --upgrade`, then `uv sync` | moves every package to its latest version |

## Code

| File in `src/chromattice/` | Content                                       |
|----------------------------|-----------------------------------------------|
| `genome.py`                | the 16 chromosomes, cut into beads            |
| `lattice.py`               | the grid and the possible moves               |
| `rules.py`                 | nucleus, nucleolus, SPB, telomeres            |
| `start.py`                 | starting position                             |
| `loops.py`                 | cohesin loops, drawn for each nucleus         |
| `engine.py`                | the Monte Carlo moves                         |
| `simulate.py`              | one nucleus, or many in parallel              |
| `files.py`                 | HDF5 and GSD files                            |
| `mesh.py`                  | sphere of the nucleus for OVITO, with Blender |
| `hic.py`                   | the Hi-C map                                  |
| `compare.py`               | comparison with a real map, figures           |
| `figures.py`               | colors and style shared by the figures        |
| `msd.py`                   | locus motion, duration of one step            |
| `scan.py`                  | the points of a scan, simulated and packed    |
| `score.py`                 | scores of a scan, tables and figures          |
| `cli.py`                   | the `chromattice` command                     |
| `pool.py`                  | several processes, or one for debugging       |

| Elsewhere | |
|---|---|
| `tests/` | run them with `pytest` |
| `resources/hicmap/` | the real Hi-C map (AD265 + AD266), 1 to 40 kb |
| `resources/scc1_peaks.tsv` | where cohesins sit (Costantino 2020) |
| `resources/herbert2017_msd.tsv` | locus motion in live cells (Herbert 2017) |
| `.run/`, `.vscode/` | commands ready to use in PyCharm, in VS Code |
| `bash/in2p3/` | scripts for the cluster |
| `img/` | schemas, and the scripts that draw them |

To debug: `-w 1` runs everything in one process. `engine.py` is compiled by
Numba; set `NUMBA_DISABLE_JIT=1` to step into it, with `configs/test.yaml`
(100 to 1000 times slower).
