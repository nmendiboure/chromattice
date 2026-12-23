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

`uv sync` installs everything in `.venv/`. Run it again after a `git pull`.
For 3D pictures (`render`): `uv sync --extra render`.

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

## Code

In `src/chromattice/`, one folder per question. `cli.py` holds the
`chromattice` command.

| `model/` | What is a nucleus, how does it move? |
|---|---|
| `genome.py` | the 16 chromosomes, cut into beads |
| `lattice.py` | the grid and the possible moves |
| `rules.py` | nucleus, nucleolus, SPB, telomeres |
| `loops.py` | cohesin loops, drawn for each nucleus |
| `start.py` | starting position |
| `engine.py` | the Monte Carlo moves |

| `run/` | Launch simulations |
|---|---|
| `simulate.py` | one nucleus, or many in parallel |
| `scan.py` | the points of a scan, simulated and packed |
| `pool.py` | several processes, or one for debugging |

| `analysis/` | Measure, compare with experiments |
|---|---|
| `hic.py` | the Hi-C map |
| `bootstrap.py` | noise: what other nuclei would have given |
| `compare.py` | comparison with a real map, figures |
| `score.py` | scores of a scan, tables and figures |
| `msd.py` | locus motion, duration of one step |

| `records/` | What is written, where it comes from |
|---|---|
| `files.py` | HDF5 and GSD files, settings |
| `trace.py` | signature, version and date of the results |

| `plots/` | Show |
|---|---|
| `style.py` | colors, font and style shared by the figures |
| `nucleus.py` | distance map of one nucleus |
| `mesh.py` | surfaces: nucleus for OVITO (with Blender), nucleolus for `render.py` |
| `render.py` | 3D pictures and movies |
| `fonts/` | replaces Arial where it is not installed |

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
