# chromattice

Simulates the 16 chromosomes of a budding yeast nucleus in 3D (G2/M), as
chains of beads that move at random on a grid, and compares their Hi-C map
with a real one.

| Documentation | |
|---|---|
| [docs/model.md](docs/model.md) | why a grid, FCC or BCC, the nucleus, the energies |
| [docs/monte_carlo.md](docs/monte_carlo.md) | how beads move: Metropolis rule, seeds, pivots |
| [docs/equilibrium.md](docs/equilibrium.md) | the start and the warmup: forgetting the starting position |
| [docs/msd.md](docs/msd.md) | how long one step lasts, in seconds |
| [docs/parallel.md](docs/parallel.md) | many nuclei at once, on a PC and on the cluster |
| [docs/scoring.md](docs/scoring.md) | `compare` and `score`: ratios, correlations, gaps, predicted model |

## Install

You need [Miniforge](https://conda-forge.org/download/) (conda).

```bash
git clone https://github.com/nmendiboure/chromattice.git
cd chromattice
conda env create -f environment.yml
conda activate chromattice
```

Check that it works (a few seconds):

```bash
chromattice run -c configs/test.yaml
```

## Commands

`chromattice <command> -h` lists the options of a command. The same letters
mean the same thing everywhere:

| Option               | Meaning                                         |
|----------------------|-------------------------------------------------|
| `-c`, `--config`     | settings, YAML file (see `configs/`)            |
| `-i`, `--input`      | what to read: a folder of nuclei, or one `.h5`  |
| `-o`, `--output`     | where to write                                  |
| `-e`, `--experiment` | real Hi-C map, `.mcool`                         |
| `-n`, `--nuclei`     | how many nuclei                                 |
| `-s`, `--seed`       | nucleus number                                  |
| `-w`, `--workers`    | how many at a time (default: all the cores)     |

### Nuclei on a PC

| Command | Does | Writes |
|---|---|---|
| `chromattice run -c configs/g2m_2kb.yaml -s 1` | one nucleus, a few minutes | `data/g2m_2kb/nucleus_0001.h5` |
| `chromattice batch -c configs/g2m_2kb.yaml -n 100` | 100 nuclei, all the cores | `data/g2m_2kb/nucleus_*.h5` |
| `chromattice hic -i data/g2m_2kb` | their Hi-C map | `data/g2m_2kb/hic.mcool` |
| `chromattice compare -i data/g2m_2kb -e real_map.mcool` | ratios simulation / experiment, figures | `data/g2m_2kb/compare/` |
| `chromattice msd -i data/g2m_2kb` | duration of one step, from locus motion | `data/g2m_2kb/msd/` |
| `chromattice export -i data/g2m_2kb/nucleus_0001.h5` | a file for [OVITO](https://www.ovito.org) (color by *Charge*: one color per chromosome) | `nucleus_0001.gsd` |
| `chromattice mesh -c configs/g2m_2kb.yaml` | the sphere of the nucleus, to load in OVITO with the `.gsd`; needs [Blender](https://www.blender.org) (`blender` in the PATH) | `ressources/sphere_1000.obj` |

Another seed gives another nucleus. If `batch` is stopped (Ctrl+C), run the
same command again: finished nuclei are kept.

### Search for the best settings (cluster)

`configs/scan.yaml` lists the settings to vary and their ranges. Each
*point* is one set of values; point 0 is the base config.

| Command | Does | Writes |
|---|---|---|
| `chromattice scan -c configs/scan.yaml` | every point × every nucleus | `data/scan/point_0012/nucleus_0003.h5` |
| `chromattice pack -i data/scan` | one uncompressed `.tar` per point, fast to copy | `data/scan/point_0012.tar` |
| `chromattice score -i data/scan -e real_map.mcool` | compares every point, predicts better settings | `data/scan/score/` |

On CC-IN2P3: `bash/in2p3/submit_scan.sh` runs `scan` on several nodes,
then `pack`. Steps in [docs/parallel.md](docs/parallel.md); how to read
`score/` in [docs/scoring.md](docs/scoring.md).

## Code

| File in `src/chromattice/` | Content                                       |
|----------------------------|-----------------------------------------------|
| `genome.py`                | the 16 chromosomes, cut into beads            |
| `lattice.py`               | the grid and the possible moves               |
| `rules.py`                 | nucleus, nucleolus, SPB, telomeres            |
| `start.py`                 | starting position                             |
| `loops.py`                 | cohesin loops, drawn for each nucleus         |
| `scc1_peaks.tsv`           | where cohesins sit (Costantino 2020)          |
| `engine.py`                | the Monte Carlo moves                         |
| `simulate.py`              | one nucleus, or many in parallel              |
| `files.py`                 | HDF5 and GSD files                            |
| `mesh.py`                  | sphere of the nucleus for OVITO, with Blender |
| `hic.py`                   | the Hi-C map                                  |
| `compare.py`               | comparison with a real map, figures           |
| `figures.py`               | colors and style shared by the figures        |
| `msd.py`                   | locus motion, duration of one step            |
| `herbert2017_msd.tsv`      | locus motion in live cells                    |
| `scan.py`                  | the points of a scan, simulated and packed    |
| `score.py`                 | scores of a scan, tables and figures          |
| `model.py`                 | predicted model: better settings from a scan  |
| `cli.py`                   | the `chromattice` command                     |
| `pool.py`                  | several processes, or one for debugging       |

Schemas are in `img/` (SVG), with the script that draws them. Run the
tests with `pytest`.

`python -m chromattice` works like `chromattice` (handy in an IDE). PyCharm
finds a ready-made run configuration for each command in `.run/`. With
`-w 1`, everything runs in one process, so a debugger stops at
breakpoints. Not in `engine.py`, compiled by Numba: set the environment
variable `NUMBA_DISABLE_JIT=1` to debug it, with `configs/test.yaml` (it gets
100 to 1000 times slower).
