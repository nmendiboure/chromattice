# chromattice

Simulates the chromosomes of a budding yeast nucleus in 3D (G2/M).

Each chromosome is a chain of beads that move at random on a grid.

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
chromattice run configs/test.yaml
```

## Use

Simulate one nucleus (about 5 minutes):

```bash
chromattice run configs/g2m_2kb.yaml --seed 1
```

The result is `data/g2m_2kb/nucleus_0001.h5`. Another seed gives another
nucleus. The settings are explained in the YAML file.

Simulate 100 nuclei, several at a time:

```bash
chromattice batch configs/g2m_2kb.yaml --nuclei 100
```

This uses the whole computer, about 45 minutes on a 14-core PC. Add
`--workers 10` to run only 10 at a time. If you stop it (Ctrl+C), run the same
command again: finished nuclei are kept.

Make the Hi-C map of these nuclei, then compare it with a real one:

```bash
chromattice hic data/g2m_2kb
chromattice compare data/g2m_2kb real_map.mcool
```

The map is `data/g2m_2kb/hic.mcool`. The figures and the simulation /
experiment ratios (1 = perfect) are in `data/g2m_2kb/compare/`.

To look at a nucleus in [OVITO](https://www.ovito.org), make a `.gsd` file:

```bash
chromattice export data/g2m_2kb/nucleus_0001.h5
```

In OVITO, add *Color coding* on *Charge* to get one color per chromosome.

## Code

| File in `src/chromattice/` | Content                                  |
|----------------------------|------------------------------------------|
| `genome.py`                | the 16 chromosomes, cut into beads       |
| `lattice.py`               | the grid and the possible moves          |
| `rules.py`                 | nucleus, nucleolus, SPB, telomeres       |
| `start.py`                 | starting position                        |
| `loops.py`                 | cohesin loops, drawn for each nucleus    |
| `scc1_peaks.tsv`           | where cohesins sit (Costantino 2020)     |
| `engine.py`                | the Monte-Carlo loop                     |
| `simulate.py`              | one nucleus, or many in parallel         |
| `files.py`                 | HDF5 and GSD files                       |
| `hic.py`                   | the Hi-C map                             |
| `compare.py`               | comparison with a real map, figures      |
| `cli.py`                   | the `chromattice` command                |

Run the tests with `pytest`.
