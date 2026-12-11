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

To look at it in [OVITO](https://www.ovito.org), make a `.gsd` file:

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
| `engine.py`                | the Monte-Carlo loop                     |
| `simulate.py`              | one simulation, from start to end        |
| `files.py`                 | HDF5 and GSD files                       |
| `cli.py`                   | the `chromattice` command                |

Run the tests with `pytest`.
