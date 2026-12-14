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
chromattice run -c configs/test.yaml
```

## Use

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

Simulate one nucleus (about 5 minutes):

```bash
chromattice run -c configs/g2m_2kb.yaml -s 1
```

The result is `data/g2m_2kb/nucleus_0001.h5`. Another seed gives another
nucleus. The settings are explained in the YAML file.

Simulate 100 nuclei, several at a time:

```bash
chromattice batch -c configs/g2m_2kb.yaml -n 100
```

This uses the whole computer, about 45 minutes on a 14-core PC. Add `-w 10`
to run only 10 at a time. If you stop it (Ctrl+C), run the same command
again: finished nuclei are kept.

Make the Hi-C map of these nuclei, then compare it with a real one:

```bash
chromattice hic -i data/g2m_2kb
chromattice compare -i data/g2m_2kb -e real_map.mcool
```

The map is `data/g2m_2kb/hic.mcool`. The figures and the simulation /
experiment ratios (1 = perfect) are in `data/g2m_2kb/compare/`.

Measure how long one step lasts, in seconds, from the motion of 4 loci of
chromosome IV measured in live cells (Herbert et al. 2017):

```bash
chromattice msd -i data/g2m_2kb
```

The nuclei are restarted for a short time with many frames (about 10
minutes). The result and the figure are in `data/g2m_2kb/msd/`.

To look at a nucleus in [OVITO](https://www.ovito.org), make a `.gsd` file:

```bash
chromattice export -i data/g2m_2kb/nucleus_0001.h5
```

In OVITO, add *Color coding* on *Charge* to get one color per chromosome.

## Search for the best settings

`configs/scan.yaml` lists the settings to vary and their range. Each
*point* is one set of values, drawn from a Sobol sequence (it covers the
ranges more evenly than random draws). All the points are simulated with the
same nuclei (seeds 1, 2, 3...):

```bash
chromattice scan -c configs/scan.yaml
chromattice pack -i data/scan
chromattice score -i data/scan -e real_map.mcool
```

`scan` saves the nuclei as `batch` does, one folder per point:
`data/scan/point_0012/nucleus_0003.h5`. `pack` puts the nuclei of each
point in one file, `point_0012.tar` (not compressed): a few big files copy
much faster than many small ones. `tar xf point_0012.tar` gives the folder
back, to use `hic`, `compare` or `export` on one point. `score` reads the
folders and the tars. Like `hic`, it counts the contacts itself: change the
distance with `-d` and the bin size with `-r`.

`data/scan/scores.csv` gives the ratios of each point, best first. `gap` is
the mean distance of the 10 ratios to 1 (0 = perfect, 0.1 = 10 % off);
`gap_weighted` is the same where the noisy ratios count less.

Add `--viewpoint V:116167` to also compare how the genome looks from one
place, here the DNA break of SHERPA, towards the other chromosomes:
`viewpoint correlation` (1 = same peaks and troughs) and
`viewpoint chromosome gap` (0 = each chromosome gets the right share).

On a cluster, cut the scan in shards, one per computer: `--shards 4
--shard 0` on the first one, `--shard 1` on the second... For CC-IN2P3, see
`bash/in2p3/submit_scan.sh`. Points or nuclei can be added later: raise them
in the YAML and run again in the same folder.

## Units

- **kT**: the energy of thermal agitation, the unit of all energies.
  1 kT = 4.2·10⁻²¹ J = 4.2 pN·nm = 0.6 kcal/mol (at 30 °C). A cost of
  1 kT is easily paid, 20 kT almost never.
- **Bead size** b: chosen so that the N beads fill a share `density` of the
  nucleus: density = N·b³ / (2·radius)³. At 2 kb, b = 37.5 nm.
- **Bend**: θ is the angle between two bonds (0 = straight). It costs
  E = κ·(1 − cos θ) kT, with κ = `stiffness_kt`.
- **Persistence length** P: the length over which the chain keeps its
  direction. P = −b / ln⟨cos θ⟩. For a smooth chain, P ≈ κ·b. On the grid
  there are only a few angles and some bonds have length 0, so that formula
  is wrong: we measured κ = 1.84 → P = 49 nm (not 69). The same stiffness as
  a bending rigidity: A = P·kT ≈ 205 pN·nm².
- **Springs** (loops, centromeres, telomeres): E = ½·k·d² kT, with
  k = `spring_kt` and d the stretch in beads (beyond the tolerance, or
  beyond touching for loops). Loops grow linearly beyond 3 beads.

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
| `msd.py`                   | locus motion, duration of one step       |
| `scan.py`                  | search for the best settings             |
| `herbert2017_msd.tsv`      | locus motion in live cells               |
| `cli.py`                   | the `chromattice` command                |
| `pool.py`                  | several processes, or one for debugging  |

Run the tests with `pytest`.

`python -m chromattice` works like `chromattice` (handy in an IDE). PyCharm
finds a ready-made run configuration for each command in `.run/`. With
`-w 1`, everything runs in one process, so a debugger stops at
breakpoints. Not in `engine.py`, compiled by Numba: set the environment
variable `NUMBA_DISABLE_JIT=1` to debug it, with `configs/test.yaml` (it gets
100 to 1000 times slower).
