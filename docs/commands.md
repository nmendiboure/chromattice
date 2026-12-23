# Commands

`chromattice <command> -h` gives the same help in the terminal.

## Which command?

| I want to... | Command |
|---|---|
| simulate one nucleus | `run` |
| simulate many nuclei | `batch` |
| see a nucleus in 3D | `export`, `mesh` |
| get the Hi-C map of my nuclei | `hic` |
| compare this map with a real one | `compare` |
| know how long one step lasts | `msd` |
| try many settings | `scan`, `pack`, `score` |

## Options shared by several commands

| Option | Meaning |
|---|---|
| `-c`, `--config` | settings, a YAML file of `configs/` |
| `-i`, `--input` | what to read |
| `-o`, `--output` | where to write |
| `-e`, `--experiment` | real Hi-C map, `.mcool` |
| `-w`, `--workers` | how many at the same time. Default: all the cores. `1`: for a debugger |
| `--plot-format` | figures in `pdf` (default) or `png`. For every command that draws: `run`, `batch`, `compare`, `msd`, `score` |

The real map (`real_map.mcool` below) is in the repository:
`resources/hicmap/AD265_AD266_S288c_1kb.mcool`.

## Simulate

| Command | Writes |
|---|---|
| `chromattice run -c configs/g2m_2kb.yaml -s 1` | `data/g2m_2kb/nucleus_0001.h5` |
| `chromattice batch -c configs/g2m_2kb.yaml -n 100` | `data/g2m_2kb/nucleus_*.h5` |

| Option | For | Meaning |
|---|---|---|
| `-s`, `--seed` | `run` | nucleus number (default: 1). Another number, another nucleus |
| `-n`, `--nuclei` | `batch` | how many nuclei, numbered 1, 2, 3... |
| `-p`, `--plot` | `run` | draw the nucleus in `plots/nucleus_0001.pdf` (`--plot-format` alone does it too) |
| `-p N`, `--plot N` | `batch` | draw N nuclei taken at random (default: 3, `0`: none) |
| `-g`, `--gsd` | both | also write the `.gsd` of each nucleus, for OVITO |
| `-m`, `--mesh` | both | also write `sphere.obj`, the sphere of the nucleus, for OVITO |

The figure is a distance map: how far apart, in nm, two places of the genome
are in this nucleus.

Stopped with Ctrl+C? Run the same `batch` again: finished nuclei are kept.

## Look in 3D

For nuclei already simulated (for new ones: `-g` and `-m` above).

| Command | Writes |
|---|---|
| `chromattice export -i data/g2m_2kb/nucleus_0001.h5` | `nucleus_0001.gsd`, to open in [OVITO](https://www.ovito.org) |
| `chromattice mesh -c configs/g2m_2kb.yaml` | `data/g2m_2kb/sphere.obj`, the sphere of the nucleus, to load with the `.gsd` |

In OVITO, color by *Charge*: one color per chromosome. `mesh`
and `-m` need [Blender](https://www.blender.org) (`blender` in the PATH).

## Compare with a real Hi-C map

| Command | Writes |
|---|---|
| `chromattice hic -i data/g2m_2kb` | `data/g2m_2kb/hic.mcool` |
| `chromattice compare -i data/g2m_2kb -e real_map.mcool` | `data/g2m_2kb/compare/` |

| Option | For | Meaning |
|---|---|---|
| `-d`, `--contact-nm` | `hic` | two beads closer than this are in contact (default: 60 nm) |
| `-r`, `--resolution` | `compare` | bin size (default: 10 000 bp) |

What the numbers mean: [scoring.md](scoring.md).

## Measure the duration of a step

| Command | Writes |
|---|---|
| `chromattice msd -i data/g2m_2kb` | `data/g2m_2kb/msd/` |

| Option | Meaning |
|---|---|
| `-n`, `--nuclei` | how many nuclei to restart (default: 40) |
| `--steps` | length of each restart (default: 200 000; longer gives the same answer) |
| `--every` | steps between two frames (default: 50) |

How it works: [msd.md](msd.md).

## Search for better settings

`configs/scan.yaml` lists the settings to vary and their ranges. One
**point** = one set of values. Point 0 = the base config, unchanged.

| Command | Does | Writes |
|---|---|---|
| `chromattice scan -c configs/scan.yaml` | simulates every point | `data/scan/point_0012/nucleus_0003.h5` |
| `chromattice pack -i data/scan` | one file per point, faster to copy | `data/scan/point_0012.tar` |
| `chromattice score -i data/scan -e real_map.mcool` | ranks the points | `data/scan/score/` |

| Option | For | Meaning |
|---|---|---|
| `--shards`, `--shard` | `scan` | cut the scan in N parts, do part K (from 0) |
| `-d`, `-r` | `score` | as for `hic` and `compare` |
| `--viewpoint V:116167` | `score` | also compare what this place sees (here the DNA break of SHERPA) |

### On the cluster (CC-IN2P3)

A scan is too big for a PC. Install chromattice there too
([README](../README.md)), on the login node: the jobs have no internet. Put
your own paths in `bash/in2p3/submit_scan.sh`, then from that folder:

| Step | Command |
|---|---|
| 1. Start the scan on 10 nodes (~2.5 h) | `./submit_scan.sh scan2 10` |
| 2. Something failed? Same command: only the missing nuclei run | `./submit_scan.sh scan2 10` |
| 3. Copy the scores to the PC | `rsync -av <user>@cca.in2p3.fr:<scans folder>/scan2/score <local folder>/` |

`pack` and `score` run by themselves at the end of the scan. The nuclei stay
on the cluster (~7 GB for a whole scan). To look at one point, copy its
`point_0012.tar` and open it with `tar xf point_0012.tar`: `hic` and
`compare` then work on the folder `point_0012`.
