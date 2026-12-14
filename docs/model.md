# The model

## Why this project

We want many 3D shapes of the yeast genome (G2/M): the positions of the 16
chromosomes inside the nucleus, cell after cell. SHERPA uses them as a
backdrop: the distance between the DNA break and any other place of the
genome.

The previous model (hoomd-nucleus, molecular dynamics) needed 37 minutes
per nucleus, had many settings, and its Hi-C map was far from the real one.
chromattice aims at the opposite: a few minutes per nucleus on one core,
few settings, a Hi-C map close to the experiment, and code simple enough
to be taken over.

## A polymer on a grid

Each chromosome is a chain of **beads**, 1 bead = 2 kb of DNA. The beads
are not anywhere in space: they sit on the sites of a grid (a *lattice*).
A bead moves by jumping to a neighbouring site.

Why a grid?

- **Fast.** Positions are small integers. Checking that two beads do not
  overlap is reading one number: is this site taken?
- **Simple.** No forces, no velocities, no time step to tune: only an
  energy and a rule to accept or refuse a jump (see
  [monte_carlo.md](monte_carlo.md)).

### Which grid: simple cubic, BCC or FCC

![The 3 cubic lattices](../img/lattices.svg)

| Grid | Neighbours of a site | Directions a bond can take |
|---|---|---|
| Simple cubic | 6 | only along the axes: chains look like staircases |
| BCC (body-centered cubic) | 8 | the diagonals of the cube |
| **FCC** (face-centered cubic) | **12**, all at the same distance | the most directions, the closest to a real chain |

chromattice uses FCC: with 12 directions a chain bends more freely and the
grid shows less. Two consecutive beads are either on neighbouring sites
(bond of length 1) or on the same site (bond of length 0): the chain can
stretch and shrink a little, which lets beads slide along it.

### Difference with molecular dynamics

| | Molecular dynamics (hoomd-nucleus) | Lattice Monte Carlo (chromattice) |
|---|---|---|
| Positions | anywhere in space | sites of a grid |
| What moves a bead | forces, integrated in tiny time steps | random jumps, accepted or not by their energy |
| Cost | forces between all close pairs, every step | one bead and its neighbours per try |
| Time | in the equations | measured afterwards (see [msd.md](msd.md)) |

Both give the same shapes at equilibrium if the energies are the same: the
probability of a shape follows its energy (Boltzmann's law). Only the way
to get there differs.

## The nucleus

- **Size**: a sphere of radius 1 µm. The bead size is chosen so that the
  beads fill a share `density` of it: density = N · b³ / (2 · radius)³. At
  2 kb and density 0.04, b ≈ 37.5 nm.
- **SPB** (spindle pole body): on one side of the nucleus. The
  microtubules hold the 16 centromeres at about 350 nm from it.
- **Nucleolus**: an ellipsoid on the other side, about 30 % of the volume.
  No chromatin inside, except the rDNA.
- **Telomeres**: held near the nuclear wall.
- **rDNA**: the real rDNA (~1 Mb of repeats) is not simulated. Chromosome
  XII is cut in two at the rDNA, and both cut ends are pulled into the
  nucleolus: 16 chromosomes, 17 chains.
- **Cohesin loops**: in each nucleus, cohesins tie pairs of beads, which
  folds the chromosomes into loops. The possible anchors are the Scc1 peaks
  of a real experiment (Costantino 2020); each nucleus draws its own loops.

## Energies

All energies are in **kT**, the energy of thermal agitation (1 kT = 4.2 pN·nm
at 30 °C). A cost of 1 kT is easily paid, 20 kT almost never.

| What | Energy | Setting |
|---|---|---|
| Bending the chain | κ · (1 − cos θ), θ the angle between two bonds | `chromatin.stiffness_kt` (κ) |
| Centromere too far or too close to the SPB | ½ · k · d², d = distance beyond the tolerance, in beads | `centromeres.*` |
| Telomere off the wall | ½ · k · d², same idea | `telomeres.spring_kt`, `tolerance_nm` |
| Two telomeres in contact (< 60 nm) | − attraction | `telomeres.attraction_kt` |
| Cohesin loop stretched | ½ · k · d² up to 3 beads, then grows linearly | `loops.spring_kt` |
| rDNA outside the nucleolus | pull × how far out | `nucleolus.rdna_pull_kt` |
| Forbidden | infinite: outside the nucleus, chromatin in the nucleolus, two beads on one site (except two chain neighbours) | |

Every setting is in [`configs/g2m_2kb.yaml`](../configs/g2m_2kb.yaml), with
its unit.

**Stiffness on the grid.** The persistence length P is the length over
which the chain keeps its direction: P = −b / ln⟨cos θ⟩. For a smooth
chain P ≈ κ · b, but the grid has only a few angles and some bonds of
length 0, so that formula is wrong here: we measured κ = 1.84 → P = 49 nm
(not 69 nm).

## Where it is in the code

| File in `src/chromattice/` | Content |
|---|---|
| `genome.py` | the 16 chromosomes, cut into beads |
| `lattice.py` | the FCC grid, the possible moves, the bending energy |
| `rules.py` | bead size, nucleus, nucleolus, SPB, telomeres: one energy per site |
| `loops.py` | cohesin loops, drawn for each nucleus |
| `start.py` | starting position (see [equilibrium.md](equilibrium.md)) |
| `engine.py` | the Monte Carlo moves (see [monte_carlo.md](monte_carlo.md)) |
