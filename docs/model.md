# The model

Each chromosome is a chain of **beads**, 1 bead = 2 kb of DNA. The beads
sit on the sites of a **grid** and move by jumping to a neighbouring site.

Why a grid? It is fast (is this site taken? one number to read) and simple
(no forces, no velocities).

![The 3 cubic lattices](../img/lattices.svg)

Orange: one site and its bonds to the neighbours that this cube shows. The
others are in the next cubes.

| Grid | Neighbours of a site |
|---|---|
| Simple cubic | 6: chains look like staircases |
| BCC | 8 |
| **FCC, used here** | **12**: chains bend the most freely |

Two beads that follow each other are on neighbouring sites, or on the same
site: the chain can stretch and shrink a little.

### Which sites can a bead use?

Sites have whole coordinates (x, y, z), and only those where **x + y + z is
even** exist: one point out of two. The FCC cube drawn above has a side of 2.

Pythagoras gives their distance to (0, 0, 0): √(x² + y² + z²). Two neighbours
are √2 apart, and this is the width of a bead.

| Point | x + y + z | Distance | In bead widths |
|---|---|---|---|
| (1, 0, 0) | 1, odd: **not a site** | | |
| (1, 1, 0) | 2 | √(1 + 1 + 0) = √2 | 1: a neighbour |
| (2, 0, 0) | 2 | √(4 + 0 + 0) = 2 | 1.41 |
| (2, 1, 1) | 4 | √(4 + 1 + 1) = √6 | 1.73 |
| (2, 2, 0) | 4 | √(4 + 4 + 0) = √8 | 2 |

**Why 12 neighbours?** Two coordinates change by +1 or −1, the third stays:
3 choices of the third × 4 choices of signs = 12. The sum stays even, so a
bead never leaves these sites.

These distances also set how many beads count as contacts around a bead: see
[the capture radius](scoring.md#what-is-a-contact).

## The nucleus

| Part | In the model |
|---|---|
| Nucleus | a sphere of radius 1 µm |
| Beads | fill 6.85 % of the sphere (`density`), which makes them 45 nm wide |
| SPB | on one side of the nucleus; holds the 16 centromeres at ~290 nm |
| Nucleolus | a crescent against the wall on the other side, closed to chromatin, see below |
| Telomeres | held near the wall |
| rDNA | its ~150 repeats are not simulated: chromosome XII is cut in two there, and both cut ends are pulled into the nucleolus |
| Cohesin loops | tie pairs of beads, see below |

**The nucleolus** is the nucleus minus a large ball, where the chromatin
lives. What is left is a crescent with sharp edges.

| Setting | Meaning |
|---|---|
| `nucleolus.volume_fraction` | its share of the nucleus: 30 %. In real cells, [up to a third](https://pmc.ncbi.nlm.nih.gov/articles/PMC5558912) |
| `nucleolus.wall_fraction` | share of the wall it covers: 50 %, chosen by eye, not measured. Larger: thinner crescent |

## The loops

![How cohesins make loops, in 4 steps](../img/loops.svg)

1. Each nucleus draws its **barriers** among the Scc1 peaks (grey): places
   where a cohesin is already bound. High peaks are drawn more often.
2. A cohesin lands anywhere and slides both ways until a barrier stops it.
   Here it passes b and c, which are not barriers.
3. In another nucleus, c is a barrier too: the loops are smaller. Loops sit
   side by side, never crossed.
4. Each cohesin that slid is a spring between its two barriers: the DNA
   between them makes a loop.

| Setting | Meaning |
|---|---|
| `loops.active_sites` | share of the Scc1 peaks that are barriers in each nucleus. Lower: larger loops |
| `loops.cohesins_per_mb` | how many cohesins land and slide. Two between the same barriers make one loop |

A barrier makes no loop by itself, and barriers too close to each other make
none. The Scc1 peaks come from a real experiment (Costantino 2020).

## The energies

In **kT**, the energy of thermal agitation: a cost of 1 kT is easily paid,
20 kT almost never. d = distance too far, in beads.

| What costs energy | Energy | Setting |
|---|---|---|
| Bending the chain by an angle θ | κ · (1 − cos θ) | `chromatin.stiffness_kt` (κ) |
| Centromere too close to the SPB or too far | ½ · k · d² | `centromeres.*` |
| Telomere off the wall | ½ · k · d² | `telomeres.spring_kt`, `tolerance_nm` |
| Stretching a cohesin loop | ½ · k · d², linear beyond 3 beads | `loops.spring_kt` |
| rDNA outside the nucleolus | pull × how far out, in nucleus radii | `nucleolus.rdna_pull_kt` |
| **Gain**: two telomeres in contact | − attraction | `telomeres.attraction_kt` |

Forbidden: leaving the nucleus, entering the nucleolus (except the rDNA),
two beads on one site (except two that follow each other).

All the settings, with their units: [`configs/g2m_2kb.yaml`](../configs/g2m_2kb.yaml).

**Stiffness.** κ = 1.25 gives a persistence length (the length over which
the chain keeps its direction) of 43 nm. The usual formula
κ × bead size would say 56 nm: it is wrong on a grid.
