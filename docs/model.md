# The model

Each chromosome is a chain of **beads**, 1 bead = 2 kb of DNA. The beads
sit on the sites of a **grid** and move by jumping to a neighbouring site.

Why a grid? It is fast (is this site taken? one number to read) and simple
(no forces, no velocities).

![The 3 cubic lattices](../img/lattices.svg)

| Grid | Neighbours of a site |
|---|---|
| Simple cubic | 6: chains look like staircases |
| BCC | 8 |
| **FCC, used here** | **12**: chains bend the most freely |

Two beads that follow each other are on neighbouring sites, or on the same
site: the chain can stretch and shrink a little.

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

| Setting | Meaning |
|---|---|
| `loops.active_sites` | share of the Scc1 peaks that are barriers in each nucleus. High peaks are drawn more often. Lower: larger loops |
| `loops.cohesins_per_mb` | how many cohesins land and slide. Two between the same barriers make one loop |

A **barrier** is a place where a cohesin is already bound. It stops the
others, and makes no loop by itself. The Scc1 peaks come from a real
experiment (Costantino 2020). Barriers too close to each other make no loop.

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
