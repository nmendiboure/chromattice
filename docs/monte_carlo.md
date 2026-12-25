# Monte Carlo: how beads move

## One try

![One try: draw a bead, draw a jump, accept or refuse](../img/mc_move.svg)

*Drawn on a flat grid (6 neighbours per site; 12 in 3D).*

1. Draw a bead at random.
2. Draw a jump that keeps it next to its two neighbours in the chain. The
   red cross is too far from one of them.
3. Site taken? The try fails.
4. Compute the energy change ΔE (energies: [model.md](model.md)).
5. Accept or refuse: the Metropolis rule.

**1 step** = as many tries as there are beads (6045): each bead tries to
move once, on average.

## The Metropolis rule

![Chance to accept a jump, against the energy change](../img/metropolis.svg)

| Energy change ΔE | Chance to accept |
|---|---|
| goes down, or stays | 100 % |
| + 0.5 kT | 61 % |
| + 1 kT | 37 % |
| + 3 kT | 5 % |
| + 10 kT | 0.005 % |
| forbidden | 0 |

When the energy goes up, the chance is e^(−ΔE). After many tries, shapes
of low energy are seen often and shapes of high energy rarely, as in
nature (Boltzmann's law).

## One seed = one cell

| | |
|---|---|
| Same seed, same settings | exactly the same nucleus |
| Another seed | another cell: another start, other loops, other jumps |

A Hi-C map adds up many nuclei, as the experiment adds up many cells.

## The life of a nucleus

A nucleus must **forget its starting position**, or the result would
depend on how we placed the chromosomes. So nothing is saved at first: this
is the warmup.

| Phase | Steps | What happens |
|---|---|---|
| Start | | chromosomes grow from the SPB side, each arm up or down at random |
| Warmup 1, soft | 20 000 | telomeres free, chains may overlap: the arms mix very fast |
| Warmup 2, tighten | 50 000 | telomeres pulled back to the wall, overlaps cost more and more |
| Warmup 3, rigid | 50 000 | all the rules, no overlap |
| Production | 200 000 | 20 frames, one every 10 000 steps |

Settings: `warmup:` and `production:` in
[`configs/g2m_2kb.yaml`](../configs/g2m_2kb.yaml). One nucleus takes a few
minutes on one core.

**Does it forget?** Yes: on 60 nuclei, neither the direction of the arms
nor the place of the chromosomes keeps any trace of the start. Without the
soft phase, 700 000 steps were not enough.

**More nuclei or more frames?** More nuclei: frames of one nucleus look
alike.

## Pivots: to forget faster

![A pivot: the end of the chain turns around one bead](../img/pivot.svg)

Bead by bead, a long arm turns very slowly. During the warmup, the engine
also turns whole chain ends at once, with the same Metropolis rule. The end
keeps its shape, only the angle at the pivot changes. Most
pivots fail because the end lands on another chain. In the soft phase it
may: the arms forget the start in a few thousand steps.

A pivot is not a real motion (the arm jumps through others), so there are
none in the production.
