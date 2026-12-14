# Monte Carlo: how beads move

## One try

The engine (`engine.py`, `run_steps`) repeats this:

![One try: draw a bead, draw a jump, accept or refuse](../img/mc_move.svg)

*Drawn on a flat slice of the grid (6 neighbours per site; 12 in 3D).*

1. **Draw a bead** at random.
2. **Draw a jump** among the ones that keep the chain connected: its two
   neighbours in the chain do not move, so the bead may only go where it
   stays next to both.
3. **Is the new site free?** One bead per site, except two chain
   neighbours (bond of length 0). If not, the try fails.
4. **Energy change** ΔE = energy after − energy before: the site rules,
   the 3 angles around the bead, its telomere or loop partner (see
   [model.md](model.md)).
5. **Metropolis rule**: accept or refuse.

**1 step = N tries**, N being the number of beads (6045 at 2 kb): on
average, each bead tries to move once.

## The Metropolis rule

![Chance to accept a jump, against the energy change](../img/metropolis.svg)

- ΔE ≤ 0 (the jump lowers the energy): **always accepted**.
- ΔE > 0: accepted with probability **e^(−ΔE)**. Draw a number between 0
  and 1; accept if it is below e^(−ΔE).

| ΔE | Chance to accept |
|---|---|
| 0.5 kT | 61 % |
| 1 kT | 37 % |
| 3 kT | 5 % |
| 10 kT | 0.005 % |
| forbidden (infinite) | 0 |

Why this rule? After many tries, each shape is visited with a probability
proportional to e^(−E): the Boltzmann law of a system at temperature T.
Going uphill now and then is what makes thermal agitation.

## Random numbers and nuclei

Every random draw comes from one generator started from a **seed**. Same
settings + same seed = exactly the same nucleus. Another seed = another
nucleus: another start, other cohesin loops, other jumps.

So **one seed = one cell**. Cell-to-cell variability is the spread between
seeds, and a Hi-C map is the average of many nuclei, as the experiment
averages millions of cells. How much a result moves from one set of nuclei
to another is measured in [scoring.md](scoring.md) (the "noise").

Each nucleus keeps a few **frames**: its positions at a few moments (20
frames, 10 000 steps apart). Frames of one nucleus look alike; more nuclei
help much more than more frames.

## Pivot moves

Bead by bead, a long arm turns very slowly. During the warmup only, the
engine also tries **pivots** (`pivot_moves`): take a bead, and turn or
mirror the whole end of the chain after it, like a cube is turned.

![A pivot: the end of the chain turns around one bead](../img/pivot.svg)

The end keeps its shape; only the angle at the pivot changes. Its new
sites must be free, and the pivot is accepted by the same Metropolis rule,
so the final shapes follow the same law. It is not a real motion (a whole
arm jumps through others), so it is switched off when positions are saved. See [equilibrium.md](equilibrium.md).

## Speed

About 5 000 steps per second on one core; ~3 300 per core when 20 nuclei
run at once on a 14-core PC. One nucleus (900 000 steps) takes a few
minutes. The engine is compiled by Numba (Python turned into machine
code).
