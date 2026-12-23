# How long is one step?

**1 step ≈ 0.27 ms** with `configs/g2m_2kb.yaml`. The 200 000 steps of
production are ~55 s of real time (the warmup has pivots, which are not a
real motion).

This number depends on the settings (0.10 ms with a less dense nucleus and
other loops): run `chromattice msd` again when they change.

Monte Carlo has no clock. `chromattice msd` finds this number by comparing
how far DNA moves in the simulation and in live cells.

## How

The **MSD** (mean square displacement) says how far a place of the genome
has moved after a time t, squared and averaged.

1. Restart saved nuclei and follow 4 places of chromosome IV.
2. Compute their MSD against the number of steps.
3. Take the MSD of the same places in live cells (Herbert 2017), against
   seconds.
4. Find the step duration that puts the two sets of curves together.

## Limits

| Limit | Effect |
|---|---|
| The simulated MSD rises less steeply than the real one (t^0.4 against t^0.65) | 0.13 to 0.5 ms, depending on the times compared: see `msd/summary.txt` |
| Telomeres slid too freely along the wall | the last 40 kb of each chromosome are slowed down 10 times (`telomeres.mobility`, `slow_kb`). Shapes do not change, only speed |
| The place near a telomere (Gr4) | not used to find the number |
