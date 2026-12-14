# Time: how long is one step?

Monte Carlo has no clock: a step is "each bead tried to move once". To
turn steps into seconds, we compare how far loci move in the simulation
and in live cells.

## MSD

The **mean square displacement** of a locus after a time t:

MSD(t) = average of (position at t₀ + t − position at t₀)²

It grows with t: fast at first, then slower, because the chain and the
nucleus hold the locus back. Under a microscope only 2 of the 3 directions
are seen: MSD 2D = ⅔ · MSD 3D.

## Calibration (`chromattice msd`)

1. Saved nuclei are restarted from their last frame, with many frames
   (one every 50 steps), and 4 loci of chromosome IV are followed.
2. Their MSD is computed, in µm², against the number of steps.
3. The reference: the same loci in live cells (Herbert et al. 2017,
   `src/chromattice/herbert2017_msd.tsv`).
4. The step duration that puts the simulated curves on the measured ones
   is the answer. The curves are compared in log, so that a 10 % gap
   counts the same at 0.5 s and at 10 s.

Result at 2 kb: **1 step ≈ 0.11 ms** (0.07 to 0.18 ms depending on the time
scale used). A nucleus of 900 000 steps is then ~100 s of real time.

## Limits

- The simulated MSD rises less steeply than the measured one (exponent
  ~0.5 against ~0.65). So the answer depends a little on the time scale:
  `calibration.txt` gives it for short and long times.
- The locus Gr4, 20 kb from a telomere, is left out of the fit: telomeres
  slid along the wall too freely. The last 40 kb of each chromosome now
  move 10 times less often (`telomeres.mobility`, `slow_kb`). This changes
  the speed, not the equilibrium shapes.
