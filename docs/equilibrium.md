# Equilibrium: forgetting the start

## Why it matters

A simulation has to start from some position. If the nucleus still
remembers it when positions are saved, the result depends on our choice of
start, not on the rules. We only want shapes that the rules alone explain:
the **equilibrium**.

## The start (`start.py`)

1. Each chromosome is a short rod standing on the SPB side, centromere in
   the middle. Its two arms go up or down, **each at random**.
2. All the arms grow together, one bead inserted at a time at a random
   place, until each one has its length.
3. If an arm is trapped (no free site left next to it), everything starts
   again with other rods, 10 tries at most.

Why at random? We measured that the nucleus remembers the direction of the
arms for a very long time. Always sending the two arms of a chromosome
apart made the long-range contacts of the Hi-C map too low (0.65 instead
of ~1): a bias of the start, not a property of the model.

## How the memory was measured

For each chromosome, the angle between its two arms. Started "apart"
(cos = −1) and started "together" (cos = +1), two sets of nuclei must end
with the same angle. With beads moving one by one and telomeres held at
the wall, the two sets were still different after 3 million steps.

## The warmup (`simulate.py`)

Nothing is saved during the warmup (`run.warmup_steps` = 700 000 steps):

| Part of the warmup | Steps | What happens |
|---|---|---|
| Loose | 200 000 | telomeres free: no wall spring, no attraction. The arms can turn. |
| Re-tie | 200 000 | telomeres tied back to the wall little by little, from 0 to full strength |
| Rest | 300 000 | all the rules |
| All along | | 200 pivot tries per step (see [monte_carlo.md](monte_carlo.md)) |

Held at the wall from the start, telomeres pin the arms where they were
born. Pivots turn whole arm ends at once: the arms forget the start in
~300 000 steps instead of ~2 million bead by bead.

Then **20 frames** are saved, 10 000 steps apart, with bead moves only.

With this warmup, the "apart" and "together" starts end at the same angle
between arms (cos ≈ 0.2), and stay there: the start is forgotten.

## Settings

In `run:` of [`configs/g2m_2kb.yaml`](../configs/g2m_2kb.yaml):
`warmup_steps`, `loose_steps`, `retie_steps`, `pivots_per_step`, `frames`,
`steps_per_frame`.
