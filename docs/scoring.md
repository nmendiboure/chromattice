# Reading the scores

`compare` scores one set of nuclei, `score` every point of a scan. Same
numbers in both.

| Number | Question | Perfect |
|---|---|---|
| **Ratios** | is the **number** of contacts right? | 1 |
| **Correlations** | are the contacts in the right **places**? | 1 |
| **Gaps** | all the ratios in one number | 0 |

## What is a contact?

Two beads whose centres are closer than the **capture radius**, `-d`.

![The neighbours of a bead on the grid, and the capture radius](../img/contacts.svg)

Orange: one bead. Blue: in contact with it, their centre is within the capture
radius (the circle; a sphere in 3D). Grey: too far.

The numbers are the layers of neighbours. They are at fixed distances
([why](model.md#which-sites-can-a-bead-use)):

| Layer | Distance, in bead widths | Sites |
|---|---|---|
| 1 | 1 | 12 |
| 2 | 1.41 | 6 |
| 3 | 1.73 | 24 |
| 4 | 2 | 12 |

Layer n is at √n bead widths, so a radius `-d` reaches the layers up to d²:
1.55² = 2.4, so layers 1 and 2, 12 + 6 = 18 sites. Only the number of layers
within the radius matters:

| `-d`, in bead widths | Layers | Sites around a bead |
|---|---|---|
| 1.2 | 1 | 12 |
| **1.55, default** | 1 and 2 | 18 |
| 1.85 | 1 to 3 | 42 |
| 2.1 | 1 to 4 | 54 |

**Why not in nm?** The width of a bead changes with `nucleus.density`. The same
radius in nm would count more layers at a low density than at a high one, and
the points of a scan could not be compared.

The simulation does not use this radius. To try another one, only `score` or
`hic` has to run again:

```bash
chromattice score -i data/scan -e real_map.mcool -d 1.85 -o data/scan/score_1.85
```

Compare only results made with the same `-d`.

## Before comparing

Both maps get the same treatment:

| Step | Why |
|---|---|
| Bins of 10 kb | to have enough contacts in each |
| Bins without data and the rDNA removed | repeated DNA is badly measured |
| Contacts in a bin or with the next one removed | so many that they hide the others |
| ICE balancing: same total for every bin | some bins are easier to detect than others |

## Ratios

Ratio = contacts in the simulation / contacts in the experiment.
1.2 = 20 % too many, 0.5 = half of them missing. **Target: 0.8 to 1.2.**

| Ratio | Contacts counted |
|---|---|
| `20 - 40 kb` ... `640 - 1500 kb` | same chromosome, at this distance |
| `inside an arm` | same arm of a chromosome, 160 to 640 kb apart |
| `between the two arms` | one end on each side of the centromere, 160 to 640 kb apart |
| `different chromosomes` | two different chromosomes |
| `between centromeres` | centromeres of two chromosomes |
| `between telomeres` | chromosome ends of two chromosomes |
| `across the rDNA` | the two sides of the rDNA. In the tables only: too few contacts to count in the gaps |

Every bin has the same total, so when a ratio goes up, others go down.

**Known limit of the model:** too many contacts `inside an arm`, too few
`between the two arms`. No setting corrects it.

## Correlations

Pearson's r between the two maps, pair of bins by pair of bins.

| Correlation | Usual value | Why |
|---|---|---|
| `same chromosome` | ~0.9 | easy: contacts drop with distance in both maps |
| `different chromosomes` | ~0.5 with 60 nuclei | harder: few contacts, so noisy. **It rises with the number of nuclei**: compare only sets of the same size |

## Gaps

| Gap | Meaning |
|---|---|
| `gap` | how far the ratios are from 1, on average. 0.1 ≈ 10 % |
| `gap_weighted` | the same, but noisy ratios count less. **Ranks the points** (`score` only) |

`gap` is the mean of |log(ratio)|: 2 times too many and 2 times too few are
equally bad. In `gap_weighted`, each ratio weighs 1 / (noise² + 0.05²).

## Noise: is it luck?

`+/-` = how much a number would move if other nuclei had been simulated
(1 standard deviation). A difference below 2 `+/-` may be luck.

It is a bootstrap: draw as many nuclei as there are, with replacement, make
their map, measure again, 30 times. `+/-` is the spread of the 30 results.

| Number | Says |
|---|---|
| `+/-` of a ratio | far from 1 by more than 2 `+/-`? The model is wrong there, not unlucky |
| `perfect model` (`compare`) | the gap that noise alone would give. A gap well above: more nuclei will not help |
| `+/-` of a point (`score`) | noise of its `gap_weighted`, for the 10 best |
| "n points are within..." (`score`) | the points that may be as good as the best |

4 times more nuclei = 2 times less noise. The noise of the real map is not
counted.

For the weights of `gap_weighted`, `score` uses a faster way: it compares two
halves of the nuclei of each point, over all the points.

## What `score` writes

In `<scan>/score/`, or the folder given with `-o`:

| File | Content |
|---|---|
| `summary.txt` | the noise and the 10 best points |
| `scores.csv` | everything, one row per point, best first |
| `noise.csv`, `noise.pdf` | noise of each ratio, and its weight |
| `ratios.pdf` | ratios and correlations of all the points, the best in orange |
| `settings.pdf` | `gap_weighted` against each setting |
| `best_scanned.yaml` | config of the best point, ready for `batch` |

With `--viewpoint V:116167`, two more numbers, for the contacts of this
place with the other chromosomes:

| Number | Meaning |
|---|---|
| `viewpoint correlation` | right places? 1 = perfect |
| `viewpoint chromosome gap` | right share for each chromosome? 0 = perfect |

## After a scan

| Look at | Ask | Then |
|---|---|---|
| `ratios.pdf` | is a ratio wrong for every point? | it is a limit of the model, not of the settings |
| `settings.pdf` | are the good points at the edge of a range? | widen this range in the next scan |
| `best_scanned.yaml` | is the best point really good? | simulate it with more nuclei (below) |

```bash
chromattice batch -c data/scan/score/best_scanned.yaml -n 200 -o data/best
chromattice hic -i data/best
chromattice compare -i data/best -e real_map.mcool
```

Nuclei 1 to 60 are those of the scan; only the next ones are new. The best of
many points was also a bit lucky: expect a slightly larger gap here.
