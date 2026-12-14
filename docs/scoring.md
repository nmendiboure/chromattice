# Comparing with a real Hi-C map: `compare` and `score`

`chromattice compare` compares the nuclei of one folder with a real map.
`chromattice score` does the same comparison for every point of a scan,
then fits a **predicted model** to guess better settings. Same functions,
same numbers (`compare.py`).

## 1. From nuclei to a map

1. **Contacts.** In each saved frame, two beads closer than 60 nm (`-d`)
   are in contact. All the frames of all the nuclei are added up.
2. **Bins.** Beads are grouped by 10 kb of DNA (`-r`): the map is a table
   of contacts between bins, like the real one.
3. **Same treatment for both maps:**
   - keep only the bins with data in both (repeated DNA has almost none in
     the experiment), and drop the rDNA;
   - drop the contacts inside a bin and with the next bin: there are so
     many that they would hide everything else, and the experiment
     measures them badly;
   - **ICE balancing**: rescale the bins until every bin has the same
     total. In the experiment some bins are easier to detect than others;
     this removes it. It also removes the total number of contacts, which
     means nothing (more nuclei, more sequencing).

## 2. The ratios

A ratio = contacts of the simulation / contacts of the experiment, added
over a group of pairs of bins.

| Reading | Means |
|---|---|
| 1 | as many contacts as in real cells |
| 1.2 | 20 % too many |
| 0.8 | 20 % too few |
| 0.5 | half of them missing |

Target: every ratio between 0.8 and 1.2.

| Ratio | Pairs of bins |
|---|---|
| `20 - 40 kb` ... `640 - 1500 kb` | on the **same chromosome**, this far apart along the DNA |
| `different chromosomes` | on **two different chromosomes** |
| `between centromeres` | the centromere bins of two chromosomes |
| `between telomeres` | the end bins of two chromosomes |
| `across the rDNA` | 100 kb on each side of the rDNA, on chromosome XII |

Balancing gives every bin the same total, so ratios are **relative**: if a
group has too many contacts, others must have too few. That is why a
setting often raises some ratios and lowers others.

## 3. The correlations

Ratios say **how many** contacts; correlations say whether they are **in
the right places**. A correlation compares two lists of numbers, pair of
bins by pair of bins: the simulated values and the real ones. We use the
**Pearson** coefficient r:

| r | Means |
|---|---|
| 1 | where the experiment is high, the simulation is high too |
| 0 | no link |
| −1 | opposite |

- `correlation same chromosome`: pairs on one chromosome. It is easily
  high (~0.85): in both maps contacts drop with the distance along the DNA.
- `correlation different chromosomes`: pairs on two chromosomes. Lower
  (~0.25): there is no such drop, the signal is in details (centromeres
  around the SPB, telomeres at the wall), and each pair has few contacts,
  so both maps are noisy. Compare its values with each other, not with 1.

### Seen from one place (`--viewpoint`)

`--viewpoint V:116167` (the DNA break of SHERPA) looks at the row of that
bin only, towards the other chromosomes:

- `viewpoint correlation`: Pearson r between its simulated and real
  contacts, bin by bin.
- `viewpoint chromosome gap`: its contacts added per chromosome, simulation
  / experiment, then the mean distance to 1 (in log, see below). 0 = each
  chromosome gets the right share.

## 4. The noise of a ratio

A ratio from 60 nuclei is not exact: other nuclei would give a slightly
different one. To measure how much, each point's nuclei are cut in two
halves (1st, 3rd, 5th... and 2nd, 4th...). The ratio is computed for each
half; the gap between the two halves, over all the points, gives the
**noise** of that ratio: 0.05 = it moves by about 5 % from one set of nuclei
to another.

Long distances and the rDNA are noisy (few contacts), short distances are
not. Get more nuclei to lower the noise: twice as many nuclei, noise
divided by 1.4.

## 5. One number per point: `gap` and `gap_weighted`

How far a ratio is from 1 is measured in log: |log(ratio)|. In log, 2× too
many and 2× too few are equally bad, and 0.1 ≈ 10 % off.

- **`gap`** = the mean of |log(ratio)| over the ratios. 0 = perfect.
- **`gap_weighted`** = the same mean, but each ratio weighs
  1 / (noise² + 0.05²): a noisy ratio counts less, as its error may be
  luck. Below 5 % of noise all ratios weigh the same. Points are ranked by
  `gap_weighted`.

Example: ratios 1.1, 0.9 and 1.0 give |log| 0.095, 0.105, 0: gap = 0.067.

Correlations and viewpoint numbers are in the tables, but not in the gaps.

## 6. The predicted model

A scan simulates 257 points. The predicted model guesses the ratios of
**settings that were not simulated**, to find better ones.

**What it is.** For each ratio, a formula fitted on the points
(`model.py`):

log(ratio) = a + b₁·x₁ + c₁·x₁² + b₂·x₂ + c₂·x₂² + ...

x is the place of a setting in its range, from −0.5 (lowest) to +0.5
(highest), in log scale when the range is log. Each setting gets a straight
line plus a curve (x²), so the formula can find a best value in the middle
of a range. It has no term mixing two settings: it assumes their effects
add up. For 10 settings, 21 numbers per ratio, fitted on 257 points.

**Least squares.** The numbers a, b, c are the ones that make the sum of
(measured − predicted)² over all the points as small as possible.

**Is it right?** Checked on points it did not see: the points are cut in
5 groups; each group is predicted by a formula fitted on the 4 others
(*cross-validation*). The gap between predicted and measured is the
**prediction error** of each ratio (`model_check.csv`, `model_check.pdf`).
An error close to the noise of the ratio is as good as it gets.

**Effects.** From the formula: how much each ratio changes when one setting
goes from the bottom to the top of its range, the others in the middle
(`effects.csv`, `effects.pdf`). +10 = this ratio is 10 % higher at the top
of the range; −10 = 10 % lower; 0 = this setting does not touch it.

**Best predicted settings.** The settings with the lowest predicted
`gap_weighted`, inside the ranges of the scan. To find them, start from 200
random places and from each one walk downhill (the L-BFGS-B method follows
the slope and stays inside the ranges); keep the lowest end.

**Use it with care.** It is a guess: check it by simulating it
(`best_predicted.yaml`). If a best value is at the edge of its range, the
formula extrapolates there: widen that range in the next scan.

## 7. What `score` writes

In `<scan>/score/` (the tables open in Excel or LibreOffice):

| File | Content |
|---|---|
| `summary.txt` | everything below in a few lines (also printed) |
| `scores.csv` | one row per point, best first: settings, number of nuclei, ratios, correlations, viewpoint, `gap`, `gap_weighted`. Point 0 = the base config |
| `noise.csv` | noise of each ratio and its weight in `gap_weighted` |
| `best_scanned.yaml` | config of the best point, ready for `chromattice batch` |
| `best_predicted.yaml`, `best_predicted.csv` | config and values of the best predicted settings |
| `effects.csv` | effect of each setting on each ratio, % |
| `model_check.csv` | prediction error of each ratio (0.05 = 5 %) |
| `ratios.pdf` | the ratios of every point (grey), of the base config, the best point and the best predicted settings |
| `settings.pdf` | `gap_weighted` of every point against each setting: where good points sit |
| `effects.pdf` | the effects, as a colored table |
| `model_check.pdf` | measured against predicted, for points the model did not see |
| `noise.pdf` | noise of each ratio |

## 8. Reading a scan, step by step

1. `summary.txt`: where is the base config (point 0) in the ranking? A
   point clearly better than it is worth a look.
2. `ratios.pdf`: which ratios stay off whatever the settings (grey spread
   away from 1)? Those are limits of the model, not of the settings.
3. `effects.pdf`: which settings move which ratios, and whether two ratios
   pull in opposite directions.
4. `model_check.pdf`: can the predicted settings be trusted?
5. Check `best_predicted.yaml` with 60 nuclei, then `compare`:

   ```bash
   chromattice batch -c scan2/score/best_predicted.yaml -n 60 -o data/scan2_best
   chromattice hic -i data/scan2_best
   chromattice compare -i data/scan2_best -e real_map.mcool
   ```
