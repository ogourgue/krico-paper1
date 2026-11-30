# S4: sensitivity to the thresholds, and overlap of the criteria

How much the classification depends on each of its parameters, and what
the fixed order of the rules hides. Both analyses derive the outcome of
every particle again from the diagnostics stored in dataset v3.0.0, with
the `krico_recruitment` package: no rule is written here.

- `sweep.py` writes `data/sweep.nc`: particle counts by spawning date,
  release subarea and outcome under each variant, one parameter differing
  from the baseline at a time. The default list:

  | Parameter | Baseline | Variants |
  |---|---|---|
  | Sea ice at spawning (M1) | 0.80 | 0.70, 0.90 |
  | Cold limit (M3) | −1 °C, hatching at 1000 m | off, −1.5, −0.5 °C; hatching at 530 m |
  | Sea ice during calyptopis (M4) | 0.40 | 0.20, 0.30, 0.50, 0.60 |
  | Days under that ice (M4) | 10 | 5, 15 |
  | Development rate | 1 | 0.65 to 1.20 in steps of 0.05 |
  | Stage at the advance | FIV | FIII, FV |
  | Shelf/slope depth | 2000 m | 1500, 3000 m |
  | Opening of the advance detection | 1 April | 15 March, 15 April |

  `--add PARAMETER=VALUE` adds a variant, `--only` runs a chosen list.
- `compare.py` reads it and writes `data/sweep_summary.csv`: per variant
  and subarea, the season mean and raw peak of recruitment potential, the
  share of each outcome, the dominant constraint and the rank of the
  subarea.
- `overlap.py` writes `data/criteria_overlap.nc` and `.csv`: particles by
  the criteria they meet, each criterion evaluated whatever the others say
  (M1, M3, M4, the state at the advance or at the end of tracking), and the
  M4 particles whose advance came before their starvation day.

`common.py` is the helper file shared, as identical copies, with the other
folders written for v3.0.0.

Limits, all from what the dataset stores: the rate variants rescale the
stored development and are slightly approximate; the rate cannot be
combined with another M4 threshold or go below 0.633; another opening date
is evaluated at the baseline stage, shelf/slope depth and rate only.

```bash
export KRICO_POST=/path/to/krico-post-production
python sweep.py            # about 2 hours for the default list
python compare.py
python overlap.py          # about 20 minutes
```
