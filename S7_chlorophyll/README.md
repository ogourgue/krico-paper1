# S7: the chlorophyll seen by the larvae

Chlorophyll is a diagnostic: it changes no outcome. Pass 2 of dataset
v3.0.0 stores, for every particle, the mean chlorophyll at its positions
over two periods of its life (the calyptopis window and the furcilia
window), in a satellite climatology and in a model hindcast. This folder
reduces every index of pass 2, so that the index shown in the paper can be
chosen without another pass over the files.

- `aggregate.py` reads the pass 1 and the pass 2 file of each cohort and
  writes `data/chlorophyll.nc`:
  - per cohort and release subarea, over all particles: the number with a
    value, the sum and the sum of logarithms of each index (arithmetic and
    geometric means, and the share of particles with a value);
  - over the years, by spawning date, release subarea and outcome: the
    distribution of each index, in bins of a tenth of a decade from 0.001
    to 100 mg m⁻³;
  - the two products on the same days: satellite mean against the model
    surface value matched to it, as a two-way distribution and as the
    moments of their logarithms.
- `summary.py` reads it and writes `data/chlorophyll_curves.csv` (each
  index by spawning date, per subarea), `data/chlorophyll_summary.csv`
  (season means, coverage, dates of the highest and lowest value),
  `data/chlorophyll_by_outcome.csv` (median and quartiles by outcome) and
  `data/product_agreement.csv` (ratio of the geometric means and
  correlation of the logarithms of the two products).

| Index | Pass 2 variable | Days counted |
|---|---|---|
| `satellite_mean`, `satellite_median` | `chl_satellite_mean`, `chl_satellite_median` | Every day with a satellite value |
| `satellite_mean_min10`, `satellite_median_min10` | The same | Days resting on at least 10 observations |
| `model_surface`, `model_mean_200m` | `chl_model_surface`, `chl_model_mean_200m` | Every day with a model value |
| `model_at_depth` | `chl_model_at_depth` | Days with a model value at the depth of the particle |
| `model_surface_matched`, `model_surface_matched_min10` | `chl_model_surface_matched` | The days of the satellite index |

A curve is the mean over the spawning years of the cohort means, and a
season mean its mean over the 120 common spawning dates, as for
recruitment potential.

Each pass 2 file is checked when it is read: dataset version, release
date, the same particles in the same order as the pass 1 file, and the two
bounds of the windows equal to those of pass 1.

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py        # reads both sets once
python summary.py
```
