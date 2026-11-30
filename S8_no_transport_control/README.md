# S8: the classification without transport

What transport changes. Every particle of dataset v3.0.0 is classified a
second time as a larva held where it was released: it stays in its release
cell for the 201 days of a trajectory and experiences the daily sea ice of
that cell and the daily temperature of the level that holds its release
depth. This is the calculation of a static grid on the cells and dates of
the releases; the difference from the classification of the trajectories,
particle by particle, is the effect of transport.

The held larva is classified by the `krico_recruitment` package
(`no_transport.py`, which passes the two series through the function that
reads a trajectory, then `classify.outcome`): no rule is written here. The
diagnostics of the 24 days before release (M1, M3) are those of the pass 1
file, the same with and without transport.

- `control.py` reads the pass 1 files and the release-cell files (pass 0)
  and writes `data/control_counts.nc`: particles by spawning date, release
  subarea and outcome, with transport and held, under the baseline and a
  few variants (sea ice at spawning 0.70 and 0.90, development rate 0.80
  and 1.20, opening of the advance detection on 15 March and 15 April);
  at the baseline, each particle by its two outcomes; and, at the
  baseline, the held larva developing with the mean temperature of the
  upper 250 m, as the larvae of Thorpe et al. (2019) do.
- `summary.py` reads it and writes `data/control_summary.csv` (season mean
  and raw peak of recruitment potential and share of each outcome, with
  transport and held, per variant and subarea), `data/control_curves.csv`
  (the curves by spawning date) and `data/control_paired.csv` (each pair
  of outcomes, in % of the releases).

By construction a held larva never leaves the domain, and its sea floor is
that of its cell: its recruits are in the on-shelf/slope class, except for
about 40 particles per cohort linked to a deeper neighbour of their
release cell. Read the control on both classes together, on M4, M5 and M6.

The release-cell files are an intermediate product of
krico-post-production and are not part of the published dataset.

```bash
export KRICO_POST=/path/to/krico-post-production
export KRICO_GLORYS12_RELEASE_CELLS=/path/to/Pre/GLORYS12_RELEASE_CELLS
python control.py --limit 3        # a test on three cohorts
python control.py --jobs 4         # one spawning year per process, about 3 GB each
python summary.py
```
