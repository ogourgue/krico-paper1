# F4: from the subarea of release to the subarea of fate

Where the particles released in a subarea are when their outcome is
decided, outcome by outcome: the source-to-fate matrices of the revised
Figure 4.

- `aggregate.py` writes `data/fate_counts.nc`: particles by spawning date,
  release subarea, fate subarea and stored outcome. The fate position is
  the one stored in the files (`final_lon`, `final_lat`).
- `summary.py` reads it and writes `data/fate_matrix.csv` (per outcome and
  pair of subareas: share of the releases of the source, and share of the
  releases of the domain, both as season means), `data/retention.csv` (per
  outcome and source: share found in the source subarea itself, main other
  destination) and `data/arrivals.csv` (per outcome and fate subarea: what
  arrives there, the share released there, main other origin).

The matrices are not a connectivity study: the position is taken at a
different moment for each outcome.

| Outcome | Fate position |
|---|---|
| Recruits (both classes), M5 | Day of the sea-ice advance |
| M4 | Day the run of days under ice becomes too long |
| M6, censored, exited the domain | Last day with a position |
| M1, M3 | Release: the rules act before it |

A fate position outside every subarea is counted in `outside`. Both
subareas follow the 0.05° raster rule of `common.py`, the helper file
shared, as identical copies, with the other folders written for v3.0.0.

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py        # about 20 minutes
python summary.py
```

The folders `F4_source_maps/` and `F5_destination_maps/` hold the maps of
the submitted version (dataset v2.0.0), which move to the Supporting
Information.
