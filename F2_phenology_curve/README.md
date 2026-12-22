# F2 — Phenology curve

Figure 2: winter readiness by spawning date.

- **(a) The domain.** The two classes of larvae ready for winter, stacked: on-shelf/slope below, off-shelf/slope above. The top of the stack is winter readiness with transport. The dashed curve is the same classification without transport.
- **(b) The release subareas.** One curve per subarea, both classes, as a share of the releases of the subarea.

The folder makes the figure and the numbers the text quotes with it: season means, peaks and windows per subarea, with and without transport, and the exchange of larvae ready for winter between the two runs.

## What is computed

- **Winter readiness.** The share of the simulated larvae that are ready for winter. A larva is ready for winter when no rule of the classification removes it: it has reached furcilia IV when sea ice advances over it. The winter under sea ice is not simulated, so winter readiness is not recruitment. The two classes say where the larva is at that moment: over the shelf or slope (sea floor shallower than 2000 m), or beyond. The files, variables and outcomes that hold these larvae keep the word `recruit` of the dataset in their names.
- **With transport.** The outcome stored for each particle in dataset v3.0.0 (GLORYS12 sea ice).
- **Without transport.** Every particle is classified a second time as a larva held where it was released. It stays in its release cell for the 201 days of a trajectory, with the daily sea ice of that cell and the daily temperature of the model level that holds its release depth. The rules before release (M1, M3) are evaluated at the release cell and are the same in both runs. A held larva stays over the sea floor of its release cell, so the held larvae ready for winter are not split in classes: the run compares with both classes.
- **Spawning date.** The axis of every curve. A cohort is released 24 days after spawning: the spawning dates run from 22 October to 18 February (19 February in a leap year).
- **Release subarea.** The subarea of the release position, on a 0.05° raster of the CCAMLR shapefile, with 48.6 split at 60°S. The domain is the sum over the subareas, with the particles released outside every subarea (0.13%).

| Quantity | Definition |
|---|---|
| Curve | Winter readiness: the larvae ready for winter as a share of the subarea's own releases, per spawning date: the mean over the 32 spawning years of the rate of each cohort |
| Season mean | Mean of the curve over the 120 spawning dates that exist in every year (22 October to 18 February) |
| Peak | Largest value of the curve over those dates, and its date |
| Window | The run of consecutive dates around the peak on which the curve is at or above 90% of the peak |
| Effect of transport | The curve with transport (both classes) minus the curve without, in points |
| Exchange | Particles ready for winter in both runs, only without transport, only with transport, as season means in % of the releases |

The peak dates are raw, and the 90% of the window is a convention. Both depend on the closing date of the detection of the sea-ice advance, which is later for the late cohorts: a peak date is not an optimum date.

No rule of the classification is written in this folder. The outcome of the held larva is computed by the `krico_recruitment` package of [krico-post-production](https://github.com/ogourgue/krico-post-production), the package that produced the stored outcome.

## Files

| File | Role |
|---|---|
| `aggregate.py` | Counts the larvae ready for winter of every cohort, with and without transport, by spawning date and release subarea; writes `data/recruit_counts.nc` |
| `data/recruit_counts.nc` | Per spawning year, spawning day and release subarea: releases, larvae ready for winter of each class with transport, without transport, and in both runs |
| `summary.py` | Computes the curves and the numbers from `data/recruit_counts.nc`; writes the three tables |
| `data/subarea_curves.csv` | The curves, one row per spawning date: on-shelf/slope class and both classes with transport, and without transport, for each subarea and the domain |
| `data/subarea_summary.csv` | With transport, per subarea and for the domain: season mean, peak and window of the on-shelf/slope class and of both classes; off-shelf/slope share of the larvae ready for winter; contribution of the subarea to the domain season mean |
| `data/transport_effect.csv` | Per subarea and for the domain: season mean, peak and window with and without transport; the effect of transport on the season mean, and its smallest and largest value over the spawning dates; the exchange |
| `plot.py` | Draws the figure from `data/subarea_curves.csv` |
| `phenology_curve.pdf` | Figure 2 for the submission (AGU takes no PNG) |
| `phenology_curve.png` | The same figure at 500 dpi, for the manuscript draft |

All of these are committed.

## What the folder reads

No script reads a file of another figure or analysis folder, and none imports code from the repository.

| Input | Read by | Where it comes from |
|---|---|---|
| `$KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc` | `aggregate.py` | The 3,848 cohort files of dataset v3.0.0 (pass 1), in a clone of krico-post-production |
| `$KRICO_GLORYS12_RELEASE_CELLS/glorys12_release_cells_YYYY.nc` | `aggregate.py` | The release-cell files (pass 0) of krico-post-production: daily sea ice and temperature of every release cell |
| The `krico_recruitment` package | `aggregate.py` | `$KRICO_POST/recruitment` |
| `../ccamlr-data/CCAMLR_ASD_EPSG4326.shp` | `aggregate.py` | Bundled in the repository |
| `data/recruit_counts.nc` | `summary.py` | `aggregate.py` |
| `data/subarea_curves.csv` | `plot.py` | `summary.py` |

`aggregate.py` checks every cohort file when it reads it: the dataset version and the sea-ice source, the release and spawning dates, and that the package gives back the stored outcome of every particle. It also checks that the two sets of files go together: the release cell of every particle is the cell found again from its release position, and the sea ice at spawning of the cohort file is that of the release-cell file.

Python packages: `numpy`, `pandas`, `xarray`, `netCDF4`, `matplotlib`; `aggregate.py` also needs `geopandas` and `shapely`. The Arial font must be installed, or matplotlib falls back to its default font.

## Design of the figure

- **Size and type:** the quarter-page width of AGU, 95 mm, with two panels, one above the other. Every panel is 4:3, which makes the figure 141 mm high. Arial with 8 points as the base size; every other setting keeps matplotlib's default.
- **Panel (a)** is in greys and black, because the domain is none of the subareas: dark grey for the on-shelf/slope class, light grey for the off-shelf/slope class, a solid black curve with transport and a dashed one without.
- **Panel (b)** takes matplotlib's default colours, `C0` to `C7`, for the subareas from west to east. The code of each subarea is written beside its curve, in its colour.
- **No peak date is marked.**

## Run

The figure needs only what is committed:

```bash
python plot.py
```

The PDF carries no creation date, so a second run writes the same file.

To compute everything again:

```bash
export KRICO_POST=/path/to/krico-post-production
export KRICO_GLORYS12_RELEASE_CELLS=/path/to/Pre/GLORYS12_RELEASE_CELLS
python aggregate.py --jobs 4     # one spawning year per process, about 3 GB each
python summary.py
python plot.py
```

`aggregate.py` took 78 minutes with eight processes (`--jobs 8`) on a MacBook Pro with an M2 Max and 32 GB. `python aggregate.py --limit 3` reads the first three cohorts only, as a test; give it another `--out`, or it replaces `data/recruit_counts.nc`.
