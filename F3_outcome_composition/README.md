# F3 — Outcome composition

Figure 3: the outcome of the releases, by spawning date and per release subarea.

- **(a) The domain by spawning date.** The share of each outcome, stacked.
- **(b) The release subareas.** One stacked bar per subarea: the season mean of the same shares.
- **(c) to (f) Four subareas by spawning date.** As (a), for the subareas that hold most of the recruits: 88.3, 48.1, 48.2 and 48.4, as shares of the releases of the subarea.

The folder makes the figure and the numbers the text quotes with it: the share of each outcome by spawning date, its season mean per subarea, and the shares before, inside and after the window of each subarea.

## What is computed

- **Outcome.** The one stored for each particle in dataset v3.0.0 (GLORYS12 sea ice), with transport. Nothing is classified in this folder: it counts.
- **Spawning date.** The axis of every curve. A cohort is released 24 days after spawning: the spawning dates run from 22 October to 18 February (19 February in a leap year).
- **Release subarea.** The subarea of the release position, on a 0.05° raster of the CCAMLR shapefile, with 48.6 split at 60°S. The domain is the sum over the subareas, with the particles released outside every subarea (0.13%).

| Outcome | Meaning |
|---|---|
| `recruit_on_shelf_slope` | Recruit, found over the shelf or slope (sea floor shallower than 2000 m) at its sea-ice advance |
| `recruit_off_shelf_slope` | Recruit, found beyond the shelf and slope |
| `M1_spawning_under_ice` | Compact sea ice at spawning |
| `M3_cold_sensitivity` | Water too cold for the embryo |
| `M4_calyptopis_starvation` | Calyptopis too long under sea ice |
| `M5_overwintering_stage` | Not at furcilia IV at its sea-ice advance |
| `M6_overwintering_habitat` | No sea-ice advance while the particle is tracked |
| `censored` | The same, with sea ice rising at the end of tracking |
| `exited_domain` | Left the model domain |

| Quantity | Definition |
|---|---|
| Curve | Particles of one outcome as a share of the subarea's own releases, per spawning date: the mean over the 32 spawning years of the rate of each cohort |
| Season mean | Mean of the curve over the 120 spawning dates that exist in every year (22 October to 18 February) |
| Recruits | The two classes of recruits together: recruitment potential |
| M6 and censored | The two outcomes with no sea-ice advance, together. The figure draws them as one |
| Window | The run of consecutive dates around the peak of the curve of the recruits on which that curve is at or above 90% of the peak |
| Before, inside, after | The spawning dates before the window, of the window and after it. The share of an outcome over one of them is the mean of its curve over those dates |

The 90% of the window is a convention, and its dates depend on the closing date of the detection of the sea-ice advance, which is later for the late cohorts. So does the share of M6 by spawning date: an early cohort is tracked for fewer days after 1 April, and an advance that comes later is not seen. The decline of M6 through the season is in part an effect of this.

The order of the rules does not change who recruits: a recruit meets none of the criteria. It decides the outcome of a particle that meets several of them, which takes the first in the order M1, M3, M4, M5, M6.

## Files

| File | Role |
|---|---|
| `aggregate.py` | Counts the particles of every cohort by spawning date, release subarea and outcome; writes `data/outcome_counts.nc` |
| `data/outcome_counts.nc` | Per spawning year, spawning day, release subarea and outcome: number of particles |
| `summary.py` | Computes the curves and the numbers from `data/outcome_counts.nc`; writes the three tables |
| `data/outcome_curves.csv` | The curves, one row per spawning date: the nine outcomes, the recruits, and M6 with the censored, for each subarea and the domain |
| `data/outcome_composition.csv` | The season means of the same, one row per subarea and for the domain |
| `data/window_composition.csv` | Per subarea and for the domain, one row per period (before, inside, after the window): its dates and the share of each outcome over them |
| `plot.py` | Draws the figure from `data/outcome_curves.csv` and `data/outcome_composition.csv` |
| `outcome_composition.pdf` | Figure 3 for the submission (AGU takes no PNG) |
| `outcome_composition.png` | The same figure at 500 dpi, for the manuscript draft |

All of these are committed. The tables are in % of the releases.

## What the folder reads

No script reads a file of another figure or analysis folder, and none imports code from the repository.

| Input | Read by | Where it comes from |
|---|---|---|
| `$KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc` | `aggregate.py` | The 3,848 cohort files of dataset v3.0.0 (pass 1), in a clone of krico-post-production |
| `../ccamlr-data/CCAMLR_ASD_EPSG4326.shp` | `aggregate.py` | Bundled in the repository |
| `data/outcome_counts.nc` | `summary.py` | `aggregate.py` |
| `data/outcome_curves.csv`, `data/outcome_composition.csv` | `plot.py` | `summary.py` |

`aggregate.py` reads three variables of each cohort file (`outcome`, `release_lon`, `release_lat`) and checks the file when it reads it: the dataset version and the sea-ice source, the release and spawning dates, and that the outcome codes are the nine above, in this order.

Python packages: `numpy`, `pandas`, `xarray`, `netCDF4`, `matplotlib`; `aggregate.py` also needs `geopandas` and `shapely`. The Arial font must be installed, or matplotlib falls back to its default font.

## Design of the figure

- **Size and type:** the full-page width of AGU, 190 mm, with two rows of three panels and one legend under them. Arial with 8 points as the base size; every other setting keeps matplotlib's default.
- **One order for every stack.** From the bottom: the two classes of recruits, on-shelf/slope then off-shelf/slope, whose top is recruitment potential; then M6, M5, M4, M3 and M1; and the particles that left the domain at the top. Read from the top, the rules come in the order in which they are applied.
- **Colours.** The two classes of recruits take the greys they have in Figure 2a. The other outcomes take matplotlib's default colours in the order of the rules: `C0` for M1 to `C4` for M6, and `C5` for the particles that left the domain.
- **The censored particles are drawn with M6.**
- **The letter of each panel stands on a white patch,** because the corner of every panel is filled with colour. Panels (c) to (f) carry the code of their subarea after the letter.
- **No date is marked.**

## Run

The figure needs only what is committed:

```bash
python plot.py
```

The PDF carries no creation date, so a second run writes the same file.

To compute everything again:

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py --jobs 4     # one spawning year per process
python summary.py
python plot.py
```

`python aggregate.py --limit 3` reads the first three cohorts only, as a test; give it another `--out`, or it replaces `data/outcome_counts.nc`.
