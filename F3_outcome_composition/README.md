# F3 — Outcome composition

Figure 3: the outcome of the releases by spawning date, one panel per release subarea. Each panel stacks the share of each outcome among the releases of its subarea. The eight subareas are in three groups, each under a heading:

- **(a-d) A window between sea-ice retreat and advance.** 88.3, 48.1, 48.2 and 48.4, west to east: the four subareas with the highest winter readiness.
- **(e-f) Too much sea ice: late retreat, early advance.** 48.5 and 48.6S, where sea ice at spawning (M1) comes first among the outcomes.
- **(g-h) Too little sea ice: no advance.** 48.3 and 48.6N, where almost every release meets no sea-ice advance (M6).

The folder makes the figure and the numbers the text quotes with it: the share of each outcome by spawning date, its season mean per subarea and for the domain, and the shares before, inside and after the window of each subarea.

## What is computed

- **Outcome.** The one stored for each particle in dataset v3.0.0 (GLORYS12 sea ice), with transport. Nothing is classified in this folder: it counts.
- **Ready for winter.** A larva that no rule of the classification removes: it has reached furcilia IV when sea ice advances over it. The winter under sea ice is not simulated, so this is not recruitment. Winter readiness is the share of the releases that are ready for winter. The files, variables and outcomes that hold these larvae keep the word `recruit` of the dataset in their names.
- **Spawning date.** The axis of every curve. A cohort is released 24 days after spawning: the spawning dates run from 22 October to 18 February (19 February in a leap year).
- **Release subarea.** The subarea of the release position, on a 0.05° raster of the CCAMLR shapefile, with 48.6 split at 60°S. The domain is the sum over the subareas, with the particles released outside every subarea (0.13%).

| Outcome | Meaning |
|---|---|
| `recruit_on_shelf_slope` | Ready for winter, found over the shelf or slope (sea floor shallower than 2000 m) at its sea-ice advance |
| `recruit_off_shelf_slope` | Ready for winter, found beyond the shelf and slope |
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
| Ready for winter (`recruits` in the tables) | The two classes together. Their share of the releases is winter readiness |
| M6 and censored | The two outcomes with no sea-ice advance, together. The figure draws them as one |
| Domain | Every release: the sum over the subareas. It is in the tables, not in the figure |
| Window | The run of consecutive dates around the peak of the curve of winter readiness on which that curve is at or above 90% of the peak |
| Before, inside, after | The spawning dates before the window, of the window and after it. The share of an outcome over one of them is the mean of its curve over those dates |

The 90% of the window is a convention, and its dates depend on the closing date of the detection of the sea-ice advance, which is later for the late cohorts. So does the share of M6 by spawning date: an early cohort is tracked for fewer days after 1 April, and an advance that comes later is not seen. The decline of M6 through the season is in part an effect of this.

The order of the rules does not change which larvae are ready for winter: such a larva meets none of the criteria. It decides the outcome of a particle that meets several of them, which takes the first in the order M1, M3, M4, M5, M6.

## Files

| File | Role |
|---|---|
| `aggregate.py` | Counts the particles of every cohort by spawning date, release subarea and outcome; writes `data/outcome_counts.nc` |
| `data/outcome_counts.nc` | Per spawning year, spawning day, release subarea and outcome: number of particles |
| `summary.py` | Computes the curves and the numbers from `data/outcome_counts.nc`; writes the three tables |
| `data/outcome_curves.csv` | The curves, one row per spawning date: the nine outcomes, the larvae ready for winter, and M6 with the censored, for each subarea and the domain |
| `data/outcome_composition.csv` | The season means of the same, one row per subarea and for the domain |
| `data/window_composition.csv` | Per subarea and for the domain, one row per period (before, inside, after the window): its dates and the share of each outcome over them |
| `plot.py` | Draws the figure from `data/outcome_curves.csv` |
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
| `data/outcome_curves.csv` | `plot.py` | `summary.py` |

`aggregate.py` reads three variables of each cohort file (`outcome`, `release_lon`, `release_lat`) and checks the file when it reads it: the dataset version and the sea-ice source, the release and spawning dates, and that the outcome codes are the nine above, in this order.

Python packages: `numpy`, `pandas`, `xarray`, `netCDF4`, `matplotlib`; `aggregate.py` also needs `geopandas` and `shapely`. The Arial font must be installed, or matplotlib falls back to its default font.

## Design of the figure

- **Size and type:** the full-page width of AGU, 190 mm, with two rows of four panels and one legend under them. Every panel is 4:3, which makes the figure 94 mm high. Arial with 8 points as the base size; every other setting keeps matplotlib's default.
- **No panel for the domain.** The share of each outcome in the domain depends on how the releases are spread between the subareas: 48.3 and 48.6N hold a third of the releases and most of the M6 of the domain, whatever the spawning date. The domain is in the tables.
- **Three groups.** The first is the first four subareas of the ranking by winter readiness. The four others are split by the outcome that comes first in their season mean: M1 in 48.5 and 48.6S, M6 in 48.3 and 48.6N. Inside a group the subareas run from west to east.
- **A heading over each group,** from the left edge of its first panel, after the letters of its panels: "(a-d)", "(e-f)", "(g-h)". The figures of the paper carry no title; these headings are the exception, because the grouping is what the figure says.
- **One order for every stack.** From the bottom: the two classes of larvae ready for winter, on-shelf/slope then off-shelf/slope, whose top is winter readiness; then M6, M5, M4, M3 and M1; and the particles that left the domain at the top. Read from the top, the rules come in the order in which they are applied.
- **Colours.** The two classes of larvae ready for winter take the greys they have in Figure 2a. The other outcomes take matplotlib's default colours in the order of the rules: `C0` for M1 to `C4` for M6, and `C5` for the particles that left the domain.
- **The censored particles are drawn with M6.**
- **The letter of each panel stands on a white patch,** because the corner of every panel is filled with colour, and is followed by the code of the subarea.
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

`aggregate.py` took about one minute with eight processes (`--jobs 8`) on a MacBook Pro with an M2 Max and 32 GB. `python aggregate.py --limit 3` reads the first three cohorts only, as a test; give it another `--out`, or it replaces `data/outcome_counts.nc`.
