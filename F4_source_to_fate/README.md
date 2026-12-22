# F4 — Source to fate

Figure 4: where the particles released in a subarea are when their outcome is decided, outcome by outcome. Six matrices, each with the release subarea in its rows and the fate subarea in its columns:

- **(a) Ready for winter,** the two classes together, then **(b) on-shelf/slope** and **(c) off-shelf/slope**, where these larvae are at their sea-ice advance.
- **(d) M4, (e) M5 and (f) M6,** where the particles that are not ready for winter are when their outcome is decided.

The folder makes the figure and the numbers the text quotes with it: for each outcome, the share of the releases of a subarea found in each subarea, the share found in the release subarea itself, and what each subarea receives from the others.

## What is computed

- **Outcome.** The one stored for each particle in dataset v3.0.0 (GLORYS12 sea ice), with transport. Nothing is classified in this folder: it counts.
- **Spawning date.** A cohort is released 24 days after spawning: the spawning dates run from 22 October to 18 February (19 February in a leap year).
- **Release subarea.** The subarea of the release position, on a 0.05° raster of the CCAMLR shapefile, with 48.6 split at 60°S.
- **Ready for winter.** A larva that no rule of the classification removes: it has reached furcilia IV when sea ice advances over it. The winter under sea ice is not simulated, so this is not recruitment. Winter readiness is the share of the releases that are ready for winter. The files, variables and outcomes that hold these larvae keep the word `recruit` of the dataset in their names.
- **Fate position and fate subarea.** The position stored with the outcome (`final_lon`, `final_lat`): where the particle is on the day its outcome is decided. The fate subarea is the subarea of that position, by the same raster. A position inside the domain and outside every subarea is counted in `outside`.

The day of the fate position differs between the outcomes:

| Outcome | Meaning | Day of the fate position |
|---|---|---|
| `recruit_on_shelf_slope` | Ready for winter, found over the shelf or slope (sea floor shallower than 2000 m) at its sea-ice advance | Sea-ice advance |
| `recruit_off_shelf_slope` | Ready for winter, found beyond the shelf and slope | Sea-ice advance |
| `M1_spawning_under_ice` | Compact sea ice at spawning | Release: the rule acts before it |
| `M3_cold_sensitivity` | Water too cold for the embryo | Release: the rule acts before it |
| `M4_calyptopis_starvation` | Calyptopis too long under sea ice | The day the run of days under sea ice becomes too long |
| `M5_overwintering_stage` | Not at furcilia IV at its sea-ice advance | Sea-ice advance |
| `M6_overwintering_habitat` | No sea-ice advance while the particle is tracked | Last day with a position |
| `censored` | The same, with sea ice rising at the end of tracking | Last day with a position |
| `exited_domain` | Left the model domain | Last day with a position |

**The matrices are not connectivity matrices.** The fate position is taken on a different day for each outcome, and for each particle. For a larva ready for winter it is the position at the sea-ice advance, not where the larva spends the winter.

| Quantity | Definition |
|---|---|
| Season mean | Of a number of particles over a number of releases: the mean over the 32 spawning years of the rate of each cohort, then the mean over the 120 spawning dates that exist in every year (22 October to 18 February). Every spawning date has the same weight |
| `pct_of_subarea_releases` | Season mean of the particles of one outcome released in a subarea and found in another, in % of the releases of the release subarea. Over the fate subareas and the nine outcomes, a release subarea sums to 100. It does not depend on how the releases are spread between the subareas |
| `pct_of_domain_releases` | The same particles in % of all releases. Over everything, it sums to 100, and it can be summed along both dimensions. It depends on how the releases are spread between the subareas |
| Ready for winter (`recruits` in the tables) | The two classes together. Their share of the releases is winter readiness |
| M6 and censored | The two outcomes with no sea-ice advance, together. The figure draws them as one |
| Domain | Every release, whatever its subarea |

## Files

| File | Role |
|---|---|
| `aggregate.py` | Counts the particles of every cohort by spawning date, release subarea, fate subarea and outcome; writes `data/fate_counts.nc` |
| `data/fate_counts.nc` | Per spawning year, spawning day, release subarea, fate subarea and outcome: number of particles |
| `summary.py` | Computes the season means from `data/fate_counts.nc`; writes the three tables |
| `data/fate_matrix.csv` | One row per outcome, release subarea and fate subarea: the number of particles, `pct_of_subarea_releases` and `pct_of_domain_releases`. The nine outcomes, the larvae ready for winter, and M6 with the censored |
| `data/by_release_subarea.csv` | One row per outcome and release subarea, and for the domain: the particles of that outcome in % of the releases, the share of them found in their release subarea, and the main other fate subarea with its share |
| `data/by_fate_subarea.csv` | One row per outcome and fate subarea: the particles of that outcome found there in % of all releases, the share of them released there, and the main other release subarea with its share |
| `plot.py` | Draws the figure from `data/fate_matrix.csv` |
| `source_to_fate.pdf` | Figure 4 for the submission (AGU takes no PNG) |
| `source_to_fate.png` | The same figure at 500 dpi, for the manuscript draft |

All of these are committed. A release subarea, or a fate subarea, with no particle of an outcome has no row for it in the last two tables.

## What the folder reads

No script reads a file of another figure or analysis folder, and none imports code from the repository.

| Input | Read by | Where it comes from |
|---|---|---|
| `$KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc` | `aggregate.py` | The 3,848 cohort files of dataset v3.0.0 (pass 1), in a clone of krico-post-production |
| `../ccamlr-data/CCAMLR_ASD_EPSG4326.shp` | `aggregate.py` | Bundled in the repository |
| `data/fate_counts.nc` | `summary.py` | `aggregate.py` |
| `data/fate_matrix.csv` | `plot.py` | `summary.py` |

`aggregate.py` reads five variables of each cohort file (`outcome`, `release_lon`, `release_lat`, `final_lon`, `final_lat`) and checks the file when it reads it: the dataset version and the sea-ice source, the release and spawning dates, that the outcome codes are the nine above, in this order, and that every particle has a fate position.

Python packages: `numpy`, `pandas`, `xarray`, `netCDF4`, `matplotlib`; `aggregate.py` also needs `geopandas` and `shapely`. The Arial font must be installed, or matplotlib falls back to its default font.

## Design of the figure

- **Size and type:** the full-page width of AGU, 190 mm, with two rows of three panels. Every panel is 4:3, which makes the figure 105 mm high. Arial with 8 points as the base size; every other setting keeps matplotlib's default.
- **A cell is a share of the releases of the release subarea** (`pct_of_subarea_releases`), as in Figures 2b and 3. Along a row, the cells of panels (b) to (f) sum, with M1, M3 and the particles that left the domain, to 100.
- **Six panels.** The larvae ready for winter and their two classes in the first row; M4, M5 and M6, in the order of the rules, in the second. M6 is drawn with the censored particles. M1 and M3 have no panel: their fate position is the release position. The particles that left the domain have none either.
- **Rows from the bottom, columns from the left,** both from west to east: 88.3, 48.1, 48.2, 48.3, 48.4, 48.5, 48.6N, 48.6S. The releases outside every subarea (0.13%) have no row; they are in the tables.
- **The cell of the release subarea itself is framed,** so the frames run along the diagonal. A number in a frame is what is found in the release subarea; a number to the right of a frame is what was carried downstream, mostly to the east. Three neighbours are not east of each other: 48.3 lies north of 48.2, 48.5 south of 48.2 to 48.4, and 48.6S south of 48.6N. The westward return of the Weddell gyre (48.6S to 48.5, 48.5 to 48.1) is to the left of the frames.
- **"Outside" is set apart by a line.** It is the last column: inside the domain and outside every subarea, so east of nothing.
- **Each cell carries its value as a whole number.** A cell under 0.5% carries none. The values to two decimals are in `data/fate_matrix.csv`.
- **Shading.** From white, at 0, to the colour of the outcome, at 50% and above: grey for the larvae ready for winter, and for M4, M5 and M6 the colours they have in Figure 3 (`C2`, `C3`, `C4`). The scale is the same in the six panels: the same shade is the same value. The largest value of the larvae ready for winter is 44%; one cell is above 50% (M6 released and found in 48.6N, 76%). The numbers are white from 30%, where the cell is dark. There is no colour bar: the numbers give the values.
- **The letter of each panel stands in the upper left corner,** followed by the name of its outcome, on a white patch. That corner holds the particles released in 48.6S and found in the western subareas: none. `plot.py` stops if the letter would hide a number.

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

`python aggregate.py --limit 3` reads the first three cohorts only, as a test; give it another `--out`, or it replaces `data/fate_counts.nc`.
