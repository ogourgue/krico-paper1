"""
Tests of the scripts written for dataset v3.0.0.

    export KRICO_POST=/path/to/krico-post-production
    python -m pytest tests -q

Unit tests of the shared helpers, then an end-to-end test: two synthetic
seasons are written (make_synthetic.py), every script is run on them, and
verify_independent.py computes everything again without the helpers and
without the package. Takes about a minute.
"""

from __future__ import annotations

import datetime as dt
import os
import shutil
import subprocess
import sys
from pathlib import Path

import netCDF4
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from krico_paper1 import cohorts, curves, season, subareas  # noqa: E402

needs_package = pytest.mark.skipif(
    not os.environ.get("KRICO_POST"), reason="KRICO_POST is not set")


# ---------------------------------------------------------------------------
# season
# ---------------------------------------------------------------------------

def test_every_cohort_has_its_own_place_on_the_axis():
    releases = season.expected_release_dates()
    assert len(releases) == 3848
    places = [season.position(r - dt.timedelta(days=24)) for r in releases]
    assert len(set(places)) == 3848
    days = np.array([d for _, d in places])
    assert days.min() == 0 and days.max() == 120
    # Day 120 (19 February) in the eight leap years only.
    last = sorted(int(season.SPAWNING_YEARS[y]) for y, d in places if d == 120)
    assert last == [1996, 2000, 2004, 2008, 2012, 2016, 2020, 2024]


def test_spawning_dates():
    assert season.position(dt.date(1993, 10, 22)) == (0, 0)
    assert season.position(dt.date(2025, 2, 18)) == (31, 119)
    # Released on 29 February 1996: spawned on 5 February, like the release
    # of 1 March 1995.
    assert season.position(dt.date(1996, 2, 29) - dt.timedelta(days=24)) == (2, 106)
    assert season.position(dt.date(1995, 3, 1) - dt.timedelta(days=24)) == (1, 106)
    # Released on 1 March 1996: spawned on 6 February.
    assert season.position(dt.date(1996, 3, 1) - dt.timedelta(days=24)) == (2, 107)
    assert season.label(0) == "22 October"
    assert season.label(75) == "5 January"
    assert season.label(106) == "5 February"
    assert season.label(119) == "18 February"
    assert season.label(120) == "19 February"
    with pytest.raises(ValueError):
        season.position(dt.date(1993, 10, 21))
    with pytest.raises(ValueError):
        season.position(dt.date(2025, 10, 22))


# ---------------------------------------------------------------------------
# subareas
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def lookup():
    return subareas.Lookup()


@pytest.mark.parametrize("lon, lat, expected", [
    (-36.6, -54.4, "48.3"),      # South Georgia
    (-45.6, -60.6, "48.2"),      # South Orkney Islands
    (-55.2, -61.1, "48.1"),      # Elephant Island
    (-26.5, -57.8, "48.4"),      # South Sandwich Islands
    (-40.0, -72.0, "48.5"),      # Weddell Sea
    (3.4, -54.4, "48.6N"),       # Bouvet
    (0.0, -68.0, "48.6S"),       # off Dronning Maud Land
    (0.0, -59.99, "48.6N"),      # either side of 60 S
    (0.0, -60.01, "48.6S"),
    (-85.0, -70.0, "88.3"),      # Bellingshausen Sea
    (-60.0, -45.0, "outside"),   # north of the subareas
    (60.0, -60.0, "outside"),    # off the raster
    (np.nan, -60.0, "outside"),
])
def test_known_positions(lookup, lon, lat, expected):
    index = lookup(np.array([lon]), np.array([lat]))[0]
    assert subareas.SUBAREAS[index] == expected


def test_every_subarea_is_named():
    assert set(subareas.NAMES) == set(subareas.SUBAREAS)
    assert subareas.NAMES["88.3"] == "Bellingshausen Sea"
    assert subareas.NAMES["48.6N"] == "Bouvet"
    assert subareas.NAMES["48.6S"] == "Dronning Maud Land"


# ---------------------------------------------------------------------------
# counting and curves
# ---------------------------------------------------------------------------

def test_tally():
    a = np.array([0, 1, 1, 2, 2, 2])
    b = np.array([1, 0, 0, 1, 1, 0])
    table = cohorts.tally((3, 2), a, b)
    assert table.tolist() == [[0, 1], [2, 0], [1, 2]]
    assert cohorts.tally((3, 2), a[:0], b[:0]).sum() == 0


def test_curves_on_a_table_made_by_hand():
    labels = ["recruit_on_shelf_slope", "recruit_off_shelf_slope", "other"]
    counts = np.zeros((season.N_YEARS, season.N_SPAWNING_DAYS, 2, 3), dtype=np.int64)
    has_data = np.zeros((season.N_YEARS, season.N_SPAWNING_DAYS), dtype=bool)
    # Two years, two days. Subarea A releases 100, subarea B releases 300.
    #            year 0, day 0   year 1, day 0   year 0, day 1   year 1, day 1
    # A  on/off      10 / 20         30 / 0          0 / 0           20 / 20
    # B  on/off       0 / 30          0 / 60         30 / 30          0 / 0
    for (y, d, s), (on, off, n) in {
            (0, 0, 0): (10, 20, 100), (1, 0, 0): (30, 0, 100),
            (0, 1, 0): (0, 0, 100), (1, 1, 0): (20, 20, 100),
            (0, 0, 1): (0, 30, 300), (1, 0, 1): (0, 60, 300),
            (0, 1, 1): (30, 30, 300), (1, 1, 1): (0, 0, 300)}.items():
        counts[y, d, s] = (on, off, n - on - off)
        has_data[y, d] = True
    summary, table = curves.summarise(counts, has_data, labels, ["A", "B"])
    s = summary.set_index("subarea")
    # A, both classes: day 0 = mean(30%, 30%) = 30; day 1 = mean(0, 40%) = 20.
    assert s.loc["A", "both_classes_mean_pct"] == pytest.approx(25.0)
    assert s.loc["A", "both_classes_peak_pct"] == pytest.approx(30.0)
    assert s.loc["A", "both_classes_peak_date"] == "22 October"
    # A, on-shelf/slope: day 0 = mean(10, 30) = 20; day 1 = mean(0, 20) = 10.
    assert s.loc["A", "on_shelf_slope_mean_pct"] == pytest.approx(15.0)
    assert s.loc["A", "off_shelf_slope_share_pct"] == pytest.approx(40.0)
    # B, both classes: day 0 = mean(10, 20) = 15; day 1 = mean(20, 0) = 10.
    assert s.loc["B", "both_classes_mean_pct"] == pytest.approx(12.5)
    # Domain (400 released): day 0 = mean(60, 90)/400 = 18.75; day 1 =
    # mean(60, 40)/400 = 12.5.
    assert s.loc["domain", "both_classes_mean_pct"] == pytest.approx(15.625)
    assert s.loc["domain", "both_classes_peak_date"] == "22 October"
    assert (s.loc["A", "both_classes_domain_points"]
            + s.loc["B", "both_classes_domain_points"]) == pytest.approx(15.625)
    assert table["domain_both_classes"].iloc[1] == pytest.approx(12.5)
    assert table["n_years"].iloc[0] == 2 and table["n_years"].iloc[2] == 0


# ---------------------------------------------------------------------------
# End to end, on synthetic files
# ---------------------------------------------------------------------------

def run(*args):
    done = subprocess.run([sys.executable, *map(str, args)], cwd=ROOT,
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    return done.stdout


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory):
    folder = tmp_path_factory.mktemp("synthetic")
    run("tests/make_synthetic.py", folder, "--years", "1995-1996",
        "--particles", "200")
    return folder


@needs_package
def test_scripts_agree_with_the_independent_check(synthetic, tmp_path):
    out = tmp_path
    data = ["--data", synthetic, "--allow-incomplete"]
    run("counts/aggregate.py", *data, "--out", out / "outcome_counts.nc")
    run("counts/summary.py", "--counts", out / "outcome_counts.nc",
        "--out-dir", out)
    run("S4_threshold_sensitivity/sweep.py", *data, "--out", out / "sweep.nc")
    run("S4_threshold_sensitivity/compare.py", "--sweep", out / "sweep.nc",
        "--out", out / "sweep_summary.csv")
    listing = run("S4_threshold_sensitivity/overlap.py", *data, "--out",
                  out / "criteria_overlap.nc")
    assert "give the stored outcome counts: yes" in listing
    run("S5_warm_limit/aggregate.py", *data, "--out",
        out / "spawning_temperature_counts.nc")
    run("S5_warm_limit/summary.py", "--counts",
        out / "spawning_temperature_counts.nc", "--out-dir", out)
    run("S6_spawning_zone/aggregate.py", *data, "--out",
        out / "depth_band_counts.nc")
    listing = run("tests/verify_independent.py", synthetic, out)
    assert listing.strip().endswith("ALL AGREE"), listing[-3000:]
    assert "DIFFERS" not in listing


@needs_package
def test_an_incomplete_folder_is_refused(synthetic):
    done = subprocess.run(
        [sys.executable, "counts/aggregate.py", "--data", str(synthetic),
         "--out", "/dev/null"], cwd=ROOT, capture_output=True, text=True)
    assert done.returncode != 0
    assert "does not hold the 3848 cohorts" in done.stderr


@needs_package
def test_a_file_that_is_not_the_dataset_is_refused(synthetic, tmp_path):
    pkg = cohorts.package()
    offset = pkg.sea_ice.SPAWNING_OFFSET_DAYS
    original = cohorts.find(synthetic, offset, allow_incomplete=True)[0]

    def copy(change):
        folder = tmp_path / change.__name__
        folder.mkdir()
        shutil.copy(original.path, folder / original.name)
        with netCDF4.Dataset(folder / original.name, "a") as nc:
            nc.set_auto_maskandscale(False)
            change(nc)
        return cohorts.find(folder, offset, allow_incomplete=True)[0]

    def version(nc):
        nc.dataset_version = "2.0.0"

    def ice_source(nc):
        nc.sic_source = "NSIDC G02202 v6"

    def one_outcome(nc):
        nc["outcome"][0] = (int(nc["outcome"][0]) + 1) % 9

    def spawning_date(nc):
        nc.m1_spawning_date = "1994-10-23"

    cohorts.read_pass1(original, pkg)                 # the original passes
    for change, message in ((version, "dataset_version"),
                            (ice_source, "sic_source"),
                            (one_outcome, "another outcome"),
                            (spawning_date, "m1_spawning_date")):
        with pytest.raises(ValueError, match=message):
            cohorts.read_pass1(copy(change), pkg)


@needs_package
def test_what_the_dataset_cannot_answer_is_refused(synthetic):
    """The refusals come from the package; the sweep must not hide them."""
    sys.path.insert(0, str(ROOT / "S4_threshold_sensitivity"))
    import sweep
    pkg = cohorts.package()
    cohort = cohorts.find(synthetic, pkg.sea_ice.SPAWNING_OFFSET_DAYS,
                          allow_incomplete=True)[0]
    loaded = cohorts.read_pass1(cohort, pkg)
    for parameter, value in (("m4_sic", "0.45"), ("m3_hatching_depth", "700"),
                             ("rate", "0.63"), ("nonsense", "1")):
        with pytest.raises(ValueError):
            sweep.evaluate(pkg, loaded, parameter, value)
    sweep.evaluate(pkg, loaded, "rate", "0.65")
    assert np.array_equal(sweep.evaluate(pkg, loaded, "baseline", ""),
                          loaded.d["outcome"])
    assert np.array_equal(sweep.evaluate(pkg, loaded, "advance_opening", "04-01"),
                          loaded.d["outcome"])
