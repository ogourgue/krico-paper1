"""
The spawning-date axis.

A cohort is released as calyptopis I a fixed number of days after spawning
(24, the constant of krico-post-production; each cohort file gives its own
spawning date in the attribute m1_spawning_date). The figures and tables
are drawn against the spawning date, not the release date.

    spawning year Y   spawning from 22 October of Y-1 to 18 February of Y
                      (19 February in a leap year), released from
                      15 November of Y-1 to 14 March of Y
    spawning day      days since 22 October of Y-1: 0 to 119, and 120 in a
                      leap year

The index follows the calendar date of spawning. No spawning date is a
29 February, so every cohort has a place on the axis, including the eight
released on a 29 February. Day 120 (19 February) exists in the eight leap
years only: a climatology over days 0 to 119 uses 3,840 of the 3,848
cohorts and leaves out the eight spawned on a 19 February.

This differs from the release-day index of the v2.0.0 aggregations, which
left out the 29 February releases and gave the releases of 1 to 14 March
the same index in every year. In a leap year those releases were spawned
one calendar day later than in the other years (6 to 19 February against
5 to 18 February); here they are placed on their own spawning dates.
"""

from __future__ import annotations

import datetime as dt

import numpy as np

SPAWNING_YEARS = np.arange(1994, 2026)
N_YEARS = SPAWNING_YEARS.size

FIRST_SPAWNING = (10, 22)      # month, day
N_SPAWNING_DAYS = 121          # day 120 (19 February) in leap years only
N_COMMON_DAYS = 120            # days present in every spawning year

FIRST_RELEASE = (11, 15)
LAST_RELEASE = (3, 14)


def spawning_year(spawning_date: dt.date) -> int:
    """Spawning year of a spawning date: the year in which the season ends."""
    return spawning_date.year + 1 if spawning_date.month >= 7 else spawning_date.year


def spawning_day(spawning_date: dt.date) -> int:
    """Days since 22 October of the year before the spawning year."""
    start = dt.date(spawning_year(spawning_date) - 1, *FIRST_SPAWNING)
    return (spawning_date - start).days


def position(spawning_date: dt.date) -> tuple[int, int]:
    """
    (year index, spawning day) of a spawning date on the axis. Raises
    ValueError for a date outside the 32 seasons.
    """
    year = spawning_year(spawning_date)
    day = spawning_day(spawning_date)
    i_year = year - int(SPAWNING_YEARS[0])
    if not (0 <= i_year < N_YEARS and 0 <= day < N_SPAWNING_DAYS):
        raise ValueError(f"spawning date {spawning_date} is outside the "
                         f"seasons {SPAWNING_YEARS[0]} to {SPAWNING_YEARS[-1]}")
    return i_year, day


def date_of(day: int) -> dt.date:
    """Calendar date of a spawning day, in a year without 29 February."""
    return dt.date(2001, *FIRST_SPAWNING) + dt.timedelta(days=int(day))


def label(day: int) -> str:
    """'22 October' for day 0, '5 January' for day 75."""
    d = date_of(day)
    return f"{d.day} {d.strftime('%B')}"


def expected_release_dates() -> list[dt.date]:
    """Release dates of the 3,848 cohorts, in order."""
    dates = []
    for year in SPAWNING_YEARS:
        day = dt.date(int(year) - 1, *FIRST_RELEASE)
        last = dt.date(int(year), *LAST_RELEASE)
        while day <= last:
            dates.append(day)
            day += dt.timedelta(days=1)
    return dates
