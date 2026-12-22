"""
Figure 3: the outcome of the releases by spawning date, one panel per
release subarea.

Each panel stacks the share of each outcome among the releases of its
subarea. The eight subareas are in three groups, each under a heading that starts with the
letters of its panels:

    (a)-(d)   the four subareas with the highest winter readiness,
              west to east (88.3, 48.1, 48.2, 48.4): a window opens
              between the retreat of the sea ice and its advance
    (e), (f)  48.5 and 48.6S, where sea ice at spawning (M1) comes first
              among the outcomes: too much sea ice
    (g), (h)  48.3 and 48.6N, where almost every release meets no sea-ice
              advance (M6): too little sea ice

Every stack has the same order. From the bottom: the two classes of
larvae ready for winter (on-shelf/slope, then off-shelf/slope), whose top
is winter readiness, the share of the simulated larvae that no rule
removes; then the other outcomes in the reverse order of the rules (M6,
M5, M4, M3, M1); and the particles that left the domain at the top. The
censored particles are drawn with M6.

A share is the mean over the 32 spawning years of the rate of each cohort,
over the 120 spawning dates that exist in every year (22 October to
18 February). No date is marked. The share of M6 by spawning date depends
on the closing date of the detection of the sea-ice advance (summary.py).

The figure follows the AGU graphic requirements. The font is Arial with
8 points as the base size; every other setting keeps matplotlib's default.
The two classes of larvae ready for winter take the greys they have in
Figure 2a; the other outcomes take the default colours, C0 to C5, in the
order of the rules.

Input:   data/outcome_curves.csv    (summary.py)
Outputs: outcome_composition.pdf    for the submission (AGU takes no PNG)
         outcome_composition.png    the same figure at 500 dpi, for the
                                    manuscript draft

Usage:
    python plot.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
})

# The width of an AGU full page (190 mm), in inches. Every panel is 4:3;
# the height is the one that two rows of such panels need, with their
# headings and the legend under them.
FIGSIZE = (190 / 25.4, 94 / 25.4)
PANEL_ASPECT = 3 / 4        # height over width

# The layers of a stack, from the bottom: column of the tables, label of
# the legend, colour. The larvae ready for winter take the two greys of
# Figure 2a; the other outcomes take C0 to C5 in the order of the rules, M1
# first.
LAYERS = [
    ("recruit_on_shelf_slope", "On-shelf/slope", "0.55"),
    ("recruit_off_shelf_slope", "Off-shelf/slope", "0.85"),
    ("M6_and_censored", "M6", "C4"),
    ("M5_overwintering_stage", "M5", "C3"),
    ("M4_calyptopis_starvation", "M4", "C2"),
    ("M3_cold_sensitivity", "M3", "C1"),
    ("M1_spawning_under_ice", "M1", "C0"),
    ("exited_domain", "Left the domain", "C5"),
]

# The groups of panels, in the order of the panels (two rows of four): the
# heading written over the first panel of the group, after the letters of
# its panels, and its release subareas, west to east. The first group is the first four subareas by
# winter readiness; the two others are split by the outcome that comes
# first, M1 or M6.
GROUPS = [
    ("A window between sea-ice retreat and advance",
     ["88.3", "48.1", "48.2", "48.4"]),
    ("Too much sea ice: late retreat, early advance", ["48.5", "48.6S"]),
    ("Too little sea ice: no advance", ["48.3", "48.6N"]),
]

# Resolution of the PNG, in dots per inch. AGU takes 300 to 600 for a raster.
PNG_DPI = 500

# Distance of a panel letter from the corner of its panel, in points.
LETTER_MARGIN = 4

N_COMMON_DAYS = 120     # 22 October (day 0) to 18 February (day 119)
TICK_DAYS = [10, 40, 71, 102]
TICK_LABELS = ["1 Nov", "1 Dec", "1 Jan", "1 Feb"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def panel_letter(ax, letter: str) -> None:
    """
    The letter of a panel, as plain text in its upper left corner, on a
    white patch: the corner of every panel is filled with colour.
    """
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction",
                xytext=(LETTER_MARGIN, -LETTER_MARGIN),
                textcoords="offset points", ha="left", va="top",
                bbox=dict(boxstyle="square,pad=0.2", facecolor="white",
                          edgecolor="none"))


def stack_by_date(ax, curves, name: str) -> None:
    """The shares of the outcomes of one subarea (or the domain), stacked."""
    ax.stackplot(curves["spawning_day"].to_numpy(),
                 *[curves[f"{name}_{column}"].to_numpy()
                   for column, _, _ in LAYERS],
                 colors=[colour for _, _, colour in LAYERS],
                 labels=[label for _, label, _ in LAYERS])
    ax.set_xlim(0, N_COMMON_DAYS - 1)
    ax.set_xticks(TICK_DAYS)
    ax.set_xticklabels(TICK_LABELS)


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot(curves_path: Path, out_path: Path) -> None:
    curves = pd.read_csv(curves_path)
    if not np.array_equal(curves["spawning_day"].to_numpy(),
                          np.arange(N_COMMON_DAYS)):
        raise ValueError(f"{curves_path}: unexpected spawning days")

    fig, axes = plt.subplots(2, 4, figsize=FIGSIZE, sharex=True, sharey=True,
                             constrained_layout=True)
    panels = list(zip(axes.flat, "abcdefgh"))
    for heading, subareas in GROUPS:
        group, panels = panels[:len(subareas)], panels[len(subareas):]
        for (ax, letter), name in zip(group, subareas):
            stack_by_date(ax, curves, name)
            ax.set_box_aspect(PANEL_ASPECT)
            panel_letter(ax, f"({letter}) {name}")
        # The heading of the group starts at the left edge of its first
        # panel and runs over the next ones: "(a-d) ...".
        group[0][0].set_title(f"({group[0][1]}-{group[-1][1]}) {heading}",
                              loc="left")
    axes[0, 0].set_ylim(0, 100)
    for ax in axes[-1, :]:
        ax.set_xlabel("Spawning date")
    for ax in axes[:, 0]:
        ax.set_ylabel("Share of releases (%)")

    # One legend for the eight panels, under them, from the top of a stack
    # to its bottom.
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="outside lower center",
               ncols=len(LAYERS))

    # No creation date in the PDF: two runs then write the same file, and
    # git shows a change only when the figure changes.
    for path, options in (
            (out_path.with_suffix(".pdf"), {"metadata": {"CreationDate": None}}),
            (out_path.with_suffix(".png"), {"dpi": PNG_DPI})):
        fig.savefig(path, **options)
        print(f"Wrote {path}")
    plt.close(fig)


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--curves", default=str(here / "data" / "outcome_curves.csv"))
    ap.add_argument("--out", default=str(here / "outcome_composition"),
                    help="path of the figure, without .pdf or .png")
    args = ap.parse_args()
    plot(Path(args.curves), Path(args.out))


if __name__ == "__main__":
    main()
