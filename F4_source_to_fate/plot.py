"""
Figure 4: where the particles released in a subarea are when their
outcome is decided, outcome by outcome.

Six matrices, one per outcome. A row is a release subarea and a column the
fate subarea: the subarea of the fate position, the position of a particle
on the day its outcome is decided.

    (a)  the larvae ready for winter, both classes   day of the sea-ice
    (b)  those of the on-shelf/slope class            advance
    (c)  those of the off-shelf/slope class
    (d)  M4    day the run of days under sea ice becomes too long
    (e)  M5    day of the sea-ice advance
    (f)  M6    last day with a position, with the censored particles

A cell is the season mean of the particles of that outcome released in the
subarea of its row and found in the subarea of its column, in % of the
releases of the release subarea (summary.py). Along a row, the six cells
of (b) to (f), with M1, M3 and the particles that left the domain, sum to
100. M1 and M3 have no matrix: the two rules act before the release, so
their fate position is the release position.

The subareas run from west to east, upwards and to the right. The rows
start at the bottom, so that the upper left corner, where the letter of
the panel is written, is empty. The last column, "Outside", is inside the
domain and outside every subarea; a line sets it apart.

The cell of the release subarea itself is framed: the frames run along
the diagonal. A number in a frame is what is found in the release
subarea; a number to the right of a frame is what was carried downstream,
mostly to the east (48.3 lies north of 48.2, 48.5 south of 48.2 to 48.4,
and 48.6S south of 48.6N).

Each cell is shaded from white, at 0, to the colour of its outcome, at
50% and above, on one scale for the six panels, and carries its value as
a whole number, in white where the cell is dark. A cell under 0.5%
carries no number.

The matrices are not connectivity matrices: the fate position is taken on
a different day for each outcome, and for each particle.

The figure follows the AGU graphic requirements. The font is Arial with
8 points as the base size; every other setting keeps matplotlib's default.
The larvae ready for winter are in grey; M4, M5 and M6 take the colours
they have in Figure 3.

Input:   data/fate_matrix.csv    (summary.py)
Outputs: source_to_fate.pdf    for the submission (AGU takes no PNG)
         source_to_fate.png    the same figure at 500 dpi, for the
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
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
})

# The width of an AGU full page (190 mm), in inches. Every panel is 4:3;
# the height is the one that two rows of such panels need, with the names
# of the fate subareas under them.
FIGSIZE = (190 / 25.4, 105 / 25.4)
PANEL_ASPECT = 3 / 4        # height over width

# The panels, in their order (two rows of three): outcome in the table,
# label after the letter of the panel, full colour of a cell. M4, M5 and M6
# take the colours of Figure 3; the larvae ready for winter are in grey.
PANELS = [
    ("recruits", "Ready for winter", "0.25"),
    ("recruit_on_shelf_slope", "On-shelf/slope", "0.25"),
    ("recruit_off_shelf_slope", "Off-shelf/slope", "0.25"),
    ("M4_calyptopis_starvation", "M4", "C2"),
    ("M5_overwintering_stage", "M5", "C3"),
    ("M6_and_censored", "M6", "C4"),
]

# The release subareas, west to east: the rows, from the bottom. The fate
# subareas are the same, then "outside": the columns, from the left.
SUBAREAS = ["88.3", "48.1", "48.2", "48.3", "48.4", "48.5", "48.6N", "48.6S"]
OUTSIDE = "outside"
OUTSIDE_LABEL = "Outside"

# The shading, the same in the six panels: white at 0, the full colour of
# the outcome at this value, in %, and above it. The largest value of the
# larvae ready for winter is 44%; one cell of M6 is above 50%.
FULL_COLOUR = 50

# The number written in a cell: in white from this value, in %, where the
# cell is dark.
NUMBER = "{:.0f}"
WHITE_NUMBER_FROM = 30

# The lines between cells; the frame of the cell of the release subarea
# itself and the line before "Outside" have the width of the axes.
CELL_EDGE = "0.85"
FRAME_WIDTH = mpl.rcParams["axes.linewidth"]

# Resolution of the PNG, in dots per inch. AGU takes 300 to 600 for a raster.
PNG_DPI = 500

# Distance of a panel letter from the corner of its panel, in points.
LETTER_MARGIN = 4


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def panel_letter(ax, letter: str):
    """
    The letter of a panel, as plain text in its upper left corner, on a
    white patch that hides the lines between the cells under it.
    """
    return ax.annotate(letter, xy=(0, 1), xycoords="axes fraction",
                       xytext=(LETTER_MARGIN, -LETTER_MARGIN),
                       textcoords="offset points", ha="left", va="top",
                       bbox=dict(boxstyle="square,pad=0.2", facecolor="white",
                                 edgecolor="none"))


def matrix_of(table, outcome: str) -> np.ndarray:
    """(release subarea, fate subarea) of one outcome, in % of the releases."""
    rows = table[table["outcome"] == outcome]
    if rows.empty:
        raise ValueError(f"no outcome {outcome!r} in the table")
    matrix = rows.pivot(index="release_subarea", columns="fate_subarea",
                        values="pct_of_subarea_releases")
    return matrix.loc[SUBAREAS, SUBAREAS + [OUTSIDE]].to_numpy()


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot(table_path: Path, out_path: Path) -> None:
    table = pd.read_csv(table_path, dtype={"release_subarea": str,
                                           "fate_subarea": str})

    fig, axes = plt.subplots(2, 3, figsize=FIGSIZE, sharex=True, sharey=True,
                             constrained_layout=True)
    n_rows, n_columns = len(SUBAREAS), len(SUBAREAS) + 1
    letters, numbers = [], []
    for ax, letter, (outcome, label, colour) in zip(axes.flat, "abcdef", PANELS):
        matrix = matrix_of(table, outcome)
        shades = LinearSegmentedColormap.from_list(outcome, ["white", colour])
        ax.imshow(matrix, cmap=shades, vmin=0, vmax=FULL_COLOUR,
                  origin="lower", aspect="auto")
        ax.set_box_aspect(PANEL_ASPECT)
        for row in range(n_rows):
            for column in range(n_columns):
                text = NUMBER.format(matrix[row, column])
                if float(text) > 0:
                    dark = matrix[row, column] >= WHITE_NUMBER_FROM
                    numbers.append(ax.text(
                        column, row, text, ha="center", va="center",
                        color="white" if dark else "black"))
            # The frame of the release subarea itself: on the diagonal,
            # drawn over the lines between the cells.
            ax.add_patch(Rectangle((row - 0.5, row - 0.5), 1, 1, fill=False,
                                   edgecolor="black", linewidth=FRAME_WIDTH,
                                   zorder=3))
        # "Outside" is none of the subareas: a line sets it apart.
        ax.axvline(n_columns - 1.5, color="black", linewidth=FRAME_WIDTH)
        # Hairlines between the cells, and no tick mark.
        ax.set_xticks(np.arange(n_columns + 1) - 0.5, minor=True)
        ax.set_yticks(np.arange(n_rows + 1) - 0.5, minor=True)
        ax.grid(which="minor", color=CELL_EDGE, linewidth=0.5)
        ax.tick_params(which="both", length=0)
        ax.set_xticks(range(n_columns))
        ax.set_xticklabels(SUBAREAS + [OUTSIDE_LABEL], rotation=90)
        ax.set_yticks(range(n_rows))
        ax.set_yticklabels(SUBAREAS)
        letters.append(panel_letter(ax, f"({letter}) {label}"))
    for ax in axes[-1, :]:
        ax.set_xlabel("Found in")
    for ax in axes[:, 0]:
        ax.set_ylabel("Released in")

    # The letter of a panel must hide no number.
    fig.canvas.draw()
    for letter in letters:
        patch = letter.get_bbox_patch().get_window_extent()
        for number in numbers:
            if number.axes is letter.axes and patch.overlaps(
                    number.get_window_extent()):
                raise ValueError(f"the letter {letter.get_text()!r} hides the "
                                 f"number {number.get_text()!r}")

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
    ap.add_argument("--table", default=str(here / "data" / "fate_matrix.csv"))
    ap.add_argument("--out", default=str(here / "source_to_fate"),
                    help="path of the figure, without .pdf or .png")
    args = ap.parse_args()
    plot(Path(args.table), Path(args.out))


if __name__ == "__main__":
    main()
