"""
Figure 3: the outcome of the releases, by spawning date and per release
subarea.

    (a)       the domain by spawning date: the share of each outcome,
              stacked
    (b)       one stacked bar per release subarea: the season mean of the
              same shares
    (c)-(f)   as (a), for the four subareas that hold most of the recruits
              (88.3, 48.1, 48.2, 48.4), as shares of the releases of the
              subarea

Every stack has the same order. From the bottom: the two classes of
recruits (on-shelf/slope, then off-shelf/slope), whose top is recruitment
potential; then the outcomes without recruitment in the reverse order of
the rules (M6, M5, M4, M3, M1); and the particles that left the domain at
the top. The censored particles are drawn with M6.

A share is the mean over the 32 spawning years of the rate of each cohort,
over the 120 spawning dates that exist in every year (22 October to
18 February). No date is marked.

The figure follows the AGU graphic requirements. The font is Arial with
8 points as the base size; every other setting keeps matplotlib's default.
The two classes of recruits take the greys they have in Figure 2a; the
other outcomes take the default colours, C0 to C5, in the order of the
rules.

Inputs:  data/outcome_curves.csv, data/outcome_composition.csv   (summary.py)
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

# The width of an AGU full page (190 mm), in inches. The height holds two
# rows of panels and the legend under them.
FIGSIZE = (190 / 25.4, 112 / 25.4)

# The layers of a stack, from the bottom: column of the tables, label of
# the legend, colour. The recruits take the two greys of Figure 2a; the
# other outcomes take C0 to C5 in the order of the rules, M1 first.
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

# Panel (b): the release subareas, west to east.
SUBAREAS = ["88.3", "48.1", "48.2", "48.3", "48.4", "48.5", "48.6N", "48.6S"]

# Panels (c) to (f): the subareas of the 2 x 2 block, west to east.
BLOCK = ["88.3", "48.1", "48.2", "48.4"]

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

def plot(curves_path: Path, composition_path: Path, out_path: Path) -> None:
    curves = pd.read_csv(curves_path)
    if not np.array_equal(curves["spawning_day"].to_numpy(),
                          np.arange(N_COMMON_DAYS)):
        raise ValueError(f"{curves_path}: unexpected spawning days")
    composition = pd.read_csv(composition_path, dtype={"subarea": str})
    composition = composition.set_index("subarea")

    fig, axes = plt.subplots(2, 3, figsize=FIGSIZE, sharey=True,
                             constrained_layout=True)
    ax_a, ax_b = axes[0, 0], axes[1, 0]
    block = [axes[0, 1], axes[0, 2], axes[1, 1], axes[1, 2]]

    # ------------------------------------------------------------------
    # (a) the domain by spawning date
    # ------------------------------------------------------------------
    stack_by_date(ax_a, curves, "domain")
    ax_a.set_ylim(0, 100)
    ax_a.set_xlabel("Spawning date")
    ax_a.set_ylabel("Share of releases (%)")
    panel_letter(ax_a, "(a)")

    # ------------------------------------------------------------------
    # (b) season means, one bar per release subarea
    # ------------------------------------------------------------------
    bottom = np.zeros(len(SUBAREAS))
    for column, _, colour in LAYERS:
        share = composition.loc[SUBAREAS, f"{column}_pct"].to_numpy()
        ax_b.bar(np.arange(len(SUBAREAS)), share, bottom=bottom, color=colour)
        bottom += share
    ax_b.set_xticks(np.arange(len(SUBAREAS)))
    ax_b.set_xticklabels(SUBAREAS, rotation=90)
    ax_b.set_xlabel("Release subarea")
    ax_b.set_ylabel("Share of releases (%)")
    panel_letter(ax_b, "(b)")

    # ------------------------------------------------------------------
    # (c) to (f) the four subareas of the block, by spawning date
    # ------------------------------------------------------------------
    for ax, name, letter in zip(block, BLOCK, "cdef"):
        stack_by_date(ax, curves, name)
        ax.set_xlabel("Spawning date")
        panel_letter(ax, f"({letter}) {name}")

    # One legend for the six panels, under them, from the top of a stack
    # to its bottom.
    handles, labels = ax_a.get_legend_handles_labels()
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
    ap.add_argument("--composition",
                    default=str(here / "data" / "outcome_composition.csv"))
    ap.add_argument("--out", default=str(here / "outcome_composition"),
                    help="path of the figure, without .pdf or .png")
    args = ap.parse_args()
    plot(Path(args.curves), Path(args.composition), Path(args.out))


if __name__ == "__main__":
    main()
