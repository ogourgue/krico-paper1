"""
Figure 2: winter readiness by spawning date.

Winter readiness is the share of the simulated larvae that are ready for
winter: those that no rule of the classification removes.

    (a)  the domain: the two classes of larvae ready for winter stacked
         (on-shelf/slope below, off-shelf/slope above), and above them the
         curve of the same classification without transport, in which
         every larva is held in its release cell
    (b)  one curve per release subarea, both classes, as a share of the
         releases of the subarea

A curve is the mean over the 32 spawning years of the rate of each cohort,
over the 120 spawning dates that exist in every year (22 October to
18 February). No peak date is marked: a raw peak date is not an optimum,
because it depends on the closing date of the detection of the sea-ice
advance.

The curve without transport compares with the top of the stack (both
classes): a held larva stays over the sea floor of its release cell, so
the held larvae ready for winter are all on-shelf/slope by construction.

The figure follows the AGU graphic requirements. The font is Arial with
8 points as the base size; every other setting keeps matplotlib's default.
Panel (b) takes the default colours, C0 to C7; panel (a) is in greys and
black, because the domain is none of the subareas.

Input:   data/subarea_curves.csv    (summary.py)
Outputs: phenology_curve.pdf    for the submission (AGU takes no PNG)
         phenology_curve.png    the same figure at 500 dpi, for the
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

# The width of an AGU quarter page (95 mm), in inches. Every panel is 4:3;
# the height is the one that two such panels need, one above the other.
FIGSIZE = (95 / 25.4, 141 / 25.4)
PANEL_ASPECT = 3 / 4        # height over width

# Panel (a): two greys for the two classes of larvae ready for winter; both
# curves in black, dashed without transport.
COLOR_ON = "0.55"
COLOR_OFF = "0.85"

# Panel (b): the release subareas, west to east, take C0 to C7 in this order.
SUBAREAS = ["88.3", "48.1", "48.2", "48.3", "48.4", "48.5", "48.6N", "48.6S"]

# Where the code of each subarea is written in panel (b): the spawning day
# under the middle of the label, and the side of the curve it sits on. They
# are chosen by eye, where the curve is flat and no other curve is near.
# 48.3 lies on the axis under 48.6N and 48.6S: its label is lifted by two
# lines of text and a hairline in its colour leads to the curve, drawn under
# the curves.
LABELS = {
    "88.3": dict(day=80, side="above"),
    "48.1": dict(day=75, side="below"),
    "48.2": dict(day=78, side="below"),
    "48.3": dict(day=90, side="above", lift=2.0),
    "48.4": dict(day=100, side="below"),
    "48.5": dict(day=57, side="above"),
    "48.6N": dict(day=108, side="above"),
    "48.6S": dict(day=33, side="above"),
}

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
    """The letter of a panel, as plain text in its upper left corner."""
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction",
                xytext=(LETTER_MARGIN, -LETTER_MARGIN),
                textcoords="offset points", ha="left", va="top")


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot(curves_path: Path, out_path: Path) -> None:
    curves = pd.read_csv(curves_path)
    days = curves["spawning_day"].to_numpy()
    if not np.array_equal(days, np.arange(N_COMMON_DAYS)):
        raise ValueError(f"{curves_path}: unexpected spawning days")

    on = curves["domain_on_shelf_slope"].to_numpy()
    both = curves["domain_both_classes"].to_numpy()
    held = curves["domain_without_transport"].to_numpy()

    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=FIGSIZE, sharex=True,
                                     constrained_layout=True)
    for ax in (ax_a, ax_b):
        ax.set_box_aspect(PANEL_ASPECT)
    size = mpl.rcParams["font.size"]

    # ------------------------------------------------------------------
    # (a) the domain, in greys and black: it is none of the subareas
    # ------------------------------------------------------------------
    ax_a.stackplot(days, on, both - on, colors=[COLOR_ON, COLOR_OFF],
                   labels=["On-shelf/slope", "Off-shelf/slope"])
    # The top of the stack is the curve of both classes with transport.
    ax_a.plot(days, both, color="black", label="With transport")
    ax_a.plot(days, held, color="black", linestyle="--",
              label="Without transport")

    ax_a.set_ylim(0, 30)
    ax_a.set_yticks([0, 10, 20, 30])
    ax_a.set_ylabel("Winter readiness (%)")
    panel_letter(ax_a, "(a)")
    # Legend from top to bottom, as the curves are.
    handles, labels = ax_a.get_legend_handles_labels()
    ax_a.legend(handles[::-1], labels[::-1])

    # ------------------------------------------------------------------
    # (b) per release subarea: C0 to C7, west to east
    # ------------------------------------------------------------------
    for name in SUBAREAS:
        ax_b.plot(days, curves[f"{name}_both_classes"].to_numpy())

    ax_b.set_xlim(0, N_COMMON_DAYS - 1)
    ax_b.set_xticks(TICK_DAYS)
    ax_b.set_xticklabels(TICK_LABELS)
    ax_b.set_ylim(0, 90)
    ax_b.set_yticks([0, 20, 40, 60, 80])
    ax_b.set_ylabel("Winter readiness (%)")
    ax_b.set_xlabel("Spawning date")
    panel_letter(ax_b, "(b)")

    # The code of each subarea beside its curve (LABELS), in the colour of
    # the curve. The label clears the curve over its whole width, by a
    # quarter of a line of text.
    fig.canvas.draw()
    box = ax_b.get_window_extent()
    y_low, y_high = ax_b.get_ylim()
    line = 1.15 * size * fig.dpi / 72 / box.height * (y_high - y_low)
    for k, name in enumerate(SUBAREAS):
        where = LABELS[name]
        curve = curves[f"{name}_both_classes"].to_numpy()
        text = ax_b.text(where["day"], 0, name, ha="center", va="center",
                         color=f"C{k}")
        half = (text.get_window_extent().width / box.width
                * (N_COMMON_DAYS - 1) / 2)
        under = curve[max(0, int(where["day"] - half)):
                      int(np.ceil(where["day"] + half)) + 1]
        lift = where.get("lift", 0.0) * line
        if where["side"] == "above":
            y = under.max() + 0.75 * line + lift
        else:
            y = under.min() - 0.75 * line - lift
        text.set_y(y)
        if lift:
            ax_b.plot([where["day"]] * 2,
                      [curve[where["day"]], y - 0.5 * line],
                      color=f"C{k}", linewidth=0.5, zorder=1.5)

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
    ap.add_argument("--curves", default=str(here / "data" / "subarea_curves.csv"))
    ap.add_argument("--out", default=str(here / "phenology_curve"),
                    help="path of the figure, without .pdf or .png")
    args = ap.parse_args()
    plot(Path(args.curves), Path(args.out))


if __name__ == "__main__":
    main()
