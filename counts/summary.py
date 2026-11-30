"""
Recruitment potential by spawning date, for the domain and per subarea,
from data/outcome_counts.nc.

For each release subarea and for the domain, and for two readings of
recruitment (the on-shelf/slope class alone, and both classes):

    curve        recruits as a share of the subarea's own releases, per
                 spawning date: the mean over the spawning years of the
                 rate of each cohort
    season mean  mean of the curve over the 120 spawning dates that exist
                 in every year (22 October to 18 February)
    peak         largest value of the curve over those dates, and its date

and also the off-shelf/slope share of the recruits (ratio of the two season
means) and the contribution of each subarea to the domain season mean
(recruits of the subarea over the releases of the whole domain), which
sums to the domain value.

The peak dates are raw: the bracket of the advance window (Text S2) has to
be applied per subarea before an optimum date is quoted.

Input:   data/outcome_counts.nc
Outputs: data/subarea_summary.csv   one row per subarea and for the domain
         data/subarea_curves.csv    the curves, one row per spawning date

Usage:
    python summary.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import curves  # noqa: E402

def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(here / "data" / "outcome_counts.nc"))
    ap.add_argument("--out-dir", default=str(here / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        counts = ds["counts"].sum("fate_subarea").values
        has_data = ds["has_data"].values
        labels = [str(v) for v in ds["outcome"].values]
        names = [str(v) for v in ds["release_subarea"].values]
    summary, table = curves.summarise(counts, has_data, labels, names)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out / "subarea_summary.csv", index=False, float_format="%.4f")
    table.to_csv(out / "subarea_curves.csv", index=False, float_format="%.4f")
    print(f"Wrote {out / 'subarea_summary.csv'} and {out / 'subarea_curves.csv'}")

    print(f"\n{int(has_data.sum())} cohorts; season mean and raw peak, in % "
          "of the subarea's own releases")
    print(f"{'':8s} {'on-shelf/slope only':>34s} {'both classes':>34s} "
          f"{'off share':>10s} {'points':>7s}")
    for _, r in summary.iterrows():
        if not np.isfinite(r.get("both_classes_mean_pct", np.nan)):
            continue
        cells = []
        for reading in ("on_shelf_slope", "both_classes"):
            cells.append(f"{r[f'{reading}_mean_pct']:6.2f}, "
                         f"{r[f'{reading}_peak_pct']:6.2f} on "
                         f"{r[f'{reading}_peak_date']:<12s}")
        print(f"{r['subarea']:8s} {cells[0]:>34s} {cells[1]:>34s} "
              f"{r['off_shelf_slope_share_pct']:9.0f}% "
              f"{r['both_classes_domain_points']:7.2f}")


if __name__ == "__main__":
    main()
