"""Hindcast: how well would phenocast have projected 2026 events in advance?

For each site and event:
1. Download daily Tmin/Tmax for 2001–2026 from Open-Meteo (one request per site).
2. Work out the event date in every year (what actually happened, per the model).
3. Pretend it is 1 Apr, 15 Apr and 1 May 2026; project the 2026 date using only data
   up to that day plus 2001–2025 as analogue years.
4. Compare the projections with the 2026 date the model gives from the full record.

Run:  .venv/bin/python examples/hindcast_2026.py
"""

from __future__ import annotations

import pandas as pd

import phenocast as pc
from phenocast.sources import openmeteo

SITES = [
    # name, lat, lon, species, stage
    ("Philadelphia, PA", 39.95, -75.17, "spotted_lanternfly", "egg_hatch"),
    ("Ann Arbor, MI", 42.28, -83.74, "emerald_ash_borer", "adult_emergence"),
]
HISTORY_START, HISTORY_END = "2001-01-01", "2026-12-10"
TARGET_SEASON = 2026
AS_OF_DATES = ["2026-04-01", "2026-04-15", "2026-05-01"]


def fmt(date) -> str:
    return "—" if pd.isna(date) else f"{date:%d %b}"


def run_site(name, lat, lon, species, stage):
    event = pc.catalog.get(species, stage)
    weather = openmeteo.fetch_history(lat, lon, HISTORY_START, HISTORY_END, units="F")
    dd = event.degree_days(weather.tmin, weather.tmax, units="F").to_series()

    dates = pc.event_dates(dd, event.threshold, event.start)
    actual = dates.loc[TARGET_SEASON]
    past = dates.loc[: TARGET_SEASON - 1].dropna()
    doy = past.map(lambda d: d.day_of_year)
    on_target_year = lambda n: pd.Timestamp(TARGET_SEASON, 1, 1) + pd.Timedelta(days=int(round(n)) - 1)  # noqa: E731
    typical = on_target_year(doy.median())

    print(f"\n{event.common_name} — {stage.replace('_', ' ')} — {name}")
    print(f"  model: {event.threshold:g} °{event.units}-days, base {event.base:g}, "
          f"upper {event.upper}, {event.method}, from {event.start}  [{event.source}]")
    print(f"  2001–2025 median date: {fmt(typical)}  (earliest {fmt(past.loc[doy.idxmin()])} {doy.idxmin()}, "
          f"latest {fmt(past.loc[doy.idxmax()])} {doy.idxmax()})")
    print(f"  2026 actual (model applied to observed weather): {fmt(actual)}")

    history = dd.loc[: f"{TARGET_SEASON - 1}-12-31"]
    rows = []
    for as_of in AS_OF_DATES:
        current = dd.loc[pc.season_start(TARGET_SEASON, event.start) : as_of]
        proj = pc.project_event(current, history, event.threshold, event.start)
        lo, mid, hi = proj.quantile(0.1), proj.median, proj.quantile(0.9)
        inside = (lo <= actual <= hi) if not (pd.isna(lo) or pd.isna(hi)) else False
        err = (mid - actual).days if not pd.isna(mid) else None
        print(f"  as of {pd.Timestamp(as_of):%d %b}: {proj.accumulated:5.0f} DD so far → "
              f"projected {fmt(mid)} (10–90%: {fmt(lo)}–{fmt(hi)}), "
              f"error {err:+d} d, actual inside range: {'yes' if inside else 'no'}")
        rows.append(dict(site=name, event=event.key, as_of=as_of, accumulated=proj.accumulated,
                         p10=lo, median=mid, p90=hi, actual=actual, error_days=err, inside=inside))
    return rows


def main():
    rows = []
    for site in SITES:
        rows += run_site(*site)
    out = pd.DataFrame(rows)
    out_dir = __import__("pathlib").Path(__file__).parent / "output"
    out_dir.mkdir(exist_ok=True)
    out.to_csv(out_dir / "hindcast_2026.csv", index=False)
    print(f"\nSaved {out_dir / 'hindcast_2026.csv'}")
    print("Weather data by Open-Meteo.com (CC BY 4.0)")


if __name__ == "__main__":
    main()
