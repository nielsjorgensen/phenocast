"""Do the garlic mustard thresholds (fitted on Open-Meteo weather) hold on Daymet weather?

Thresholds are tied to the weather product they were fitted on. Before applying them to
Daymet at county scale, compare at the fitting sites (2017-2025 onsets):
- degree-days on each observed onset date from both products, and
- the error of the catalogue threshold when driven by each product.

Run:  cd examples && ../.venv/bin/python daymet_consistency.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
from phenocast.sources import daymet, inaturalist, npn
from phenocast.validate import observed_onsets

LAST_DAYMET_YEAR = 2025


def dd_series(tmin, tmax, event):
    return pc.accumulate(pd.Series(event.degree_days(tmin.to_numpy(), tmax.to_numpy(), units="F"), index=tmin.index))


def compare(event, observed, locations):
    rows = []
    for r in observed.itertuples():
        lat, lon = locations[r.site]
        om_tmin, om_tmax = cp.weather(r.site, lat, lon)
        dm = daymet.fetch_point(lat, lon, 2017, LAST_DAYMET_YEAR, units="F", cache_dir=cp.CACHE)
        dm_tmin, dm_tmax = dm.tmin.to_series(), dm.tmax.to_series()
        cum_om, cum_dm = dd_series(om_tmin, om_tmax, event), dd_series(dm_tmin, dm_tmax, event)
        season = lambda c: c[c.index.year == r.season]  # noqa: E731
        rows.append({
            "site": r.site, "season": r.season, "onset": r.onset,
            "dd_openmeteo": cum_om.get(r.onset, np.nan), "dd_daymet": cum_dm.get(r.onset, np.nan),
            "pred_openmeteo": pc.first_crossing(season(cum_om), event.threshold),
            "pred_daymet": pc.first_crossing(season(cum_dm), event.threshold),
        })
    df = pd.DataFrame(rows)
    df["err_openmeteo"] = (df.pred_openmeteo - df.onset).dt.days
    df["err_daymet"] = (df.pred_daymet - df.onset).dt.days
    return df


def report(label, df):
    ratio = (df.dd_daymet / df.dd_openmeteo).median()
    rmse = lambda e: float(np.sqrt((e**2).mean()))  # noqa: E731
    print(f"{label}: {len(df)} site-years 2017-{LAST_DAYMET_YEAR}")
    print(f"  degree-days at onset, Daymet / Open-Meteo: median ratio {ratio:.3f} "
          f"(IQR {(df.dd_daymet / df.dd_openmeteo).quantile(0.25):.3f}-{(df.dd_daymet / df.dd_openmeteo).quantile(0.75):.3f})")
    print(f"  threshold error  Open-Meteo: bias {df.err_openmeteo.mean():+.1f} d, RMSE {rmse(df.err_openmeteo):.1f} d")
    print(f"                   Daymet:     bias {df.err_daymet.mean():+.1f} d, RMSE {rmse(df.err_daymet):.1f} d")
    print(f"  date shift Daymet - Open-Meteo: mean {(df.pred_daymet - df.pred_openmeteo).dt.days.mean():+.1f} d, "
          f"max |{(df.pred_daymet - df.pred_openmeteo).dt.days.abs().max()}| d")
    return ratio


def main():
    # iNaturalist (population onset)
    event = pc.catalog.get("garlic_mustard", "flowering_onset_population")
    rows, locs = [], {}
    for city, (lat, lon) in cp.CITIES.items():
        counts = inaturalist.daily_counts(56061, lat=lat, lng=lon, radius_km=cp.RADIUS_KM, start=cp.START, end=cp.END,
                                          annotation="flowers", quality_grade=cp.GRADES, cache_dir=cp.CACHE)
        for season, r in observed_onsets(counts, q=0.05, window_end="07-15", min_obs=10).iterrows():
            if season <= LAST_DAYMET_YEAR:
                rows.append({"site": city, "season": int(season), "onset": r.onset})
                locs[city] = (lat, lon)
    df_pop = compare(event, pd.DataFrame(rows), locs)
    report("population onset (iNaturalist sites)", df_pop)

    # Nature's Notebook (typical plant)
    event = pc.catalog.get("garlic_mustard", "flowering_onset_typical")
    records = npn.individual_phenometrics([308], cp.START, cp.END, states=cp.STATES, cache_dir=cp.CACHE)
    on = npn.site_onsets(records, "Open flowers", max_prior_no_days=14)
    on = on[(on.season >= 2017) & (on.season <= LAST_DAYMET_YEAR)]
    keys = [cp.cell_key(r.latitude, r.longitude) for r in on.itertuples()]
    on = on.assign(site=[k[0] for k in keys]).groupby(["site", "season"], as_index=False).agg(onset=("onset", "median"))
    on["onset"] = on.onset.dt.normalize()
    locs = {k: (la, lo) for k, la, lo in keys}
    df_typ = compare(event, on, locs)
    report("typical plant (Nature's Notebook cells)", df_typ)

    pd.concat([df_pop.assign(stage="population"), df_typ.assign(stage="typical")]).to_csv(
        cp.OUT / "daymet_consistency.csv", index=False)


if __name__ == "__main__":
    main()
