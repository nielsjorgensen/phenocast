"""Test range-wide flowering thresholds on spring 2026, a year no fit has used.

Same method as the six-species test of 2026-12-21 (VALIDATION.md), except that onsets come from
people's "flowers" tags only (no classifier labels, no photo downloads), as in these species' fits:
- cities: the dense eastern network with >= 10 flowering photos in 2026, inside the latitudes the
  threshold was fitted on (cities outside are listed, not scored);
- onset: species_fit's rule (5th percentile, strays dropped against the city's other seasons);
- forecast: Open-Meteo 2026 put on Daymet's scale with each city's March-June 2025 ratio, as the live
  forecast does; the actual next 15 days stand in for the weather forecast; then Daymet 2001-2024;
- usual date: the model's own median date over 2001-2024 at the city.

Pass marks, set before scoring: >= 10 cities; the forecast made about four weeks before the usual
flowering date has a lower RMSE than the usual date; its 10-90 % range, with the model error chosen
on 2017-2025, holds >= 70 % of dates.

Reported beside them, not a pass mark: each city's mean observed onset in 2017-2025, where it has
two or more seasons (a harder rival than the model's median).

Musk thistle (added later the same day) uses labelled photos in every year, as in its fit; its 2026 photos
come from label_flowers/label_2026.py. Its forecast dates were set before those photos were fetched. Leafy spurge and plumeless thistle (2026-12-23) are done the same way, with classifiers trained on labels
assigned by eye; set LABEL_DIR to the folder with their 2017-2025 labels (batch5 and batch4).

Run:  cd examples && ../.venv/bin/python spring_2026_test.py [key ...]
Writes output/spring_2026_<key>.csv.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf
import species_fit as spf
from phenocast.sources import inaturalist, openmeteo
from phenocast.validate import observed_onsets
from season_forecast import harmonize

AS_OF = {"multiflora_rose": ("04-15", "05-06"), "st_johns_wort": ("05-15", "06-05"),
         "musk_thistle": ("05-01", "05-22"),
         "leafy_spurge_virgata": ("04-15", "05-06"), "plumeless_thistle": ("05-21", "06-11")}  # four weeks ahead, three later
LABELLED = {k: cp.OUT / "label_flowers" / folder / f"{k}_2026_labelled.csv" for k, folder in
            {"musk_thistle": "batch4", "leafy_spurge_virgata": "hand2026", "plumeless_thistle": "hand2026"}.items()}
MIN_CITIES, MIN_COVERAGE, FORECAST_DAYS = 10, 0.70, 15
WEATHER = {"2025": ("2025-03-01", "2025-06-30"), "2026": ("2026-01-01", "2026-07-15")}
SPECS = {s[0]: s for s in spf.SPECIES + spf.BATCH2 + spf.BATCH3 + spf.BATCH4 + spf.BATCH5 + spf.BATCH6 + spf.BATCH7 + spf.BATCH8}


def labelled_counts(key: str, city: str, lat: float, lon: float) -> pd.Series:
    """Photos in flower per day near a city: 2017-2025 as in the fit, plus the labelled 2026 photos."""
    from label_flowers.label_2026 import near

    old = pd.read_csv(spf.LABELS_DIR / f"{key}.csv", parse_dates=["observed_on"])
    new = near(pd.read_csv(LABELLED[key], parse_dates=["observed_on"]), lat, lon)
    both = pd.concat([old[old.site == city], new])
    return both[both.label == 1].drop_duplicates("id").observed_on.value_counts().sort_index()


def onsets(key: str) -> pd.DataFrame:
    """Every season's onset at every city, 2017-2026."""
    _, _, _, inat_id, _, window_end = SPECS[key]
    rows = []
    for city, (lat, lon, region) in spf.sites("dense").items():
        if key in LABELLED:
            counts = labelled_counts(key, city, lat, lon)
        else:
            counts = inaturalist.daily_counts(inat_id, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start=f"{rf.YEARS[0]}-01-01",
                                              end="2026-12-10", annotation="flowers", quality_grade="research,needs_id",
                                              cache_dir=cp.CACHE)
        if counts.empty:
            continue
        o = observed_onsets(counts, q=0.05, window_end=window_end, min_obs=10, max_gap_days=spf.STRAY_GAP_DAYS)
        rows += [{"city": city, "lat": lat, "lon": lon, "region": region, "season": int(s), "onset": r.onset, "n": int(r.n_obs)}
                 for s, r in o.iterrows() if r.onset.day_of_year > 7]
    return pd.DataFrame(rows)


def weather(cities: pd.DataFrame) -> dict[tuple[str, str], pd.DataFrame]:
    """Open-Meteo daily temperatures per city and period, cached."""
    out = {}
    for period, (start, end) in WEATHER.items():
        files = {c.city: cp.CACHE / f"openmeteo_test_{c.lat:.3f}_{c.lon:.3f}_{start}_{end}.csv" for c in cities.itertuples()}
        missing = cities[[not files[c].exists() for c in cities.city]]
        if len(missing):
            for c, ds in zip(missing.city, openmeteo.fetch_history_many(list(zip(missing.lat, missing.lon)), start, end, units="F")):
                ds.to_dataframe()[["tmin", "tmax"]].to_csv(files[c])
        for c, f in files.items():
            out[c, period] = pd.read_csv(f, index_col=0, parse_dates=True)
    return out


def run(key: str, given: dict | None = None) -> pd.DataFrame:
    """``given`` (south_fit.py): the fit, its onsets, every season's onsets, forecast dates and name, for a species not fitted by species_fit.py."""
    name, summary = (f"{key}_labelled", "species_fit_labelled_summary.csv") if key in LABELLED else (key, "species_fit_summary.csv")
    fit = given["fit"] if given else pd.read_csv(cp.OUT / summary).set_index("key").loc[name]
    fitted = given["fitted"] if given else pd.read_csv(spf.OUT / f"{name}_onsets.csv")
    dates = given["dates"] if given else AS_OF[key]
    base, threshold, start, sd = float(fit.base_F), float(fit.threshold), fit.start, float(fit.model_sd_days)
    every = given["every"] if given else onsets(key)
    now = every[every.season == 2026].reset_index(drop=True)
    wx = weather(now)

    def dd(t):
        return pd.Series(pc.degree_days(t.tmin.to_numpy(), t.tmax.to_numpy(), base=base, method="simple"), index=t.index)

    rows = []
    for c in now.itertuples():
        history = dd(rf.daymet_near(c.lat, c.lon, (2001, 2025)).to_dataframe())
        this_year = dd(wx[c.city, "2026"]) / harmonize(history, dd(wx[c.city, "2025"]))
        this_year = this_year[this_year.index >= pc.season_start(2026, start)]
        past = pc.event_dates(history[history.index.year <= 2024], threshold, start).dropna()
        usual = pd.Timestamp("2026-01-01") + pd.Timedelta(days=float(np.median([d.day_of_year for d in past])) - 1)
        seen = every[(every.city == c.city) & (every.season < 2026)].onset.dt.day_of_year
        row = {"city": c.city, "lat": c.lat, "region": c.region, "n": c.n, "onset": c.onset,
               "inside": fitted.lat.min() - 0.05 <= c.lat <= fitted.lat.max() + 0.05,
               "usual": (usual - c.onset).days,
               "own_mean": round(seen.mean()) - c.onset.day_of_year if len(seen) >= 2 else np.nan}
        for i, as_of in enumerate(dates or ("own", "own+21")):
            made = pd.Timestamp(f"2026-{as_of}") if dates else usual - pd.Timedelta(days=given["ahead"] - 21 * i)  # west_2026.py: each place's own date
            cutoff = made + pd.Timedelta(days=FORECAST_DAYS)
            p = pc.project_event(this_year[this_year.index <= cutoff], history[history.index.year <= 2024], threshold, start,
                                 season=2026).with_model_error(sd)
            row |= {f"err{i}": (p.median - c.onset).days, f"in{i}": p.quantile(0.1) <= c.onset <= p.quantile(0.9)}
        cum = this_year.cumsum()
        hit = cum[cum >= threshold]
        row["full_weather"] = (hit.index[0] - c.onset).days if len(hit) else np.nan
        rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(cp.OUT / f"spring_2026_{key}.csv", index=False)

    s = d[d.inside]
    e = {k: rf.rmse(s[k].dropna()) for k in ("err0", "err1", "usual", "full_weather")}
    marks = {"cities": len(s) >= MIN_CITIES, "beats usual date": e["err0"] < e["usual"], "range": s.in0.mean() >= MIN_COVERAGE}
    print(f"\n{given["name"] if given else SPECS[key][1]}: {threshold:g} F-days, base {base:g} F from {start}, model error ±{sd:g} d; "
          f"{len(s)} cities inside {fitted.lat.min():.1f}-{fitted.lat.max():.1f} N ({len(d) - len(s)} outside)")
    dates = dates or ("four weeks before each place's usual date", "a week before it")
    print(f"  forecast {dates[0]}: RMSE {e['err0']:.1f} d, bias {s.err0.mean():+.1f}, in range {s.in0.mean():.0%}")
    print(f"  forecast {dates[1]}: RMSE {e['err1']:.1f} d, bias {s.err1.mean():+.1f}, in range {s.in1.mean():.0%}")
    print(f"  usual date: RMSE {e['usual']:.1f} d, bias {s.usual.mean():+.1f};  2026 weather in full: RMSE {e['full_weather']:.1f} d")
    own = s.dropna(subset=["own_mean"])
    if len(own):
        print(f"  {len(own)} cities with 2+ earlier seasons: forecast {rf.rmse(own.err0):.1f} d, their own mean date {rf.rmse(own.own_mean):.1f} d")
    print("  pass marks:", ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in marks.items()))
    return d


if __name__ == "__main__":
    for species in sys.argv[1:] or AS_OF:
        run(species)
