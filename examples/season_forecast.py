"""Season forecast of garlic mustard first flowering, per county, with a skill check.

How a forecast is made for a place and an "as of" date:
1. This season so far: Open-Meteo daily Tmin/Tmax from 1 January (the weather the
   thresholds were fitted on). In live use, the 16-day forecast is appended.
2. The rest of the season: each of 2001-2025 in turn (Daymet at the same point), giving one
   possible date per year -> median, 10-90 % range, probabilities.
3. Daymet is rescaled to Open-Meteo at each point (ratio of their degree-days over a
   stretch where both exist), so the two pieces add up on the same scale.

Modes:
  skill     At the iNaturalist cities, forecast every observed onset (2017-2026) from
            15 Mar, 1 Apr and 15 Apr of its year; score against the observed date and a
            climatology-only forecast.
  counties  Replay: every county as of a past date, from observations only; CSV + map.
            Before 1 January this is a pure outlook from past years.
  live      Today's forecast for every county: observed weather so far + the 16-day
            forecast + past years. Writes output/live/<date>/ and output/live/latest.html.
            Options: --season YYYY (override), --out DIR.

Run:  cd examples
      ../.venv/bin/python season_forecast.py skill
      ../.venv/bin/python season_forecast.py counties 2026-04-15
      ../.venv/bin/python season_forecast.py counties 2026-12-19     # 2027 outlook
      ../.venv/bin/python season_forecast.py live                    # run daily from 1 January
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
from phenocast.sources import daymet, inaturalist, openmeteo
from phenocast.validate import observed_onsets

HISTORY = (2001, 2025)
STAGE = "flowering_onset_population"
SD_CANDIDATES = (0, 3, 4, 5, 6, 7)
MODEL_SD_DAYS = 4.0  # chosen by `skill`: 10-90 % ranges then hold 78-92 % of observed dates
EVENT = pc.catalog.get("garlic_mustard", STAGE)
openmeteo.MIN_INTERVAL_S = 0.8  # keep long requests under the free tier's per-minute weight


def dd(tmin: pd.Series, tmax: pd.Series) -> pd.Series:
    return pd.Series(EVENT.degree_days(tmin.to_numpy(), tmax.to_numpy(), units="F"), index=tmin.index)


def harmonize(dm_dd: pd.Series, om_dd: pd.Series) -> float:
    """Open-Meteo / Daymet degree-day ratio over Jan-Jun of the years both cover."""
    both = pd.concat({"dm": dm_dd, "om": om_dd}, axis=1).dropna()
    both = both[both.index.month <= 6]
    if both["dm"].sum() <= 0:
        return 1.0
    return float(both["om"].sum() / both["dm"].sum())


def forecast(current_dd: pd.Series, history_dd: pd.Series, season: int) -> pc.Projection:
    return pc.project_event(current_dd, history_dd, EVENT.threshold, EVENT.start, season=season)


# ------------------------------------------------------------------------- skill


def skill():
    rows = []
    for city, (lat, lon) in cp.CITIES.items():
        counts = inaturalist.daily_counts(56061, lat=lat, lng=lon, radius_km=cp.RADIUS_KM, start=cp.START, end=cp.END,
                                          annotation="flowers", quality_grade=cp.GRADES, cache_dir=cp.CACHE)
        onsets = observed_onsets(counts, q=0.05, window_end="07-15", min_obs=10)
        if onsets.empty:
            continue
        om_tmin, om_tmax = cp.weather(city, lat, lon)  # Open-Meteo 2017-2026
        om = dd(om_tmin, om_tmax)
        dm_ds = daymet.fetch_point(lat, lon, *HISTORY, units="F", cache_dir=cp.CACHE)
        dm = dd(dm_ds.tmin.to_series(), dm_ds.tmax.to_series())
        for season, r in onsets.iterrows():
            season = int(season)
            # rescale using years other than the one being forecast
            ratio = harmonize(dm[dm.index.year != season], om[om.index.year != season])
            history = dm[dm.index.year != season] * ratio
            for as_of in ("03-15", "04-01", "04-15"):
                cutoff = pd.Timestamp(f"{season}-{as_of}")
                if r.onset <= cutoff:
                    continue  # already flowering: nothing to forecast
                cur = om[(om.index >= f"{season}-01-01") & (om.index <= cutoff)]
                proj = forecast(cur, history, season)
                clim = forecast(cur.iloc[:0], history, season)
                row = {"site": city, "season": season, "as_of": as_of, "observed": r.onset,
                       "median": proj.median, "p10": proj.quantile(0.1), "p90": proj.quantile(0.9),
                       "clim_median": clim.median, "ratio": ratio}
                for sd in SD_CANDIDATES:
                    wide = proj.with_model_error(sd)
                    row[f"in_sd{sd}"] = wide.quantile(0.1) <= r.onset <= wide.quantile(0.9)
                    row[f"width_sd{sd}"] = (wide.quantile(0.9) - wide.quantile(0.1)).days
                rows.append(row)
    df = pd.DataFrame(rows)
    df["err"] = (df["median"] - df["observed"]).dt.days
    df["clim_err"] = (df["clim_median"] - df["observed"]).dt.days
    df["inside"] = (df["observed"] >= df["p10"]) & (df["observed"] <= df["p90"])
    df["width"] = (df["p90"] - df["p10"]).dt.days
    rmse = lambda e: float(np.sqrt((e**2).mean()))  # noqa: E731
    print(f"Forecast skill at iNaturalist cities, garlic mustard first flowering ({len(df.drop_duplicates(['site', 'season']))} site-years)")
    print(f"harmonizing ratio Open-Meteo/Daymet: median {df.ratio.median():.3f} (range {df.ratio.min():.3f}-{df.ratio.max():.3f})\n")
    df["lead_days"] = (df.observed - pd.to_datetime(df.season.astype(str) + "-" + df.as_of)).dt.days
    summary = df.groupby("as_of").apply(lambda g: pd.Series({
        "n": len(g), "lead_days": float(g.lead_days.median()),
        "rmse": rmse(g.err), "bias": g.err.mean(), "climatology_rmse": rmse(g.clim_err),
        "in_10_90": g.inside.mean(), "range_width": g.width.median(),
    }), include_groups=False)
    print(summary.round(2).to_string())
    print("\nShare of observed dates inside the 10-90 % range (median range width, days), by model error added:")
    cal = pd.DataFrame({f"sd {sd} d": df.groupby("as_of").apply(
        lambda g, sd=sd: f"{g[f'in_sd{sd}'].mean():.0%} ({g[f'width_sd{sd}'].median():.0f})", include_groups=False)
        for sd in SD_CANDIDATES})
    cal.loc["all"] = [f"{df[f'in_sd{sd}'].mean():.0%} ({df[f'width_sd{sd}'].median():.0f})" for sd in SD_CANDIDATES]
    print(cal.to_string())
    df.to_csv(cp.OUT / "forecast_skill.csv", index=False)
    return summary


# ----------------------------------------------------------------------- counties

COUNTIES_FILE = Path(__file__).parent / "data" / "counties_garlic_mustard.csv"
HARMONIZE_YEAR = 2025


def county_points() -> pd.DataFrame:
    """Counties where the threshold applies (fitted states, inside the fitted latitudes).

    Census 2024 interior points; regenerate with county_dates.py if the threshold changes.
    """
    return pd.read_csv(COUNTIES_FILE, dtype={"geoid": str})


def _history(pts: pd.DataFrame) -> dict[str, pd.Series]:
    """Daymet daily degree-days per county, rescaled to Open-Meteo."""
    ratios = harmonize_ratios(pts)
    out = {}
    for i, c in enumerate(pts.itertuples(), 1):
        dm_ds = daymet.fetch_point(c.lat, c.lon, *HISTORY, units="F", cache_dir=cp.CACHE)
        dm = dd(dm_ds.tmin.to_series(), dm_ds.tmax.to_series())
        ratio = ratios[c.geoid]
        out[c.geoid] = (dm * ratio, ratio)
        if i % 100 == 0:
            print(f"  history {i}/{len(pts)}")
    return out


RATIOS_FILE = Path(__file__).parent / "data" / f"harmonize_ratios_{HARMONIZE_YEAR}.csv"


def harmonize_ratios(pts: pd.DataFrame) -> dict[str, float]:
    """Open-Meteo / Daymet degree-day ratio per county for HARMONIZE_YEAR.

    Read from RATIOS_FILE when it covers every county (the ratios never change once
    computed), otherwise computed from both products and written there.
    """
    if RATIOS_FILE.exists():
        saved = pd.read_csv(RATIOS_FILE, dtype={"geoid": str}).set_index("geoid")["ratio"]
        if set(pts.geoid) <= set(saved.index):
            return saved.to_dict()
    om = _openmeteo_harmonize_year(pts)
    ratios = {}
    for c in pts.itertuples():
        dm_ds = daymet.fetch_point(c.lat, c.lon, *HISTORY, units="F", cache_dir=cp.CACHE)
        dm = dd(dm_ds.tmin.to_series(), dm_ds.tmax.to_series())
        o = om[c.geoid]
        ratios[c.geoid] = harmonize(dm[dm.index.year == HARMONIZE_YEAR], dd(o["tmin"], o["tmax"]))
    pd.Series(ratios, name="ratio").rename_axis("geoid").round(5).to_csv(RATIOS_FILE)
    return ratios


def _openmeteo_harmonize_year(pts: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Open-Meteo daily weather for HARMONIZE_YEAR per county (cached; missing ones batched)."""
    def file(geoid):
        return cp.CACHE / f"openmeteo_county_{geoid}_{HARMONIZE_YEAR}.csv"

    legacy = lambda g: cp.CACHE / f"openmeteo_county_{g}_2025-01-01_2026-06-30.csv"  # noqa: E731
    out, missing = {}, []
    for c in pts.itertuples():
        for f in (file(c.geoid), legacy(c.geoid)):
            if f.exists():
                df = pd.read_csv(f, index_col=0, parse_dates=True)
                out[c.geoid] = df[df.index.year == HARMONIZE_YEAR]
                break
        else:
            missing.append(c)
    if missing:
        print(f"  fetching Open-Meteo {HARMONIZE_YEAR} for {len(missing)} counties")
        dss = openmeteo.fetch_history_many([(c.lat, c.lon) for c in missing],
                                           f"{HARMONIZE_YEAR}-01-01", f"{HARMONIZE_YEAR}-12-31", units="F")
        for c, ds in zip(missing, dss):
            df = ds.to_dataframe()[["tmin", "tmax"]]
            df.to_csv(file(c.geoid))
            out[c.geoid] = df
    return out


def _season_for(day: pd.Timestamp) -> int:
    return day.year + 1 if day.month >= 7 else day.year  # after midsummer, look ahead to next spring


def _project_all(pts, current: dict[str, pd.Series], history, season, today) -> pd.DataFrame:
    """Project every county; the result's attrs["timeline"] is the expected share of
    counties past the threshold on each day from 1 March to 15 June."""
    rows, projs = [], []
    for c in pts.itertuples():
        hist, ratio = history[c.geoid]
        proj = forecast(current[c.geoid], hist, season).with_model_error(MODEL_SD_DAYS)
        projs.append(proj)
        rows.append({"state": c.state, "geoid": c.geoid, "name": c.name, "lat": c.lat, "lon": c.lon, "ratio": ratio,
                     "accumulated": proj.accumulated, "status": proj.status(today),
                     "p10": proj.quantile(0.1), "p25": proj.quantile(0.25), "median": proj.median,
                     "p75": proj.quantile(0.75), "p90": proj.quantile(0.9),
                     "p_by_15_apr": proj.probability_by(pd.Timestamp(season, 4, 15)),
                     "p_by_1_may": proj.probability_by(pd.Timestamp(season, 5, 1)),
                     "p_by_15_may": proj.probability_by(pd.Timestamp(season, 5, 15))})
    out = pd.DataFrame(rows)
    days = pd.date_range(f"{season}-03-01", f"{season}-06-15")
    out.attrs["timeline"] = pd.Series([sum(p.probability_by(d) for p in projs) / len(projs) for d in days], index=days)
    out.attrs["threshold"] = EVENT.threshold
    return out


def _report(out, season, today, note):
    print(f"\nSeason {season}, {note}: {len(out)} counties")
    print(f"  median date {out['median'].min():%d %b} to {out['median'].max():%d %b}; status: "
          + ", ".join(f"{k} {v}" for k, v in out.status.value_counts().items()))


def counties(as_of: str):
    """Replay: forecast as it would have looked on a past date (observations only, no forecast)."""
    as_of = pd.Timestamp(as_of)
    season = _season_for(as_of)
    pts = county_points()
    history = _history(pts)
    current = {}
    for c in pts.itertuples():
        f = cp.CACHE / f"openmeteo_county_{c.geoid}_2025-01-01_2026-06-30.csv"
        om = pd.read_csv(f, index_col=0, parse_dates=True) if f.exists() and season <= 2026 else None
        cur = dd(om["tmin"], om["tmax"]) if om is not None else pd.Series(dtype=float, index=pd.DatetimeIndex([]))
        current[c.geoid] = cur[(cur.index >= f"{season}-01-01") & (cur.index <= as_of)]
    out = _project_all(pts, current, history, season, as_of)
    tag = f"{season}_asof_{as_of:%Y-%m-%d}"
    out.to_csv(cp.OUT / f"forecast_{tag}.csv", index=False)
    note = ("Outlook from past years (season not started)" if as_of < pd.Timestamp(season, 1, 1)
            else f"Replay of {as_of:%-d %B %Y}: observed weather to that day, then past years")
    (cp.OUT / f"forecast_{tag}.html").write_text(render_page(out, season, as_of, note))
    _report(out, season, as_of, f"as of {as_of:%d %b %Y}")
    print(f"  wrote {cp.OUT / f'forecast_{tag}.csv'} and .html")
    return out


def live(season: int | None = None, out_dir: Path | None = None, today: pd.Timestamp | None = None):
    """Today's forecast: this season's observed weather, the 16-day forecast, then past years.

    Writes <out_dir>/<today>/forecast.csv, forecast.html, season_weather.csv.gz and
    copies the map and table to <out_dir>/latest.html and latest.csv.
    """
    import gzip
    import shutil

    today = (today or pd.Timestamp.today()).normalize()
    season = season or _season_for(today)
    out_dir = Path(out_dir or cp.OUT / "live")
    run_dir = out_dir / f"{today:%Y-%m-%d}"
    run_dir.mkdir(parents=True, exist_ok=True)
    cp.CACHE.mkdir(parents=True, exist_ok=True)
    pts = county_points()
    history = _history(pts)

    frames = openmeteo.season_to_date(list(zip(pts.lat, pts.lon)), f"{season}-01-01", today, cache_dir=cp.CACHE)
    # late in the year the 16-day forecast can run into next season: keep this season only
    season_end = pc.season_start(season + 1, EVENT.start) - pd.Timedelta(days=1)
    frames = [f[f.index <= season_end] for f in frames]
    if any(len(f) for f in frames):  # save the inputs before projecting
        with gzip.open(run_dir / "season_weather.csv.gz", "wt") as fh:
            fh.write("geoid,date,tmin_f,tmax_f,source\n")
            for c, f in zip(pts.itertuples(), frames):
                for d, r in f.iterrows():
                    fh.write(f"{c.geoid},{d:%Y-%m-%d},{r.tmin:.1f},{r.tmax:.1f},{r.source}\n")
    current = {c.geoid: (dd(f["tmin"].astype(float), f["tmax"].astype(float)) if len(f)
                         else pd.Series(dtype=float, index=pd.DatetimeIndex([])))
               for c, f in zip(pts.itertuples(), frames)}
    out = _project_all(pts, current, history, season, today)

    sources = frames[0]["source"] if len(frames[0]) else pd.Series(dtype=str)
    last_obs = sources.index[sources != "forecast"].max() if len(sources) else None
    last_fc = sources.index.max() if len(sources) else None
    note = ("outlook from past years (season not started)" if last_obs is None else
            f"forecast as of {today:%-d %B %Y}: observed to {last_obs:%-d %b}, forecast to {last_fc:%-d %b}, then past years")
    out.drop(columns=["ratio"]).to_csv(run_dir / "forecast.csv", index=False)
    (run_dir / "forecast.html").write_text(render_page(out, season, today, note[0].upper() + note[1:]))
    shutil.copyfile(run_dir / "forecast.html", out_dir / "latest.html")
    shutil.copyfile(run_dir / "forecast.csv", out_dir / "latest.csv")
    _report(out, season, today, note)
    print(f"  wrote {run_dir} and {out_dir / 'latest.html'}")
    return out


def _repo_url() -> str | None:
    """Public repository URL: from GitHub Actions, else from the git remote."""
    import os
    import subprocess

    if os.environ.get("GITHUB_REPOSITORY"):
        return f"https://github.com/{os.environ['GITHUB_REPOSITORY']}"
    try:
        url = subprocess.run(["git", "config", "--get", "remote.origin.url"], capture_output=True, text=True,
                             cwd=Path(__file__).parent).stdout.strip()
    except OSError:
        return None
    return url.removesuffix(".git") if url.startswith("https://github.com/") else None


def render_page(df: pd.DataFrame, season: int, today: pd.Timestamp, note: str) -> str:
    """The self-contained public page (map, county card, timeline, method)."""
    from forecast_page import render_page as page

    return page(df, season=season, today=today, note=note, timeline=df.attrs["timeline"],
                threshold=EVENT.threshold, model_sd_days=MODEL_SD_DAYS, repo_url=_repo_url())


def _arg(flag: str):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else None


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("skill", "counties", "live"):
        sys.exit(__doc__)
    if sys.argv[1] == "skill":
        skill()
    elif sys.argv[1] == "live":
        live(season=int(_arg("--season")) if _arg("--season") else None,
             out_dir=Path(_arg("--out")) if _arg("--out") else None)
    else:
        counties(sys.argv[2] if len(sys.argv) > 2 else pd.Timestamp.today().strftime("%Y-%m-%d"))
