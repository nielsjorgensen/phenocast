"""Daily forecast of garlic mustard first flowering for every county in its eastern range.

Model: catalogue entry ``garlic_mustard/flowering_onset_range``: simple degree-days, base
32 F, counted from 1 March, threshold 647 F-days, fitted on Daymet weather at sites from
Tennessee to Quebec (VALIDATION.md, "Range-wide garlic mustard").

For each county (Census interior point; examples/data/counties_garlic_mustard.csv):
1. This season so far: Open-Meteo archive, recent days and the 16-day forecast, converted
   to Daymet's scale with the county's Open-Meteo/Daymet degree-day ratio (March-June 2025).
2. The rest of the season: each of 2001-2024 in turn, from Daymet at the same point.
3. The model's own error (forecast_model_sd_days in the catalogue entry) is added, so the
   "8 years in 10" ranges hold about 8 in 10 outcomes (range_fit.forecast_skill).
Before 1 March it is an outlook from past years.

Writes <out>/<date>/forecast.csv, forecast.html, season_weather.csv.gz, and copies the page
and table to <out>/latest.html and latest.csv.

Run:  cd examples && ../.venv/bin/python season_forecast.py live [--season YYYY] [--out DIR]
"""

from __future__ import annotations

import gzip
import shutil
import sys
from pathlib import Path

import pandas as pd

import calibrate_plants as cp
import phenocast as pc
from phenocast.sources import daymet, openmeteo

EVENT = pc.catalog.get("garlic_mustard", "flowering_onset_range")
MODEL_SD_DAYS = float(EVENT.extra["forecast_model_sd_days"])
HISTORY = (2001, 2025)  # Daymet years; complete March-February seasons are 2001-2024
HARMONIZE = ("2025-03-01", "2025-06-30")
COUNTIES_FILE = Path(__file__).parent / "data" / "counties_garlic_mustard.csv"
RATIOS_FILE = Path(__file__).parent / "data" / "harmonize_ratios_2025_mar-jun.csv"
openmeteo.MIN_INTERVAL_S = 0.8  # keep long requests under the free tier's per-minute weight


def county_points() -> pd.DataFrame:
    """Counties inside the fitted span, with garlic mustard records (build_counties.py)."""
    return pd.read_csv(COUNTIES_FILE, dtype={"geoid": str})


def dd(tmin: pd.Series, tmax: pd.Series) -> pd.Series:
    """Daily degree-days for the model (temperatures in F)."""
    return pd.Series(EVENT.degree_days(tmin.to_numpy(), tmax.to_numpy(), units="F"), index=tmin.index)


def harmonize(dm_dd: pd.Series, om_dd: pd.Series) -> float:
    """Open-Meteo / Daymet degree-day ratio over the days both cover (March-June)."""
    both = pd.concat({"dm": dm_dd, "om": om_dd}, axis=1).dropna()
    both = both[both.index.month.isin([3, 4, 5, 6])]
    return float(both["om"].sum() / both["dm"].sum()) if both["dm"].sum() > 0 else 1.0


_DAYMET: dict[str, pd.Series] = {}


# Coastal interior points can fall on water, where Daymet has no cell: try nearby points.
_NUDGES = [(0, 0)] + [(dy * k, dx * k) for k in (0.05, 0.1, 0.2) for dy, dx in
                      ((0, -1), (0, 1), (1, 0), (-1, 0), (1, -1), (-1, -1), (1, 1), (-1, 1))]


def _daymet_dd(c) -> pd.Series:
    if c.geoid not in _DAYMET:
        for dy, dx in _NUDGES:
            try:
                ds = daymet.fetch_point(c.lat + dy, c.lon + dx, *HISTORY, units="F", cache_dir=cp.CACHE)
                break
            except (RuntimeError, ValueError):
                continue
        else:
            raise RuntimeError(f"no Daymet cell near {c.name}, {c.state}")
        _DAYMET[c.geoid] = dd(ds.tmin.to_series(), ds.tmax.to_series())
    return _DAYMET[c.geoid]


def _openmeteo_harmonize(pts: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Open-Meteo daily weather over HARMONIZE per county (cached; missing ones batched)."""
    def file(geoid):
        return cp.CACHE / f"openmeteo_county_{geoid}_{HARMONIZE[0]}_{HARMONIZE[1]}.csv"

    older = [lambda g: cp.CACHE / f"openmeteo_county_{g}_2025.csv",
             lambda g: cp.CACHE / f"openmeteo_county_{g}_2025-01-01_2026-06-30.csv"]
    out, missing = {}, []
    for c in pts.itertuples():
        for f in (file(c.geoid), *(o(c.geoid) for o in older)):
            if f.exists():
                df = pd.read_csv(f, index_col=0, parse_dates=True)
                out[c.geoid] = df[(df.index >= HARMONIZE[0]) & (df.index <= HARMONIZE[1])]
                break
        else:
            missing.append(c)
    if missing:
        print(f"  fetching Open-Meteo {HARMONIZE[0]}..{HARMONIZE[1]} for {len(missing)} counties")
        dss = openmeteo.fetch_history_many([(c.lat, c.lon) for c in missing], *HARMONIZE, units="F")
        for c, ds in zip(missing, dss):
            df = ds.to_dataframe()[["tmin", "tmax"]]
            df.to_csv(file(c.geoid))
            out[c.geoid] = df
    return out


def harmonize_ratios(pts: pd.DataFrame) -> dict[str, float]:
    """Per-county ratio, read from RATIOS_FILE when it covers every county, else computed."""
    if RATIOS_FILE.exists():
        saved = pd.read_csv(RATIOS_FILE, dtype={"geoid": str}).set_index("geoid")["ratio"]
        if set(pts.geoid) <= set(saved.index):
            return saved.to_dict()
    om = _openmeteo_harmonize(pts)
    ratios = {c.geoid: harmonize(_daymet_dd(c), dd(om[c.geoid]["tmin"], om[c.geoid]["tmax"]))
              for c in pts.itertuples()}
    pd.Series(ratios, name="ratio").rename_axis("geoid").round(5).to_csv(RATIOS_FILE)
    return ratios


def _season_for(day: pd.Timestamp) -> int:
    return day.year + 1 if day.month >= 7 else day.year  # after midsummer, look ahead to next spring


def _project_all(pts, current: dict[str, pd.Series], season: int, today: pd.Timestamp) -> pd.DataFrame:
    """Project every county; attrs["timeline"] is the expected share of counties past the
    threshold on each day from 1 March to 15 June."""
    rows, projs = [], []
    for i, c in enumerate(pts.itertuples(), 1):
        proj = pc.project_event(current[c.geoid], _daymet_dd(c), EVENT.threshold, EVENT.start,
                                season=season).with_model_error(MODEL_SD_DAYS)
        projs.append(proj)
        rows.append({"state": c.state, "geoid": c.geoid, "name": c.name, "lat": c.lat, "lon": c.lon,
                     "recorded": int(c.recorded), "first_year": c.first_year,
                     "accumulated": proj.accumulated, "status": proj.status(today),
                     "p10": proj.quantile(0.1), "p25": proj.quantile(0.25), "median": proj.median,
                     "p75": proj.quantile(0.75), "p90": proj.quantile(0.9),
                     "p_by_15_apr": proj.probability_by(pd.Timestamp(season, 4, 15)),
                     "p_by_1_may": proj.probability_by(pd.Timestamp(season, 5, 1)),
                     "p_by_15_may": proj.probability_by(pd.Timestamp(season, 5, 15))})
        if i % 400 == 0:
            print(f"  projected {i}/{len(pts)}")
    out = pd.DataFrame(rows)
    days = pd.date_range(f"{season}-03-01", f"{season}-06-15")
    out.attrs["timeline"] = pd.Series([sum(p.probability_by(d) for p in projs) / len(projs) for d in days], index=days)
    return out


def live(season: int | None = None, out_dir: Path | None = None, today: pd.Timestamp | None = None):
    """Today's forecast for every county; see the module docstring."""
    today = (today or pd.Timestamp.today()).normalize()
    season = season or _season_for(today)
    out_dir = Path(out_dir or cp.OUT / "live")
    run_dir = out_dir / f"{today:%Y-%m-%d}"
    run_dir.mkdir(parents=True, exist_ok=True)
    cp.CACHE.mkdir(parents=True, exist_ok=True)
    pts = county_points()

    start = pc.season_start(season, EVENT.start)
    frames = openmeteo.season_to_date(list(zip(pts.lat, pts.lon)), start, today, cache_dir=cp.CACHE)
    season_end = pc.season_start(season + 1, EVENT.start) - pd.Timedelta(days=1)
    frames = [f[f.index <= season_end] for f in frames]
    if any(len(f) for f in frames):  # save the inputs before projecting
        with gzip.open(run_dir / "season_weather.csv.gz", "wt") as fh:
            fh.write("geoid,date,tmin_f,tmax_f,source\n")
            for c, f in zip(pts.itertuples(), frames):
                for d, r in f.iterrows():
                    fh.write(f"{c.geoid},{d:%Y-%m-%d},{r.tmin:.1f},{r.tmax:.1f},{r.source}\n")
    # this season's Open-Meteo degree-days, on Daymet's scale (ratios are only needed once
    # the season has data, so a pre-season outlook makes no Open-Meteo requests at all)
    ratios = harmonize_ratios(pts) if any(len(f) for f in frames) else {}
    current = {c.geoid: (dd(f["tmin"].astype(float), f["tmax"].astype(float)) / ratios[c.geoid] if len(f)
                         else pd.Series(dtype=float, index=pd.DatetimeIndex([])))
               for c, f in zip(pts.itertuples(), frames)}
    out = _project_all(pts, current, season, today)

    sources = frames[0]["source"] if len(frames[0]) else pd.Series(dtype=str)
    if len(sources):
        last_obs, last_fc = sources.index[sources != "forecast"].max(), sources.index.max()
        note = (f"Forecast as of {today:%-d %B %Y}: observed weather to {last_obs:%-d %b}, "
                f"forecast to {last_fc:%-d %b}, then past years")
    else:
        note = f"Outlook from past springs; the season's count starts on {start:%-d %B %Y}"
    out.to_csv(run_dir / "forecast.csv", index=False)
    (run_dir / "forecast.html").write_text(render_page(out, season, today, note))
    shutil.copyfile(run_dir / "forecast.html", out_dir / "latest.html")
    shutil.copyfile(run_dir / "forecast.csv", out_dir / "latest.csv")
    print(f"\nSeason {season}: {note}; {len(out)} counties")
    print(f"  median date {out['median'].min():%d %b} to {out['median'].max():%d %b}; status: "
          + ", ".join(f"{k} {v}" for k, v in out.status.value_counts().items()))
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
    from forecast_page import render_page as page

    return page(df, season=season, today=today, note=note, timeline=df.attrs["timeline"],
                threshold=EVENT.threshold, start=EVENT.start, model_sd_days=MODEL_SD_DAYS, repo_url=_repo_url())


def _arg(flag: str):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else None


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] != "live":
        sys.exit(__doc__)
    live(season=int(_arg("--season")) if _arg("--season") else None,
         out_dir=Path(_arg("--out")) if _arg("--out") else None)
