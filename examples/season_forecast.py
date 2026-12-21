"""Daily first-flowering forecasts for every county where each forecast species' model was tested.

Species, areas and page text are in forecast_species.py; each uses its catalogue entry
``<species>/flowering_onset_range`` (VALIDATION.md): garlic mustard (base 32 F from 1 March,
647 F-days) and Morrow's honeysuckle (base 41 F from 1 February, 440 F-days).

For each county (Census interior point; examples/data/counties_<species>.csv):
1. This season so far: Open-Meteo archive, recent days and the 16-day forecast, converted
   to Daymet's scale with the county's Open-Meteo/Daymet degree-day ratio (March-June 2025).
   The weather is fetched once and shared by all species.
2. The rest of the season: each of 2001-2024 in turn, from Daymet at the same point.
3. The model's own error (forecast_model_sd_days in the catalogue entry) is added, so the
   "8 years in 10" ranges hold about 8 in 10 outcomes (range_fit.forecast_skill).
Before a species' count starts, its page is an outlook from past years.

Writes <out>/index.html, the front page: every species for one county (county_page.py). Each
species gets <out>/<slug>.html and .csv, with dated copies in <out>/<date>/ (the first species is
forecast.* there, and also latest.* in <out>). The season's weather is <out>/<date>/season_weather.csv.gz.

Run:  cd examples && ../.venv/bin/python season_forecast.py live [--season YYYY] [--out DIR] [--drafts]
--drafts adds the species not yet published (forecast_species.py), for a local look.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pandas as pd

import calibrate_plants as cp
import phenocast as pc
from forecast_species import ALL_SPECIES, GARLIC_MUSTARD, SPECIES, ForecastSpecies
from phenocast.sources import daymet, openmeteo

HISTORY = (2001, 2025)  # Daymet years; complete March-February seasons are 2001-2024
HARMONIZE = ("2025-03-01", "2025-06-30")
RATIOS_FILE = Path(__file__).parent / "data" / "harmonize_ratios_2025_mar-jun.csv"
openmeteo.MIN_INTERVAL_S = 0.8  # keep long requests under the free tier's per-minute weight


def county_points(sp: ForecastSpecies = GARLIC_MUSTARD) -> pd.DataFrame:
    """Counties inside the species' tested area, with its records (build_counties.py)."""
    return pd.read_csv(sp.counties_file, dtype={"geoid": str})


def dd(tmin: pd.Series, tmax: pd.Series, sp: ForecastSpecies = GARLIC_MUSTARD) -> pd.Series:
    """Daily degree-days for the species' model (temperatures in F)."""
    return pd.Series(sp.event.degree_days(tmin.to_numpy(), tmax.to_numpy(), units="F"), index=tmin.index)


def harmonize(dm_dd: pd.Series, om_dd: pd.Series) -> float:
    """Open-Meteo / Daymet degree-day ratio over the days both cover (March-June)."""
    both = pd.concat({"dm": dm_dd, "om": om_dd}, axis=1).dropna()
    both = both[both.index.month.isin([3, 4, 5, 6])]
    return float(both["om"].sum() / both["dm"].sum()) if both["dm"].sum() > 0 else 1.0


_DAYMET: dict[tuple[str, str], pd.Series] = {}


# Coastal interior points can fall on water, where Daymet has no cell: try nearby points.
_NUDGES = [(0, 0)] + [(dy * k, dx * k) for k in (0.05, 0.1, 0.2) for dy, dx in
                      ((0, -1), (0, 1), (1, 0), (-1, 0), (1, -1), (-1, -1), (1, 1), (-1, 1))]


def _daymet_dd(c, sp: ForecastSpecies = GARLIC_MUSTARD) -> pd.Series:
    if (sp.key, c.geoid) not in _DAYMET:
        for dy, dx in _NUDGES:
            try:
                ds = daymet.fetch_point(c.lat + dy, c.lon + dx, *HISTORY, units="F", cache_dir=cp.CACHE)
                break
            except (RuntimeError, ValueError):
                continue
        else:
            raise RuntimeError(f"no Daymet cell near {c.name}, {c.state}")
        _DAYMET[sp.key, c.geoid] = dd(ds.tmin.to_series(), ds.tmax.to_series(), sp)
    return _DAYMET[sp.key, c.geoid]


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
        for i in range(0, len(missing), 100):  # saved as it goes: a rate limit costs only the last chunk
            chunk = missing[i:i + 100]
            dss = openmeteo.fetch_history_many([(c.lat, c.lon) for c in chunk], *HARMONIZE, units="F")
            for c, ds in zip(chunk, dss):
                df = ds.to_dataframe()[["tmin", "tmax"]]
                df.to_csv(file(c.geoid))
                out[c.geoid] = df
    return out


def harmonize_ratios(pts: pd.DataFrame, sp: ForecastSpecies = GARLIC_MUSTARD) -> dict[str, float]:
    """Per-county ratio, read from the species' column of RATIOS_FILE when it covers every
    county, else computed and saved there."""
    saved = pd.read_csv(RATIOS_FILE, dtype={"geoid": str}).set_index("geoid") if RATIOS_FILE.exists() else pd.DataFrame()
    if sp.key in saved and set(pts.geoid) <= set(saved[sp.key].dropna().index):
        return saved[sp.key].dropna().to_dict()
    om = _openmeteo_harmonize(pts)
    ratios = {c.geoid: round(harmonize(_daymet_dd(c, sp), dd(om[c.geoid]["tmin"], om[c.geoid]["tmax"], sp)), 5)
              for c in pts.itertuples()}
    new = pd.Series(ratios, name=sp.key)
    pd.concat([saved.drop(columns=sp.key, errors="ignore"), new], axis=1).rename_axis("geoid").sort_index().to_csv(RATIOS_FILE)
    return ratios


def _season_for(day: pd.Timestamp) -> int:
    return day.year + 1 if day.month >= 7 else day.year  # after midsummer, look ahead to next spring


def _project_all(sp: ForecastSpecies, pts, current: dict[str, pd.Series], season: int, today: pd.Timestamp) -> pd.DataFrame:
    """Project every county; attrs["timeline"] is the expected share of counties past the
    threshold on each day of the species' axis."""
    ev = sp.event
    key_dates = [pd.Timestamp(f"{season}-{d}") for d in sp.key_dates]
    rows, projs = [], []
    for i, c in enumerate(pts.itertuples(), 1):
        proj = pc.project_event(current[c.geoid], _daymet_dd(c, sp), ev.threshold, ev.start,
                                season=season).with_model_error(sp.model_sd_days)
        projs.append(proj)
        rows.append({"state": c.state, "geoid": c.geoid, "name": c.name, "lat": c.lat, "lon": c.lon,
                     "recorded": int(c.recorded), "first_year": c.first_year,
                     "accumulated": proj.accumulated, "status": proj.status(today),
                     "p10": proj.quantile(0.1), "p25": proj.quantile(0.25), "median": proj.median,
                     "p75": proj.quantile(0.75), "p90": proj.quantile(0.9),
                     **{k: getattr(c, k) for k in ("elev_ft", "seen") if hasattr(c, k)},
                     **{f"p_by_{d:%-d_%b}".lower(): proj.probability_by(d) for d in key_dates}})
        if i % 400 == 0:
            print(f"  {sp.key}: projected {i}/{len(pts)}")
    out = pd.DataFrame(rows)
    days = pd.date_range(f"{season}-{sp.axis[0]}", f"{season}-{sp.axis[1]}")
    out.attrs["timeline"] = pd.Series([sum(p.probability_by(d) for p in projs) / len(projs) for d in days], index=days)
    return out


def _forecast_species(sp: ForecastSpecies, weather: dict[str, pd.DataFrame], season: int, today: pd.Timestamp):
    """One species' table and the note on what weather it uses."""
    pts = county_points(sp)
    start = pc.season_start(season, sp.event.start)
    if today < start:  # nothing counts yet: an outlook from past years
        frames = {g: weather[g].iloc[:0] for g in pts.geoid}
    else:
        frames = {g: weather[g][weather[g].index >= start] for g in pts.geoid}
    # this season's Open-Meteo degree-days, on Daymet's scale (ratios are only needed once
    # the season has data, so a pre-season outlook makes no Open-Meteo requests at all)
    ratios = harmonize_ratios(pts, sp) if any(len(f) for f in frames.values()) else {}
    current = {g: (dd(f["tmin"].astype(float), f["tmax"].astype(float), sp) / ratios[g] if len(f)
                   else pd.Series(dtype=float, index=pd.DatetimeIndex([])))
               for g, f in frames.items()}
    out = _project_all(sp, pts, current, season, today)

    sources = frames[pts.geoid.iloc[0]]["source"]
    if len(sources):
        observed, last_fc = sources.index[sources != "forecast"], sources.index.max()
        note = (f"Forecast as of {today:%-d %B %Y}: "
                + (f"observed weather to {observed.max():%-d %b}, " if len(observed) else "")
                + f"forecast to {last_fc:%-d %b}, then past years")
    else:
        note = f"Outlook from past springs; the season's count starts on {start:%-d %B %Y}"
    return out, note


def live(season: int | None = None, out_dir: Path | None = None, today: pd.Timestamp | None = None,
         species: tuple[ForecastSpecies, ...] = SPECIES):
    """Today's forecast for every species and county; see the module docstring."""
    today = (today or pd.Timestamp.today()).normalize()
    season = season or _season_for(today)
    out_dir = Path(out_dir or cp.OUT / "live")
    run_dir = out_dir / f"{today:%Y-%m-%d}"
    run_dir.mkdir(parents=True, exist_ok=True)
    cp.CACHE.mkdir(parents=True, exist_ok=True)

    # one weather fetch for every county any species needs, from the earliest season start
    pts = pd.concat([county_points(sp) for sp in species]).drop_duplicates("geoid").sort_values("geoid")
    start = min(pc.season_start(season, sp.event.start) for sp in species)
    frames = openmeteo.season_to_date(list(zip(pts.lat, pts.lon)), start, today, cache_dir=cp.CACHE)
    season_end = min(pc.season_start(season + 1, sp.event.start) for sp in species) - pd.Timedelta(days=1)
    weather = {g: f[f.index <= season_end] for g, f in zip(pts.geoid, frames)}
    if any(len(f) for f in weather.values()):  # save the inputs before projecting
        with gzip.open(run_dir / "season_weather.csv.gz", "wt") as fh:
            fh.write("geoid,date,tmin_f,tmax_f,source\n")
            for g, f in weather.items():
                for d, r in f.iterrows():
                    fh.write(f"{g},{d:%Y-%m-%d},{r.tmin:.1f},{r.tmax:.1f},{r.source}\n")

    results = {}
    for i, sp in enumerate(species):
        out, note = _forecast_species(sp, weather, season, today)
        results[sp.slug] = out
        run_name, names = ("forecast", (sp.slug, "latest")) if i == 0 else (sp.slug, (sp.slug,))
        out.to_csv(run_dir / f"{run_name}.csv", index=False)
        (run_dir / f"{run_name}.html").write_text(render_page(sp, out, season, today, note, site_root="../", species=species))
        page = render_page(sp, out, season, today, note, species=species)
        for name in names:
            (out_dir / f"{name}.html").write_text(page)
        for name in names:  # latest.*: the first species under its older name
            out.to_csv(out_dir / f"{name}.csv", index=False)
        print(f"\n{sp.key}, season {season}: {note}; {len(out)} counties")
        print(f"  median date {out['median'].min():%d %b} to {out['median'].max():%d %b}; status: "
              + ", ".join(f"{k} {v}" for k, v in out.status.value_counts().items()))
        for k in [k for k in _DAYMET if k[0] == sp.key]:
            del _DAYMET[k]  # free memory before the next species
    import cheatgrass_page
    import mismatch_page
    from county_page import FILE, render_county_page

    (out_dir / FILE).write_text(render_county_page(results, season=season, today=today, repo_url=_repo_url(), species=species))
    mismatch_page.write(out_dir / mismatch_page.FILE)
    cheatgrass_page.write(out_dir / cheatgrass_page.FILE)
    print(f"  wrote {run_dir}, {out_dir / 'latest.html'}, {FILE}, {mismatch_page.FILE} and {cheatgrass_page.FILE}")
    return results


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


def render_page(sp: ForecastSpecies, df: pd.DataFrame, season: int, today: pd.Timestamp, note: str,
                site_root: str = "", species: tuple[ForecastSpecies, ...] = SPECIES) -> str:
    from forecast_page import render_page as page

    return page(sp, df, season=season, today=today, note=note, timeline=df.attrs["timeline"],
                repo_url=_repo_url(), site_root=site_root, species=species)


def _arg(flag: str):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else None


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] != "live":
        sys.exit(__doc__)
    live(season=int(_arg("--season")) if _arg("--season") else None,
         out_dir=Path(_arg("--out")) if _arg("--out") else None,
         species=ALL_SPECIES if "--drafts" in sys.argv else SPECIES)
