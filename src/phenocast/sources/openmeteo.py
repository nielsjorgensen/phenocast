"""Daily min/max temperature for a point from Open-Meteo (https://open-meteo.com).

- History: the Historical Weather API (reanalysis-based, roughly 1940 to ~5 days ago).
- Forecast: the Forecast API (up to 16 days ahead, plus up to ~3 months of recent days).

Terms: Open-Meteo's free API is for non-commercial use, and data are CC BY 4.0
(credit "Weather data by Open-Meteo.com"). Commercial use needs an Open-Meteo plan.

Requires the optional dependency ``requests`` (``pip install phenocast[openmeteo]``).
"""

from __future__ import annotations

import time

import pandas as pd
import xarray as xr

ARCHIVE_URL = "https://archive-api.open-meteo.com/v1/archive"
FORECAST_URL = "https://api.open-meteo.com/v1/forecast"
_UNIT_PARAM = {"F": "fahrenheit", "C": "celsius"}
# Seconds between requests. The free tier counts long requests as several calls
# (roughly days/14 x variables/10), so many-site runs should space requests out.
MIN_INTERVAL_S = 0.0
_last_request = 0.0


def _get(url: str, params: dict, timeout: float) -> dict:
    try:
        import requests
    except ImportError as err:  # pragma: no cover
        raise ImportError("Open-Meteo access needs `requests`: pip install 'phenocast[openmeteo]'") from err
    global _last_request
    wait = MIN_INTERVAL_S - (time.monotonic() - _last_request)
    if wait > 0:
        time.sleep(wait)
    for attempt in range(4):
        try:
            response = requests.get(url, params=params, timeout=timeout)
        except (requests.Timeout, requests.ConnectionError):
            if attempt == 3:
                raise
            time.sleep(15 * (attempt + 1))
            continue
        _last_request = time.monotonic()
        if response.status_code != 429 or attempt == 3:
            break
        time.sleep(61)  # free tier allows a fixed number of calls per minute
    if response.status_code != 200:
        reason = response.json().get("reason", response.text) if response.content else response.reason
        raise RuntimeError(f"Open-Meteo request failed ({response.status_code}): {reason}")
    return response.json()


def _to_dataset(payload: dict, units: str, source: str) -> xr.Dataset:
    daily = payload["daily"]
    time = pd.to_datetime(daily["time"])
    tmax = pd.to_numeric(pd.Series(daily["temperature_2m_max"]), errors="coerce").to_numpy(float)
    tmin = pd.to_numeric(pd.Series(daily["temperature_2m_min"]), errors="coerce").to_numpy(float)
    attrs = {"units": units}
    ds = xr.Dataset(
        {
            "tmin": ("time", tmin, attrs),
            "tmax": ("time", tmax, attrs),
        },
        coords={"time": time},
    )
    ds.attrs.update(
        source=source,
        attribution="Weather data by Open-Meteo.com (CC BY 4.0)",
        latitude=payload.get("latitude"),
        longitude=payload.get("longitude"),
        elevation=payload.get("elevation"),
        timezone=payload.get("timezone"),
    )
    return ds


def _params(latitude, longitude, units):
    if units not in _UNIT_PARAM:
        raise ValueError("units must be 'F' or 'C'")
    return {
        "latitude": latitude,
        "longitude": longitude,
        "daily": "temperature_2m_max,temperature_2m_min",
        "temperature_unit": _UNIT_PARAM[units],
        "timezone": "auto",
    }


def fetch_history(
    latitude: float,
    longitude: float,
    start,
    end,
    *,
    units: str = "F",
    timeout: float = 60.0,
) -> xr.Dataset:
    """Observed (reanalysis) daily ``tmin``/``tmax`` between ``start`` and ``end`` inclusive."""
    params = _params(latitude, longitude, units)
    params.update(
        start_date=pd.Timestamp(start).strftime("%Y-%m-%d"),
        end_date=pd.Timestamp(end).strftime("%Y-%m-%d"),
    )
    return _to_dataset(_get(ARCHIVE_URL, params, timeout), units, "open-meteo archive")


def fetch_forecast(
    latitude: float,
    longitude: float,
    *,
    past_days: int = 0,
    forecast_days: int = 16,
    units: str = "F",
    timeout: float = 60.0,
) -> xr.Dataset:
    """Daily ``tmin``/``tmax`` forecast, optionally including the last ``past_days`` days."""
    params = _params(latitude, longitude, units)
    params.update(past_days=past_days, forecast_days=forecast_days)
    return _to_dataset(_get(FORECAST_URL, params, timeout), units, "open-meteo forecast")


# --------------------------------------------------------------- many locations


def _weight(n_points: int, n_days: int) -> float:
    """Approximate free-tier call weight: each location counts, long ranges count extra."""
    return n_points * max(1.0, n_days / 14 * 2 / 10)


def _many(url: str, points, extra: dict, units: str, source: str, n_days: int,
          batch: int, timeout: float) -> list[xr.Dataset]:
    """One request per ``batch`` locations; results in the order of ``points``."""
    points = [(float(la), float(lo)) for la, lo in points]
    # long ranges are slow to serve: keep each request to roughly 4000 location-days
    batch = max(1, min(batch, 4000 // max(n_days, 1)))
    out: list[xr.Dataset] = []
    for i in range(0, len(points), batch):
        chunk = points[i:i + batch]
        params = _params(",".join(f"{la:.4f}" for la, _ in chunk), ",".join(f"{lo:.4f}" for _, lo in chunk), units)
        params.update(extra)
        payload = _get(url, params, timeout)
        payloads = payload if isinstance(payload, list) else [payload]
        if len(payloads) != len(chunk):
            raise RuntimeError(f"Open-Meteo returned {len(payloads)} locations for {len(chunk)} requested")
        out += [_to_dataset(p, units, source) for p in payloads]
        # stay under ~550 weighted calls per minute
        time.sleep(_weight(len(chunk), n_days) / 9.0 if i + batch < len(points) else 0)
    return out


def fetch_history_many(points, start, end, *, units: str = "F", batch: int = 50, timeout: float = 120.0):
    """:func:`fetch_history` for many ``(lat, lon)`` points, batched."""
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    extra = {"start_date": f"{start:%Y-%m-%d}", "end_date": f"{end:%Y-%m-%d}"}
    return _many(ARCHIVE_URL, points, extra, units, "open-meteo archive", (end - start).days + 1, batch, timeout)


def fetch_forecast_many(points, *, past_days: int = 0, forecast_days: int = 16, units: str = "F",
                        batch: int = 50, timeout: float = 120.0):
    """:func:`fetch_forecast` for many ``(lat, lon)`` points, batched."""
    extra = {"past_days": past_days, "forecast_days": forecast_days}
    return _many(FORECAST_URL, points, extra, units, "open-meteo forecast", past_days + forecast_days, batch, timeout)


def season_to_date(
    points,
    season_start,
    today,
    *,
    stable_lag_days: int = 6,
    forecast_days: int = 16,
    units: str = "F",
    batch: int = 50,
    cache_dir=None,
) -> list[pd.DataFrame]:
    """This season's daily weather for many points: observed so far, then the forecast.

    - From ``season_start`` to ``today - stable_lag_days``: the historical archive
      (reanalysis; its most recent days are provisional, hence the lag).
    - Any later day up to ``today - 1``: the forecast endpoint's recent past.
    - ``today`` and the next ``forecast_days - 1`` days: the forecast.

    Each frame has columns ``tmin``, ``tmax`` and ``source`` (``archive``, ``recent``,
    ``forecast`` or ``filled``) on a contiguous daily index from ``season_start``. Missing
    values are handled by ``_close_gaps``; longer gaps in past weather raise. Before the season
    starts the frames are empty. Archive days the archive cannot yet supply are taken
    from the forecast endpoint instead (it reaches back at most 92 days).

    With ``cache_dir``, archive days already fetched for the same points and season are
    kept and only newer days are requested, so a daily run costs a few days of archive
    plus the forecast. Cached archive days are not refreshed if the archive later revises
    them (preliminary reanalysis is finalised after a few months); delete the cache file
    to refetch.
    """
    season_start, today = pd.Timestamp(season_start).normalize(), pd.Timestamp(today).normalize()
    points = list(points)
    empty = pd.DataFrame(columns=["tmin", "tmax", "source"], index=pd.DatetimeIndex([], name="time"))
    if today < season_start:
        return [empty.copy() for _ in points]

    archive_end = today - pd.Timedelta(days=stable_lag_days)
    observed = [empty.copy() for _ in points]
    if archive_end >= season_start:
        file = _archive_cache_file(cache_dir, points, season_start, units) if cache_dir is not None else None
        kept = _read_archive_cache(file, len(points)) if file is not None and file.exists() else None
        if kept is None:
            kept = [empty[["tmin", "tmax"]].copy() for _ in points]
        have_to = min((k.index.max() if len(k) else season_start - pd.Timedelta(days=1)) for k in kept)
        fetch_from = max(have_to + pd.Timedelta(days=1), season_start)
        if fetch_from <= archive_end:
            new = fetch_history_many(points, fetch_from, archive_end, units=units, batch=batch)
            kept = [pd.concat([k[k.index < fetch_from], ds.to_dataframe()[["tmin", "tmax"]].dropna()])
                    for k, ds in zip(kept, new)]
        kept = [k[(k.index >= season_start) & (k.index <= archive_end)] for k in kept]
        if file is not None:
            _write_archive_cache(file, kept)
        observed = [k.assign(source="archive") for k in kept]

    first_needed = [(obs.index.max() + pd.Timedelta(days=1)) if len(obs) else season_start for obs in observed]
    past_days = max((today - f).days for f in first_needed)
    if past_days > 92:
        raise RuntimeError("archive is more than 92 days behind; the forecast endpoint cannot fill the gap")
    recent = fetch_forecast_many(points, past_days=max(past_days, 0), forecast_days=forecast_days,
                                 units=units, batch=batch)
    frames = []
    for obs, start_fill, ds in zip(observed, first_needed, recent):
        fc = ds.to_dataframe()[["tmin", "tmax"]]
        fc = fc[fc.index >= start_fill]
        fc = fc.assign(source=["recent" if d < today else "forecast" for d in fc.index])
        df = pd.concat([obs, fc]).sort_index()
        df = _close_gaps(df[df.index >= season_start], season_start, today)
        if df is None:
            raise RuntimeError(f"season weather has gaps at {ds.attrs.get('latitude')}, {ds.attrs.get('longitude')}")
        df.index.name = "time"
        frames.append(df)
    return frames


MAX_FILL_DAYS = 2  # missing past days in a row that may be interpolated


def _close_gaps(df: pd.DataFrame, season_start: pd.Timestamp, today: pd.Timestamp) -> pd.DataFrame | None:
    """A gap-free season, or None if past weather is missing for longer than MAX_FILL_DAYS.

    One missing value must not stop a run for every place. A forecast is cut at its first
    missing day (callers go on from there with past years). Up to MAX_FILL_DAYS missing past
    days in a row are interpolated between their neighbours, with source ``filled``.
    """
    end = max(df.index.max(), today - pd.Timedelta(days=1)) if len(df) else today - pd.Timedelta(days=1)
    df = df.reindex(pd.date_range(season_start, end))
    missing = df[["tmin", "tmax"]].isna().any(axis=1)
    ahead = missing.index[missing & (missing.index >= today)]
    if len(ahead):
        df, missing = df[df.index < ahead[0]], missing[missing.index < ahead[0]]
    if missing.any():
        if missing.groupby((~missing).cumsum()).sum().max() > MAX_FILL_DAYS or missing.all():
            return None
        temps = df[["tmin", "tmax"]].astype(float).mask(missing)
        df = df.assign(source=df["source"].mask(missing, "filled"), **temps.interpolate(limit_direction="both"))
    return df


def _archive_cache_file(cache_dir, points, season_start, units):
    import hashlib
    from pathlib import Path

    key = hashlib.sha1(repr([(round(a, 4), round(b, 4)) for a, b in points]).encode()).hexdigest()[:12]
    return Path(cache_dir) / f"openmeteo_season_{season_start:%Y-%m-%d}_{units}_{len(points)}pts_{key}.csv"


def _read_archive_cache(file, n_points: int) -> list[pd.DataFrame]:
    df = pd.read_csv(file, parse_dates=["time"])
    out = []
    for i in range(n_points):
        part = df[df.point == i].set_index("time")[["tmin", "tmax"]]
        out.append(part)
    return out


def _write_archive_cache(file, kept: list[pd.DataFrame]) -> None:
    file.parent.mkdir(parents=True, exist_ok=True)
    rows = [k.reset_index().assign(point=i) for i, k in enumerate(kept)]
    pd.concat(rows)[["point", "time", "tmin", "tmax"]].to_csv(file, index=False)
