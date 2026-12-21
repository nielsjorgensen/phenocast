"""Daily Tmin/Tmax for a point from Daymet (1 km, North America, 1980 to last year).

Uses the ORNL DAAC single-pixel API (no key). Daymet years have 365 days: in leap years
31 December is dropped, so day-of-year maps to dates normally and 29 February is kept.
Requests for a year not yet released return the latest year instead, so this module
checks the years it gets back.

Cite: Thornton, M.M., et al. 2022. Daymet: Daily Surface Weather Data on a 1-km Grid for
North America, Version 4 R1. ORNL DAAC. https://doi.org/10.3334/ORNLDAAC/2129
"""

from __future__ import annotations

import hashlib
import io
import time
from pathlib import Path

import pandas as pd
import xarray as xr

from .. import __version__

API_URL = "https://daymet.ornl.gov/single-pixel/api/data"
USER_AGENT = f"phenocast/{__version__} (open-source phenology research)"
CITATION = ("Thornton, M.M., R. Shrestha, Y. Wei, P.E. Thornton, S-C. Kao, and B.E. Wilson. 2022. "
            "Daymet: Daily Surface Weather Data on a 1-km Grid for North America, Version 4 R1. "
            "ORNL DAAC. https://doi.org/10.3334/ORNLDAAC/2129")
MIN_INTERVAL_S = 0.5
_last_request = 0.0


def _fetch(params: dict, timeout: float) -> str:
    import requests

    global _last_request
    wait = MIN_INTERVAL_S - (time.monotonic() - _last_request)
    if wait > 0:
        time.sleep(wait)
    for attempt in range(3):
        response = requests.get(API_URL, params=params, timeout=timeout, headers={"User-Agent": USER_AGENT})
        _last_request = time.monotonic()
        if response.status_code == 200 or attempt == 2:
            break
        time.sleep(5 * (attempt + 1))
    if response.status_code != 200:
        raise RuntimeError(f"Daymet request failed ({response.status_code}): {response.text[:200]}")
    return response.text


def parse(text: str, columns: tuple[str, ...] = ("tmin", "tmax")) -> pd.DataFrame:
    """Parse a single-pixel CSV response into a date column and ``columns`` (temperatures in °C, rain in mm/day)."""
    lines = text.splitlines()
    try:
        start = next(i for i, line in enumerate(lines) if line.startswith("year,yday"))
    except StopIteration as err:
        raise ValueError("not a Daymet single-pixel CSV response") from err
    df = pd.read_csv(io.StringIO("\n".join(lines[start:])))
    df.columns = [c.split(" (")[0].strip() for c in df.columns]
    df["date"] = pd.to_datetime(df["year"].astype(str) + "-01-01") + pd.to_timedelta(df["yday"] - 1, unit="D")
    return df[["date", *columns]]


def fetch_point(
    lat: float,
    lon: float,
    start_year: int,
    end_year: int,
    *,
    units: str = "C",
    cache_dir=None,
    timeout: float = 120.0,
) -> xr.Dataset:
    """Daily ``tmin``/``tmax`` for whole years ``start_year``..``end_year`` at a point."""
    params = {"lat": round(lat, 4), "lon": round(lon, 4), "vars": "tmax,tmin",
              "start": f"{start_year}-01-01", "end": f"{end_year}-12-31"}
    file = None
    if cache_dir is not None:
        key = hashlib.sha1(repr(sorted(params.items())).encode()).hexdigest()[:16]
        file = Path(cache_dir) / f"daymet_{key}.csv"
    if file is not None and file.exists():
        text = file.read_text()
    else:
        text = _fetch(params, timeout)
        if file is not None:
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(text)

    df = parse(text)
    got = set(df["date"].dt.year)
    missing = sorted(set(range(start_year, end_year + 1)) - got)
    if missing:
        raise ValueError(f"Daymet has no data for {missing} (latest available: {max(got)})")
    df = df[df["date"].dt.year.between(start_year, end_year)].set_index("date")
    if units.upper().lstrip("°") == "F":
        df = df * 9.0 / 5.0 + 32.0
    attrs = {"units": units.upper().lstrip("°")}
    ds = xr.Dataset({"tmin": ("time", df["tmin"].to_numpy(), attrs), "tmax": ("time", df["tmax"].to_numpy(), attrs)},
                    coords={"time": df.index.to_numpy()})
    ds.attrs.update(source="Daymet V4 R1 single-pixel", citation=CITATION, latitude=lat, longitude=lon,
                    request_url=API_URL, request_params=params, cache_file=None if file is None else str(file))
    return ds


def fetch_precip(lat: float, lon: float, start_year: int, end_year: int, *, cache_dir=None, timeout: float = 120.0) -> pd.Series:
    """Daily precipitation (mm) for whole years at a point, indexed by date."""
    params = {"lat": round(lat, 4), "lon": round(lon, 4), "vars": "prcp",
              "start": f"{start_year}-01-01", "end": f"{end_year}-12-31"}
    file = None
    if cache_dir is not None:
        key = hashlib.sha1(repr(sorted(params.items())).encode()).hexdigest()[:16]
        file = Path(cache_dir) / f"daymet_{key}.csv"
    if file is not None and file.exists():
        text = file.read_text()
    else:
        text = _fetch(params, timeout)
        if file is not None:
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(text)
    df = parse(text, ("prcp",))
    missing = sorted(set(range(start_year, end_year + 1)) - set(df["date"].dt.year))
    if missing:
        raise ValueError(f"Daymet has no data for {missing}")
    return df.set_index("date")["prcp"].rename("prcp_mm")
