"""Seasons, degree-day accumulation and threshold crossings.

A season starts on a month-day (``"01-01"`` by default; some models use ``"03-01"`` or
``"12-10"``). Seasons are labelled by the calendar year that holds most of the season:
a start before 1 July is labelled by its start year (1 Mar 2025 – 28 Feb 2026 is season
2025); a later start by the following year (10 Dec 2025 – 9 Dec 2026 is season 2026).

Functions accept a :class:`pandas.Series` indexed by date (a single point) or an
:class:`xarray.DataArray` with a time dimension (a point or a grid).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import xarray as xr


def _parse_start(start: str) -> tuple[int, int]:
    try:
        month, day = (int(p) for p in str(start).split("-"))
        pd.Timestamp(2000, month, day)  # validates (2000 is a leap year)
    except (ValueError, TypeError) as err:
        raise ValueError(f"season start must look like 'MM-DD', got {start!r}") from err
    return month, day


def _label_offset(month: int) -> int:
    """0 if a season starting in ``month`` is labelled by its start year, else 1."""
    return 0 if month < 7 else 1


def season_labels(times, start: str = "01-01") -> np.ndarray:
    """Season label for each timestamp (see module docstring for the convention)."""
    month, day = _parse_start(start)
    times = pd.DatetimeIndex(times)
    years = times.year.to_numpy()
    on_or_after = (times.month > month) | ((times.month == month) & (times.day >= day))
    start_year = np.where(on_or_after, years, years - 1)
    return start_year + _label_offset(month)


def season_start(season: int, start: str = "01-01") -> pd.Timestamp:
    """First day of a labelled season."""
    month, day = _parse_start(start)
    return pd.Timestamp(season - _label_offset(month), month, day)


def accumulate(dd, start: str = "01-01", *, time_dim: str = "time"):
    """Cumulative degree-days, restarting at the beginning of each season.

    Missing days are *not* treated as zero: once a value is missing, the rest of that
    season's accumulation is missing too, so gaps can't silently delay an event.
    """
    if isinstance(dd, pd.Series):
        labels = season_labels(dd.index, start)
        return dd.groupby(labels).transform(lambda s: s.cumsum(skipna=False))

    if isinstance(dd, xr.DataArray):
        labels = xr.DataArray(
            season_labels(dd[time_dim].values, start),
            dims=time_dim,
            coords={time_dim: dd[time_dim]},
            name="season",
        )
        out = dd.groupby(labels).cumsum(dim=time_dim, skipna=False)
        out = out.drop_vars("season", errors="ignore")
        out.name = "cumulative_degree_days"
        out.attrs = {**dd.attrs, "season_start": start}
        return out

    raise TypeError("accumulate() needs a pandas Series with a DatetimeIndex or an xarray DataArray")


def first_crossing(cumulative, threshold: float, *, time_dim: str = "time"):
    """Date on which cumulative degree-days first reach ``threshold``.

    Use on a single season (see :func:`event_dates` for many). Returns ``NaT`` where
    the threshold is never reached. For a DataArray the result keeps every
    non-time dimension, so a grid in gives a map of dates out.
    """
    if isinstance(cumulative, pd.Series):
        hits = cumulative.index[(cumulative >= threshold).to_numpy()]
        return hits[0] if len(hits) else pd.NaT

    if isinstance(cumulative, xr.DataArray):
        reached = cumulative >= threshold
        idx = reached.argmax(time_dim)
        dates = cumulative[time_dim].isel({time_dim: idx}).drop_vars(time_dim, errors="ignore")
        dates = dates.where(reached.any(time_dim))
        dates.name = "event_date"
        dates.attrs = {"threshold": threshold}
        return dates

    raise TypeError("first_crossing() needs a pandas Series or an xarray DataArray")


def event_dates(dd, threshold: float, start: str = "01-01", *, time_dim: str = "time"):
    """Event date in every season covered by a series of daily degree-days.

    Returns a Series indexed by season, or a DataArray with a ``season`` dimension.
    """
    cumulative = accumulate(dd, start, time_dim=time_dim)
    if isinstance(cumulative, pd.Series):
        labels = season_labels(cumulative.index, start)
        out = cumulative.groupby(labels).apply(lambda s: first_crossing(s, threshold))
        out.index.name = "season"
        return pd.to_datetime(out)

    labels = xr.DataArray(
        season_labels(cumulative[time_dim].values, start),
        dims=time_dim,
        coords={time_dim: cumulative[time_dim]},
        name="season",
    )
    return cumulative.groupby(labels).map(
        lambda g: first_crossing(g.drop_vars("season", errors="ignore"), threshold, time_dim=time_dim)
    )
