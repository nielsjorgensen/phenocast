"""Where could a plant live? A simple climate envelope for species without a usable habitat model (rules 6-9 in docs/EXTENSION_PROTOCOL.md).

Used by extrapolate.py, which passes the county points and weather.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import phenocast as pc

LOW, HIGH, NEAR_KM = 2.5, 97.5, 150.0
MIN_FOUND, MIN_KNOWN, MIN_GAP, MIN_ABSENT = 0.80, 10, 0.20, 10


def climate(wx: pd.DataFrame) -> pd.DataFrame:
    """Per county, 2001-2024 means: January low, July high, degree days above 50 F from January to August."""
    month, year = wx.date.dt.month.to_numpy(), wx.date.dt.year
    dd = pd.Series(pc.degree_days(wx.tmin_f.to_numpy(), wx.tmax_f.to_numpy(), base=50.0, method="simple"), index=wx.index)
    return pd.DataFrame({"january_low": wx.tmin_f[month == 1].astype(float).groupby(wx.geoid).mean(), "july_high": wx.tmax_f[month == 7].astype(float).groupby(wx.geoid).mean(),
                         "warmth": dd.groupby(wx.geoid).sum() / year.nunique()})


def distances(points: pd.DataFrame) -> np.ndarray:
    la, lo = np.radians(points.lat.to_numpy(float)), np.radians(points.lon.to_numpy(float))
    a = np.sin((la[:, None] - la) / 2) ** 2 + np.cos(la[:, None]) * np.cos(la) * np.sin((lo[:, None] - lo) / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def fits(c: np.ndarray, km: np.ndarray, known: np.ndarray, judged: np.ndarray) -> np.ndarray:
    """Which of the judged counties lie inside the envelope of the known ones and near one of them."""
    if known.sum() < MIN_KNOWN:
        return np.zeros(judged.sum(), bool)
    lo, hi = np.percentile(c[known], [LOW, HIGH], axis=0)
    return ((c[judged] >= lo) & (c[judged] <= hi)).all(axis=1) & (km[np.ix_(judged, known)].min(axis=1) <= NEAR_KM)


def envelope(points: pd.DataFrame, c: pd.DataFrame, km: np.ndarray, known: set[str], seen: set[str], effort: pd.Series, past_edge: np.ndarray) -> tuple[set[str], dict]:
    """Suitable counties, and the check on hidden states. `seen` has any record; `effort` counts records of the other species; `past_edge` marks the counties the check is about."""
    x, k = c.loc[points.index].to_numpy(), points.index.isin(known)
    ok = np.zeros(len(points), bool)
    for s in points.state.unique():
        here = (points.state == s).to_numpy()
        ok[here] = fits(x, km, k & ~here, here)
    present = k & past_edge
    e = effort.reindex(points.index).fillna(0).to_numpy()
    absent = past_edge & ~points.index.isin(seen) & (e >= np.median(e[past_edge])) if past_edge.any() else past_edge
    found, wrong = ok[present].mean() if present.any() else np.nan, ok[absent].mean() if absent.any() else np.nan
    passed = bool(present.sum() >= MIN_KNOWN and absent.sum() >= MIN_ABSENT and found >= MIN_FOUND and found - wrong >= MIN_GAP)
    check = {"known": int(present.sum()), "found": round(float(found), 3) if present.any() else None, "absent": int(absent.sum()), "let_in": round(float(wrong), 3) if absent.any() else None, "used": passed}
    return set(points.index[fits(x, km, k, np.ones(len(points), bool))]), check
