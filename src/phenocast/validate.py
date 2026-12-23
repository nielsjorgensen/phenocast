"""Compare model event dates with observations, and fit thresholds from observations.

Observed onset
    From daily observation counts of a life stage (e.g. iNaturalist "nymph" or
    "flowers"), the onset in a season is the date by which a fraction ``q`` of that
    season's observations (inside a window) had been made. A low quantile is more
    robust than the single earliest record, which is often a misidentification, a
    misdated photo or an unusually warm microsite.

Skill
    Every score is reported next to a *calendar baseline*: predicting each onset as the
    average day of year of the other onsets (leave-one-out). A degree-day model is only
    useful where it beats that baseline, i.e. where it explains why some years are
    early and others late.

Calibration
    :func:`fit_thermal_time` scans candidate base temperatures; for each it takes the
    cumulative degree-days on each observed onset date, sets the threshold to their
    mean, and scores the resulting predicted dates. It reports leave-one-out error so
    the score is not flattered by fitting.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .degree_days import degree_days
from .season import accumulate, season_labels, season_start


# ------------------------------------------------------------------ observed onsets


def observed_onsets(
    counts: pd.Series,
    *,
    q: float = 0.05,
    start: str = "01-01",
    window_end: str | None = "07-31",
    min_obs: int = 10,
    max_gap_days: int | None = None,
    max_stray_obs: int = 2,
) -> pd.DataFrame:
    """Onset date per season from daily observation counts.

    Parameters
    ----------
    q
        Fraction of the season's (windowed) observations that must have been made.
    window_end
        Ignore observations after this month-day, so late records of a lingering
        stage (old seed heads, late adults) don't stretch the season. ``None`` keeps all.
    min_obs
        Seasons with fewer observations in the window are skipped.
    max_gap_days
        Drop early strays: at most ``max_stray_obs`` of the season's first
        observations (and no more than its first 20 %) are left out when more than
        this many days separate them from the rest, and the first of them is also
        more than this many days ahead of the earliest onset (without strays left
        out) in at least two other seasons in ``counts``. A misidentified or misdated
        record weeks ahead of the rest would otherwise set the onset; the second
        test keeps real early starts, as in plants that flower for months with few
        early photos. ``None`` keeps all.
    max_stray_obs
        Most observations that can be dropped as strays (see ``max_gap_days``).

    Returns
    -------
    DataFrame indexed by season with columns ``onset`` and ``n_obs``.
    """
    counts = counts.sort_index()
    labels = season_labels(counts.index, start)
    parts = {}
    for season in np.unique(labels):
        part = counts[labels == season]
        if window_end is not None:
            first = season_start(int(season), start)
            month, day = (int(x) for x in window_end.split("-"))
            end = pd.Timestamp(first.year, month, day)
            if end < first:
                end = pd.Timestamp(first.year + 1, month, day)
            part = part[part.index <= end]
        parts[int(season)] = part[part > 0]

    def onset_of(part):
        cumulative = part.cumsum()
        return cumulative.index[np.searchsorted(cumulative.to_numpy(), q * int(part.sum()), side="left")]

    def day(season, when):  # days since the season began, comparable across seasons
        return (when - season_start(season, start)).days

    raw = {s: day(s, onset_of(p)) for s, p in parts.items() if int(p.sum()) >= min_obs}
    rows = {}
    for season, part in parts.items():
        if max_gap_days is not None and len(part) > 1:
            kept = _without_strays(part, max_gap_days, max_stray_obs)
            others = [d for s, d in raw.items() if s != season]
            if len(kept) < len(part) and len(others) >= 2 and day(season, part.index[0]) < min(others) - max_gap_days:
                part = kept
        total = int(part.sum())
        if total < min_obs:
            continue
        rows[season] = {"onset": onset_of(part), "n_obs": total}
    out = pd.DataFrame.from_dict(rows, orient="index", columns=["onset", "n_obs"])
    out.index.name = "season"
    return out


def _without_strays(part: pd.Series, max_gap_days: int, max_stray_obs: int = 2) -> pd.Series:
    """Daily counts without the first few observations (at most ``max_stray_obs``, and within the first
    20 %) when a gap of more than ``max_gap_days`` cuts them off from the rest."""
    days = np.repeat(part.index.to_numpy(), part.to_numpy().astype(int))
    head = min(max_stray_obs, max(1, int(np.ceil(len(days) * 0.2))))
    gaps = (days[1:head + 1] - days[:head]) / np.timedelta64(1, "D") if len(days) > 1 else np.array([])
    cuts = np.nonzero(gaps > max_gap_days)[0]
    return part[part.index >= days[cuts[-1] + 1]] if len(cuts) else part


# --------------------------------------------------------------------------- skill


def _day_of_season(dates: pd.Series, start: str) -> pd.Series:
    out = []
    for date in dates:
        if pd.isna(date):
            out.append(np.nan)
            continue
        season = int(season_labels([date], start)[0])
        out.append((date - season_start(season, start)).days)
    return pd.Series(out, index=dates.index, dtype=float)


def _holdout_means(values: np.ndarray, groups) -> np.ndarray:
    """For each element, the mean of the elements *not* in its group (NaN if none)."""
    values = np.asarray(values, dtype=float)
    groups = np.arange(len(values)) if groups is None else np.asarray(groups)
    out = np.full(len(values), np.nan)
    for i in range(len(values)):
        keep = (groups != groups[i]) & ~np.isnan(values)
        if keep.any():
            out[i] = values[keep].mean()
    return out


def calendar_baseline(observed: pd.Series, start: str = "01-01", groups=None) -> pd.Series:
    """Predict each onset from the mean day of season of the others.

    By default each case is left out on its own; pass ``groups`` (e.g. the season of
    each case) to leave out whole groups, so a year is never predicted from other sites
    in that same year.
    """
    doy = _day_of_season(observed, start)
    if doy.notna().sum() < 2:
        return pd.Series(pd.NaT, index=observed.index, dtype="datetime64[ns]")
    loo = _holdout_means(doy.to_numpy(), groups)
    preds = []
    for (idx, date), days in zip(observed.items(), loo):
        if np.isnan(days):
            preds.append(pd.NaT)
            continue
        season = int(season_labels([date], start)[0])
        preds.append(season_start(season, start) + pd.Timedelta(days=float(np.round(days))))
    return pd.Series(preds, index=observed.index)


@dataclass(frozen=True)
class Skill:
    n: int
    bias_days: float  # mean(predicted - observed); positive = model too late
    mae_days: float
    rmse_days: float
    r: float  # correlation of predicted vs observed day of season (year-to-year skill)
    baseline_rmse_days: float  # calendar baseline (leave-one-out)
    debiased_rmse_days: float = float("nan")  # errors after removing the mean error of the *other* cases

    @property
    def beats_baseline(self) -> bool:
        return bool(self.rmse_days < self.baseline_rmse_days)

    @property
    def timing_beats_baseline(self) -> bool:
        """Whether the model, with its constant offset removed, beats the calendar."""
        return bool(self.debiased_rmse_days < self.baseline_rmse_days)

    def as_dict(self) -> dict:
        return {**self.__dict__, "beats_baseline": self.beats_baseline,
                "timing_beats_baseline": self.timing_beats_baseline}


def skill(predicted: pd.Series, observed: pd.Series, start: str = "01-01", groups=None) -> Skill:
    """Error statistics for predicted vs observed dates (aligned on index).

    ``groups`` (aligned on index) makes the calendar baseline and the debiasing
    leave out whole groups (e.g. seasons) instead of single cases.
    """
    both = pd.concat({"pred": predicted, "obs": observed}, axis=1).dropna()
    if both.empty:
        return Skill(0, *(float("nan"),) * 6)
    err = (both["pred"] - both["obs"]).dt.days.astype(float)
    p, o = _day_of_season(both["pred"], start), _day_of_season(both["obs"], start)
    r = float(np.corrcoef(p, o)[0, 1]) if len(both) > 2 and p.std() > 0 and o.std() > 0 else float("nan")
    g = None if groups is None else pd.Series(groups).reindex(both.index).to_numpy()
    base = calendar_baseline(both["obs"], start, groups=g)
    base_err = (base - both["obs"]).dt.days.astype(float)
    debiased = err - _holdout_means(err.to_numpy(), g)
    return Skill(
        n=len(both),
        bias_days=float(err.mean()),
        mae_days=float(err.abs().mean()),
        rmse_days=float(np.sqrt((err**2).mean())),
        r=r,
        baseline_rmse_days=float(np.sqrt((base_err**2).mean())) if base_err.notna().any() else float("nan"),
        debiased_rmse_days=float(np.sqrt((debiased**2).mean())),
    )


# --------------------------------------------------------------------- calibration


@dataclass
class Fit:
    base: float
    threshold: float
    units: str
    method: str
    start: str
    skill: Skill  # in-sample
    loo_rmse_days: float  # threshold refit without each observation (or holdout group) in turn
    table: pd.DataFrame  # per observation: site, season, observed, predicted, dd_at_onset
    scan: pd.DataFrame  # per candidate base: threshold, rmse, loo_rmse, dd_cv

    def plausible_bases(self, tolerance_days: float = 0.5) -> list[float]:
        """Bases whose leave-one-out error is within ``tolerance_days`` of the best.

        Dates alone often pin down the base only loosely; report this range rather
        than a single base as if it were exact.
        """
        ok = self.scan["loo_rmse_days"] <= self.loo_rmse_days + tolerance_days
        return sorted(self.scan.loc[ok, "base"].tolist())


def _first_cross_date(cum: pd.Series, threshold: float):
    hits = cum.index[(cum >= threshold).to_numpy()]
    return hits[0] if len(hits) else pd.NaT


def fit_thermal_time(
    weather: dict[str, tuple[pd.Series, pd.Series]],
    observed: pd.DataFrame,
    *,
    bases,
    units: str = "F",
    method: str = "simple",
    upper: float | None = None,
    start: str = "01-01",
    holdout: str | None = None,
) -> Fit:
    """Fit a base temperature and degree-day threshold to observed onset dates.

    Parameters
    ----------
    weather
        ``{site: (tmin, tmax)}`` daily Series in ``units``.
    observed
        Columns ``site``, ``season`` and ``onset`` (one row per site-season).
    bases
        Candidate base temperatures.
    holdout
        Column of ``observed`` whose groups are held out together when scoring, e.g.
        ``"season"`` for leave-one-year-out. ``None`` holds out one case at a time.
    """
    obs = observed.reset_index(drop=True)
    obs["onset"] = pd.to_datetime(obs["onset"]).dt.normalize()  # e.g. a median can land at noon
    missing = sorted(set(obs["site"]) - set(weather))
    if missing:
        raise ValueError(f"no weather for sites: {missing}")
    groups = None if holdout is None else obs[holdout].to_numpy()
    if len(obs) < 3:
        raise ValueError("need at least 3 site-seasons to fit a threshold")

    scan_rows, best = [], None
    for base in bases:
        if upper is not None and upper <= base:
            continue
        cums = {
            site: accumulate(pd.Series(degree_days(tmin.to_numpy(), tmax.to_numpy(), base=base, upper=upper,
                                                    method=method), index=tmin.index), start)
            for site, (tmin, tmax) in weather.items()
        }
        dd_at = np.array([cums[r.site].get(r.onset, np.nan) for r in obs.itertuples()])
        if np.isnan(dd_at).any():
            continue
        threshold = float(dd_at.mean())

        def predict(thr, row):
            cum = cums[row.site]
            return _first_cross_date(cum[season_labels(cum.index, start) == row.season], thr)

        preds = pd.Series([predict(threshold, r) for r in obs.itertuples()])
        held_thresholds = _holdout_means(dd_at, groups)
        loo = pd.Series(
            [predict(t, r) if not np.isnan(t) else pd.NaT for t, r in zip(held_thresholds, obs.itertuples())]
        )
        err = (preds - obs["onset"]).dt.days.astype(float)
        loo_err = (loo - obs["onset"]).dt.days.astype(float)
        row = dict(base=base, threshold=threshold, rmse_days=float(np.sqrt(np.nanmean(err**2))),
                   loo_rmse_days=float(np.sqrt(np.nanmean(loo_err**2))), dd_cv=float(dd_at.std() / dd_at.mean()))
        scan_rows.append(row)
        # Whole-day errors make near-ties common; break them with the base whose
        # degree-day total at onset varies least (Arnold's least-variability idea).
        score = (round(row["loo_rmse_days"], 2), row["dd_cv"])
        if best is None or score < best[3]:
            best = (row, preds, dd_at, score)

    if best is None:
        uncovered = [f"{r.site} {r.onset:%Y-%m-%d}" for r in obs.itertuples()
                     if r.onset not in weather[r.site][0].index]
        raise ValueError(f"no candidate base produced a fit; onsets outside the weather record: {uncovered[:5]}")
    row, preds, dd_at, _ = best
    table = obs.assign(predicted=preds.values, dd_at_onset=dd_at)
    table["error_days"] = (table["predicted"] - table["onset"]).dt.days
    return Fit(
        base=row["base"], threshold=row["threshold"], units=units, method=method, start=start,
        skill=skill(table["predicted"], table["onset"], start, groups=groups),
        loo_rmse_days=row["loo_rmse_days"], table=table, scan=pd.DataFrame(scan_rows),
    )
