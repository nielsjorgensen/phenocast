"""Project an event date beyond the weather forecast with an analogue ensemble.

Start from the degree-days accumulated so far this season (observations plus any
forecast). Then finish the season once for each past year, using that year's
remaining daily degree-days. Each finish gives one possible event date; together
they give a distribution: median date, a 10–90 % range, and P(event by a date).

Past seasons are aligned by *day of season*, so leap years shift by at most a day.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd

from .season import first_crossing, season_labels, season_start

# Notification windows used by USA-NPN Pheno Forecasts ("approximately two weeks
# and again six days ahead").
APPROACHING_DAYS = 14
IMMINENT_DAYS = 6


@dataclass(frozen=True)
class Projection:
    """Projected timing of one event at one place for one season."""

    threshold: float
    season: int
    as_of: pd.Timestamp
    accumulated: float
    observed_date: pd.Timestamp | None
    ensemble: pd.Series  # analogue season -> projected date (NaT: not reached)
    model_sd_days: float = 0.0  # model error added around every date (see with_model_error)

    @property
    def reached(self) -> bool:
        return self.observed_date is not None

    def with_model_error(self, sd_days: float) -> "Projection":
        """The same projection, with each date treated as uncertain by ``sd_days``.

        The analogue ensemble only spreads for weather the forecast cannot know. Even
        with perfect weather a threshold model misses by its own error, so ranges
        built from the ensemble alone become too narrow as the event nears. With
        ``sd_days > 0`` every analogue date (or the date the threshold was crossed)
        becomes a normal distribution with that standard deviation, and quantiles and
        probabilities come from their mixture. Set it from the model's validation error.
        """
        if sd_days < 0:
            raise ValueError("sd_days must be >= 0")
        return replace(self, model_sd_days=float(sd_days))

    def _centres(self) -> tuple[list[pd.Timestamp], int]:
        """Dates to mix (reached members, or the crossing date) and the member count."""
        if self.reached:
            return [self.observed_date], 1
        return list(self.ensemble.dropna()), len(self.ensemble)

    def probability_by(self, date) -> float:
        """Probability that the event has happened on or before ``date``."""
        date = pd.Timestamp(date)
        centres, n = self._centres()
        if n == 0:
            return float("nan")
        if self.model_sd_days == 0:
            return float(sum(c <= date for c in centres) / n)
        z = [((date - c).days + 0.5) / self.model_sd_days for c in centres]
        return float(sum(0.5 * (1 + math.erf(v / math.sqrt(2))) for v in z) / n)

    def probability_this_season(self) -> float:
        if self.reached:
            return 1.0
        if self.ensemble.empty:
            return float("nan")
        return float(self.ensemble.notna().mean())

    def quantile(self, q: float) -> pd.Timestamp:
        """Date by which a fraction ``q`` of analogue years reach the event.

        Years that never reach it count as "later than everything", so if fewer
        than ``q`` of them reach it the answer is ``NaT``.
        """
        if self.model_sd_days > 0:
            centres, n = self._centres()
            if n == 0 or not centres:
                return pd.NaT
            pad = pd.Timedelta(days=int(5 * self.model_sd_days) + 1)
            for day in pd.date_range(min(centres) - pad, max(centres) + pad):
                if self.probability_by(day) >= q:
                    return day
            return pd.NaT
        if self.reached:
            return self.observed_date
        if self.ensemble.empty:
            return pd.NaT
        n = len(self.ensemble)
        dates = self.ensemble.dropna().sort_values()
        k = int(np.ceil(q * n)) - 1
        k = max(k, 0)
        return dates.iloc[k] if k < len(dates) else pd.NaT

    @property
    def median(self) -> pd.Timestamp:
        return self.quantile(0.5)

    def status(self, today=None) -> str:
        """One of ``reached``, ``imminent``, ``approaching``, ``not yet``, ``unlikely``."""
        today = self.as_of if today is None else pd.Timestamp(today)
        if self.reached and self.observed_date <= today:
            return "reached"
        if self.probability_by(today + pd.Timedelta(days=IMMINENT_DAYS)) >= 0.5:
            return "imminent"
        if self.probability_by(today + pd.Timedelta(days=APPROACHING_DAYS)) >= 0.5:
            return "approaching"
        if self.probability_this_season() < 0.5:
            return "unlikely"
        return "not yet"

    def summary(self) -> str:
        head = f"Season {self.season}, as of {self.as_of:%d %b %Y}: {self.accumulated:.0f} of {self.threshold:g} DD"
        if self.reached:
            return f"{head}. Reached on {self.observed_date:%d %b %Y}."
        lo, mid, hi = (self.quantile(q) for q in (0.1, 0.5, 0.9))
        fmt = lambda d: "not reached" if pd.isna(d) else f"{d:%d %b}"  # noqa: E731
        return (
            f"{head}. Projected {fmt(mid)} (10–90%: {fmt(lo)} – {fmt(hi)}), "
            f"from {len(self.ensemble)} analogue years; status: {self.status()}."
        )


def project_event(
    current: pd.Series,
    history: pd.Series,
    threshold: float,
    start: str = "01-01",
    *,
    season: int | None = None,
) -> Projection:
    """Project when cumulative degree-days will reach ``threshold`` this season.

    Parameters
    ----------
    current
        Daily degree-days for the current season, from its first day up to the last
        day available (observations, optionally followed by forecast days). Must be
        contiguous and complete.
    history
        Daily degree-days for past seasons. Only complete seasons are used; the
        current season is ignored if present.
    threshold
        Cumulative degree-days at which the event happens.
    start
        Season start, ``"MM-DD"``.
    season
        Needed only before the season has begun (``current`` empty): the season to
        project. The result is then a pure outlook from the analogue years.
    """
    current = current.sort_index()
    if current.empty:
        if season is None:
            raise ValueError("`current` is empty: pass `season` for a pre-season outlook")
        as_of = season_start(season, start) - pd.Timedelta(days=1)
        cumulative = current
        accumulated = 0.0
    else:
        labels = np.unique(season_labels(current.index, start))
        if len(labels) != 1:
            raise ValueError(f"`current` must lie within one season; it spans {list(labels)}")
        if season is not None and season != int(labels[0]):
            raise ValueError(f"`current` is season {int(labels[0])}, not {season}")
        season = int(labels[0])
        first_day = season_start(season, start)
        expected = pd.date_range(first_day, current.index[-1])
        if not current.index.equals(expected):
            raise ValueError(
                f"`current` must run day by day from the season start ({first_day:%Y-%m-%d}) with no gaps"
            )
        if current.isna().any():
            raise ValueError("`current` contains missing values")
        cumulative = current.cumsum()
        as_of = current.index[-1]
        accumulated = float(cumulative.iloc[-1])

    if accumulated >= threshold:
        return Projection(
            threshold, season, as_of, accumulated, first_crossing(cumulative, threshold), pd.Series(dtype="datetime64[ns]")
        )

    elapsed = len(current)
    members: dict[int, pd.Timestamp] = {}
    hist_labels = season_labels(history.index, start)
    for year in np.unique(hist_labels):
        if year == season:
            continue
        past = history[hist_labels == year].sort_index()
        if past.index[0] != season_start(int(year), start) or len(past) < 365 or past.isna().any():
            continue  # incomplete season
        remaining = past.to_numpy()[elapsed:]
        running = accumulated + np.cumsum(remaining)
        hit = np.flatnonzero(running >= threshold)
        members[int(year)] = as_of + pd.Timedelta(days=int(hit[0]) + 1) if hit.size else pd.NaT

    ensemble = pd.Series(members, dtype="datetime64[ns]")
    ensemble.index.name = "analogue_season"
    return Projection(threshold, season, as_of, accumulated, None, ensemble)
