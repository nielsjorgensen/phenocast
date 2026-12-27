"""How wide should forecast ranges be? Model error per species under the rules in docs/RANGE_PROTOCOL.md.

Forecasts are made 28 and 7 days before each place's usual date, with weather known 15 days further, and the threshold refitted without the
year being forecast. Every past date counts, whether or not flowers had been seen by then. The arithmetic is that of phenocast.project_event
and Projection.with_model_error, done for many errors at once (tests/test_range_check.py compares the two).

Run:  cd examples && ../.venv/bin/python range_check.py            # writes output/range_check.csv
      cd examples && ../.venv/bin/python range_check.py seen2026   # the 2026 tests again with the new errors; already seen, decides nothing
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor
from math import erf

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf

LEADS, KNOWN_DAYS, TARGET = (28, 7), 15, 0.80
GRID = np.arange(1, 20.5, 0.5)
TYPICAL_GRID = np.arange(0.5, 25.5, 0.5)
OUT = cp.OUT / "range_check.csv"
CDF = np.vectorize(lambda z: 0.5 * (1 + erf(z / 2 ** 0.5)))
LABELLED = cp.OUT / "species_fit"
SOUTH = {"chinese_privet": "LISI", "japanese_spiraea": "SPJA", "spreading_hedge_parsley": "TOAR"}


def species() -> list[dict]:
    """Fit, onsets and present model error of every species in rule 6."""
    from species_explorer import species_list
    out = [{"key": s["event"].species, "base": float(s["event"].base), "start": s["event"].start, "threshold": float(s["event"].threshold),
            "now": float(s["event"].extra["forecast_model_sd_days"]), "onsets": s["onsets"]} for s in species_list() if not s["broad"]]
    north = pd.read_csv(cp.OUT / "north_fit_summary.csv").set_index("key")
    for key in ("garden_valerian", "goutweed", "chinese_wisteria"):
        r = north.loc[key]
        out.append({"key": key, "base": float(r.base_F), "start": r.start, "threshold": float(r.threshold), "now": float(r.model_sd_days),
                    "onsets": pd.read_csv(LABELLED / f"{key}_labelled_onsets.csv", parse_dates=["onset"])})
    more = [(k, cp.OUT / "south_fit" / "summary.csv", s, cp.OUT / "south_fit" / f"{s}_onsets.csv") for k, s in SOUTH.items()]
    more.append(("chinaberry", cp.OUT / "texas_fit" / "summary.csv", "MEAZ", cp.OUT / "texas_fit" / "MEAZ_onsets.csv"))
    more += [(f"west_{k}", cp.OUT / f / "summary_labelled.csv", k, cp.OUT / f / f"{k}_labelled_onsets.csv")
             for k, f in (("st_johns_wort", "west"), ("houndstongue", "west2"), ("orange_hawkweed", "west2"))]
    for key, summary, name, file in more:
        r = pd.read_csv(summary).set_index("key").loc[name]
        out.append({"key": key, "base": float(r["base"] if "base" in r else r.base_F), "start": r.start, "threshold": float(r.threshold), "now": np.nan,
                    "onsets": pd.read_csv(file, parse_dates=["onset"])})
    return out


def daily(lat: float, lon: float, base: float, start: str) -> tuple[np.ndarray, np.ndarray]:
    """Years, and cumulative degree-days from the start date by year (rows) and day of the year (columns)."""
    ds = rf.daymet_near(lat, lon, (2001, 2025))
    tmin, tmax = ds.tmin.to_series(), ds.tmax.to_series()
    dd = pd.Series(np.asarray(pc.degree_days(tmin.to_numpy(), tmax.to_numpy(), base=base, method="simple"), float), index=tmin.index)
    dd[dd.index.strftime("%m-%d") < start] = 0.0
    t = pd.DataFrame({"y": dd.index.year, "d": dd.index.day_of_year, "v": dd.to_numpy()}).pivot(index="y", columns="d", values="v").fillna(0.0)
    return t.index.to_numpy(), t.to_numpy().cumsum(1)


def crossing(cum: np.ndarray, threshold) -> np.ndarray:
    """First day of the year on which each row reaches the threshold (nan: never)."""
    over = cum >= np.reshape(threshold, (-1, 1))
    return np.where(over.any(1), over.argmax(1) + 1.0, np.nan)


def centres(cum: np.ndarray, years: np.ndarray, season: int, threshold: float, known_to: int, start_day: int = 1) -> tuple[np.ndarray, int]:
    """The dates project_event would mix for a season whose weather is known up to a day of the year, and how many years they stand for."""
    past = (years != season) & (years <= 2024)
    now = cum[years == season][0]
    if known_to >= start_day and now[known_to - 1] >= threshold:
        return crossing(now[None], threshold), 1
    here = now[known_to - 1] if known_to >= start_day else 0.0
    rest = cum[past] - (cum[past][:, [known_to - 1]] if known_to >= start_day else 0.0)
    rest[:, :max(known_to, 0)] = -np.inf
    c = crossing(rest, threshold - here)
    return c[~np.isnan(c)], len(c)


def share_by(day, c: np.ndarray, n: int, sd) -> np.ndarray:
    """Projection.probability_by, for an array of model errors."""
    return CDF((day - c[None, :] + 0.5) / np.asarray(sd, float)[:, None]).sum(1) / n


def holds(day: int, c: np.ndarray, n: int, sd) -> np.ndarray:
    """Is the day inside the 10-90 % range, for each model error?"""
    if not len(c):
        return np.zeros(len(sd), bool)
    return (share_by(day, c, n, sd) >= 0.1) & (share_by(day - 1, c, n, sd) < 0.9)


def limits(c: np.ndarray, n: int, sd: float) -> tuple[int, int, int]:
    grid = np.arange(-60, 460)
    p = CDF((grid[:, None] - c[None, :] + 0.5) / sd).sum(1) / n
    return tuple(int(grid[np.argmax(p >= q)]) for q in (0.1, 0.5, 0.9))


def interval_score(day: int, lo: int, hi: int) -> float:
    """Width of an 80 % range plus 10 days for every day outside it (rule 12)."""
    return hi - lo + 10 * max(lo - day, day - hi, 0)


def smallest(cover: np.ndarray, grid: np.ndarray) -> float:
    """Smallest error at which every column (one per moment) holds at least the target share; the largest if none does."""
    ok = (cover >= TARGET).all(1)
    return float(grid[np.argmax(ok)] if ok.any() else grid[-1])


def past_forecasts(s: dict) -> pd.DataFrame:
    """One row per site-year and moment: does the range hold the date, at each error in GRID?"""
    d, _ = rf.add_weather(s["onsets"].drop(columns=["dd_at_onset"], errors="ignore").reset_index(drop=True), s["base"], s["start"])
    start_day, rows = pd.Timestamp(f"2001-{s['start']}").day_of_year, []
    for _, g in d.groupby("site"):
        years, cum = daily(g.lat.iloc[0], g.lon.iloc[0], s["base"], s["start"])
        for r in g.itertuples():
            t = d.dd_at_onset[d.season != r.season].mean()
            day = r.onset.day_of_year
            own = crossing(cum[(years != r.season) & (years <= 2024)], t)
            own = own[~np.isnan(own)]
            usual = int(np.median(own))
            t_region = d.dd_at_onset[d.region != r.region].mean() if d.region.nunique() > 1 else t
            far = crossing(cum[(years != r.season) & (years <= 2024)], t_region)
            far = far[~np.isnan(far)]
            row = {"site": r.site, "region": r.region, "season": r.season, "day": day, "usual": usual, "own": own, "typical": holds(day, far, len(far), TYPICAL_GRID)}
            for lead in LEADS:
                c, n = centres(cum, years, r.season, t, usual - lead + KNOWN_DAYS, start_day)
                row |= {f"c{lead}": c, f"n{lead}": n, f"in{lead}": holds(day, c, n, GRID)}
            rows.append(row)
    return pd.DataFrame(rows)


def score(s: dict) -> dict:
    p = past_forecasts(s)
    hit = np.stack([np.stack(p[f"in{lead}"]) for lead in LEADS], axis=2).astype(float)  # site-years x errors x moments
    sd = smallest(hit.mean(0), GRID)
    unseen, seasons = np.zeros((len(p), 2)), p.season.to_numpy()
    for season in np.unique(seasons):
        out = seasons == season
        unseen[out] = hit[out][:, np.searchsorted(GRID, smallest(hit[~out].mean(0), GRID))]
    now = s["now"] if s["now"] == s["now"] else present(s)
    at = lambda e: np.stack([[holds(r.day, getattr(r, f"c{lead}"), getattr(r, f"n{lead}"), [e])[0] for lead in LEADS] for r in p.itertuples()]).mean(0)  # noqa: E731
    keep = max(sd, now)
    f = [interval_score(r.day, *limits(r.c28, r.n28, keep)[::2]) for r in p.itertuples()]
    u = [interval_score(r.day, *limits(r.own, len(r.own), keep)[::2]) for r in p.itertuples()]
    typical = np.stack(p.typical).mean(0)
    by_year = pd.Series(unseen[:, 0]).groupby(seasons).agg(["mean", "size"])
    by_year = by_year[by_year["size"] >= 5]["mean"]
    a, b = at(now), at(keep)
    return {"key": s["key"], "site_years": len(p), "seasons": len(np.unique(seasons)), "now": now, "now_28": a[0], "now_7": a[1], "found": sd, "unseen_28": unseen[:, 0].mean(),
            "unseen_7": unseen[:, 1].mean(), "new": keep, "new_28": b[0], "new_7": b[1], "worst_year": by_year.min() if len(by_year) else np.nan,
            "score_28": np.mean(f), "score_typical": np.mean(u), "typical_sd": float(TYPICAL_GRID[np.argmax(typical >= TARGET)]) if (typical >= TARGET).any() else np.nan}


def present(s: dict) -> float:
    """The error the earlier rule gives a species whose value was not stored (south_fit.py, west_2026.py)."""
    sds = (0, 3, 4, 5, 6, 7) + ((8, 10) if s["key"].startswith("west_") else ())
    sk = rf.forecast_skill(s["onsets"], s["start"], sds=sds, base=s["base"])
    cover = {e: float(sk[f"in_{e}"].mean()) for e in sds}
    return float(min(cover, key=lambda e: abs(cover[e] - 0.8) + (0.01 if cover[e] < 0.8 else 0)))


def main():
    with ProcessPoolExecutor(4) as ex:
        t = pd.DataFrame(ex.map(score, species()))
    t.to_csv(OUT, index=False)
    print(t.round(2).to_string(index=False))
    m = t[["now_28", "now_7", "unseen_28", "unseen_7"]].mean()
    ok = all(0.77 <= m[c] <= 0.88 for c in ("unseen_28", "unseen_7")) and abs(m.unseen_7 - TARGET) < abs(m.now_7 - TARGET)
    print("\naverage over species:", m.round(3).to_dict(), "->", "adopted" if ok else "NOT adopted")


def seen_2026():
    """2026 shares and scores with the present and the new errors."""
    import spring_2026_test as st
    from season_forecast import harmonize

    new, rows = pd.read_csv(OUT).set_index("key"), []
    files = {k: f"spring_2026_{SOUTH.get(k, 'MEAZ' if k == 'chinaberry' else k)}.csv" for k in new.index}
    fits = {s["key"]: s for s in species()}
    for key, f in files.items():
        if not (cp.OUT / f).exists():
            continue
        d, s = pd.read_csv(cp.OUT / f, parse_dates=["onset"]), fits[key]
        d = d[d.inside]
        where = coordinates(s)
        got = []
        for r in d.itertuples():
            if r.city not in where:
                continue
            lat, lon = where[r.city]
            years, cum = daily(lat, lon, s["base"], s["start"])
            own = crossing(cum[years <= 2024], s["threshold"])
            own = own[~np.isnan(own)]
            dd = lambda t: pd.Series(np.asarray(pc.degree_days(t.tmin.to_numpy(), t.tmax.to_numpy(), base=s["base"], method="simple"), float), index=t.index)  # noqa: E731
            wx = {p: st.weather(pd.DataFrame([{"city": r.city, "lat": lat, "lon": lon}]))[r.city, p] for p in ("2025", "2026")}
            history = dd(rf.daymet_near(lat, lon, (2001, 2025)).to_dataframe())
            y = dd(wx["2026"]) / harmonize(history, dd(wx["2025"]))
            y[y.index.strftime("%m-%d") < s["start"]] = 0.0
            now = np.r_[y.to_numpy().cumsum(), np.full(cum.shape[1] - len(y), y.sum())]
            usual = int(np.median(own))
            c, n = centres(np.vstack([cum[years <= 2024], now]), np.r_[years[years <= 2024], 2026], 2026, s["threshold"], usual - 28 + KNOWN_DAYS,
                           pd.Timestamp(f"2001-{s['start']}").day_of_year)
            day = r.onset.day_of_year
            e = new.loc[key]
            got.append([*holds(day, c, n, [e.now, e.new]), interval_score(day, *limits(c, n, e.new)[::2]), interval_score(day, *limits(own, len(own), e.new)[::2])])
        if got:
            a = np.array(got, float)
            rows.append({"key": key, "cities": len(a), "now": e.now, "in_now": a[:, 0].mean(), "new": e.new, "in_new": a[:, 1].mean(), "score": a[:, 2].mean(), "score_typical": a[:, 3].mean()})
    t = pd.DataFrame(rows)
    t.to_csv(cp.OUT / "range_check_2026.csv", index=False)
    print(t.round(2).to_string(index=False))


def coordinates(s: dict) -> dict:
    """City -> latitude and longitude, from the dense network and the species' own fitted sites."""
    import species_fit as spf
    own = {r.site: (r.lat, r.lon) for r in s["onsets"].drop_duplicates("site").itertuples()}
    return {k: v[:2] for k, v in spf.sites("dense").items()} | own


if __name__ == "__main__":
    seen_2026() if sys.argv[1:] == ["seen2026"] else main()
