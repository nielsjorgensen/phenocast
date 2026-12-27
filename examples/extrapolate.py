"""How fast do first-flowering dates go wrong beyond the latitudes a model was fitted in?

County dates stop at the northernmost and southernmost fitting sites, though many of these plants grow further out.
To judge dates beyond the edge, the outer sites on one side are hidden, the threshold is refitted on the rest (start
date and base stay as chosen on all sites, which flatters the test a little), and the hidden sites are predicted.
Repeating this for every possible edge gives errors by distance beyond it, pooled over species with equal weight.

Rules set before scoring: estimates are shown only where the expected error is at most 15 days (the typical-dates
limit), and not in a direction where the models do worse than a straight line of date on latitude.

Then dates are estimated for counties outside a species' tested latitudes where the plant is on record (three or more
records, or listed as established), up to 6 degrees beyond the edge. Their ranges carry the larger of the model's
leave-one-region-out error and its error in this test. A species that does worse than its own latitude line on a side, or
misses by more than 15 days there, gets no estimates on that side (decided per species after seeing the pooled scores:
it only removes estimates). South of 35 N, where nothing was fitted, estimates must also pass a
check against southern photos (south_check.py). Nor does a county where the date would fall within two weeks of the start of counting.

Since 2026-12-26 counties without enough records also get estimates where the USGS INHABIT habitat model finds them suitable, and ranges
widen with distance past the edge (rules in docs/EXTENSION_PROTOCOL.md). Species that model cannot serve get a simple climate envelope instead
(climate_envelope.py), if it passes its check on hidden states. Counties on the Plains (97 to 104 W) follow plains.py's test on photos there.

Run:  cd examples && ../.venv/bin/python extrapolate.py        # writes output/extrapolation_errors.csv and _summary.csv
      ... extrapolate.py estimate <registry.db>                # then writes output/extrapolated_dates.json
"""

from __future__ import annotations

import json
import sqlite3
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import broad_dates as bd
import calibrate_plants as cp
import climate_envelope as ce
import phenocast as pc
import range_fit as rf

MIN_TRAIN, MIN_SITES = 15, 5
BINS = [0, 1, 2, 3, 4, 6]
MIN_SUITABLE, MIN_AGREE, MIN_KNOWN = 0.10, 0.80, 10  # docs/EXTENSION_PROTOCOL.md
MAX_ERROR, MAX_DISTANCE, MIN_HIDDEN_SITES, AFTER_START = 15.0, 6.0, 3, 14


def beyond_edge(args) -> pd.DataFrame:
    key, onsets, base, start, broad = args
    d, cums = rf.add_weather(onsets, base, start)
    day, rows = d.onset.dt.day_of_year, []
    lats = np.sort(d.lat.unique())
    for side in ("south", "north"):
        for edge in lats:  # the outermost site kept
            keep = d.lat >= edge if side == "south" else d.lat <= edge
            if keep.all() or keep.sum() < MIN_TRAIN or d.site[keep].nunique() < MIN_SITES:
                continue
            threshold = d.dd_at_onset[keep].mean()
            slope, at0 = np.polyfit(d.lat[keep], day[keep], 1)
            for r in d[~keep].itertuples():
                p = rf.predict(cums[r.site], r.season, threshold)
                rows.append({"key": key, "broad": broad, "side": side, "edge": edge, "site": r.site, "lat": r.lat, "season": r.season,
                             "distance": abs(edge - r.lat), "error": (p - r.onset).days if pd.notna(p) else np.nan,
                             "line_error": at0 + slope * r.lat - r.onset.day_of_year})
    return pd.DataFrame(rows)


def pooled(e: pd.DataFrame) -> pd.DataFrame:
    """By side and distance: bias and RMSE, each species weighing the same."""
    e = e.dropna(subset=["error"]).assign(bin=lambda x: pd.cut(x.distance, BINS))
    s = e.groupby(["side", "bin", "key"], observed=True).agg(n=("error", "size"), bias=("error", "mean"),
                                                            mse=("error", lambda x: np.mean(x**2)), line=("line_error", lambda x: np.mean(x**2)))
    s = s[s.n >= 3].reset_index()
    return s.groupby(["side", "bin"], observed=True).agg(species=("key", "size"), bias=("bias", "mean"), rmse=("mse", lambda x: np.sqrt(x.mean())),
                                                         median_rmse=("mse", lambda x: np.sqrt(x.median())), latitude_line=("line", lambda x: np.sqrt(x.mean())),
                                                         line_median=("line", lambda x: np.sqrt(x.median()))).round(1).reset_index()


def side_error(e: pd.DataFrame, key: str, side: str, broad: bool) -> tuple[float, str | None]:
    """Expected error beyond this side's edge, and why no estimate is given, if so. Few hidden sites: use the group's worst distance band."""
    own = e[(e.key == key) & (e.side == side)].dropna(subset=["error"])
    if own.site.nunique() >= MIN_HIDDEN_SITES:
        err, line = rf.rmse(own.error), rf.rmse(own.line_error)
        return err, "a simple north-south rule does better there" if err > line else "the model misses by more than 15 days there" if err > MAX_ERROR else None
    group = pooled(e[(e.broad == broad) & (e.side == side)])
    return float(group.rmse.max()), None


def all_points() -> tuple[pd.DataFrame, pd.DataFrame]:
    """County points and January-August weather for the forecast domain and, once fetched, the counties south of it."""
    import export_species_bundles as us
    import south_counties as so
    pts, files = [us.us_points()], [us.shared_weather(None)]
    if so.WEATHER.exists():
        pts.append(so.points())
        files.append(so.WEATHER)
    wx = pd.concat([pd.read_csv(f, dtype={"geoid": str, "tmin_f": "float32", "tmax_f": "float32"}, parse_dates=["date"]) for f in files], ignore_index=True)
    return pd.concat(pts, ignore_index=True).set_index("geoid"), wx


def recorded(db: sqlite3.Connection, inat_id: int, name: str) -> dict[str, tuple[int, bool]]:
    """US counties with records of the plant: number of records, and whether that counts as a known location."""
    tx = db.execute("SELECT taxon_id FROM taxon_identifier WHERE system = 'inaturalist' AND identifier = ?", (str(inat_id),)).fetchone() \
        or db.execute("SELECT id FROM taxon WHERE scientific_name = ? AND rank = 'species'", (name,)).fetchone()
    q = "SELECT county_id, sum(n_records), max(status = 'established') FROM county_status WHERE taxon_id = ? AND status <> 'eradicated' GROUP BY 1"
    return {c[-5:]: (int(n or 0), bool((n or 0) >= 3 or est)) for c, n, est in db.execute(q, tx or ("",))}


def suitable(db: sqlite3.Connection, inat_id: int, name: str) -> set[str] | None:
    """US counties the INHABIT model (fifth-percentile threshold) finds suitable and within its range; None without a model."""
    tx = db.execute("SELECT taxon_id FROM taxon_identifier WHERE system = 'inaturalist' AND identifier = ?", (str(inat_id),)).fetchone() \
        or db.execute("SELECT id FROM taxon WHERE scientific_name = ? AND rank = 'species'", (name,)).fetchone()
    rows = db.execute("SELECT area_id, suitable_fraction, threshold_note FROM area_suitability WHERE taxon_id = ? AND model_run_id = 'run:inhabit-v4:fifth'",
                      tx or ("",)).fetchall()
    return {a[-5:] for a, f, note in rows if not note and (f or 0) >= MIN_SUITABLE} if rows else None


def error_at(bands: pd.DataFrame, side: str, away: float) -> float:
    """Pooled error at this distance past the edge, never less than nearer the edge."""
    b = bands[bands.side == side]
    return float(b[[i.left < max(away, 1e-9) for i in b.bin]].rmse.max())


def estimate(registry: str):
    import export_species_bundles as us
    import south_check
    from species_explorer import species_list

    e = pd.read_csv(cp.OUT / "extrapolation_errors.csv")
    fit = {s["key"]: max(s["loro_rmse"], bd.RANGE_ERROR.get(s["key"], 0.0)) for s in e_summary()}
    db = sqlite3.connect(f"file:{registry}?mode=ro", uri=True)
    points, wx = all_points()
    years, md = wx.date.dt.year.to_numpy(), (wx.date.dt.month * 100 + wx.date.dt.day).to_numpy()
    doy = wx.date.dt.day_of_year.to_numpy()
    rows_of = {g: np.asarray(i) for g, i in wx.groupby("geoid").indices.items()}
    tmin, tmax = wx.tmin_f.to_numpy(), wx.tmax_f.to_numpy()
    west_of = PlainsDates()
    deep = south_check.verdicts() if (cp.OUT / "south_check.csv").exists() else {}
    domain_south = us.us_points().lat.min()
    out, listed = {}, species_list()
    ids_of = {s["event"].species: (us.SPECS[s["event"].species][3] if s["event"].species in us.SPECS else 56061,
                                   us.REGISTRY_NAMES.get(s["event"].species, s["event"].scientific_name)) for s in listed}
    records = {k: recorded(db, *i) for k, i in ids_of.items()}
    everything = pd.DataFrame({k: pd.Series({g: n for g, (n, _) in v.items()}, dtype=float) for k, v in records.items()}).fillna(0)
    climate, km = ce.climate(wx), ce.distances(points)
    for s in listed:
        ev, d = s["event"], s["onsets"]
        known, suits = records[ev.species], suitable(db, *ids_of[ev.species])
        bands = pooled(e[e.broad == s["broad"]])
        lo, hi, dated = d.lat.min(), d.lat.max(), {c["geoid"] for c in s["counties"]}
        start = int(ev.start.replace("-", ""))
        start_day = pd.Timestamp(f"2001-{ev.start}").day_of_year
        res = {"records": {g: n for g, (n, _) in known.items()}, "dates": {}, "no_date": {}, "sides": {}, "suitable_only": [], "away": {}}
        beyond = {g for g, (_, sure) in known.items() if sure and g in points.index and 0 < max(lo - points.lat[g], points.lat[g] - hi) <= MAX_DISTANCE}
        agree = len(beyond & suits) / len(beyond) if suits is not None and beyond else None
        extend = agree is not None and len(beyond) >= MIN_KNOWN and agree >= MIN_AGREE
        res["habitat"] = {"model": suits is not None, "recorded_beyond": len(beyond), "agree": None if agree is None else round(agree, 3), "used": extend}
        if not extend:  # second step: the climate envelope
            away_ = np.maximum(lo - points.lat, points.lat - hi).to_numpy()
            sure_ = {g for g, (_, sure) in known.items() if sure}
            suits, res["envelope"] = ce.envelope(points, climate, km, sure_, set(known), everything.drop(columns=ev.species).sum(axis=1), (away_ > 0) & (away_ <= MAX_DISTANCE))
            extend = res["envelope"]["used"]
            print("  envelope", res["envelope"])
        places = {**{g: (0, False) for g in (suits if extend else ())}, **known}
        for side in ("south", "north"):
            err, why = side_error(e, ev.species, side, s["broad"])
            sd = max(err, fit[ev.species])
            why = why or ("the model misses by more than 15 days there" if sd > MAX_ERROR else None)
            res["sides"][side] = {"error": round(sd, 1), "excluded": why}
            for g, (n, sure) in places.items():
                if g in dated or g not in points.index or (points.lat[g] < lo) != (side == "south"):
                    continue
                away = lo - points.lat[g] if side == "south" else points.lat[g] - hi
                fits = extend and g in suits
                reason = why or ("only one or two records" if not sure and not fits else "too far from the nearest fitting site" if away > MAX_DISTANCE else None)
                spread = max(sd, error_at(bands, side, away)) if 0 < away <= MAX_DISTANCE else sd
                if not reason and spread > MAX_ERROR:
                    reason = "expected error is over 15 days this far out"
                if not reason and points.lat[g] < domain_south:  # south of every fitting site: judged on southern photos (south_check.py)
                    keep, southern, own = deep.get(ev.species, (False, 0.0, False))
                    spread = max(spread, southern)
                    reason = None if keep and spread <= MAX_ERROR else ("dates did not hold up against photos this far south" if own else "too few photos this far south to check a date"
                                                                                       if (south_check.OUT / f"{ev.species}.csv").exists() else "dates this far south have not been checked")
                if not reason and away <= 0:
                    reason = "tested latitude, but no reliable date"
                if not reason:
                    i = rows_of[g]
                    i = i[md[i] >= start]
                    dd = pd.Series(pc.degree_days(tmin[i], tmax[i], base=float(ev.base), method="simple")).groupby(years[i]).cumsum().to_numpy()
                    hit = pd.Series(doy[i][dd >= ev.threshold]).groupby(years[i][dd >= ev.threshold]).min()
                    if len(hit) < 20:
                        reason = "warmth needed is not reached by the end of August in most years"
                    elif hit.median() < start_day + AFTER_START:
                        reason = "date would fall too close to the start of counting"
                    else:
                        res["dates"][g] = bd.mixture_quantiles(hit, spread)
                        res["away"][g] = round(float(away), 1)
                        if not sure:
                            res["suitable_only"].append(g)
                if reason and n:
                    res["no_date"][g] = reason
        west_of.add(res, ev, s["broad"], lo, hi, fit[ev.species], known, suitable(db, *ids_of[ev.species]) if res["habitat"]["used"] else None, deep, domain_south)
        out[ev.species] = res
        print(f"{ev.species}: {len(res['dates'])} estimated ({len(res['suitable_only'])} on habitat alone; agreement {agree if agree is None else round(agree, 2)} of {len(beyond)}), {len(res['no_date'])} recorded without a date; "
              + ", ".join(f"{k} {v['error']} d{' (none: ' + v['excluded'] + ')' if v['excluded'] else ''}" for k, v in res["sides"].items()), flush=True)
    (cp.OUT / "extrapolated_dates.json").write_text(json.dumps(out, separators=(",", ":")))


class PlainsDates:
    """Counties between 97 and 104 W, for species that pass the test on photos there (rules 10-13)."""

    def __init__(self):
        import plains
        self.ready = plains.WEATHER.exists() and plains.CHECK.exists()
        if self.ready:
            self.edge, self.points, self.verdict = plains.EDGE, plains.points().set_index("geoid"), plains.verdicts()
            wx = pd.read_csv(plains.WEATHER, dtype={"geoid": str, "tmin_f": "float32", "tmax_f": "float32"}, parse_dates=["date"])
            self.year, self.doy = wx.date.dt.year.to_numpy(), wx.date.dt.day_of_year.to_numpy()
            self.md = (wx.date.dt.month * 100 + wx.date.dt.day).to_numpy()
            self.lo, self.hi = wx.tmin_f.to_numpy(), wx.tmax_f.to_numpy()
            self.rows = {g: np.asarray(i) for g, i in wx.groupby("geoid").indices.items()}

    def add(self, res, ev, broad, south, north, loro, known, suits, deep, domain_south):
        if not self.ready:
            return
        keep, err, own = self.verdict[ev.species]
        here = {g for g, (_, sure) in known.items() if sure and g in self.points.index}
        agree = len(here & suits) / len(here) if suits is not None and here else None
        extend = agree is not None and len(here) >= MIN_KNOWN and agree >= MIN_AGREE
        spread = max(loro, err) if err == err else np.nan
        res["plains"] = {"used": keep and spread <= MAX_ERROR, "error": None if spread != spread else round(spread, 1), "own": own, "recorded": len(here), "agree": None if agree is None else round(agree, 3), "habitat": extend}
        start, start_day = int(ev.start.replace("-", "")), pd.Timestamp(f"2001-{ev.start}").day_of_year
        for g in {**{g: 0 for g in (suits if extend else ()) if g in self.points.index}, **{g: 0 for g in known if g in self.points.index}}:
            n, sure = known.get(g, (0, False))
            lat, spread_here = self.points.lat[g], spread
            reason = None
            if not res["plains"]["used"]:
                reason = "dates did not hold up against photos on the Plains" if own else "too few photos on the Plains to check a date"
            elif not sure and not (extend and g in suits):
                reason = "only one or two records"
            elif not south <= lat <= north and not (lat < domain_south and south <= domain_south):
                reason = "outside the latitudes the model was tested in, this far west"
            elif lat < domain_south:
                ok, southern, _ = deep.get(ev.species, (False, 0.0, False))
                spread_here = max(spread, southern)
                if not ok or spread_here > MAX_ERROR or lat < south:
                    reason = "dates this far south have not held up or not been checked"
            if not reason:
                i = self.rows[g][self.md[self.rows[g]] >= start]
                dd = pd.Series(pc.degree_days(self.lo[i], self.hi[i], base=float(ev.base), method="simple")).groupby(self.year[i]).cumsum().to_numpy()
                hit = pd.Series(self.doy[i][dd >= ev.threshold]).groupby(self.year[i][dd >= ev.threshold]).min()
                if len(hit) < 20:
                    reason = "warmth needed is not reached by the end of August in most years"
                elif hit.median() < start_day + AFTER_START:
                    reason = "date would fall too close to the start of counting"
                else:
                    res["dates"][g] = bd.mixture_quantiles(hit, spread_here)
                    res["away"][g] = round(float(self.edge - self.points.lon[g]), 1)
                    if not sure:
                        res["suitable_only"].append(g)
            if reason and n:
                res["no_date"][g] = reason
        print("  plains", res["plains"], sum(g in self.points.index for g in res["dates"]), "dated")


def e_summary() -> list[dict]:
    """Leave-one-region-out error of each species, from the same scoring the explorer shows."""
    from species_explorer import observed_vs_predicted, species_list
    return [{"key": s["event"].species, "loro_rmse": observed_vs_predicted(s)[2]} for s in species_list()]


def main():
    from species_explorer import species_list
    jobs = [(s["event"].species, s["onsets"], float(s["event"].base), s["event"].start, s["broad"]) for s in species_list()]
    with ProcessPoolExecutor(3) as ex:
        e = pd.concat(ex.map(beyond_edge, jobs), ignore_index=True)
    e.to_csv(cp.OUT / "extrapolation_errors.csv", index=False)
    print("not reached in the year:", int(e.error.isna().sum()), "of", len(e))
    for name, part in (("all species", e), ("weather models", e[~e.broad]), ("typical dates", e[e.broad])):
        print(f"\n{name}\n{pooled(part).to_string(index=False)}")
    pooled(e).to_csv(cp.OUT / "extrapolation_summary.csv", index=False)


if __name__ == "__main__":
    if sys.argv[1:2] == ["estimate"] and len(sys.argv) == 3:
        estimate(str(Path(sys.argv[2]).resolve()))
    else:
        main()
