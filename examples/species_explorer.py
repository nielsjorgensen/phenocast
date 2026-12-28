"""A local page for looking at every species side by side, across the lower 48 states: the eastern weather models and typical dates
(broad_dates.py), and the western ones (west_dates.py, and St. John's wort on the Northwest coast). A species fitted in both has two
thresholds; its map shows both sets of dates.

Four tabs: a county map of the usual first-flowering date (median over 2001-2024), marking which counties were tested, which are
estimated past the tested latitudes (extrapolate.py), fading with distance, and which have records but no date; every species' dates in one county; how
well the model fits (observed vs predicted, error by start date and base); and how to read it. Page: data/explorer_template.html.

Run:  cd examples && ../.venv/bin/python species_explorer.py <registry.db>
Writes examples/output/explorer/index.html (self-contained; open it in a browser).
"""

from __future__ import annotations

import html
import json
import sqlite3
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import broad_dates as bd
import calibrate_plants as cp
import county_spread
import national_pixels
import phenocast as pc
import range_fit as rf
import species_fit as spf

OUT = cp.OUT / "explorer"
LIGHT = ["#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
DARK = ["#cce3fd", "#84b9f3", "#519ced", "#2370cd", "#1757ac"]
WEST = {"WA", "OR", "CA", "ID", "NV", "UT", "AZ", "NM", "CO", "WY", "MT"}


def county_dates(key: str, e, broad: bool = False) -> list[dict]:
    """US and Canadian county rows from the newest bundles fitted with exactly this threshold and base (re-fits leave older ones behind)."""
    tag = "range" if key == "garlic_mustard" else f"{'broad' if broad else 'species'}-{key}"
    rows = []
    for suffix in ("", "-canada"):
        found = []
        for refit in ("", "-refit"):
            for f in cp.OUT.glob(f"county_bundle_{tag}{refit}{suffix}_*.json"):
                b = json.loads(f.read_text())
                th = b["thresholds"].get(e.stage)
                if th and abs(th["threshold"] - e.threshold) < 0.5 and th["base"] == e.base:
                    found.append((b["generated"], b["counties"]))
        if found:
            rows += max(found, key=lambda x: x[0])[1]
        elif not suffix:
            raise SystemExit(f"no county bundle matches {key}: {e.threshold:g} at base {e.base:g}")
        else:
            print(f"{key}: no matching Ontario and Quebec dates")
    moved = {(m["old_run_id"].split(":")[-1].removesuffix("-refit"), m["geoid"]): m for f in sorted(cp.OUT.glob("county_bundle_moved-points_*.json")) for m in json.loads(f.read_text())["dates"]}
    # dates at points moved since the bundles were made (moved_county_dates.py), matched by run because the registry files some species under other names
    return [{**c, **m["now"]} if (m := moved.get((tag, c["geoid"]))) and abs(c["doy_p50"] - m["was"]["doy_p50"]) < 0.01 else c for c in rows]


def species_list() -> list[dict]:
    summary = pd.read_csv(cp.OUT / "species_fit_summary.csv").set_index("key")
    labelled = pd.read_csv(cp.OUT / "species_fit_labelled_summary.csv").set_index("key")
    out = []
    for e in pc.catalog.events():
        if e.stage != "flowering_onset_range":
            continue
        if e.species == "garlic_mustard":
            onsets = pd.read_csv(cp.OUT / "range_fit_onsets.csv", parse_dates=["onset"])
            onsets = onsets[(onsets.source == "iNaturalist") & (onsets.region != "West")].drop(columns=["dd_at_onset"], errors="ignore")
            scan = pd.read_csv(cp.OUT / "range_fit_scan.csv").rename(columns={"single_LOYO": "loyo"})
            calendar = rf.rmse(rf.local_calendar(onsets.reset_index(drop=True)))
        elif (cp.OUT / "species_fit" / f"{e.species}_labelled_onsets.csv").exists() and "labelled" in (e.source or ""):
            # fitted from photos labelled in flower (examples/label_flowers)
            key = f"{e.species}_labelled"
            onsets = pd.read_csv(cp.OUT / "species_fit" / f"{key}_onsets.csv", parse_dates=["onset"])
            scan = pd.read_csv(cp.OUT / "species_fit" / f"{key}_scan.csv")
            calendar = float(labelled.loc[key, "calendar_rmse"])
        else:
            onsets = pd.read_csv(cp.OUT / "species_fit" / f"{e.species}_onsets.csv", parse_dates=["onset"])
            scan = pd.read_csv(cp.OUT / "species_fit" / f"{e.species}_scan.csv")
            calendar = float(summary.loc[e.species, "calendar_rmse"])
        out.append({"event": e, "onsets": onsets.reset_index(drop=True), "scan": scan, "calendar": calendar,
                    "broad": False, "counties": county_dates(e.species, e)})
    table = pd.read_csv(cp.OUT / "broad_dates_species.csv")
    for s in table[table.qualifies].itertuples():
        e = SimpleNamespace(species=s.key, stage=bd.STAGE, common_name=s.common_name, scientific_name=s.scientific_name,
                            threshold=s.threshold, base=s.base_F, start=s.start, extra={},
                            notes=". ".join(x for x in (f"Typical dates, not a forecast: the ranges include the model's full error ({s.loro} d in "
                                                        "unseen regions" + (f"; the ranges carry {s.range_error} d" if s.range_error > s.loro else "") + ")", bd.NOTES.get(s.key), bd.EXCEPTIONS.get(s.key) or bd.CAVEATS.get(s.key)) if x))
        name = f"{s.key}_labelled" if s.key in bd.LABELLED else s.key
        out.append({"event": e, "onsets": bd.onsets(s.key), "scan": pd.read_csv(cp.OUT / "species_fit" / f"{name}_scan.csv"),
                    "calendar": s.calendar, "broad": True, "counties": county_dates(s.key, e, broad=True)})
    return sorted(out, key=lambda x: (x["broad"], x["event"].common_name))


def observed_vs_predicted(sp) -> tuple[list, float, float, float]:
    e, d0 = sp["event"], sp["onsets"]
    d, cums = rf.add_weather(d0, float(e.base), e.start)
    loyo = rf.score(d, cums, "single", "season")
    loro = rf.score(d, cums, "single", "region")
    pts = [[int(o.day_of_year), int(o.day_of_year + err), reg] for o, err, reg in zip(d.onset, loyo, d.region) if pd.notna(err)]
    return pts, rf.rmse(loyo), rf.rmse(loro), float(loyo.mean())


def scored(e, onsets, scan, calendar) -> dict:
    """The numbers and points of the Model check tab."""
    pts, loyo, loro, bias = observed_vs_predicted({"event": e, "onsets": onsets})
    scan = scan[["start", "base_F", "loyo"]].dropna()
    return {"threshold": e.threshold, "base": e.base, "start": e.start, "n": len(onsets), "seasons": int(onsets.season.nunique()),
            "sites": int(onsets.site.nunique()), "loyo": round(loyo, 1), "loro": round(loro, 1), "bias": round(bias, 1), "calendar": round(calendar, 1),
            "points": pts, "scan": [[r.start, int(r.base_F), round(float(r.loyo), 2)] for r in scan.itertuples()], "notes": e.notes or ""}


def western(shapes: dict) -> dict:
    """The western thresholds: typical dates for the densest spot in a county (newest bundle per species), and St. John's wort's live forecast."""
    import west_fit as wf

    def grid(o):
        return pd.DataFrame([spf.evaluate(o, a, b, loro=False) for a in wf.STARTS for b in spf.BASES])

    out = {}
    for f in sorted(cp.OUT.glob("registry_bundle_broad-west-*.json")):  # by date within a species, so the newest wins
        key = f.stem.split("broad-west-")[1].rsplit("_", 1)[0]
        b = json.loads(f.read_text())
        t = b["thresholds"][0]
        folder = next(d for d in (cp.OUT / "west3", cp.OUT / "west2") if (d / f"points_{key}.csv").exists())
        o = pd.read_csv(folder / f"{key}_labelled_onsets.csv", parse_dates=["onset"])
        name = pd.read_csv(folder / "summary_labelled.csv").set_index("key").common_name[key]
        e = SimpleNamespace(threshold=t["threshold"], base=t["base"], start=t["season_start"], notes=". ".join(x for x in (
            f"Typical dates, not a forecast: the ranges include the model's full error ({t['loro_rmse_days']} d in unseen regions)", t["note"], t.get("caveat")) if x))
        rows = json.loads((cp.OUT / f.name.replace("registry_", "county_")).read_text())["counties"]
        out[key] = {**scored(e, o, grid(o), t["baseline_rmse_days"]), "broad": True, "name": name, "sci": t["scientific_name"], "inat": t["inaturalist_taxon_id"],
                    "counties": {c["geoid"]: [round(c[p]) for p in ("doy_p10", "doy_p50", "doy_p90")] for c in rows}, "ft": {c["geoid"]: c["elev_ft"] for c in rows}}
    e = next(e for e in pc.catalog.events() if e.stage == "flowering_onset_west")
    o = pd.read_csv(cp.OUT / "west" / "st_johns_wort_labelled_onsets.csv", parse_dates=["onset"])
    calendar = pd.read_csv(cp.OUT / "west" / "summary_labelled.csv").set_index("key").calendar[e.species]
    ids = {(c["name"], c["state"]): g for g, c in shapes["counties"].items()}
    places = pd.read_csv(Path(__file__).parent / "data" / "counties_st_johns_wort.csv")
    out[e.species] = {**scored(SimpleNamespace(threshold=e.threshold, base=e.base, start=e.start, notes=e.notes), o, grid(o), float(calendar)), "broad": False, "counties": {}, "ft": {},
                      "live": sorted({ids[k] for k in zip(places.name, places.state) if k in ids})}
    return out


def tried_in_west() -> set[str]:
    """The species whose western results are in, whatever they were (keys are the same as in the East)."""
    return {k for d in ("west", "west2", "west3", "west4") for f in (cp.OUT / d).glob("summary*.csv") for k in pd.read_csv(f).key}


def western_gaps(s: dict, records: dict, states: dict, tried: bool) -> dict:
    """Why a western county with records of the species has no date."""
    w = s.get("west") or (s if s.get("only") else None)
    live = set((w or {}).get("live", []))
    why = ("no spot here with enough flowering sightings in the tested area; a neighbouring county may have one" if w and w["counties"] else
           "tested only for the Northwest coast's live forecast" if w else "tested in the West, without dates good enough to show" if tried else "not tested in the West")
    return {g: "in this year's live forecast for the Northwest coast; no typical date worked out" if g in live else why
            for g in {*records, *live} if states.get(g) in WEST and g not in s["counties"] and g not in (w or s)["counties"]}


PLAINS_NOTE = ("<li><b>The Plains, 97° to 104° W:</b> no species was fitted there. A species gets dates only if its unchanged model held up against people's flowering photos around 25 Plains cities, "
               "and only between the latitudes it was tested in.{} Counties there with records are listed without a date.</li>")
FADE = (0.95, 0.65, 0.4)  # estimates up to 2, 4 and 6 degrees past the tested latitudes


def build(registry: str):
    from extrapolate import recorded

    OUT.mkdir(parents=True, exist_ok=True)
    shapes = json.loads((Path(__file__).parent / "data" / "map_shapes_us.json").read_text())  # build_map_shapes.py --us
    states = {g: c["state"] for g, c in shapes["counties"].items()}
    west, tried = western(shapes), tried_in_west()
    extra = cp.OUT / "extrapolated_dates.json"  # extrapolate.py estimate: dates past the tested latitudes, where the plant is on record
    extra = json.loads(extra.read_text()) if extra.exists() else {}
    passed = any(v.get("plains", {}).get("used") for v in extra.values())  # any species whose dates held up on the Plains (plains.py)
    inside = county_spread.spread()  # how far dates vary inside hilly counties, where pixel dates exist
    payload, options = {}, []
    for sp in species_list():
        e = sp["event"]
        counties = {c["geoid"]: [round(c["doy_p10"]), round(c["doy_p50"]), round(c["doy_p90"])] for c in sp["counties"]}
        s = payload[e.species] = {
            **scored(e, sp["onsets"], sp["scan"], sp["calendar"]), "name": e.common_name, "sci": e.scientific_name, "counties": counties, "broad": sp["broad"],
            **{short: extra.get(e.species, {}).get(k, {}) for short, k in (("est", "dates"), ("nod", "no_date"), ("rec", "records"), ("sides", "sides"), ("away", "away"))},
            "hab": dict.fromkeys(extra.get(e.species, {}).get("suitable_only", []), 1),
        }
        s["inside"] = {g: v for g, v in inside.get(e.species, {}).items() if g in counties or g in s["est"]}
        if e.species in west:
            s["west"] = west.pop(e.species)
        s["nod"] = {**{g: "between the areas tested in the East and the West" if states[g] not in WEST else "" for g in s["rec"]
                       if g in states and g not in s["est"] and g not in counties}, **s["nod"], **western_gaps(s, s["rec"], states, e.species in tried)}
        options.append((e.species, e.common_name, "Typical dates only" if sp["broad"] else "Weather models"))
    pixels = {"species": {}}
    if (national_pixels.FOLDER / "typical.npz").exists():  # 4 km dates, only in counties that have a date from an eastern model
        pixels = national_pixels.export({k: {g for g in (*s["counties"], *s["est"]) if not (g in s.get("west", {}).get("counties", {}))} for k, s in payload.items()}, list(shapes["counties"]))
    db = sqlite3.connect(f"file:{Path(registry).resolve()}?mode=ro", uri=True)
    for key, w in sorted(west.items(), key=lambda x: x[1]["name"]):  # fitted in the West only
        rec = {g: n for g, (n, _) in recorded(db, w["inat"], w["sci"]).items()}
        s = payload[key] = {**w, "only": True, "est": {}, "away": {}, "hab": {}, "rec": rec, "sides": {}}
        s["nod"] = {**{g: "not tested in the East" for g in rec if g in states and states[g] not in WEST}, **western_gaps(s, rec, states, True)}
        options.append((key, w["name"], "West only, typical dates"))
    county_paths = "".join(f'<path class="c" data-g="{g}" d="{c["d"]}"/>' for g, c in shapes["counties"].items())
    state_paths = "".join(f'<path class="stb" d="{d}"/>' for d in shapes["states"].values())
    labels = "".join(f'<text class="stl" x="{x}" y="{y}">{st}</text>' for st, (x, y) in shapes["labels"].items())
    points = Path(__file__).parent / "data" / "counties_plains.csv"
    plains = dict.fromkeys(pd.read_csv(points, dtype=str).geoid, 1) if points.exists() else {}
    names = {g: f'{c["name"].split(" (")[0]}, {c["state"]}' for g, c in shapes["counties"].items()}
    sel = "".join(f'<optgroup label="{lab}">' + "".join(f'<option value="{k}">{html.escape(n)}</option>' for k, n, g in options if g == lab)
                  + "</optgroup>" for lab in ("Weather models", "Typical dates only", "West only, typical dates"))
    data = json.dumps({"species": payload, "names": names, "plains": plains, "px": pixels, "scale": shapes["scale"]}, separators=(",", ":"))
    colours = lambda ramp: "".join(f"--c{i}:{c};" for i, c in enumerate(ramp))  # noqa: E731
    stripe = ('<pattern id="{0}" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
              '<rect width="5" height="5" style="fill:var({1})"/><rect width="1.7" height="5" style="fill:var(--bg)"/></pattern>')
    patterns = "".join(stripe.format(f"p{i}", f"--c{i}") for i in range(5)) + stripe.format("pband", "--band") + (
        '<pattern id="pnod" width="5" height="5" patternUnits="userSpaceOnUse"><rect width="5" height="5" style="fill:var(--out)"/>'
        '<circle cx="2.5" cy="2.5" r="1.3" style="fill:var(--nod)"/></pattern>')
    page = (Path(__file__).parent / "data" / "explorer_template.html").read_text()
    for mark, text in {"/*LIGHT*/": colours(LIGHT), "/*DARK*/": colours(DARK), "<!--OPTIONS-->": sel, "<!--PATTERNS-->": patterns,
                       "/*BINS*/": "".join(f".b{i}{{fill:var(--c{i})}}.e{i}{{fill:url(#p{i})}}" for i in range(5)) + "".join(f".f{i}{{fill-opacity:{o}}}" for i, o in enumerate(FADE)),
                       "<!--VIEWBOX-->": shapes["viewBox"], "<!--MAP-->": county_paths + state_paths + labels, "/*DATA*/": data, "<!--PLAINS-->": PLAINS_NOTE.format("" if passed else " None has passed so far.") if (cp.OUT / "plains_check.csv").exists() else ""}.items():
        assert page.count(mark) == 1, mark
        page = page.replace(mark, text)
    (OUT / "index.html").write_text(page)
    print(f"{len(payload)} species -> {OUT / 'index.html'}")


if __name__ == "__main__":
    build(sys.argv[1]) if len(sys.argv) == 2 else sys.exit(__doc__)
