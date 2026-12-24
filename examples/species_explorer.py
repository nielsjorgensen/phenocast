"""A local page for looking at every range-wide species side by side: weather models and typical dates (broad_dates.py).

Four tabs: a county map of the usual first-flowering date (median over 2001-2024), marking which counties were tested, which are
estimated past the tested latitudes (extrapolate.py) and which have records but no date; every species' dates in one county; how
well the model fits (observed vs predicted, error by start date and base); and how to read it. Page: data/explorer_template.html.

Run:  cd examples && ../.venv/bin/python species_explorer.py
Writes examples/output/explorer/index.html (self-contained; open it in a browser).
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import broad_dates as bd
import calibrate_plants as cp
import phenocast as pc
import range_fit as rf

OUT = cp.OUT / "explorer"
LIGHT = ["#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
DARK = ["#cce3fd", "#84b9f3", "#519ced", "#2370cd", "#1757ac"]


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
    return rows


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
                                                        "unseen regions)", bd.NOTES.get(s.key), bd.EXCEPTIONS.get(s.key) or bd.CAVEATS.get(s.key)) if x))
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


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    shapes = json.loads((Path(__file__).parent / "data" / "map_shapes_south.json").read_text())  # build_map_shapes.py --south
    extra = cp.OUT / "extrapolated_dates.json"  # extrapolate.py estimate: dates past the tested latitudes, where the plant is on record
    extra = json.loads(extra.read_text()) if extra.exists() else {}
    payload, options = {}, []
    for sp in species_list():
        e = sp["event"]
        counties = {c["geoid"]: [round(c["doy_p10"]), round(c["doy_p50"]), round(c["doy_p90"])] for c in sp["counties"]}
        pts, loyo, loro, bias = observed_vs_predicted(sp)
        scan = sp["scan"][["start", "base_F", "loyo"]].dropna()
        payload[e.species] = {
            "name": e.common_name, "sci": e.scientific_name, "threshold": e.threshold, "base": e.base,
            "start": e.start, "n": len(sp["onsets"]), "seasons": int(sp["onsets"].season.nunique()),
            "sites": int(sp["onsets"].site.nunique()), "loyo": round(loyo, 1), "loro": round(loro, 1),
            "bias": round(bias, 1), "calendar": round(sp["calendar"], 1),
            "sd": e.extra.get("forecast_model_sd_days"), "counties": counties, "points": pts,
            "scan": [[r.start, int(r.base_F), round(float(r.loyo), 2)] for r in scan.itertuples()],
            "notes": e.notes or "", "broad": sp["broad"],
            **{short: extra.get(e.species, {}).get(k, {}) for short, k in (("est", "dates"), ("nod", "no_date"), ("rec", "records"), ("sides", "sides"))},
        }
        options.append((e.species, e.common_name, sp["broad"]))
    county_paths = "".join(f'<path class="c" data-g="{g}" d="{c["d"]}"/>' for g, c in shapes["counties"].items())
    state_paths = "".join(f'<path class="stb" d="{d}"/>' for d in shapes["states"].values())
    labels = "".join(f'<text class="stl" x="{x}" y="{y}">{st}</text>' for st, (x, y) in shapes["labels"].items())
    names = {g: f'{c["name"].split(" (")[0]}, {c["state"]}' for g, c in shapes["counties"].items()}
    sel = "".join(f'<optgroup label="{lab}">' + "".join(f'<option value="{k}">{html.escape(n)}</option>' for k, n, b in options if b == broad)
                  + "</optgroup>" for lab, broad in (("Weather models", False), ("Typical dates only", True)))
    data = json.dumps({"species": payload, "names": names}, separators=(",", ":"))
    colours = lambda ramp: "".join(f"--c{i}:{c};" for i, c in enumerate(ramp))  # noqa: E731
    stripe = ('<pattern id="{0}" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
              '<rect width="5" height="5" style="fill:var({1})"/><rect width="1.7" height="5" style="fill:var(--bg)"/></pattern>')
    patterns = "".join(stripe.format(f"p{i}", f"--c{i}") for i in range(5)) + stripe.format("pband", "--band") + (
        '<pattern id="pnod" width="5" height="5" patternUnits="userSpaceOnUse"><rect width="5" height="5" style="fill:var(--out)"/>'
        '<circle cx="2.5" cy="2.5" r="1.3" style="fill:var(--nod)"/></pattern>')
    page = (Path(__file__).parent / "data" / "explorer_template.html").read_text()
    for mark, text in {"/*LIGHT*/": colours(LIGHT), "/*DARK*/": colours(DARK), "<!--OPTIONS-->": sel, "<!--PATTERNS-->": patterns,
                       "/*BINS*/": "".join(f".b{i}{{fill:var(--c{i})}}.e{i}{{fill:url(#p{i})}}" for i in range(5)),
                       "<!--VIEWBOX-->": shapes["viewBox"], "<!--MAP-->": county_paths + state_paths + labels, "/*DATA*/": data}.items():
        assert page.count(mark) == 1, mark
        page = page.replace(mark, text)
    (OUT / "index.html").write_text(page)
    print(f"{len(payload)} species -> {OUT / 'index.html'}")


if __name__ == "__main__":
    build()
