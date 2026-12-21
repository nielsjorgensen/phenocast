"""The public forecast's species list, county files and page (examples/forecast_species.py)."""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")

from forecast_page import render_page  # noqa: E402
from forecast_species import ALL_SPECIES, SPECIES  # noqa: E402

IDS = [s.slug for s in ALL_SPECIES]


@pytest.mark.parametrize("sp", ALL_SPECIES, ids=IDS)
def test_counties_lie_inside_the_tested_area(sp):
    pts = pd.read_csv(sp.counties_file, dtype={"geoid": str})
    assert pts.geoid.is_unique
    assert pts.lat.between(*sp.lat).all() and pts.lon.between(*sp.lon).all()
    assert sp.event.confidence == "calibrated" and sp.model_sd_days > 0


def test_slugs_are_unique():
    assert len({s.slug for s in ALL_SPECIES}) == len(ALL_SPECIES)


@pytest.mark.parametrize("sp", ALL_SPECIES, ids=IDS)
def test_page_is_about_its_own_species(sp):
    d = lambda md: pd.Timestamp(f"2027-{md}")  # noqa: E731
    row = {"state": "WI", "geoid": "55025", "name": "Dane County", "lat": 43.1, "lon": -89.4, "recorded": 1,
           "first_year": 1964, "accumulated": 0.0, "status": "not yet", "p10": d("05-01"), "p25": d("05-05"),
           "median": d("05-10"), "p75": d("05-14"), "p90": d("05-18")}
    row |= {f"p_by_{d(k):%-d_%b}".lower(): 0.5 for k in sp.key_dates}
    other_id = "36029"
    if sp.points:
        row |= {"geoid": "P000", "elev_ft": 400, "seen": 12}
        other_id = "P001"
    df = pd.DataFrame([row, row | {"geoid": other_id, "name": "Erie County", "state": "NY", "median": d("05-25")}])
    days = pd.date_range(d(sp.axis[0]), d(sp.axis[1]))
    html = render_page(sp, df, season=2027, today=pd.Timestamp("2026-12-21"), note="note",
                       timeline=pd.Series(0.5, index=days), species=ALL_SPECIES)
    assert f"When will {sp.name} flower near you?" in html
    assert f"{sp.event.threshold:,.0f}&nbsp;°F-days" in html and f"above {sp.event.base:g}&nbsp;°F" in html
    assert html.count("aria-current=page") == 1
    assert "{threshold" not in html and "{start}" not in html
    if sp.points:
        assert html.count('class="c dot') == 2 and "400 ft" in html and "counties" not in html.split("<script>")[1].split("</style>")[1].replace('id="counties"', "").replace('list="counties"', "")
    for other in ALL_SPECIES:
        if other.key != sp.key:
            assert f"When will {other.name}" not in html


def test_drafts_stay_off_the_public_page():
    assert all(s.published for s in SPECIES)
    assert not next(s for s in ALL_SPECIES if s.slug == "st-johns-wort-west").published


@pytest.mark.parametrize("sp", SPECIES, ids=[s.slug for s in SPECIES])
def test_weather_ratios_cover_every_place_and_are_plausible(sp):
    """A ratio far from 1 means the live weather is for somewhere else, such as a lake."""
    ratios = pd.read_csv(sp.counties_file.parent / "harmonize_ratios_2025_mar-jun.csv", dtype={"geoid": str}).set_index("geoid")[sp.key]
    here = ratios.reindex(pd.read_csv(sp.counties_file, dtype={"geoid": str}).geoid)
    assert here.notna().all()
    assert here.between(0.75, 1.3).all(), here[~here.between(0.75, 1.3)].to_dict()
