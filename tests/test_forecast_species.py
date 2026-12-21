"""The public forecast's species list, county files and page (examples/forecast_species.py)."""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")

from forecast_page import render_page  # noqa: E402
from forecast_species import SPECIES  # noqa: E402

IDS = [s.key for s in SPECIES]


@pytest.mark.parametrize("sp", SPECIES, ids=IDS)
def test_counties_lie_inside_the_tested_area(sp):
    pts = pd.read_csv(sp.counties_file, dtype={"geoid": str})
    assert pts.geoid.is_unique
    assert pts.lat.between(*sp.lat).all() and pts.lon.between(*sp.lon).all()
    assert sp.event.confidence == "calibrated" and sp.model_sd_days > 0


def test_slugs_are_unique():
    assert len({s.slug for s in SPECIES}) == len(SPECIES)


@pytest.mark.parametrize("sp", SPECIES, ids=IDS)
def test_page_is_about_its_own_species(sp):
    d = lambda md: pd.Timestamp(f"2027-{md}")  # noqa: E731
    row = {"state": "WI", "geoid": "55025", "name": "Dane County", "lat": 43.1, "lon": -89.4, "recorded": 1,
           "first_year": 1964, "accumulated": 0.0, "status": "not yet", "p10": d("05-01"), "p25": d("05-05"),
           "median": d("05-10"), "p75": d("05-14"), "p90": d("05-18")}
    row |= {f"p_by_{d(k):%-d_%b}".lower(): 0.5 for k in sp.key_dates}
    df = pd.DataFrame([row, row | {"geoid": "36029", "name": "Erie County", "state": "NY", "median": d("05-25")}])
    days = pd.date_range(d(sp.axis[0]), d(sp.axis[1]))
    html = render_page(sp, df, season=2027, today=pd.Timestamp("2026-12-21"), note="note",
                       timeline=pd.Series(0.5, index=days))
    assert f"When will {sp.name} flower near you?" in html
    assert f"{sp.event.threshold:,.0f}&nbsp;°F-days" in html and f"above {sp.event.base:g}&nbsp;°F" in html
    assert html.count("aria-current=page") == 1
    assert "{threshold" not in html and "{start}" not in html
    for other in SPECIES:
        if other is not sp:
            assert f"When will {other.name}" not in html
