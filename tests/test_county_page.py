"""The county page (examples/county_page.py)."""

import json
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
from county_page import render_county_page  # noqa: E402
from forecast_page import STATUS_TEXT  # noqa: E402
from forecast_species import SPECIES  # noqa: E402


def tables():
    d = lambda md: pd.Timestamp(f"2027-{md}")  # noqa: E731
    out = {}
    for i, sp in enumerate(SPECIES):
        rows = [{"geoid": "P001" if sp.points else "55025", "name": "Dane County", "state": "WI", "recorded": 1, "first_year": 1964,
                 "status": "not yet", "p10": d("04-20"), "p25": d("04-25"), "median": d("05-01") + pd.Timedelta(days=i), "p75": d("05-10"),
                 "p90": d("05-15")}]
        if i == 0:  # a county only the first species covers
            rows.append(rows[0] | {"geoid": "36029", "name": "Erie County", "state": "NY", "first_year": None})
        out[sp.slug] = pd.DataFrame(rows).assign(**({"elev_ft": 400} if sp.points else {}))
    return out


def test_every_species_reaches_the_county():
    html = render_county_page(tables(), season=2027, today=pd.Timestamp("2027-01-05"))
    data = json.loads(re.search(r"const D=(\{.*?\});\n", html).group(1))
    east = [i for i, s in enumerate(SPECIES) if not s.points]
    assert [f[0] for f in data["p"]["55025"]["f"]] == east
    assert [f[0] for f in data["p"]["36029"]["f"]] == [0]
    assert data["p"]["55025"]["f"][0][3] == 120  # 1 May, counted from 1 January
    assert data["lab"]["dane county, wi (400 ft)"] == "P001"
    assert data["today"] == 4
    assert all(f'href="{s["u"]}"' in html for s in data["sp"])


def test_the_page_knows_every_status():
    html = render_county_page(tables(), season=2027, today=pd.Timestamp("2027-01-05"))
    texts = re.search(r"\['likely flowering now',(.*?)\]\[x\[6\]\]", html).group(1)
    assert len(texts.split(",")) + 1 == len(STATUS_TEXT)
