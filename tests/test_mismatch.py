"""The honeysuckle and wildflower study: its rules, and that its page renders from the committed summary."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

EXAMPLES = Path(__file__).parents[1] / "examples"
sys.path.insert(0, str(EXAMPLES))
pytest.importorskip("yaml")

import mismatch_page as mp  # noqa: E402
import mismatch_study as ms  # noqa: E402
from mismatch_data import plausible  # noqa: E402

DATA = json.loads(ms.PAGE_DATA.read_text())


def test_plausible_drops_only_the_stray():
    rng = np.random.default_rng(1)
    lat = np.linspace(36, 43, 60)
    d = pd.DataFrame({"lat": lat, "doy": 60 + 6 * (lat - 36) + rng.normal(0, 4, 60)})
    d.loc[30, "doy"] = 200
    kept = plausible(d)
    assert 30 not in kept.index and len(kept) >= 57


def test_share_before_is_strict_and_clipped():
    t = ms.share_table([np.array([100, 101, 102, 103])])
    row = np.zeros(4, int)
    assert ms.share_before(t, row, np.array([101.0, 101.5, -5.0, 500.0])).tolist() == [0.25, 0.5, 0.0, 1.0]


def test_lead_line_recovers_a_line():
    a, b = ms.lead_line(pd.DataFrame({"lat": [36, 39, 42], "days": [40, 25, 10]}))
    assert (round(a + b * 39), round(b)) == (25, -5)


def test_shares_are_consistent():
    for r in DATA["light"]:
        assert r["lost_lo"] <= r["lost"] <= r["lost_hi"]
        assert r["open_until_maples"] - r["open_until_honeysuckle"] == pytest.approx(r["lost"], abs=0.002)


def test_front_page_links_to_the_study():
    import county_page

    assert county_page.STUDY == mp.FILE


def test_page_renders():
    page = mp.render(DATA)
    assert "@@" not in page and "nan" not in page.lower().replace("nance", "") and "/Users/" not in page
    assert page.count('class="d b') == len(DATA["dots"])
