"""National pixel dates and the files the explorer's map reads (examples/national_pixels.py)."""
import base64
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
import national_pixels as nat  # noqa: E402


def test_dates_match_a_day_by_day_count():
    days, px = 243, 5
    rng = np.random.default_rng(0)
    warm = 20 + 60 * np.sin(np.arange(days) / days * np.pi)[:, None] + rng.normal(0, 8, (days, px))
    lo, hi = (warm - 10).astype("float32"), (warm + 10).astype("float32")
    lo[:, 4] = hi[:, 4] = np.nan  # an island without weather
    M = pd.DataFrame({"base": [32.0, 32.0, 41.0, 32.0], "start": ["01-01", "03-01", "04-01", "01-01"], "threshold": [500.0, 500.0, 300.0, 1e9]}, index=[7, 7, 9, 3])
    got = nat.reached(lo, hi, M, 2003)
    for i, m in enumerate(M.itertuples()):
        for p in range(px):
            total, want = 0.0, 0
            for d in range(pd.Timestamp(f"2003-{m.start}").day_of_year, days + 1):
                total += max(0.0, (float(lo[d - 1, p]) + float(hi[d - 1, p])) / 2 - m.base)
                if total >= m.threshold:
                    want = d
                    break
            assert got[i, p] == want, (i, p)


def test_map_files_give_back_the_dates_only_where_a_county_has_one(tmp_path, monkeypatch):
    county = np.array([["10001", "", "01001"], ["10001", "01001", "56001"]])
    monkeypatch.setattr(nat, "FOLDER", tmp_path)
    np.savez(tmp_path / "grid.npz", lat=np.array([40.0, 39.9]), lon=np.array([-90.0, -89.9, -89.8]), county=county)
    np.savez(tmp_path / "typical.npz", rose=np.array([120.0, 131.5, 118.0, np.nan, 140.0]))
    P = nat.export({"rose": {"10001", "01001"}}, ["01001", "10001", "56001"])
    unpack = lambda b: zlib.decompress(base64.b64decode(b))  # noqa: E731
    assert np.frombuffer(unpack(P["county"]), "<u2").reshape(2, 3).tolist() == [[2, 0, 1], [2, 1, 3]]
    assert np.cumsum(np.frombuffer(unpack(P["species"]["rose"]), "uint8"), dtype="uint8").tolist() == [120, 132, 118, 0, 0]  # no date, and a county without one
