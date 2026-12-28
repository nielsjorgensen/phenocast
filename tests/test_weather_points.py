"""Moving a county's weather point (examples/weather_points.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
import weather_points as wp  # noqa: E402

MINE = np.ones((5, 6), bool)
MINE[:, 5] = False  # the last column is another county
AWAY = np.hypot(*np.meshgrid(np.arange(5), np.arange(6), indexing="ij"))
VALLEY = np.array([[140, 110, 100, 101, 102, 101]] + [[100, 100, 101, 101, 102, 101]] * 4, float)


def test_a_mountain_point_moves_to_typical_ground_nearby():
    late, new = wp.judge(np.stack([VALLEY, VALLEY + 20]), MINE, (0, 0), AWAY)
    assert late == 39 and new == (1, 2)  # the nearest pixel with the county's median date, not the first or a neighbour county's


def test_high_ground_throughout_keeps_its_point():
    assert wp.judge(np.stack([VALLEY * 0 + 150]), MINE, (0, 0), AWAY) == (0, None)
    late, new = wp.judge(np.stack([VALLEY]), MINE, (0, 1), AWAY)
    assert late == 9 and new is not None
    slightly = VALLEY.copy()
    slightly[0, 0] = 108
    assert wp.judge(np.stack([slightly]), MINE, (0, 0), AWAY) == (7, None)  # 7 days is the limit, not over it


def test_every_moved_point_is_the_one_the_forecast_uses():
    import pandas as pd
    from build_counties import MOVED_POINTS
    from forecast_species import SPECIES

    seen = set()
    for s in SPECIES:
        if not s.points:
            d = pd.read_csv(s.counties_file, dtype={"geoid": str}).set_index("geoid")
            for g in MOVED_POINTS.keys() & set(d.index):
                assert (d.lat[g], d.lon[g]) == MOVED_POINTS[g], (s.key, g)
                seen.add(g)
    assert seen == set(MOVED_POINTS)
