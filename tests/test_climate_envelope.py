import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
import climate_envelope as ce  # noqa: E402


def world():
    """A 20 x 20 grid of counties, colder to the north; states are 5 x 5 blocks."""
    lat, lon = np.meshgrid(np.linspace(35, 45, 20), np.linspace(-95, -80, 20), indexing="ij")
    p = pd.DataFrame({"lat": lat.ravel(), "lon": lon.ravel(), "state": [f"{i // 5}{j // 5}" for i in range(20) for j in range(20)]}, index=[f"{i:05d}" for i in range(400)])
    c = pd.DataFrame({"january_low": 60 - p.lat, "july_high": 120 - p.lat, "warmth": 9000 - 100 * p.lat})
    return p, c, ce.distances(p)


def test_distance_is_in_kilometres():
    p = pd.DataFrame({"lat": [40.0, 41.0], "lon": [-90.0, -90.0]})
    assert abs(ce.distances(p)[0, 1] - 111.2) < 0.5


def test_envelope_stops_at_the_climate_limit():
    p, c, km = world()
    known = set(p.index[p.lat < 41])
    places, check = ce.envelope(p, c, km, known, known, pd.Series(10.0, index=p.index), (p.lat > 38).to_numpy())
    assert p.lat[list(places)].max() < 41.1
    assert check["used"] and check["found"] >= 0.8 and check["let_in"] == 0


def test_an_envelope_that_lets_everything_in_is_not_used():
    p, c, km = world()
    rng = np.random.default_rng(0)
    known = set(p.index[rng.random(400) < 0.5])  # present at random, whatever the climate
    _, check = ce.envelope(p, c, km, known, known, pd.Series(10.0, index=p.index), (p.lat > 38).to_numpy())
    assert check["found"] > 0.8 and check["let_in"] > 0.7 and not check["used"]


def test_far_places_are_left_out_even_if_the_climate_fits():
    p, c, km = world()
    known = set(p.index[(p.lon < -92) & (p.lat < 41)])
    places, _ = ce.envelope(p, c, km, known, known, pd.Series(10.0, index=p.index), (p.lat > 38).to_numpy())
    assert p.lon[list(places)].max() < -88
