import numpy as np
import pytest

from phenocast.sources import openmeteo

PAYLOAD = {
    "latitude": 39.96,
    "longitude": -75.17,
    "elevation": 18.0,
    "timezone": "America/New_York",
    "daily": {
        "time": ["2026-05-01", "2026-05-02", "2026-05-03"],
        "temperature_2m_max": [65.5, None, 60.4],
        "temperature_2m_min": [44.4, 48.1, 43.9],
    },
}


class FakeResponse:
    status_code = 200
    content = b"{}"

    def json(self):
        return PAYLOAD


def test_fetch_history_builds_dataset(monkeypatch):
    calls = {}

    def fake_get(url, params, timeout):
        calls.update(url=url, params=params)
        return FakeResponse()

    import requests

    monkeypatch.setattr(requests, "get", fake_get)
    ds = openmeteo.fetch_history(39.95, -75.17, "2026-05-01", "2026-05-03")
    assert calls["url"] == openmeteo.ARCHIVE_URL
    assert calls["params"]["temperature_unit"] == "fahrenheit"
    assert calls["params"]["start_date"] == "2026-05-01"
    assert list(ds.tmin.values) == [44.4, 48.1, 43.9]
    assert np.isnan(ds.tmax.values[1])  # null -> NaN, not an error
    assert ds.tmin.attrs["units"] == "F"
    assert "Open-Meteo" in ds.attrs["attribution"]


def test_rejects_unknown_units():
    with pytest.raises(ValueError):
        openmeteo.fetch_forecast(0, 0, units="K")
