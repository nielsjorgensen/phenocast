import pandas as pd
import pytest

from phenocast.sources import openmeteo


def payload(dates, tmax=60.0, tmin=40.0, nulls=()):
    return {"latitude": 43.0, "longitude": -89.0, "daily": {
        "time": [f"{d:%Y-%m-%d}" for d in dates],
        "temperature_2m_max": [None if d in nulls else tmax for d in dates],
        "temperature_2m_min": [None if d in nulls else tmin for d in dates]}}


@pytest.fixture
def fake(monkeypatch):
    calls = []
    today = pd.Timestamp("2027-03-20")

    def fake_get(url, params, timeout):
        n = len(str(params["latitude"]).split(","))
        calls.append((url, dict(params)))
        if url == openmeteo.ARCHIVE_URL:
            dates = pd.date_range(params["start_date"], params["end_date"])
            # the archive has not caught up with its last day yet
            return [payload(dates, tmax=50.0, nulls={dates[-1]}) for _ in range(n)]
        past, ahead = params["past_days"], params["forecast_days"]
        dates = pd.date_range(today - pd.Timedelta(days=past), periods=past + ahead)
        return [payload(dates, tmax=70.0) for _ in range(n)]

    monkeypatch.setattr(openmeteo, "_get", fake_get)
    monkeypatch.setattr(openmeteo.time, "sleep", lambda s: None)
    return calls, today


def test_season_to_date_joins_archive_recent_and_forecast(fake):
    calls, today = fake
    frames = openmeteo.season_to_date([(43.0, -89.0), (42.0, -88.0)], "2027-01-01", today)
    assert len(frames) == 2
    df = frames[0]
    assert df.index[0] == pd.Timestamp("2027-01-01")
    assert df.index[-1] == today + pd.Timedelta(days=15)
    assert (df.index.to_series().diff().dropna() == pd.Timedelta(days=1)).all()
    archive_end = today - pd.Timedelta(days=6)
    # last archive day was null, so it comes from the forecast endpoint's recent past
    assert df.loc[archive_end - pd.Timedelta(days=1), "source"] == "archive"
    assert df.loc[archive_end, "source"] == "recent"
    assert df.loc[today, "source"] == "forecast"
    assert (df.source == "forecast").sum() == 16
    # two points went in one request per endpoint
    assert [c[0] for c in calls] == [openmeteo.ARCHIVE_URL, openmeteo.FORECAST_URL]
    assert calls[0][1]["latitude"].count(",") == 1


def test_early_january_uses_only_the_forecast_endpoint(fake):
    calls, _ = fake
    frames = openmeteo.season_to_date([(43.0, -89.0)], "2027-03-17", "2027-03-20")
    assert [c[0] for c in calls] == [openmeteo.FORECAST_URL]
    assert frames[0].index[0] == pd.Timestamp("2027-03-17")
    assert set(frames[0].source) == {"recent", "forecast"}


def test_before_the_season_nothing_is_fetched(fake):
    calls, _ = fake
    frames = openmeteo.season_to_date([(43.0, -89.0)], "2027-01-01", "2026-12-19")
    assert calls == [] and frames[0].empty


def test_batches_split_points(fake):
    calls, today = fake
    openmeteo.season_to_date([(43.0, -89.0)] * 5, "2027-01-01", today, batch=2)
    assert sum(c[0] == openmeteo.ARCHIVE_URL for c in calls) == 3


def test_archive_cache_fetches_only_new_days(fake, tmp_path):
    calls, today = fake
    pts = [(43.0, -89.0), (42.0, -88.0)]
    first = openmeteo.season_to_date(pts, "2027-01-01", today, cache_dir=tmp_path)
    archive_calls = [c for c in calls if c[0] == openmeteo.ARCHIVE_URL]
    assert archive_calls[0][1]["start_date"] == "2027-01-01"

    later = today + pd.Timedelta(days=3)
    calls.clear()
    openmeteo.season_to_date(pts, "2027-01-01", later, cache_dir=tmp_path)
    archive_calls = [c for c in calls if c[0] == openmeteo.ARCHIVE_URL]
    # the cache held up to the day before the archive's null last day
    assert archive_calls[0][1]["start_date"] == f"{today - pd.Timedelta(days=6):%Y-%m-%d}"
    assert len(list(tmp_path.glob("openmeteo_season_*.csv"))) == 1
    assert len(first[0]) > 0


def _season_with_nulls(monkeypatch, days_from_today):
    today = pd.Timestamp("2027-01-10")
    nulls = {today + pd.Timedelta(days=d) for d in days_from_today}

    def fake_get(url, params, timeout):
        if url == openmeteo.ARCHIVE_URL:
            dates = pd.date_range(params["start_date"], params["end_date"])
        else:
            dates = pd.date_range(today - pd.Timedelta(days=params["past_days"]), periods=params["past_days"] + params["forecast_days"])
        return [payload(dates, nulls=nulls), payload(dates)]

    monkeypatch.setattr(openmeteo, "_get", fake_get)
    monkeypatch.setattr(openmeteo.time, "sleep", lambda s: None)
    return today, openmeteo.season_to_date([(43.0, -89.0), (42.0, -88.0)], "2027-01-01", today)


def test_a_missing_forecast_day_shortens_only_that_places_forecast(monkeypatch):
    today, (short, full) = _season_with_nulls(monkeypatch, [15])
    assert short.index[-1] == today + pd.Timedelta(days=14)
    assert full.index[-1] == today + pd.Timedelta(days=15)
    _, (cut, _) = _season_with_nulls(monkeypatch, [5])
    assert cut.index[-1] == today + pd.Timedelta(days=4)


def test_a_short_gap_in_past_weather_is_filled_and_marked(monkeypatch):
    today, (df, other) = _season_with_nulls(monkeypatch, [-1, -2])
    assert df.index[-1] == today + pd.Timedelta(days=15) and not df[["tmin", "tmax"]].isna().any().any()
    assert list(df.index[df.source == "filled"]) == [today - pd.Timedelta(days=2), today - pd.Timedelta(days=1)]
    assert (df.tmax == 60.0).all() and "filled" not in set(other.source)


def test_a_long_gap_in_past_weather_still_stops_the_run(monkeypatch):
    with pytest.raises(RuntimeError, match="gaps"):
        _season_with_nulls(monkeypatch, [-1, -2, -3])


def test_no_forecast_at_all_leaves_the_observed_season(monkeypatch):
    today, (df, _) = _season_with_nulls(monkeypatch, range(16))
    assert df.index[-1] == today - pd.Timedelta(days=1)
