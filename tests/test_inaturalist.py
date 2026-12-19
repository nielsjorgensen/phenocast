import pytest

from phenocast.sources import inaturalist

PAYLOAD = {"total_results": 4, "results": {"day": {"2025-05-01": 1, "2025-05-03": 3}}}


@pytest.fixture
def fake_api(monkeypatch):
    calls = []

    def fake_fetch(path, params, timeout):
        calls.append((path, dict(params)))
        return PAYLOAD

    monkeypatch.setattr(inaturalist, "_fetch", fake_fetch)
    return calls


def test_daily_counts_fills_every_day(fake_api):
    counts = inaturalist.daily_counts(
        324726, lat=39.95, lng=-75.17, radius_km=50, start="2025-05-01", end="2025-05-04", annotation="nymph"
    )
    assert list(counts) == [1, 0, 3, 0]
    path, params = fake_api[0]
    assert path == "observations/histogram"
    assert (params["term_id"], params["term_value_id"]) == (1, 5)
    assert params["quality_grade"] == "research"
    assert counts.attrs["annotation"] == "nymph"


def test_cache_avoids_second_request(fake_api, tmp_path):
    kwargs = dict(lat=43.07, lng=-89.4, radius_km=40, start="2025-05-01", end="2025-05-04",
                  annotation="flowers", cache_dir=tmp_path)
    first = inaturalist.daily_counts(56061, **kwargs)
    second = inaturalist.daily_counts(56061, **kwargs)
    assert len(fake_api) == 1
    assert first.equals(second)
    assert len(list(tmp_path.glob("inat_*.json"))) == 1
    assert first.attrs["cache_file"].endswith(".json") and first.attrs["request_params"]["taxon_id"] == 56061


def test_any_quality_and_no_annotation(fake_api):
    inaturalist.daily_counts(1, lat=0, lng=0, radius_km=1, start="2025-05-01", end="2025-05-02", quality_grade="any")
    params = fake_api[0][1]
    assert "quality_grade" not in params and "term_id" not in params


def test_unknown_annotation_rejected(fake_api):
    with pytest.raises(ValueError):
        inaturalist.daily_counts(1, lat=0, lng=0, radius_km=1, start="2025-05-01", end="2025-05-02", annotation="hatchling")
