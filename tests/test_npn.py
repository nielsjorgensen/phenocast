import pandas as pd
import pytest

from phenocast.sources import npn


def record(individual, site, year, month, day, prior_no, phenophase="Open flowers"):
    return {
        "individual_id": individual, "site_id": site, "latitude": 43.1, "longitude": -89.4, "state": "WI",
        "species_id": 308, "phenophase_description": f" {phenophase} ", "first_yes_year": year,
        "first_yes_month": month, "first_yes_day": day, "numdays_since_prior_no": prior_no,
    }


RECORDS = [
    record(1, 10, 2020, 4, 20, 5),
    record(2, 10, 2020, 4, 24, 7),
    record(2, 10, 2020, 9, 1, 30),  # a second flush later in the year: ignored
    record(3, 10, 2020, 4, 10, -9999),  # no prior "no": onset unknown, dropped
    record(4, 11, 2020, 5, 2, 20),  # previous "no" too long ago, dropped
    record(5, 11, 2021, 5, 5, 3, phenophase="Fruits"),
]


@pytest.fixture
def records(monkeypatch, tmp_path):
    calls = []

    def fake_fetch(path, params, timeout):
        calls.append(params)
        return RECORDS

    monkeypatch.setattr(npn, "_fetch", fake_fetch)
    df = npn.individual_phenometrics([308], "2020-01-01", "2021-12-31", states=["WI"], cache_dir=tmp_path)
    npn.individual_phenometrics([308], "2020-01-01", "2021-12-31", states=["WI"], cache_dir=tmp_path)
    assert len(calls) == 1  # second call served from cache
    assert ("species_id[1]", "308") in calls[0] and ("state[1]", "WI") in calls[0]
    return df


def test_records_remember_their_cache_file(records):
    assert records.attrs["cache_file"].endswith(".json")
    assert ("species_id[1]", "308") in records.attrs["request_params"]


def test_records_are_parsed(records):
    assert records["first_yes"].iloc[0] == pd.Timestamp("2020-04-20")
    assert records["phenophase_description"].iloc[0] == "Open flowers"
    assert records["numdays_since_prior_no"].isna().sum() == 1


def test_site_onsets_filter_and_median(records):
    out = npn.site_onsets(records, "open flowers")
    assert len(out) == 1
    row = out.iloc[0]
    assert row.site == "npn:10" and row.season == 2020 and row.n_individuals == 2
    assert row.onset == pd.Timestamp("2020-04-22")  # median of 20 and 24 April


def test_site_onsets_tolerance_is_configurable(records):
    out = npn.site_onsets(records, "Open flowers", max_prior_no_days=30)
    assert set(out.site) == {"npn:10", "npn:11"}


def test_no_matching_records_gives_empty_frame(records):
    assert npn.site_onsets(records, "Ripe fruits").empty
