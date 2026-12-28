"""Scoring a season's published forecasts (examples/score_season.py, rules in docs/SCORE_2027_PROTOCOL.md)."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
import score_season as ss  # noqa: E402
from forecast_species import BY_KEY, DATA, SPECIES  # noqa: E402

SLUG = "garlic-mustard"
WHERE = pd.DataFrame([{"species": SLUG, "place": f"City {i}", "geoid": f"0100{i}", "county": "A", "region": "R", "lat": 40.0, "lon": -80.0} for i in range(10)])
T = pd.Timestamp


def table(median: str, spread=5, accumulated=0.0, p90: str | None = None) -> bytes:
    m = T(median)
    q = [(m + pd.Timedelta(days=d)).strftime("%Y-%m-%d") for d in (-spread, -2, 0, 2)] + [p90 if p90 is not None else (m + pd.Timedelta(days=spread)).strftime("%Y-%m-%d")]
    return gzip.compress(("geoid,accumulated,p10,p25,median,p75,p90\n" + "".join(f"{g},{accumulated},{','.join(q)}\n" for g in WHERE.geoid)).encode())


def archive(tmp_path, tables: dict, runs: list | None = None) -> ss.Archive:
    f = tmp_path / "2027" / SLUG
    f.mkdir(parents=True)
    for date, body in tables.items():
        (f / f"{date}.csv.gz").write_bytes(body)
    pd.DataFrame([{"date": d, "species": SLUG, "threshold_F": 1, "base_F": 32, "start": "03-01", "model_sd_days": 4, "commit": "x"} for d in runs or tables]).to_csv(
        tmp_path / "2027" / "runs.csv", index=False)
    return ss.Archive(tmp_path, 2027)


def seen(day: str, n: int = 10) -> pd.DataFrame:
    return pd.DataFrame([{"species": SLUG, "place": f"City {i}", "onset": T(day), "photos": 12} for i in range(n)])


def test_uses_what_was_published_on_the_day(tmp_path):
    a = archive(tmp_path, {"2026-12-21": table("2027-05-01"), "2027-01-02": table("2027-05-09", accumulated=3), "2027-04-02": table("2027-04-20", accumulated=300),
                           "2027-04-04": table("2027-01-01", accumulated=300), "2027-04-24": table("2027-04-24", accumulated=600)})
    r = ss.score_places(a, seen("2027-04-22"), WHERE).iloc[0]
    assert (r.usual, r.usual_err, r.usual_in, r.usual_score) == (T("2027-05-01"), 9, False, 10 + 40)  # the forecast of 31 December, not the one of 2 January
    assert (r.made28, r.date28, r.err28, r.in28, r.score28) == (T("2027-04-03"), T("2027-04-20"), -2, True, 10)  # 2 April's, not the next day's
    assert (r.made7, r.err7, r.run_age7) == (T("2027-04-24"), 2, 0)


def test_a_quiet_day_is_not_a_missing_run(tmp_path):
    a = archive(tmp_path, {"2026-12-21": table("2027-05-01"), "2027-03-01": table("2027-04-25", accumulated=5)}, runs=["2026-12-21", "2027-03-01", "2027-04-02"])
    r = ss.score_places(a, seen("2027-04-25"), WHERE).iloc[0]
    assert r.date28 == T("2027-04-25") and r.run_age28 == 1  # nothing changed after 1 March, but the forecast ran on 2 April


def test_baseline_must_not_know_the_season(tmp_path):
    with pytest.raises(ValueError, match="baseline"):
        ss.score_places(archive(tmp_path, {"2026-12-21": table("2027-05-01", accumulated=1.0)}), seen("2027-04-25"), WHERE)


def test_a_date_not_reached_counts_as_the_end_of_the_year(tmp_path):
    r = ss.score_places(archive(tmp_path, {"2026-12-21": table("2027-05-01", p90="")}), seen("2027-06-30"), WHERE).iloc[0]
    assert r.usual_hi == T("2027-12-31") and r.usual_in


def test_verdicts_need_ten_places(tmp_path):
    a = archive(tmp_path, {"2026-12-21": table("2027-05-01"), "2027-03-01": table("2027-04-25", accumulated=5)})
    row = lambda n, day: ss.summarise(ss.score_places(a, seen(day, n), WHERE)).set_index("species").loc[SLUG]  # noqa: E731
    assert (row(10, "2027-04-24").helped, row(10, "2027-04-24").range_held) == ("yes", "yes")
    assert (row(10, "2027-05-02").helped, row(10, "2027-05-02").range_held) == ("no", "no")
    assert (row(9, "2027-04-24").helped, row(9, "2027-04-24").range_held) == ("too few places", "too few places")


def test_photos_are_not_listed_early():
    assert not ss.allowed(2027, "garlic_mustard", T("2027-08-31")) and ss.allowed(2027, "garlic_mustard", T("2027-09-01"))
    assert not ss.allowed(2027, "st_johns_wort", T("2027-10-15")) and ss.allowed(2027, "st_johns_wort", T("2027-10-16"))


def test_first_flowering_in_the_west():
    where = pd.DataFrame([{"species": "st-johns-wort", "place": "P1", "lat": 45.0, "lon": -123.0, "elev_m": 100}, {"species": "st-johns-wort", "place": "P2", "lat": 45.05, "lon": -123.0, "elev_m": 900}])
    days = pd.date_range("2027-06-10", periods=20)
    d = pd.DataFrame({"observed_on": days, "lat": 45.04, "lng": -123.0, "accuracy_m": np.nan, "elev": 150.0})
    d = pd.concat([d, d.assign(accuracy_m=5000.0, observed_on=T("2027-05-20"))])  # badly located photos are left out
    o = ss.western_onsets(d, where, 2027)
    assert o.place.tolist() == ["P1"] and o.onset[0] == T("2027-06-10") and o.photos[0] == 20  # P2 is nearer but 750 m higher


def test_every_place_is_in_its_forecast():
    p = ss.places()
    assert set(p.species) == {s.slug for s in SPECIES} and not p.duplicated(["species", "place"]).any()
    for s in SPECIES:
        assert set(p.geoid[p.species == s.slug]) <= set(pd.read_csv(s.counties_file, dtype={"geoid": str}).geoid)
    assert set(ss.CLOSES) == set(ss.TAXA) == set(BY_KEY)


def test_frozen_models_and_classifiers():
    import phenocast as pc
    m = pd.read_csv(DATA / "test_models_2027.csv").set_index("key")
    e = pc.catalog.get("leafy_spurge_virgata", "flowering_onset_range")
    assert len(m) == 10 and m.threshold_F_days["leafy_spurge_virgata"] == e.threshold
    z = np.load(DATA / "classifiers_2027.npz")
    for key in set(BY_KEY) - set(ss.TAGS_ONLY):
        assert z[f"{key}__weights"].shape == (512,) and 0.5 <= z[f"{key}__cutoff"] < 1


def test_page_words_follow_the_verdicts():
    import score_page as sp
    d = pd.DataFrame([{"species": SLUG, "place": f"City {i}", "county": "A", "photos": 12, "onset": T("2027-04-25"), "usual": T("2027-05-01"), "usual_err": 6, "usual_in": False, "usual_score": 20,
                       "date28": T("2027-04-20"), "lo28": T("2027-04-15"), "hi28": T("2027-04-24"), "err28": -5, "in28": False, "score28": 19, "err7": -5, "in7": False, "score7": 19} for i in range(10)])
    page = sp.render(d, ss.summarise(d), 2027, rehearsal=False)
    assert "beat the usual date for 1 of 1 species" in page and "too narrow for garlic mustard" in page
    assert "Rehearsal" not in page and "@@" not in page and "exactly as published" in page
    assert "Rehearsal, not a result" in sp.render(d, ss.summarise(d), 2026, rehearsal=True)
