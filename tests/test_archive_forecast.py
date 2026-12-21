"""The daily forecast record (examples/archive_forecast.py)."""

import csv
import gzip
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
from archive_forecast import record  # noqa: E402
from forecast_species import SPECIES  # noqa: E402

TWO = SPECIES[:2]


def publish(site: Path, date: str, median: str):
    (site / date).mkdir(parents=True)
    for i, sp in enumerate(TWO):
        name = "forecast" if i == 0 else sp.slug
        m = median if i == 0 else "2027-05-01"
        (site / date / f"{name}.csv").write_text(
            f"state,geoid,name,accumulated,p10,p25,median,p75,p90\nWI,01001,Dane,12.34,2027-04-01,2027-04-05,{m},2027-05-05,2027-05-09\n")


def test_saves_changes_only_and_logs_every_day(tmp_path):
    site, archive = tmp_path / "site", tmp_path / "archive"
    publish(site, "2027-01-01", "2027-04-20")
    assert [r["saved"] for r in record(site, archive, TWO, "abc")] == [1, 1]
    publish(site, "2027-01-02", "2027-04-21")  # only the first species moved
    assert [r["saved"] for r in record(site, archive, TWO, "abc")] == [1, 0]
    first = archive / "2027" / TWO[0].slug
    assert sorted(p.name for p in first.iterdir()) == ["2027-01-01.csv.gz", "2027-01-02.csv.gz"]
    assert len(list((archive / "2027" / TWO[1].slug).iterdir())) == 1
    assert b"01001,12.3,2027-04-01" in gzip.decompress((first / "2027-01-01.csv.gz").read_bytes())  # geoid keeps its zero
    assert len(list(csv.DictReader((archive / "2027" / "runs.csv").open()))) == 4


def test_a_recorded_day_is_never_rewritten(tmp_path):
    site, archive = tmp_path / "site", tmp_path / "archive"
    publish(site, "2027-01-01", "2027-04-20")
    record(site, archive, TWO)
    saved = (archive / "2027" / TWO[0].slug / "2027-01-01.csv.gz").read_bytes()
    for f in (site / "2027-01-01").iterdir():
        f.write_text(f.read_text().replace("2027-04-20", "2027-04-25"))
    assert record(site, archive, TWO) == []
    assert (archive / "2027" / TWO[0].slug / "2027-01-01.csv.gz").read_bytes() == saved
