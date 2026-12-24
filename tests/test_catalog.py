import numpy as np
import pytest

from phenocast import catalog


def test_builtin_catalogue_loads_and_validates():
    events = catalog.events()
    assert len(events) >= 20
    assert all(e.source for e in events)
    assert "emerald_ash_borer" in catalog.species()


def test_get_by_species_and_stage():
    eab = catalog.get("emerald_ash_borer", "adult_emergence")
    assert (eab.threshold, eab.base, eab.upper, eab.method, eab.units) == (391, 54, 97, "single_triangle", "F")
    assert eab.key == "emerald_ash_borer/adult_emergence"
    assert catalog.get("winter_moth").stage == "caterpillar_emergence"


def test_get_errors_are_helpful():
    with pytest.raises(KeyError, match="unknown species"):
        catalog.get("dragon")
    with pytest.raises(KeyError, match="several stages"):
        catalog.get("emerald_ash_borer")
    with pytest.raises(KeyError, match="no stage"):
        catalog.get("emerald_ash_borer", "molting")


def test_event_converts_celsius_input_to_its_own_units():
    eab = catalog.get("emerald_ash_borer", "adult_emergence")  # °F model
    tmin_c, tmax_c = np.array([10.0, 15.0]), np.array([25.0, 30.0])
    from_c = eab.degree_days(tmin_c, tmax_c, units="C")
    from_f = eab.degree_days(tmin_c * 9 / 5 + 32, tmax_c * 9 / 5 + 32, units="F")
    np.testing.assert_allclose(from_c, from_f)


def _doc(**event_overrides):
    event = dict(stage="x", threshold=10, units="F", base=50, upper=None,
                 method="simple", start="01-01", source="s", confidence="published")
    event.update(event_overrides)
    return {"species": {"sp": {"common_name": "c", "scientific_name": "s", "events": [event]}}}


@pytest.mark.parametrize(
    "override",
    [
        {"method": "quadruple_sine"},
        {"units": "K"},
        {"upper": 40},
        {"confidence": "vibes"},
        {"threshold_end": 5},
        {"start": "02-30"},
    ],
)
def test_parse_rejects_invalid_entries(override):
    with pytest.raises(ValueError):
        catalog.parse(_doc(**override))


def test_unknown_fields_are_kept_as_extra():
    events = catalog.parse(_doc(region="northeast"))
    assert events["sp/x"].extra == {"region": "northeast"}


def test_calibrated_entries_carry_region_and_skill():
    gm = catalog.get("garlic_mustard", "flowering_onset_population")
    assert gm.confidence == "calibrated"
    assert gm.threshold == 756 and gm.base == 32 and gm.method == "simple"
    assert "Upper Midwest" in gm.extra["region"] and "RMSE" in gm.extra["skill"]
    typical = catalog.get("garlic_mustard", "flowering_onset_typical")
    assert typical.threshold > gm.threshold  # typical plant flowers after the earliest ones


def test_range_wide_entry_counts_from_march():
    e = catalog.get("garlic_mustard", "flowering_onset_range")
    assert (e.threshold, e.base, e.start, e.method) == (647, 32, "03-01", "simple")
    assert e.extra["weather"].startswith("Daymet") and e.extra["forecast_model_sd_days"] == 4.5


def test_every_range_wide_entry_documents_its_fit():
    range_entries = [e for e in catalog.events() if e.stage == "flowering_onset_range"]
    assert len(range_entries) >= 6
    for e in range_entries:
        assert e.confidence == "calibrated"
        assert {"region", "skill", "weather", "forecast_model_sd_days"} <= set(e.extra), e.key
        assert e.extra["weather"].startswith("Daymet")


@pytest.mark.parametrize("key, threshold, base, start", [
    ("leafy_spurge_virgata", 808, 35, "01-01"),
    ("plumeless_thistle", 1781, 35, "04-01"),
    ("cypress_spurge", 310, 35, "04-01"),
    ("perennial_sowthistle", 2449, 32, "04-01"),
])
def test_entries_added_2026_12_23_say_they_are_not_forecast(key, threshold, base, start):
    e = catalog.get(key, "flowering_onset_range")
    assert (e.threshold, e.base, e.start) == (threshold, base, start)
    assert "ot used in the live forecast" in e.notes


@pytest.mark.parametrize("key, threshold, base, start", [
    ("black_locust", 532, 44, "03-01"),
    ("false_indigo", 771, 44, "02-01"),
    ("meadow_hawkweed", 656, 41, "04-01"),
    ("star_of_bethlehem", 1045, 32, "02-01"),
    ("bouncing_bet", 2579, 32, "04-01"),
    ("moth_mullein", 1063, 41, "04-01"),
    ("everlasting_pea", 1176, 41, "04-01"),
])
def test_entries_added_2026_12_24_give_their_2026_test(key, threshold, base, start):
    e = catalog.get(key, "flowering_onset_range")
    assert (e.threshold, e.base, e.start) == (threshold, base, start)
    assert "spring 2026" in e.notes and "ot used in the live forecast" in e.notes
