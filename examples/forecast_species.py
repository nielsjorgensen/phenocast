"""The species in the public forecast: which model, where it applies, and what its page says.

To add one: calibrate it (species_fit.py), add an entry here, and build its county list with
build_counties.py. season_forecast.py and forecast_page.py take everything else from here.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

import phenocast as pc

DATA = Path(__file__).parent / "data"


@dataclass(frozen=True)
class ForecastSpecies:
    key: str                     # catalogue species
    slug: str                    # page and table file names
    registry_taxon: str          # id in the invasive-plant-registry (county records)
    lat: tuple[float, float]     # where the threshold was tested
    lon: tuple[float, float]
    axis: tuple[str, str]        # date axis of the timeline (MM-DD)
    key_dates: tuple[str, ...]   # "chance by" dates on the county card (MM-DD)
    how_warmth: str              # page text (HTML)
    how_good: str
    limits: str
    manage: str                  # {county}, {p10} and {median} are filled in by the page
    stage: str = "flowering_onset_range"
    area: str = "Eastern North America"
    coverage: str = "county by county, across the eastern United States, Ontario and Quebec"
    points: bool = False         # map single places (build_west_points.py) instead of counties
    places: str | None = None    # place list to use when it is not the species' own
    published: bool = True       # False: only in local drafts (season_forecast.py live --drafts)

    @property
    def event(self):
        return pc.catalog.get(self.key, self.stage)

    @property
    def name(self) -> str:
        """Common name as written mid-sentence."""
        n = self.event.common_name
        return n if n.split()[0] in ("Morrow's", "Tatarian", "Amur") else n[0].lower() + n[1:]

    @property
    def model_sd_days(self) -> float:
        return float(self.event.extra["forecast_model_sd_days"])

    @property
    def counties_file(self) -> Path:
        return DATA / f"counties_{self.places or self.key}.csv"


GARLIC_MUSTARD = ForecastSpecies(
    key="garlic_mustard", slug="garlic-mustard", registry_taxon="tx:ALPE4",
    lat=(35.0, 47.0), lon=(-97.0, -66.0), axis=("03-01", "06-15"), key_dates=("04-15", "05-01", "05-15"),
    how_warmth="""Garlic mustard's earliest plants open their first flowers after about
 {threshold:,.0f}&nbsp;°F-days counted from {start}. Counting from {start} rather than
 1&nbsp;January matters: winter warmth in the South does not bring flowering forward, and with that start one
 threshold works from Tennessee to Quebec.""",
    how_good="""Tested on iNaturalist sightings at 31 places from Tennessee to Quebec over 2017–2025
 (120 place-years), forecasts made 11–36 days ahead missed the first-flowering date by 5–6 days on average (about 4 days at the Canadian sites). Fitted on some
 regions and tested on others, the threshold missed by about 5 days, so it carries over to places without
 observations. The "8 years in 10" ranges held the actual date about 8 times in 10.""",
    limits="""The threshold was fitted between about 35° and 47°N east of the Plains; counties outside
 that are left grey, and the West is not covered.""",
    manage="""<p>Garlic mustard is best cut or pulled before its flowers open, so no seed is set. In {county}, aim to finish cutting by <b>{p10}</b>: in 9 years of 10 the earliest plants have not flowered by then.</p>
<p>After that, pull flowering plants and bag them, since cut stems can still ripen seed. The dates move as this season's weather comes in, so check back weekly.</p>""",
)

MORROWS_HONEYSUCKLE = ForecastSpecies(
    key="morrows_honeysuckle", slug="morrows-honeysuckle", registry_taxon="tx:LOMO2",
    lat=(38.9, 45.6), lon=(-95.0, -66.0), axis=("04-01", "06-30"), key_dates=("05-01", "05-15", "06-01"),
    how_warmth="""Morrow's honeysuckle opens its first flowers after about
 {threshold:,.0f}&nbsp;°F-days counted from {start}, usually 5 to 13 days after garlic mustard in the same county.""",
    how_good="""Tested on iNaturalist photos at 34 places from Washington, DC to Montréal over 2018–2025
 (126 place-years), forecasts made between mid-March and mid-April missed the first-flowering date by about 6 days, against
 7 days for simply using each place's usual date. The gain comes in unusual springs (7.5 days against 9.7 when flowering
 was more than 5 days off its usual date); in ordinary springs the usual date does better.
 Many of the photos were marked as flowering by an image classifier, not by a person. The "8 years in 10"
 ranges held the actual date at least 8 times in 10.""",
    limits="""The threshold was fitted between about 39° and 45.5°N, from Minneapolis to the Atlantic; counties
 outside that are left grey. Morrow's honeysuckle crosses freely with Tatarian honeysuckle, and the hybrid (Bell's
 honeysuckle) is hard to tell apart, so some of the photos behind this forecast are probably hybrids.""",
    manage="""<p>Flowering is a good time to find and map bush honeysuckles: the paired white-to-yellow flowers stand out. In {county}, plan scouting from around <b>{median}</b>. Red berries follow, and birds spread the seed, so shrubs removed before the fruit ripens add no new seed.</p>
<p>The Wisconsin DNR lists digging or pulling small plants, and cut-stump or basal-bark herbicide for larger ones. Its foliar treatment is for early spring, before native plants leaf out, so it comes earlier than the flowering dates shown here. Follow the product label and local rules.</p>""",
)

ST_JOHNS_WORT = ForecastSpecies(
    key="st_johns_wort", slug="st-johns-wort", registry_taxon="tx:HYPE", stage="flowering_onset_west",
    lat=(42.0, 51.5), lon=(-125.5, -121.5), axis=("04-15", "08-31"), key_dates=("05-15", "06-01", "06-15"),
    area="Northwest coast", coverage="at places in western Oregon, western Washington and coastal British Columbia where it grows",
    points=True,
    how_warmth="""Common St. John's wort opens its first flowers after about
 {threshold:,.0f}&nbsp;°F-days counted from {start}.""",
    how_good="""Tested on spring 2026, which the model had not seen: at 20 places from western Oregon to coastal British
 Columbia, forecasts made on 15&nbsp;April missed the first-flowering date by 7.6 days, against 10.4 for each place's
 usual date. That was a warm, early spring. In 2018–2025 the model missed by about 8 days here, no real improvement on
 the usual date, so expect it to help most in unusual years. The "8 years in 10" ranges held the actual date more than
 8 times in 10 in both tests. Most of the photos were marked as flowering by an image classifier, not by a person.""",
    limits="""Dots are places where people have photographed the plant in flower, not a range map: it grows in many places
 with no dot. California, the inland Northwest and the Rockies are left out because the model has not proved reliable
 enough there. Steep mountain places where our weather sources disagree are left out too. Dates are for the elevation
 shown; higher ground nearby flowers later.""",
    manage="""<p>St. John's wort is toxic to livestock. Around {county}, expect the first flowers from about <b>{median}</b>, and plan control before seed sets: plants pulled or cut after that can still spread seed.</p>
<p>King County's noxious weed program (Washington) says pulling works for new or small patches but must be repeated, and pulled plants should be bagged because they can reroot. Mowing does not kill established plants, though regular mowing can prevent seed set. Leaf-feeding beetles are an established biological control in some areas; ask your county weed board.</p>""",
)

TATARIAN_HONEYSUCKLE = ForecastSpecies(
    key="tatarian_honeysuckle", slug="tatarian-honeysuckle", registry_taxon="tx:LOTA",
    lat=(39.7, 46.9), lon=(-95.0, -66.0), axis=("04-01", "06-30"), key_dates=("05-01", "05-15", "06-01"),
    how_warmth="""Tatarian honeysuckle opens its first flowers after about
 {threshold:,.0f}&nbsp;°F-days counted from {start}, almost the same as its close relative Morrow's honeysuckle.""",
    how_good="""Tested on spring 2026, which the model had not seen: at 21 cities, forecasts made on 15&nbsp;April missed the
 first-flowering date by 3.5 days, against 9.9 for each place's usual date. That was a warm, early spring,
 when a forecast has the most to offer. In 2018–2025, at 23 places (77 place-years), forecasts missed by
 about 5.5 days against 7.4. Many of the photos were marked as flowering by an image
 classifier, not by a person. The "8 years in 10" ranges held the actual date about 8 times in 10 or better.""",
    limits="""The threshold was fitted between about 40° and 47°N, from Minneapolis to the Atlantic; counties outside that are
 left grey. Tatarian honeysuckle crosses freely with Morrow's honeysuckle, and the hybrid (Bell's honeysuckle) is hard to tell
 apart, so some of the photos behind this forecast are probably hybrids.""",
    manage="""<p>Flowering is a good time to find and map bush honeysuckles: look for paired pink to white flowers along the stems. In {county}, plan scouting from around <b>{median}</b>. Red to orange berries follow, and birds spread the seed, so shrubs removed before the fruit ripens add no new seed.</p>
<p>The Wisconsin DNR lists digging or pulling small plants, and cut-stump or basal-bark herbicide for larger ones. Its foliar treatment is for early spring, before native plants leaf out, so it comes earlier than the flowering dates shown here. Follow the product label and local rules.</p>""",
)

AMUR_HONEYSUCKLE = ForecastSpecies(
    key="amur_honeysuckle", slug="amur-honeysuckle", registry_taxon="tx:LOMA6",
    lat=(35.0, 42.8), lon=(-96.5, -66.0), axis=("03-01", "06-15"), key_dates=("04-15", "05-01", "05-15"),
    how_warmth="""Amur honeysuckle opens its first flowers after about
 {threshold:,.0f}&nbsp;°F-days counted from {start}. It flowers later than Tatarian and Morrow's honeysuckles in the same place.""",
    how_good="""Tested on spring 2026, which the model had not seen: at 36 cities, forecasts made on 1&nbsp;April missed the
 first-flowering date by 6.2 days, against 16.6 for each place's usual date. That was a warm, early spring,
 when a forecast has the most to offer. Those forecasts used an earlier threshold; with all of 2026's weather, the current one
 missed the same cities by 6.2 days against 6.4 for the earlier one. In 2017–2025, at 16 places (41 place-years), forecasts missed by
 about 5.5 days against 7.8. On a separate set of records from marked plants (Nature's Notebook) it did no better than the usual date. Many of the photos were marked as flowering by an image
 classifier, not by a person. The "8 years in 10" ranges held the actual date about 8 times in 10 or better.""",
    limits="""The model was tested from about 35° to 42.8°N, as far west as Omaha and Topeka; counties outside that are left grey,
 including most of Wisconsin, where Amur honeysuckle does grow but there were too few flowering photos to test. North of Ann Arbor
 the evidence is from 2026 only.""",
    manage="""<p>Flowering is a good time to find and map bush honeysuckles: look for paired white flowers that fade to yellow. In {county}, plan scouting from around <b>{median}</b>. Red berries follow, so shrubs removed before the fruit ripens add no new seed.</p>
<p>The Wisconsin DNR lists hand-pulling or digging seedlings and small plants, removing the whole root system and following up for several years, and cut-stump or basal-bark herbicide for larger shrubs. Follow the product label and local rules.</p>""",
)

AUTUMN_OLIVE = ForecastSpecies(
    key="autumn_olive", slug="autumn-olive", registry_taxon="tx:ELUM",
    lat=(35.0, 44.8), lon=(-92.5, -66.0), axis=("03-01", "06-15"), key_dates=("04-15", "05-01", "05-15"),
    how_warmth="""Autumn olive opens its first flowers after about
 {threshold:,.0f}&nbsp;°F-days counted from {start}.""",
    how_good="""Tested on spring 2026, which the model had not seen: at 38 cities, forecasts made on 1&nbsp;April missed the
 first-flowering date by 6.6 days, against 14.9 for each place's usual date. That was a warm, early spring,
 when a forecast has the most to offer. In 2018–2025 there was less to go on (10 places, 30
 place-years): forecasts missed by about 6 days against 8. Many of the photos were marked as flowering by an image
 classifier, not by a person. The "8 years in 10" ranges held the actual date about 8 times in 10 or better.""",
    limits="""The threshold was fitted between about 35.5° and 42.5°N. North of that, up to Traverse City, Michigan, the evidence is
 from 2026 only, at 9 cities. Counties farther north, or west of Iowa City, are left grey.""",
    manage="""<p>Flowering is a good time to find autumn olive: look for clusters of small, fragrant, creamy-white to pale yellow flowers against silvery leaves. In {county}, plan scouting from around <b>{median}</b>. Birds spread the fruit that follows, so shrubs removed before it ripens add no new seed.</p>
<p>The Wisconsin DNR lists pulling seedlings. It advises against cutting, mowing or burning alone, because plants resprout unless the cut is followed by herbicide; it lists foliar treatment during the active growing season, and cut-stump, girdling or basal-bark treatment. Follow the product label and local rules.</p>""",
)

YELLOW_FLAG_IRIS = ForecastSpecies(
    key="yellow_flag_iris", slug="yellow-flag-iris", registry_taxon="tx:IRPS",
    lat=(35.0, 46.9), lon=(-95.0, -66.0), axis=("03-15", "06-30"), key_dates=("05-01", "05-15", "06-01"),
    how_warmth="""Yellow flag iris opens its first flowers after about
 {threshold:,.0f}&nbsp;°F-days counted from {start}.""",
    how_good="""Tested on spring 2026, which the model had not seen: at 39 cities, forecasts made on 15&nbsp;April missed the
 first-flowering date by 4.9 days, against 6.9 for each place's usual date. That was a warm, early spring,
 when a forecast has the most to offer. Those forecasts used a threshold about a day different from the current one.
 In 2017–2025, at 42 places (181 place-years), forecasts missed by about 5.4 days against 6.1. It runs about a week early in the Southeast. Many of the photos were marked as flowering by an image
 classifier, not by a person. The "8 years in 10" ranges held the actual date about 8 times in 10 or better.""",
    limits="""The threshold was fitted between about 35° and 46.5°N, from Minneapolis to the Atlantic; counties outside that are
 left grey. Garden plants are photographed too, and they may flower at slightly different times from wild ones.""",
    manage="""<p>Flowering is the time to find yellow flag iris: out of flower it is easily confused with the native blue flag iris. In {county}, plan shoreline surveys from around <b>{median}</b>.</p>
<p>The Wisconsin DNR says small patches can be dug out, taking all of the rhizomes and disposing of them in a landfill or by burning. Take care when pulling: the sap irritates some people's skin. Cutting the seed heads may slow its spread. Herbicides must be approved for use near water, and may need a permit.</p>""",
)

# The same model with California and the inland Northwest, held back after the 2026 test (VALIDATION.md)
ST_JOHNS_WORT_WEST = replace(
    ST_JOHNS_WORT, slug="st-johns-wort-west", places="st_johns_wort_west", published=False,
    lat=(34.0, 51.5), lon=(-125.5, -114.0), area="Draft: California and the Northwest",
    limits="""Draft, not published. On spring 2026 the ranges held only about half of the dates in California, and there were
 too few places in the inland Northwest to judge.""")

ALL_SPECIES = (GARLIC_MUSTARD, AUTUMN_OLIVE, AMUR_HONEYSUCKLE, MORROWS_HONEYSUCKLE, TATARIAN_HONEYSUCKLE,
               YELLOW_FLAG_IRIS, ST_JOHNS_WORT, ST_JOHNS_WORT_WEST)  # the first one is also published as latest.*
SPECIES = tuple(s for s in ALL_SPECIES if s.published)
BY_KEY = {s.key: s for s in SPECIES}
