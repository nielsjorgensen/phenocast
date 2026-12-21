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
        return n[0].lower() + n[1:] if self.key in ("garlic_mustard", "st_johns_wort") else n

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
    how_good="""Tested on spring 2026, which the model had not seen: at 21 places from western Oregon to coastal British
 Columbia, forecasts made on 15&nbsp;April missed the first-flowering date by 7.4 days, against 10.2 for each place's
 usual date. That was a warm, early spring. In 2018–2025 the model missed by about 8 days here, no real improvement on
 the usual date, so expect it to help most in unusual years. The "8 years in 10" ranges held the actual date more than
 8 times in 10 in both tests. Most of the photos were marked as flowering by an image classifier, not by a person.""",
    limits="""Dots are places where people have photographed the plant in flower, not a range map: it grows in many places
 with no dot. California, the inland Northwest and the Rockies are left out because the model has not proved reliable
 enough there. Dates are for the elevation shown; higher ground nearby flowers later.""",
    manage="""<p>St. John's wort is toxic to livestock. Around {county}, expect the first flowers from about <b>{median}</b>, and plan control before seed sets: plants pulled or cut after that can still spread seed.</p>
<p>King County's noxious weed program (Washington) says pulling works for new or small patches but must be repeated, and pulled plants should be bagged because they can reroot. Mowing does not kill established plants, though regular mowing can prevent seed set. Leaf-feeding beetles are an established biological control in some areas; ask your county weed board.</p>""",
)

# The same model with California and the inland Northwest, held back after the 2026 test (VALIDATION.md)
ST_JOHNS_WORT_WEST = replace(
    ST_JOHNS_WORT, slug="st-johns-wort-west", places="st_johns_wort_west", published=False,
    lat=(34.0, 51.5), lon=(-125.5, -114.0), area="Draft: California and the Northwest",
    limits="""Draft, not published. On spring 2026 the ranges held only about half of the dates in California, and there were
 too few places in the inland Northwest to judge.""")

ALL_SPECIES = (GARLIC_MUSTARD, MORROWS_HONEYSUCKLE, ST_JOHNS_WORT, ST_JOHNS_WORT_WEST)  # the first one is the site's front page
SPECIES = tuple(s for s in ALL_SPECIES if s.published)
BY_KEY = {s.key: s for s in SPECIES}
