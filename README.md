# phenocast

Degree-day phenology forecasting for points and grids, built on xarray.

phenocast predicts when insects emerge, eggs hatch and plants flower from daily
temperatures, and keeps every threshold's method, base temperature and citation alongside
the number.

**Live example:** a daily forecast of when seven invasive plants open their first flowers.
Pick your county to see them in the order they will flower, with what to do about each.
Garlic mustard, autumn olive, yellow flag iris and three bush honeysuckles (Amur, Morrow's and
Tatarian) are mapped across eastern North America, and common St. John's wort on the Northwest
coast: **https://nielsjorgensen.github.io/phenocast/**

> Early development. [DESIGN.md](DESIGN.md) describes the design and roadmap;
> [VALIDATION.md](VALIDATION.md) compares the models with real sightings.

## Quick example

```python
import phenocast as pc
from phenocast.sources import openmeteo

event = pc.catalog.get("spotted_lanternfly", "egg_hatch")   # threshold, method, base, source…
wx = openmeteo.fetch_history(39.95, -75.17, "2001-01-01", "2026-12-10", units="F")
dd = event.degree_days(wx.tmin, wx.tmax, units="F").to_series()

pc.event_dates(dd, event.threshold, event.start)          # hatch date in every year

# Standing on 15 April 2026: when will hatch happen?
current = dd["2026-01-01":"2026-04-15"]
history = dd[:"2025-12-31"]
print(pc.project_event(current, history, event.threshold).summary())
# Season 2026, as of 15 Apr 2026: 247 of 364 DD. Projected 01 May (10–90%: 26 Apr – 05 May) …
```

The same functions work on xarray grids (`(time, y, x)`, dask-friendly) to produce maps.

## What's inside

- **Degree-day methods:** simple average, single and double triangle, single and double
  sine, with horizontal upper cutoffs; tested against numerical integration.
- **Seasons and events:** accumulation from any start date, first-crossing dates for a
  point or a whole grid.
- **Projections:** this season's weather so far, then each past year in turn, giving a
  median date, a range and probabilities; a model-error term keeps the ranges honest.
- **Threshold catalogue:** published USA-NPN pest thresholds, plus thresholds fitted by
  phenocast from observations. Each carries a confidence level: `published`, `extension`,
  `calibrated` (fitted here; see VALIDATION.md), `personal_communication` or `unverified`.
- **Data sources:** Open-Meteo (history and forecasts), Daymet (1 km history), iNaturalist
  observations, and USA-NPN Nature's Notebook.
- **Validation tools:** onsets from observations, leave-one-year-out and
  leave-one-region-out scoring, and threshold fitting.

## The garlic mustard forecast

Garlic mustard's earliest plants open their first flowers after about 647 °F-days (base
32 °F), counted from 1 March. That threshold was fitted on iNaturalist sightings at 31
places from Tennessee to Quebec. Forecasts made 11–36 days ahead miss by 5–6 days on
average, and the threshold carries over to regions it was not fitted on. Counting from
1 March rather than 1 January turned out to matter: winter warmth in the South does not
bring flowering forward. VALIDATION.md has the details.

The forecast covers 1,586 US counties and 104 Ontario and Quebec census divisions, about
35–47°N and east of 97°W. Places outside that span are shown grey rather than guessed.

Each run combines:
1. this season's observed weather and the 16-day forecast (Open-Meteo), converted to
   Daymet's scale because the threshold was fitted on Daymet;
2. each spring from 2001 to 2024 (Daymet) to finish the season;
3. a ±4.5-day model error, so "8 years in 10" ranges hold about 8 outcomes in 10.

Before 1 March it is an outlook from past springs.

## The Morrow's honeysuckle forecast

This works the same way, with its own threshold: about 440 °F-days (base 41 °F) counted from
1 February, fitted at 34 places from Washington, DC to Montréal. It covers 781 US counties and
56 Ontario and Quebec census divisions, about 39–45.5°N and east of 95°W, with a ±4-day model
error. Forecasts made from mid-March to mid-April miss by about 6 days, against 7 for each
place's usual date; the gain comes in unusually early or late springs.

## Tatarian and Amur honeysuckle, autumn olive and yellow flag iris

These four joined after a test on spring 2026, which their models had not seen. Forecasts made
about four weeks ahead missed by 3.5 days (Tatarian), 6.2 (Amur), 6.6 (autumn olive) and 4.9
(iris), against 7 to 17 days for each place's usual date. That spring was unusually warm, which
flatters forecasts: over 2017–2025 they missed by 5.5–6.3 days against 7.4–7.7. Field bindweed
and poison hemlock failed the same test and are not included. VALIDATION.md has the details.

## The St. John's wort forecast

The first western forecast covers 52 places on the Northwest coast (western Oregon, western
Washington and coastal British Columbia) where the plant has been photographed in flower. It maps
places rather than counties because a western county's centre can sit far above where plants grow.
The threshold is about 1,675 °F-days (base 35 °F) counted from 1 March, with a ±8-day model error.
On spring 2026, which it had not seen, forecasts made on 15 April missed by 7.6 days against 10.4
for each place's usual date; in 2018–2025 it was no real improvement on the usual date.
California and the inland Northwest are held back: see VALIDATION.md.

`examples/forecast_species.py` lists the species in the forecast, with the area each was
tested in and the text on its page.

## Honeysuckle and spring wildflowers

Amur honeysuckle leafed out before nearby red and sugar maples in all 32 same-spring comparisons (12
places, a median of 26 days ahead, 95 % interval 11 to 37), while woodland wildflowers are in bloom. The
[study page](https://nielsjorgensen.github.io/phenocast/honeysuckle-wildflowers.html) shows what that means
for eight wildflowers, city by city, and what the data can't show. `examples/mismatch_data.py`,
`mismatch_leaf_model.py` and `mismatch_study.py` reproduce it; see [VALIDATION.md](VALIDATION.md).

## When cheatgrass dries out

Dry cheatgrass is wildfire fuel. From 7,073 openly licensed iNaturalist photos sorted into green, purple
and straw stages, the [cheatgrass page](https://nielsjorgensen.github.io/phenocast/cheatgrass-drying.html)
maps the typical date the grass is mostly dry at 13 western places with at least two years of photos.
These are typical dates, not a forecast: see [VALIDATION.md](VALIDATION.md). `examples/cheatgrass_dates.py`
and `cheatgrass_page.py` reproduce it.

## Keeping score

Each day's forecast is added to the
[`forecast-archive`](https://github.com/nielsjorgensen/phenocast/tree/forecast-archive) branch
(`examples/archive_forecast.py`), so the 2027 season can be scored against what people actually
photograph, using the dates as they were published at the time. The rules, places and photo classifiers for that
were fixed on 28 December 2026: see [docs/SCORE_2027_PROTOCOL.md](docs/SCORE_2027_PROTOCOL.md) and `examples/score_season.py`.

## Running the forecast yourself

```bash
scripts/daily_forecast.sh
```

This writes `examples/output/live/<date>/` (tables, pages and the season's weather) and, in
`examples/output/live/`, `index.html` (the county page) plus one self-contained page per species.

The first run downloads Daymet history for every place, which takes about 30 minutes.
Later runs use the cache and request only new days plus the forecast: about 35 batched
requests (50 places each) to each Open-Meteo endpoint.

To run it daily:
- **GitHub Actions:** `.github/workflows/daily-forecast.yml` runs at 11:30 UTC and
  publishes the pages with GitHub Pages. In a fork, set Pages to deploy from
  "GitHub Actions".
- **macOS launchd:** `scripts/com.phenocast.daily-forecast.plist` is a template; the
  comments in the file explain how to install it.

`examples/export_registry_bundle.py` and `examples/export_range_bundles.py` export
calibrated thresholds and county dates as JSON bundles, with every input file and its
SHA-256, for loading into other databases. `examples/export_canada_county_dates.py` writes
the same county dates for Ontario and Quebec census divisions.

## Development

```bash
uv venv --python 3.12 .venv
uv pip install -e ".[dev]"
.venv/bin/python -m pytest
```

The `maps` extra (`pyshp`, `shapely`, `pyproj`) is needed only to rebuild the map
outlines and county lists in `examples/`.

## Data and credits

- **Weather:** [Open-Meteo.com](https://open-meteo.com) (CC BY 4.0; the free API is for
  non-commercial use) and Daymet V4 R1 (Thornton et al. 2022, ORNL DAAC,
  [doi:10.3334/ORNLDAAC/2129](https://doi.org/10.3334/ORNLDAAC/2129)).
- **Observations:** [iNaturalist](https://www.inaturalist.org) and the
  [USA National Phenology Network](https://www.usanpn.org) (Nature's Notebook).
- **Thresholds:** USA-NPN Pheno Forecasts and the sources cited in
  `src/phenocast/data/species.yaml`.
- **Boundaries:** U.S. Census Bureau (public domain) and Statistics Canada (Open Government
  Licence – Canada).

## Licence

Apache-2.0. See [LICENSE](LICENSE).
