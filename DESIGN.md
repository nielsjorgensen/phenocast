# phenocast — design notes

*Working name. Draft started 2026-12-19.*

## What this is

An open-source Python engine for **degree-day phenology forecasting**: given daily
temperatures (observed, forecast, and historical), predict when a biological event
happens — an insect emerges, eggs hatch, a plant flowers.

The repository has three parts:

- **The engine** (`src/phenocast`): degree-day methods, season accumulation, event
  detection and ensemble date projection, for a single point or a whole grid.
- **A public forecast** (`examples/`, GitHub Pages): when garlic mustard first flowers in
  each county and census division of eastern North America, updated daily.
- **Exports:** calibrated thresholds and county dates as JSON bundles with every input and
  its hash, for loading into other databases.

The engine must be good on its own: someone who only wants accurate degree-days in
xarray should reach for it.

## Why it's needed (gap summary)

- **pyPhenology** (the only real Python phenology-model library) has had no commits since mid-2023.
- **USA-NPN Pheno Forecasts** cover ~25 phenophases of ~15 species, look 6 days ahead,
  and are described as "in development"; the hemlock woolly adelgid map is not being
  updated for 2026. Thresholds are published, but there is no reusable engine for them.
- Every source uses a different degree-day method (simple average, single/double triangle,
  single/double sine), base, upper cutoff, units and start date. Getting these exactly right
  is fiddly and is where errors creep in, so it is worth packaging once.
- Existing tools show *today's* status or a 6-day look-ahead. Very few give a
  **calibrated date range weeks ahead** ("lanternfly hatch: 6–18 May, most likely 11 May").

## Core concepts

```
daily Tmin/Tmax ──► degree_days(method, base, upper) ──► daily DD
daily DD ──► accumulate(season start) ──► cumulative DD
cumulative DD ──► first_crossing(threshold) ──► event date
observed-to-date + historical years ──► project(threshold) ──► date distribution
```

### Degree-day methods

All methods share one idea. For a within-day temperature profile `T(t)`, degree-days with
lower threshold `L` and **horizontal** upper cutoff `U` are

    DD = mean_t[ clip(T(t), L, U) − L ] = A(L) − A(U),   where A(x) = mean_t[ max(T(t) − x, 0) ]

so each method only has to define `A(x)` for its assumed profile:

| Method | Profile | Used by NPN for |
|---|---|---|
| `simple` | constant at the daily mean | winter moth, HWA, apple maggot, … |
| `single_triangle` | linear rise Tmin→Tmax→Tmin | EAB, spotted lanternfly, Japanese beetle (DDRP) |
| `double_triangle` | as above, second half uses next day's Tmin | — |
| `single_sine` | sine between Tmin and Tmax | common in UC IPM models |
| `double_sine` | sine, second half uses next day's Tmin | Asian longhorned beetle, spongy moth, lilac borer |

Vertical and intermediate cutoffs are not supported yet (horizontal is what the NPN
models use); add them if a catalogued model needs them.

### Units

Temperatures and thresholds must share units. Every catalogue entry records its unit
(`F` or `C`); the engine converts input data to the entry's unit rather than converting
thresholds, so published numbers stay exactly as published.

### Seasons

A season starts on a month-day (usually 1 Jan; some models use 1 Mar or 10 Dec). A
season is labelled by the calendar year that holds most of it: starts before 1 July use
their start year (1 Mar 2025 → season 2025), later starts the following year
(10 Dec 2025 → season 2026).

### Projection (the differentiator)

To project an event date beyond the weather forecast, take the accumulation so far
(observations + forecast), then complete the season with **each past year's** remaining
daily degree-days (an analogue ensemble). Each completion gives one possible event date;
together they give a distribution → median date, 10–90 % range, and
P(event by date). Later: weight analogue years by seasonal outlooks, and calibrate the
spread against observed hindcasts.

## Design principles

1. **xarray-native, point-or-grid.** The same call works on a 1-D time series and on a
   `(time, y, x)` cube. NumPy arrays work too.
2. **Low memory.** Everything operates along `time` and is dask-chunk-friendly, so a
   continental grid can stream on modest hardware (8 GB of RAM).
3. **Provenance is data.** Every threshold carries its citation, method, base, cutoff,
   units and start date. No anonymous magic numbers.
4. **No servers required.** Forecast products are files (COG/Zarr/PMTiles) built by a
   scheduled job; the API is serverless and scales to zero.
5. **Validated.** Each method is tested against numerical integration; each catalogue
   entry gets hindcast checks against observations (NPN, iNaturalist) where possible.

## Package layout

```
src/phenocast/
  degree_days.py   # methods + unit conversion
  season.py        # season labelling, accumulation, threshold crossing
  project.py       # analogue-ensemble projection, status
  catalog.py       # load/query species thresholds
  validate.py      # observed onsets, skill vs calendar baseline, threshold fitting
  data/species.yaml  # 14 species, 21 events, from USA-NPN (read 2026-12-19)
  sources/
    openmeteo.py   # point time series (archive + forecast)
    inaturalist.py # daily observation counts by life stage / flowering (cached, rate-limited)
    npn.py         # Nature's Notebook individual phenometrics -> quality-filtered site onsets
    daymet.py      # 1 km daily Tmin/Tmax for a point, 1980 to last year (no key)
                   # openmeteo.py also: batched many-point requests, season_to_date()
tests/             # 121 tests
examples/
  hindcast_2026.py # project 2026 events from 1 Apr / 15 Apr / 1 May, compare to actual
  validate_inat.py # validate published NPN insect thresholds (see VALIDATION.md)
  calibrate_plants.py # fit invasive-plant thresholds from iNaturalist + Nature's Notebook
  range_fit.py        # range-wide garlic mustard: single vs latitude vs regional, start/base scan
  export_range_bundles.py   # range-wide threshold + US county dates as registry bundles (run_tag "range")
  species_fit.py            # range-wide fits (43 species and stages so far): start/base scan, acceptance test, forecast spread
  export_species_bundles.py # accepted species: threshold + county-date bundles (run_tag "species-<key>")
  export_canada_county_dates.py # Ontario and Quebec census-division dates for every range threshold (run_tag "<tag>-canada")
  export_registry_bundle.py # thresholds + hashed inputs as JSON for the registry
  daymet_consistency.py     # do Open-Meteo-fitted thresholds hold on Daymet?
  west_data.py, west_fit.py # western sightings with elevations, and thresholds fitted to them; west_page.py is the local map
  build_west_points.py     # places for the western forecast -> data/counties_st_johns_wort.csv, map_shapes_west.json
  broad_dates.py            # wide typical dates for species too imprecise to forecast (registry only)
  west_dates.py             # the same for western species, dated where each has been seen in a county, not at its centre (registry only)
  county_dates.py           # typical county dates for calibrated thresholds
  spring_2027.py            # what was fixed before spring 2027: scoring places and the ten models waiting for a test
  score_season.py           # scores a season's published forecasts; score_page.py turns that into a page
  archive_forecast.py       # adds each day's published dates to the forecast-archive branch, for scoring later
  season_forecast.py        # live daily county forecasts, one weather fetch shared by all species
  forecast_species.py       # species in the public forecast: model, tested area, page text
  county_page.py            # the front page: every species for one county, in flowering order
  forecast_page.py          # the public page (map, county card, timeline, method), self-contained HTML
  build_map_shapes.py       # one-off: Census county outlines -> data/map_shapes.json (needs [maps] extra)
  build_counties.py         # one-off: counties in the fitted span + registry records -> data/
  data/counties_garlic_mustard.csv  # 1,586 US counties + 104 ON/QC census divisions, recorded flag, first year
  data/counties_morrows_honeysuckle.csv  # 781 US counties + 56 ON/QC census divisions
  canada_divisions.py       # reads Statistics Canada census divisions (ON, QC) for the build scripts
  data/harmonize_ratios_2025_mar-jun.csv  # Open-Meteo/Daymet degree-day ratio per county, Mar-Jun 2025, one column per species
  data/map_shapes.json      # simplified county/division + state/province outlines, Albers equal-area (536 KB)
scripts/
  daily_forecast.sh          # the daily run
  com.phenocast.daily-forecast.plist  # launchd template (not installed)
.github/workflows/daily-forecast.yml  # scheduled run + GitHub Pages
```

## Roadmap

**Phase 0 — engine core (done 2026-12-19)**
- [x] Degree-day methods with horizontal cutoff, tested against numerical integration
- [x] Season accumulation and first crossing (pandas + xarray, points and grids)
- [x] Analogue-ensemble projection for a point
- [x] Seed catalogue from USA-NPN Pheno Forecast thresholds
- [x] Open-Meteo point source; end-to-end hindcast example

First hindcast (projection vs. the model's own 2026 date; *not* yet a test of the
thresholds against real observations):

| Event | As of 1 Apr | As of 15 Apr | As of 1 May | 2026 date |
|---|---|---|---|---|
| Spotted lanternfly hatch, Philadelphia | 7 May (29 Apr–13 May) | 1 May (26 Apr–5 May) | 29 Apr | 29 Apr — earliest since at least 2001 |
| Emerald ash borer emergence, Ann Arbor | 8 Jun (1–16 Jun) | 5 Jun (30 May–11 Jun) | 4 Jun (28 May–11 Jun) | 4 Jun |

**Phase 1 — grids**
- Gridded sources: PRISM / Daymet (history), NOAA NBM or GFS (forecast), via
  cloud-hosted Zarr/COG so nothing large is downloaded
- Projection over grids with dask; write COG/Zarr outputs
- Compare against NPN's published Pheno Forecast rasters

**Phase 2 — validation** (first pass done 2026-12-19, see [VALIDATION.md](VALIDATION.md))
- [x] iNaturalist onsets; skill vs a hindsight-optimal calendar date and the WIFDN calendar
- [x] Threshold fitting for invasive plants from two independent sources; garlic mustard
      flowering agrees across sources (756 vs 864 °F-days at base 32 °F)
- [x] Leave-one-year-out scoring; 21 Upper Midwest sites; Nature's Notebook as a second source
- [x] Range-wide garlic mustard (2026-12-19): counting degree-days from 1 March instead of
      1 January removes a strong latitude trend; one threshold (647 °F-days, base 32 °F)
      transfers across regions from Tennessee to Quebec with ~5 days' error
- [x] Live forecast moved to the 1 March model and extended to 1,586 eastern counties (2026-12-19)
- [x] Ontario and Quebec: 104 Statistics Canada census divisions added (2026-12-19)
- [x] Ontario and Quebec county dates for every range-wide threshold (2026-12-20)
- [x] Morrow's honeysuckle in the live forecast (2026-12-21)
- [x] Tatarian and Amur honeysuckle, autumn olive and yellow flag iris in the live forecast, after a test on spring 2026 (2026-12-21)
- [x] St. John's wort on the Northwest coast, the first western forecast (2026-12-21)
- [x] County page as the site's front page (2026-12-21)
- [ ] Score the 2027 season from the daily record (forecast-archive branch, from 2026-12-21); rules, places and classifiers are fixed (docs/SCORE_2027_PROTOCOL.md), and photos are listed from 1 September 2027
- [ ] The rest of the West: California and the inland Northwest are a local draft, to be tested again on spring 2027
- [ ] Soil-temperature model for Japanese beetle; "first reported" thresholds
- [x] Calibrate ensemble spread: ±4-day model error added to the analogue ensemble
      (10–90 % ranges then hold 78–92 % of observed dates at 10–40 days' lead)

**Phase 3 — exports and the live forecast**
- **Exports (done 2026-12-19):** phenocast stays independent of any database. It writes a
  JSON bundle (`examples/export_registry_bundle.py`; format `phenocast-threshold-bundle/1`)
  with each threshold, its scores and every input file with its request and SHA-256, and
  a `phenocast-county-dates/1` bundle of typical county dates (`examples/county_dates.py`,
  `examples/export_range_bundles.py`). A separate, private invasive-plant registry loads
  both with its own tools.
  Season forecasts per county (done 2026-12-19, `examples/season_forecast.py`): this
  season's Open-Meteo weather + analogue years from Daymet rescaled to Open-Meteo, with
  model error; writes CSV and a self-contained HTML dot map. **Live mode (done
  2026-12-19):** `season_forecast.py live` / `scripts/daily_forecast.sh` adds the 16-day
  forecast, batches all counties into a few requests per endpoint
  (`openmeteo.season_to_date`), caches the season's archive so daily runs fetch only new
  days, and keeps every run's inputs. Runs daily with GitHub Actions and publishes to
  GitHub Pages; a launchd template is included for running it locally.
- Expand the catalogue beyond USA-NPN (extension services, DDRP/uspest.org, literature,
  fitted plant thresholds with a `calibrated` confidence level)

Related resource: the WIFDN Wisconsin Invasive Species Calendar (monthly, statewide,
life stage + detectability), used as a benchmark. phenocast does not model detectability
yet; a "when to survey" window would complement "when to treat".

**Phase 4 — more public forecasts**
- Non-pest events (fireflies, blooms, emergences) using the same engine
- Static map front end over precomputed tiles

## Open questions

- **Licence:** the code is Apache-2.0.
- **Data terms:** Open-Meteo's free API is for non-commercial use, which covers the public
  forecast; other uses need an Open-Meteo plan or raw NOAA/ECMWF open data.
- **Threshold quality:** some NPN thresholds rest on personal communications
  (e.g. HWA eggs); flag a confidence level per entry.
