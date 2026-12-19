# phenocast

Degree-day phenology forecasting for points and grids, built on xarray.

Predict when insects emerge, eggs hatch and plants flower from daily temperatures,
with every published threshold, method and citation kept alongside the numbers.

> Early development. See [DESIGN.md](DESIGN.md) for the plan and [VALIDATION.md](VALIDATION.md) for how the models compare with real sightings.

```python
import phenocast as pc
from phenocast.sources import openmeteo

event = pc.catalog.get("spotted_lanternfly", "egg_hatch")   # threshold, method, base, source…
wx = openmeteo.fetch_history(39.95, -75.17, "2001-01-01", "2026-12-10", units="F")
dd = event.degree_days(wx.tmin, wx.tmax, units="F").to_series()

pc.event_dates(dd, event.threshold, event.start)          # hatch date in every year

# Standing on 15 Apr 2026: when will hatch happen?
current = dd["2026-01-01":"2026-04-15"]
history = dd[:"2025-12-31"]
print(pc.project_event(current, history, event.threshold).summary())
# Season 2026, as of 15 Apr 2026: 247 of 364 DD. Projected 01 May (10–90%: 26 Apr – 05 May) …
```

The same functions work on xarray grids (`(time, y, x)`, dask-friendly) to produce maps.

Thresholds carry a confidence level: `published` (from the literature or USA-NPN),
`extension`, `calibrated` (fitted by phenocast from observations, see
[VALIDATION.md](VALIDATION.md)), `personal_communication` or `unverified`.
`examples/export_registry_bundle.py` exports calibrated thresholds with their inputs and
hashes for other systems.

## Daily county forecast

`scripts/daily_forecast.sh` forecasts garlic mustard first flowering for every county in
its eastern range where the range-wide threshold applies (1,586 US counties in 32 states and
104 Ontario and Quebec census divisions, about 35–47°N east of 97°W; counted from 1 March)
and writes
`examples/output/live/<date>/` plus `examples/output/live/latest.html`: one self-contained
page with a headline and status tiles, a county map (counties outside the fitted area shown
grey, not guessed), a county card with the date range, chances by key dates and a note for
land managers, a season timeline, how it works, and a table view. Each run uses this season's observed weather (Open-Meteo archive to 6 days ago,
the forecast endpoint's recent days after that) and the 16-day forecast, converted to
Daymet's scale (the threshold was fitted on Daymet), then each of 2001–2024 from Daymet for
the rest of the season, with a ±4.5-day model error. Before 1 March it is an outlook from
past springs.

The season's archive is cached, so a daily run requests only new days plus the forecast:
about seven batched requests per endpoint. The first run of a season, or a run on a new
machine, downloads the whole history (Daymet: about 5 minutes).

To schedule it:
- **GitHub Actions** (`.github/workflows/daily-forecast.yml`): runs at 11:30 UTC and publishes
  `latest.html` with GitHub Pages. It does nothing until the project is on GitHub with Pages
  set to "GitHub Actions".
- **This Mac** (`scripts/com.phenocast.daily-forecast.plist`): a launchd template, not installed;
  the file says how.

## Development

```bash
uv venv --python 3.12 .venv
uv pip install -e ".[dev]"
.venv/bin/python -m pytest
.venv/bin/python examples/hindcast_2026.py
```

Data in the examples: weather from Open-Meteo.com (CC BY 4.0; free API is non-commercial); observations from iNaturalist.
