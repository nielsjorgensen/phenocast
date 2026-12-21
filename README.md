# Forecast archive

The dates phenocast published each day, kept so each season can be scored against what people
actually photograph. Written by the `record` job of the daily-forecast workflow; see
`examples/archive_forecast.py` on the main branch.

- `<season>/<species>/<date>.csv.gz`: place id (`geoid`), degree-days so far, and the 10th, 25th, 50th,
  75th and 90th percentile dates of first flowering. A file is written only on days when something
  changed, so the forecast for a day is the latest file on or before it.
- `<season>/runs.csv`: one line per species and day, with the model settings and code version.

Place ids are US county FIPS codes, "CA" plus the census division for Ontario and Quebec, and "P..."
for single places (`examples/data/counties_<species>.csv` on the main branch).

Weather: Open-Meteo.com (CC BY 4.0) and Daymet V4 R1, ORNL DAAC (doi:10.3334/ORNLDAAC/2129).
