# Validation against observations (updated 2026-12-19)

Reproduce:

```bash
.venv/bin/python examples/validate_inat.py          # insects: published USA-NPN thresholds
cd examples && ../.venv/bin/python calibrate_plants.py   # plants: thresholds fitted from data
```

Tables are written to `examples/output/` (not committed); raw API responses are cached in
`examples/output/cache/`.

## Method

**Observed onsets** come from two independent sources:

- **iNaturalist** — photos annotated with the stage (nymph, adult, larva, flowers,
  fruits) within 40 km (insects) or 50 km (plants) of a city. The onset is the date by
  which **5 %** of that year's annotated photos had been taken (up to a stage-specific end
  date). Site-years need ≥ 10 photos (5 for emerald ash borer). Plants use research-grade
  and needs-ID photos; insects research grade only.
- **USA-NPN Nature's Notebook** (plants) — volunteers revisit marked plants and record each
  phenophase yes/no. The onset is a plant's first "yes", **kept only if a "no" was recorded
  at most 14 days before**, so the date is known to within two weeks; median across plants
  per site, sites pooled to 0.25° weather cells.

**Model.** Daily Tmin/Tmax from Open-Meteo (reanalysis) at each site, accumulated from
1 January. Insects use the catalogue's published method, base, cutoff and threshold.
Plants are *fitted*: simple-average degree-days, base scanned 20–52 °F, threshold = mean
degree-days on the observed onset dates.

**Scoring is leave-one-year-out:** to predict a year, the threshold (plants) and the
benchmarks are rebuilt without *any* site from that year, so no year borrows its own
weather signal from neighbouring sites.

**Benchmarks.**
- *Calendar*: the mean onset day of the other years. This is the best any fixed date could
  do on these data, chosen with hindsight, so it is a demanding baseline.
- *WIFDN*: the Wisconsin First Detector Network's Invasive Species Calendar, read as "the
  stage begins on the 15th of the first month it is listed" (Wisconsin sites only), plus
  how often the onset falls in a listed month. WIFDN is a statewide "when to look" guide,
  so the point comparison tests it outside its design.

**Scores.** RMSE in days; bias (model − observed; negative = model early); *r* between
predicted and observed day of year (does the model know which years and places are early?);
and, for insects, a *debiased* RMSE that removes the model's average offset, separating a
threshold-definition gap from timing skill.

## Insects — published USA-NPN thresholds

| Event | Site-years | Bias | RMSE | Debiased RMSE | *r* | Calendar RMSE | Verdict |
|---|---|---|---|---|---|---|---|
| Spotted lanternfly, egg hatch (PA, NY) | 31 | −4.7 d | 8.9 d | 7.7 d | 0.70 | 11.1 d | **Beats calendar** |
| Japanese beetle, adult emergence | 25 | −5.5 d | 8.6 d | 6.9 d | 0.57 | 6.2 d | Does not beat calendar |
| Spongy moth, caterpillar emergence | 24 | −11.6 d | 15.1 d | 10.1 d | 0.63 | 13.3 d | Timing beats calendar; constant offset |
| Emerald ash borer, adult emergence | 1 | — | — | — | — | — | Too few iNaturalist records |

Wisconsin sites, spongy moth (13 site-years): phenocast RMSE **15.2 d** vs WIFDN **36.3 d**;
the onset fell in a WIFDN caterpillar month in **85 %** of site-years.

- All models run early against the 5 % photo date: NPN thresholds target the *first*
  hatch or emergence, and tiny first instars are photographed later. A "first reported"
  threshold per species would close that gap.
- Japanese beetle larvae develop in soil; air degree-days are a weak driver. Next: soil
  temperature.

## Plants — thresholds fitted from observations

Upper Midwest (WI, MN, IL, MI, IA, IN, OH), 2017–2026. Taxon ids from the
invasive-plant-registry (a separate, private project). Thresholds are shown at a **common 32 °F base** so the sources can
be compared (see "Base temperature" below).

| Stage | Data | Site-years (seasons) | Threshold @ 32 °F | LOYO RMSE | Calendar RMSE | *r* |
|---|---|---|---|---|---|---|
| **Garlic mustard, flowering** | iNaturalist | 38 (10) | 756 °F-days | **6.4 d** | 8.4 d | 0.86 |
| | Nature's Notebook | 20 (9) | 864 °F-days | **7.0 d** | 11.7 d | 0.88 |
| | combined | 58 (10) | 793 °F-days | **7.2 d** | 10.3 d | 0.84 |
| **Wild parsnip, flowering** | Nature's Notebook | 18 (3) | 2241 °F-days | 11.9 d | 19.8 d | 0.64 |
| **Canada thistle, flowering** | iNaturalist | 11 (5) | 2044 °F-days | **6.3 d** | 7.8 d | 0.65 |
| | Nature's Notebook | 10 (6) | 2429 °F-days | 11.2 d | 8.8 d | 0.05 |
| **Purple loosestrife, flowering** | iNaturalist | 24 (8) | 2963 °F-days | 9.8 d | 10.7 d | 0.40 |
| Garlic mustard, fruiting | Nature's Notebook | 11 (7) | 1199 °F-days | 12.6 d | 12.9 d | 0.45 |
| Spotted knapweed, flowering | both | 3 (—) | — | — | — | — |

### What this shows

1. **Garlic mustard flowering is solid.** Two independent datasets, collected in
   completely different ways, give thresholds within 15 % of each other (756 vs 864 °F-days
   at base 32 °F), both track which years and places flower early (*r* ≈ 0.87), and both
   beat a hindsight-optimal fixed date out of sample. Nature's Notebook onsets run about
   **4.6 days later** than iNaturalist's: a median marked plant versus the earliest 5 % of
   a regional population. Pick the one that matches the decision (first flowers to act
   before, vs. typical plant).
   In Wisconsin, the combined model's error is **4.0 days** against **13.8 days** for a
   mid-April reading of the WIFDN calendar, whose April–May months contained every onset.
2. **Wild parsnip and Canada thistle look promising but thin.** Parsnip beats the calendar
   by a wide margin but spans only 3 seasons. Thistle works on iNaturalist; its Nature's
   Notebook data show no skill (*r* = 0.05) with 10 site-years — too few to tell whether
   that is the data or the model.
3. **Purple loosestrife: little skill.** Summer flowering after months of accumulation is
   dominated by noise; base temperature is entirely unconstrained (20–52 °F).
4. **Fruiting does not work yet — and the sources disagree about what "fruits" means.**
   Combining them for garlic mustard gave a 46-day offset. The likely cause (not yet
   checked photo by photo): iNaturalist's "fruits or seeds" annotation also covers last
   year's dry seed stalks photographed in spring, while Nature's Notebook "Fruits" means
   this year's fruit. Fruiting needs "ripe fruits" from Nature's
   Notebook or a later window on iNaturalist.
5. **Combined fits need care.** Mixing sources inflates the calendar baseline (sources
   differ in level), which flatters the model; compare within a source.

### Base temperature

Dates alone barely constrain the base. For most stages every base from 20 °F up to the
low 30s scores within half a day, and the best fit often sits at the bottom of the scan.
Thresholds are therefore reported at a fixed 32 °F base, with the plausible-base range
kept in `calibration_plants_summary.csv`. A threshold is meaningless without its base.

### Applying the thresholds with a different weather product

County dates use Daymet (1 km), while the thresholds were fitted on Open-Meteo reanalysis.
At the fitting sites (2017–2025, `examples/daymet_consistency.py`):

| Threshold | Daymet ÷ Open-Meteo degree-days at onset | RMSE, Open-Meteo | RMSE, Daymet | Date shift (Daymet − Open-Meteo) |
|---|---|---|---|---|
| Earliest plants (iNaturalist cities) | 1.10 | 6.6 d | 7.0 d | −4.0 d |
| Typical plant (Nature's Notebook cells) | 1.02 | 6.6 d | 7.3 d | −1.4 d |

Daymet runs warmer at the city sites (probably urban heat that a 1 km grid resolves and
reanalysis smooths away). The biases have opposite signs and errors grow by under a day, so
the thresholds are applied to Daymet without correction. County interior points are mostly
rural, so county dates may run slightly later than what is seen in town.

## Season forecasts — how good are they ahead of time?

`examples/season_forecast.py skill`: at the iNaturalist cities, every garlic mustard
first-flowering onset of 2017–2026 (38 site-years) was forecast from 15 March, 1 April and
15 April of its own year: that year's Open-Meteo weather up to the date, then each of
2001–2025 (Daymet, rescaled to Open-Meteo at the site using other years) for the rest.

| Forecast made | Days before flowering (median) | RMSE | Climatology-only RMSE | In 10–90 % range, no model error | with ±4 d model error |
|---|---|---|---|---|---|
| 15 Mar | 40 | 5.4 d | 7.7 d | 79 % | 92 % |
| 1 Apr | 23 | 5.8 d | 7.7 d | 58 % | 87 % |
| 15 Apr | 10 | 6.0 d | 7.6 d | 38 % | 78 % |

- Forecasts beat climatology at every lead, but the error does not shrink below ~6 days as
  the date nears: that floor is the threshold model's own error, not the weather.
- The past-years ensemble alone spreads only for unknown weather, so its ranges were far too
  narrow close to the event (38 % coverage). Adding a ±4-day model error to every member
  (`Projection.with_model_error`) brings coverage to 78–92 %. The 4 days was chosen on these
  same 38 site-years, so coverage on new years may be a little lower.

County check, 15 April 2026 (`season_forecast.py counties 2026-04-15`): Cook County, IL had
already crossed the threshold on 13 April (range 8–18 April); flowers were first photographed
in Chicago on 19 April. Milwaukee County was forecast for 26 April (20 April – 2 May); first
photographed 25 April. 2026 ran 12.5 days ahead of the 2001–2025 county medians; the earliest
counties (27 March, west-central Illinois) are earlier than any onset the threshold was fitted
on (6 April), so treat them as extrapolation in time.

## Range-wide garlic mustard (2026-12-19)

`examples/range_fit.py`: 55 metro areas from Tennessee to Quebec plus five western sites (31 had
enough iNaturalist flowering photos to use),
grouped into seven regions; Nature's Notebook nationally (US only). Weather: Daymet V4,
2017–2025, at each site. Simple degree-days. Scored leave-one-year-out (LOYO) and
leave-one-region-out (LORO, the test of whether a threshold transfers to a region it never
saw), against each site's own mean onset day in its other years (the *local calendar*,
a strong benchmark that needs years of local observations).

**Counting from 1 January, one threshold does not hold across the range.** Degree-days at
onset fall steadily with latitude (iNaturalist: about 1,050 °F-days in the Southeast, 940 in
the Ohio Valley, 780 in the Upper Midwest, 716 in Canada; r = −0.72), and a single threshold
does worse than the local calendar.

**Counting from 1 March removes the latitude trend.** A scan of start date (1 Jan, 1 Feb,
1 Mar) and base (32–50 °F) on iNaturalist, West excluded:

| Count from | Base | Threshold | Latitude r | LOYO | LORO |
|---|---|---|---|---|---|
| 1 Jan | 32 °F | 873 °F-days | −0.72 | 7.6 d | 8.0 d |
| 1 Feb | 32 °F | 777 | −0.48 | 5.4 d | 5.3 d |
| **1 Mar** | **32 °F** | **647** | **+0.22** | **5.4 d** | **5.0 d** |
| 1 Mar | 35 °F | 514 | +0.06 | 5.7 d | 5.2 d |

Higher bases are worse at every start date. Winter warmth before March in the South evidently
does not advance flowering (dormancy or day length still hold the plants back).

By region, base 32 °F from 1 March (iNaturalist, 120 site-years; Nature's Notebook,
46 site-years):

| Region | iNat n | 1 Jan LOYO | 1 Mar LOYO | 1 Mar LORO | Local calendar | NN n | NN 1 Jan | NN 1 Mar | NN local calendar |
|---|---|---|---|---|---|---|---|---|---|
| Canada | 18 | 8.6 | **3.7** | 3.3 | 6.0 | — | — | — | — |
| Northeast | 45 | 6.8 | **4.7** | 4.2 | 4.9 | 15 | 9.2 | 7.9 | 8.0 |
| Ohio Valley | 28 | 6.5 | 6.8 | 6.3 | 6.8 | 11 | 6.5 | 7.6 | 9.3 |
| Southeast | 10 | 10.0 | **5.8** | 5.5 | 5.3 | 9 | 11.8 | 6.3 | 7.2 |
| Upper Midwest | 16 | 8.7 | **5.9** | 5.5 | 8.7 | 8 | 11.7 | 6.4 | 10.4 |
| Plains | 3 | 5.2 | 6.0 | 5.9 | 10.0 | 3 | 8.5 | 5.2 | 3.7 |
| **All** | 120 | 7.6 | **5.4** | **5.0** | 6.3 | 46 | 9.7 | **7.1** | 8.4 |

- **Independent confirmation.** The 1 March start was chosen on iNaturalist. On Nature's
  Notebook it also removes most of the latitude trend (r −0.53 → −0.14) and cuts the error
  from 9.7 to 7.1 days, below the local calendar's 8.4. Its threshold is higher (807 vs 647):
  a typical marked plant, not the earliest in a population, as before.
- **It transfers.** Leaving out a whole region changes the error by under half a day, so one
  threshold can be applied to regions without observations, which the local calendar cannot.
- **Not yet covered:** the West (2 site-years in Colorado, Utah, Oregon, Washington; its
  mild maritime and mountain climates gave much higher totals) and the Plains (3 site-years).
- **Caveats:** the start date and base were chosen on these data (21 combinations), so the
  iNaturalist scores are mildly optimistic; thresholds are on Daymet weather; Nature's Notebook
  onsets were restricted to January–July after autumn re-flowering records slipped in.

**Forecasting ahead with the 1 March model** (`range_fit.forecast_skill`, Daymet throughout;
threshold refitted without the year forecast; the rest of the season from 2001–2024):

| Forecast made | Forecasts | Days ahead (median) | RMSE | 10–90 % range holds the date, by model error added |
|---|---|---|---|---|
| 15 Mar | 120 | 36 | 6.3 d | 0 d: 63 % · 4 d: 75 % · 5 d: 83 % |
| 1 Apr | 108 | 21 | 5.6 d | 0 d: 59 % · 4 d: 76 % · 5 d: 86 % |
| 15 Apr | 76 | 11 | 5.3 d | 0 d: 39 % · 4 d: 79 % · 5 d: 84 % |

The live forecast uses ±4.5 days (about 80 % coverage overall).

**In use since 2026-12-19:** the live forecast runs this model for 1,586 counties in 32
states (about 35–47°N east of 97°W), with this season's Open-Meteo weather converted to
Daymet's scale by a per-county ratio (March–June 2025).

## More species, range-wide (2026-12-19)

`examples/species_fit.py` repeats the garlic mustard method for 20 widely regulated invasive
plants: iNaturalist flowering onsets at the eastern range-wide sites (2017–2025), Daymet
weather, and a scan of **start date** (1 Jan, 1 Feb, 1 Mar, 1 Apr) × base (32–50 °F) for one
threshold per species. A species is accepted with ≥ 30 site-years over ≥ 5 seasons, a
leave-one-year-out (LOYO) error below the local calendar's, and a leave-one-region-out (LORO)
error within 1.5 days of LOYO. Forecast spread (±d) is set so 10–90 % ranges hold about 80 %
of outcomes for forecasts made on 15 March, 1 April and 15 April (for summer flowerers that is
50–80 days ahead).

| Species | Site-years (seasons) | Count from, base | Threshold (°F-days) | LOYO (d) | LORO (d) | Local calendar (d) | Latitude r | Nature's Notebook LOYO vs calendar (d) | Forecast RMSE (spread) | Use |
|---|---|---|---|---|---|---|---|---|---|---|
| Amur honeysuckle | 41 (9) | 1 Jan, 35 °F | 1,155 | 4.9 | 5.0 | 7.7 | -0.13 | 18 vs 17 | 5.8 d (±5) | **in catalogue** |
| Autumn olive | 30 (8) | 1 Feb, 35 °F | 835 | 4.8 | 4.7 | 7.7 | -0.05 | — | 6.2 d (±5) | **in catalogue** |
| Dame's rocket | 109 (8) | 1 Mar, 32 °F | 1,108 | 6.5 | 6.6 | 8.9 | +0.01 | — | 6.7 d (±4) | **in catalogue** |
| Multiflora rose | 77 (8) | 1 Feb, 47 °F | 521 | 12.2 | 12.2 | 14.8 | -0.07 | 21 vs 10 | 5.9 d (±3) | too imprecise (>10 d) |
| Yellow flag iris | 20 (7) | 1 Mar, 32 °F | 1,336 | 3.6 | 3.7 | 5.2 | +0.02 | — | — | needs more data (<30 site-years) |
| Japanese honeysuckle | 23 (8) | 1 Feb, 41 °F | 1,062 | 9.2 | 11.0 | 10.5 | +0.24 | 36 vs 30 | — | needs more data (<30 site-years) |
| Canada thistle | 40 (8) | 1 Apr, 38 °F | 1,370 | 6.6 | 6.5 | 9.5 | +0.06 | 25 vs 11 | 7.6 d (±7) | **in catalogue** |
| Crown vetch | 79 (9) | 1 Apr, 38 °F | 1,144 | 7.3 | 7.2 | 10.0 | +0.16 | — | 8.1 d (±6) | **in catalogue** |
| Spotted knapweed | 33 (8) | 1 Apr, 38 °F | 1,968 | 13.4 | 13.0 | 16.8 | -0.04 | — | 13.9 d (±7) | too imprecise (>10 d) |
| Purple loosestrife | 105 (9) | 1 Apr, 32 °F | 2,747 | 12.1 | 13.3 | 10.5 | -0.33 | — | — | no better than the calendar |
| Common tansy | 25 (7) | 1 Apr, 50 °F | 1,121 | 10.4 | 11.9 | 9.7 | -0.01 | — | — | needs more data (<30 site-years) |

Too few flowering-annotated photos (site-years at ≥ 10 photos): Callery pear (13), Tatarian honeysuckle (3), Japanese barberry (6), Oriental bittersweet (9), Leafy spurge (0), Tree of heaven (1), Wild parsnip (14), Musk thistle (4), Common teasel (5).

- **Five species are usable:** Amur honeysuckle and autumn olive (about 5 days), dame's rocket and
  Canada thistle (about 6.5), crown vetch (7.3). All beat each site's own calendar by 2.5–3 days
  and transfer between regions with no loss.
- **The best start date differs by species and follows flowering time:** early spring shrubs
  count from January or February, garlic mustard and dame's rocket from March, summer flowerers
  (Canada thistle, crown vetch) from April. One fixed start would not have worked.
- **Nature's Notebook does not confirm these fits.** Where it has enough data (Amur honeysuckle,
  multiflora rose, Canada thistle, Japanese honeysuckle), its onsets vary so much from year to year
  at the same site that even the local calendar misses by 10–30 days, and the model does no
  better. Unlike garlic mustard, these species have no independent confirmation yet.
- **Rejected or held back:** purple loosestrife, common tansy and Japanese honeysuckle do no better
  than the calendar (late-summer flowering is probably governed by day length more than warmth);
  multiflora rose and spotted knapweed beat the calendar but miss by 12–13 days, too imprecise to
  use; yellow flag iris looks excellent (3.6 days) but has only 20 site-years.

## Caveats

- Sample sizes are small (10–58 site-years); several stages span few seasons.
- Observer effort varies over the season and grew strongly over 2017–2026.
- Weather is reanalysis at one point per site; urban heat islands are under-represented.
- Nature's Notebook sites pooled to 0.25° cells; iNaturalist circles overlap state lines.

## Next steps

1. ~~Promote garlic mustard flowering~~ — done 2026-12-19: catalogue entries
   `garlic_mustard/flowering_onset_population` (756 °F-days) and `…/flowering_onset_typical`
   (864 °F-days), `calibrated`, base 32 °F; loaded into the invasive-plant-registry as draft
   `computed` claims. Note the iNaturalist fit's best bases are 20–30 °F; at 32 °F its
   leave-one-year-out error is 7.3 d (vs 6.4 d at the best base, 8.4 d for a fixed date).
2. Garlic mustard fruiting from Nature's Notebook "Ripe fruits"; iNaturalist fruit window
   restricted to after flowering.
3. More data for parsnip, thistle, knapweed: whole-state iNaturalist queries binned to a
   grid, and Nature's Notebook nationwide with a latitude term.
4. Insects: soil temperature for Japanese beetle; "first reported" thresholds.
