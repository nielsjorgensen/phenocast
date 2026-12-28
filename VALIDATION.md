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
| Amur honeysuckle | 41 (9) | 1 Jan, 35 °F | 1,155 | 4.9 | 5.0 | 7.7 | -0.13 | 18 vs 17 | 5.8 d (±5) | **in catalogue**; unchanged by the stray rule (2026-12-22) |
| Autumn olive | 30 (8) | 1 Feb, 35 °F | 835 | 4.8 | 4.7 | 7.7 | -0.05 | — | 6.2 d (±5) | **in catalogue** |
| Dame's rocket | 109 (8) | 1 Mar, 32 °F | 1,108 | 6.5 | 6.6 | 8.9 | +0.01 | — | 6.7 d (±4) | **in catalogue**, re-fitted 2026-12-22 |
| Multiflora rose | 77 (8) | 1 Feb, 47 °F | 521 | 12.2 | 12.2 | 14.8 | -0.07 | 21 vs 10 | 5.9 d (±3) | too imprecise (>10 d); **in catalogue** since 2026-12-23, re-fitted with strays dropped |
| Yellow flag iris | 20 (7) | 1 Mar, 32 °F | 1,336 | 3.6 | 3.7 | 5.2 | +0.02 | — | — | needs more data (<30 site-years) |
| Japanese honeysuckle | 23 (8) | 1 Feb, 41 °F | 1,062 | 9.2 | 11.0 | 10.5 | +0.24 | 36 vs 30 | — | needs more data (<30 site-years) |
| Canada thistle | 40 (8) | 1 Apr, 38 °F | 1,370 | 6.6 | 6.5 | 9.5 | +0.06 | 25 vs 11 | 7.6 d (±7) | **in catalogue**; unchanged by the stray rule (2026-12-22) |
| Crown vetch | 79 (9) | 1 Apr, 38 °F | 1,144 | 7.3 | 7.2 | 10.0 | +0.16 | — | 8.1 d (±6) | **in catalogue**, re-fitted 2026-12-22 |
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

### Second batch (2026-12-19)

The next 20 regulated species were chosen by the number of flowering-annotated iNaturalist
photos in the eastern domain (2017–2025), from the 308 species regulated in at least four
states. They were fitted on a denser network of 111 sites (the 54 above plus 57 smaller eastern
cities spaced so 50 km circles barely overlap), the batch-1 species short of data were re-tried
on it, and two leaf-out stages were tried using the "breaking leaf buds" annotation. Acceptance
rules are unchanged. One rule was added: an onset in the first week of January is treated as
censored (plants already in flower on 1 January, as lesser celandine sometimes is in the
Carolinas) and dropped.

| Species | Site-years (seasons) | Count from, base | Threshold (°F-days) | LOYO (d) | LORO (d) | Local calendar (d) | Latitude r | Nature's Notebook LOYO vs calendar (d) | Forecast RMSE (spread) | Use |
|---|---|---|---|---|---|---|---|---|---|---|
| Lesser celandine | 196 (9) | 1 Jan, 32 °F | 474 | 11.8 | 11.9 | 12.6 | -0.36 | 22 vs 12 | 12.5 d (±7) | too imprecise (~10 d or more) |
| Coltsfoot | 68 (8) | 1 Feb, 32 °F | 200 | 9.5 | 10.3 | 10.5 | -0.40 | — | 10.2 d (±7) | too imprecise (~10 d or more) |
| Yellow rocket | 49 (8) | 1 Mar, 32 °F | 706 | 5.7 | 5.7 | 5.0 | -0.32 | — | — | no better than the calendar |
| Norway maple | 20 (9) | 1 Mar, 32 °F | 498 | 2.7 | 2.7 | 5.8 | -0.26 | 7 vs 11 | — | needs more data (<30 site-years) |
| Oxeye daisy | 59 (8) | 1 Apr, 32 °F | 1,188 | 10.3 | 10.4 | 10.4 | -0.20 | — | 11.4 d (±7) | too imprecise; no gain on calendar |
| Poison hemlock | 34 (6) | 1 Mar, 35 °F | 1,407 | 6.2 | 6.3 | 8.0 | +0.22 | — | 6.2 d (±5) | **in catalogue** |
| Glossy buckthorn | 19 (6) | 1 Jan, 44 °F | 535 | 7.1 | 8.1 | 12.5 | -0.37 | — | — | needs more data (<30 site-years) |
| Border privet | 33 (6) | 1 Feb, 35 °F | 1,697 | 4.7 | 4.7 | 6.5 | -0.17 | — | 5.8 d (±4) | **in catalogue** |
| Sulphur cinquefoil | 31 (7) | 1 Apr, 50 °F | 426 | 4.7 | 4.7 | 7.5 | +0.23 | — | 5.7 d (±3) | **in catalogue** |
| Common St. John's wort | 45 (8) | 1 Feb, 50 °F | 646 | 9.8 | 9.9 | 13.7 | -0.21 | — | 11.4 d (±7) | too imprecise (~10 d or more) |
| Pale swallow-wort | 60 (8) | 1 Apr, 41 °F | 662 | 5.2 | 6.4 | 6.7 | -0.28 | — | 6.4 d (±5) | **in catalogue** |
| Wild carrot | 147 (9) | 1 Apr, 32 °F | 2,472 | 12.9 | 13.0 | 12.2 | -0.09 | — | — | no better than the calendar |
| Butter-and-eggs | 51 (9) | 1 Jan, 44 °F | 1,341 | 14.7 | 14.5 | 19.0 | -0.07 | — | 14.9 d (±7) | too imprecise (~10 d or more) |
| Bull thistle | 39 (8) | 1 Mar, 32 °F | 3,010 | 20.4 | 21.2 | 23.8 | -0.27 | — | 21.4 d (±7) | too imprecise (~10 d or more) |
| Horsenettle | 55 (9) | 1 Mar, 35 °F | 2,102 | 7.6 | 7.6 | 8.5 | -0.03 | — | 8.4 d (±7) | **in catalogue**, re-fitted 2026-12-22 |
| Field bindweed | 58 (8) | 1 Apr, 38 °F | 1,045 | 6.8 | 6.8 | 9.9 | +0.03 | — | 7.8 d (±6) | **in catalogue**, re-fitted 2026-12-22 |
| Japanese knotweed | 19 (8) | 1 Jan, 38 °F | 4,027 | 16.5 | 32.2 | 9.3 | -0.01 | 20 vs 22 | — | needs more data; regions disagree (LORO 32 d) |
| Yellow flag iris | 22 (7) | 1 Mar, 32 °F | 1,349 | 3.8 | 4.2 | 5.1 | +0.06 | — | — | needs more data (<30 site-years) |
| Wild parsnip | 15 (6) | 1 Feb, 35 °F | 1,786 | 10.1 | 10.6 | 8.3 | +0.35 | 15 vs 24 | — | needs more data (<30 site-years) |

Too few annotated photos even on the dense network (site-years at ≥ 10 photos): Wild chervil (14), Morrow's honeysuckle (8), Orange hawkweed (12), Norway maple (leaf-out) (14), Common buckthorn (leaf-out) (2); and from batch 1, Callery pear (13), Tatarian honeysuckle (3), Japanese barberry (6), Oriental bittersweet (9), Leafy spurge (0), Tree of heaven (2), Musk thistle (7), Common teasel (5).

- **Six more species are usable:** border privet and sulphur cinquefoil (about 4.7 days),
  pale swallow-wort (5.2), poison hemlock (6.3), field bindweed (6.8) and horsenettle (7.6).
  All beat each site's own calendar, by 1–3 days. Pale swallow-wort loses about a day when a
  whole region is left out. Horsenettle is native to the southeast; it is included because it is
  regulated as a weed in 33 states. None can be checked against Nature's Notebook (too few or no
  records), so like batch 1 they have no independent confirmation yet.
- **The dense network barely helps the species short of data.** Yellow flag iris went from 20 to
  22 site-years and wild parsnip from 14 to 15 (now enough to fit, but no better than the calendar).
  Their photos are concentrated in a few metro areas; more sites in between add little.
- **Held back as too imprecise:** lesser celandine (11.8 d, the most-photographed species of all),
  coltsfoot (9.5 d), St. John's wort (9.8 d), oxeye daisy (10.3 d, no better than the calendar),
  butter-and-eggs (14.7 d) and bull thistle (20.4 d). Very early and very late flowerers fit worst,
  as in batch 1.
- **Near miss: Norway maple flowering.** Only 20 site-years, so it fails the size rule, but it
  misses by 2.7 days against a 5.8-day calendar, and Nature's Notebook (73 site-years) confirms it:
  7.1 days against 11.0 for the calendar, the only independent confirmation in either batch.
  It should be accepted once a few more seasons of photos accumulate. Glossy buckthorn is a
  weaker near miss (19 site-years, 7.1 days against 12.5).
- **Leaf-out does not work from iNaturalist yet:** "breaking leaf buds" photos are too sparse
  (Norway maple 14 site-years, common buckthorn 2). Nature's Notebook leaf-out data would be the
  better source for a leaf-out stage.

## Labelling untagged photos (pilot, 2026-12-20)

Several species fail above only because few photos carry a "Flowering" annotation, not because few
photos exist. Around Madison, for example, iNaturalist has 59–125 spring photos of Morrow's
honeysuckle a year, but only 2–11 tagged as flowering. The pilot
([examples/label_flowers](examples/label_flowers/README.md)) labelled the untagged photos of the four bush
honeysuckles within 50 km of Madison, Milwaukee and Chicago (2017–2025, 2,842 observations). It used
a logistic regression on OpenCLIP ViT-B/32 image embeddings, trained on 3,006 tagged photos from
outside a box around those cities.

**The classifier.** Scored on the 316 tagged photos inside the box (179 flowering), which it never saw: AUC 0.97;
at the cutoff chosen on the training data (precision ≥ 0.985 under latitude-band cross-validation, cutoff 0.72),
precision is 0.99 and recall 0.90. A zero-shot text prompt reaches precision 0.97 and recall 0.85. The errors are
flower buds and fresh spring leaves called flowering. A looser cutoff of 0.57 let two spring-leaf photos set
first-flowering dates in March and early May, which is why the cutoff favours precision.

**First-flowering dates agree with people's tags.** The model alone, ignoring people's tags, gave the same
date (0 days' difference) in all 3 site-years with at least 10 tagged flowering photos. Three is a small check.

**Usable site-years (≥ 10 flowering photos) at the three sites:**

| Species | Tags only | Tags + model labels |
|---|---|---|
| Morrow's honeysuckle | 2 | 18 |
| Tatarian honeysuckle | 1 | 17 |
| Amur honeysuckle | 0 | 6 (all Chicago) |
| Bell's honeysuckle | 0 | 0 |

**What it says about honeysuckle in Wisconsin:**

- **The Amur honeysuckle threshold holds this far north.** The fitted threshold was 1,155 °F-days from
  1 January at base 35 °F, with its northernmost fitted site at Ann Arbor. At Chicago, in six seasons that never entered the fit, it was late by
  4.2 days on average (RMSE 4.3). Amur is too rarely photographed in Madison and Milwaukee for a date,
  which fits it being less common there than the other bush honeysuckles.
- **Morrow's and Tatarian flower about three weeks before Amur.** They reach first flowering at about
  735 and 714 °F-days on the same basis, so the Amur model is 18–19 days late for them. Around Madison they are
  also the most photographed (Morrow's 514 and Tatarian 193 observations, Amur 130, 2017–2025), so they need their own thresholds.
- **A first fit on these three sites is promising but not yet acceptable.** Leave-one-year-out:
  Morrow's 4.3–5.1 days against 10.3 for each site's own calendar; Tatarian 2.4–3.0 days against 8.7.
  The WIFDN Wisconsin calendar lists one "bush honeysuckles" entry flowering in May–June; read as
  15 May, it misses by 12 days for both species, and by 5 days for Amur. This uses 17–18 site-years at only
  three sites, with the base picked in-sample and no leave-one-region-out test, so it fails the acceptance
  rules (≥ 30 site-years). Labelling the dense site network would test it properly.

## Labelling at scale (2026-12-20)

The pilot was extended to the dense 111-site network. It covered 16 species that had failed above for lack of
flowering-annotated photos, plus Bell's honeysuckle. Each species got its own classifier, trained on that species'
tagged photos from across the East (OpenCLIP ViT-B/32 embeddings and logistic regression;
[examples/label_flowers](examples/label_flowers/README.md)). The photos are **cross-fitted by region**: every listed photo
is labelled by a model trained without any tagged photos from its region. Precision and recall below are measured
the same way. A person's tag always overrides the classifier.

**Only openly licensed photos were used.** iNaturalist's open-data store (AWS Open Data) holds about three quarters of the
photos. The rest are served from `static.inaturalist.org`, which began holding each request for 20–30 seconds under bulk
fetching, so it was dropped. People's tags on those observations still count. Licence choice has no connection to
flowering date, so this thins the data without biasing it. In all, 133,910 photos were streamed through the model
and discarded; only the embeddings were kept. Partway through, the iNaturalist API stopped answering this
machine. The lists for wild parsnip, Japanese knotweed and Bell's honeysuckle are therefore still to come.

**Rules, set before each species was run:**

1. **Classifier.** The cutoff is the lowest that reaches precision ≥ 0.985 in other regions with recall ≥ 0.6. Failing that,
   precision ≥ 0.95 is accepted; failing that, the species is not labelled.
2. **Onsets.** First-flowering dates from the classifier alone are compared with dates from tags alone, in site-years with
   ≥ 10 tagged flowering photos. Tag-only dates are noisy themselves: with 10–19 photos the 5th percentile is close to the
   earliest one. So the RMSE is set against a baseline: the classifier's own photos subsampled to the size of the tag set.
   A species passes if its RMSE is at most 1.5× the baseline and its mean error is within ±3 days, over ≥ 5 site-years.
   With fewer site-years, the pooled figures over all species decide (75 site-years: mean error +0.6 d, RMSE 10.9 d
   against a 9.2 d baseline, pass).
3. **Fit.** The usual acceptance rules apply to the labelled onsets.

Rule 2 was amended after the first species, Callery pear, and before the other twelve were run. As first written,
it compared against a flat 5-day RMSE. Callery pear's disagreements cut both ways. In Richmond in February 2020, the
classifier's earliest photos are trees in full bloom that nobody tagged. In New York in March 2022, they are white flower
buds. Callery pear fails under either version.

| Species | Tagged photos (flowering) | Precision / recall, other regions | Site-years: tags → labelled | Classifier vs tags: n, mean error, RMSE (subsample RMSE), d | LOYO / LORO vs calendar (d) | Use |
|---|---|---|---|---|---|---|
| Callery pear | 1217 (805) | 0.99 / 0.95 | 13 → 178 | 13, -3.2, 6.8 (21.2) | 7.8 / 7.8 vs 10.8 | labels fail the onset check; Nature's Notebook 15.9 vs 6.0 d |
| Tatarian honeysuckle | 934 (565) | 0.99 / 0.61 | 3 → 77 | 2, +0.0, 0.0 (0.4) | 3.8 / 4.0 vs 7.4 | **in catalogue** (pooled check) |
| Japanese barberry | 2631 (683) | AUC 0.93; no usable cutoff | 6 → — | — | — | classifier not precise enough |
| Oriental bittersweet | 3143 (634) | AUC 0.89; no usable cutoff | 9 → — | — | — | classifier not precise enough |
| Leafy spurge | 11 (10) | — | 0 → — | — | — | too few tagged photos to train |
| Tree of heaven | 2845 (244) | AUC 0.89; no usable cutoff | 2 → — | — | — | classifier not precise enough |
| Musk thistle | 906 (628) | 0.99 / 0.82 | 7 → 112 | 6, +7.2, 13.2 (2.5) | 8.3 / 8.8 vs 9.7 | labels fail the onset check |
| Common teasel | 912 (491) | 0.95 / 0.83 | 5 → 95 | 5, +13.6, 36.4 (4.5) | 10.2 / 10.1 vs 10.9 | labels fail the onset check |
| Wild chervil | 725 (576) | 0.99 / 0.87 | 14 → 51 | 12, -1.2, 5.0 (1.8) | 5.8 / 6.3 vs 4.6 | labels fail the onset check |
| Morrow's honeysuckle | 1226 (620) | 0.99 / 0.83 | 8 → 126 | 7, +0.6, 1.1 (1.1) | 4.8 / 4.8 vs 7.0 | **in catalogue** |
| Orange hawkweed | 872 (816) | 0.99 / 0.94 | 12 → 144 | 11, +0.5, 4.1 (2.7) | 5.1 / 5.4 vs 5.4 | labels fail the onset check |
| Norway maple | 1703 (753) | AUC 0.95; no usable cutoff | 20 → — | — | — | classifier not precise enough |
| Glossy buckthorn | 4024 (819) | AUC 0.85; no usable cutoff | 19 → — | — | — | classifier not precise enough |
| Yellow flag iris | 1258 (1067) | 0.99 / 0.97 | 22 → 181 | 19, -1.1, 3.3 (3.3) | 6.7 / 6.8 vs 7.6 | **in catalogue** |

- **Three species are added: Morrow's honeysuckle, Tatarian honeysuckle and yellow flag iris.** The two bush
  honeysuckles fit almost the same threshold: 440 and 432 °F-days at base 41 °F from 1 February. They are among the
  best-fitting species in the catalogue, at 3.8–4.8 days against a 7.0–7.4-day calendar. Morrow's is also confirmed by
  Nature's Notebook: 8.0 days against 8.7 for its calendar over 27 site-years. Their fitted range now reaches 45.5° and
  46.8° N, so Wisconsin is covered. Dane County's median first flowering is 12–13 May, which matches the pilot. Yellow flag
  iris beats the calendar by under a day.
- **Small or greenish flowers defeat the classifier.** Japanese barberry, oriental bittersweet, tree of heaven, Norway
  maple and glossy buckthorn have no cutoff with usable precision. A larger image model or more than the first
  photo of each observation might help.
- **Good classifiers can still shift onsets.** Musk thistle and common teasel score 0.95–0.99 precision, yet their
  classifier-only first-flowering dates fall 7–14 days after the tagged ones, on average over 5–6 site-years. (Corrected
  2026-12-23: this page used to blame small early flowers. The gaps come from a few single photos; see "Next species
  from the registry" below.) Wild chervil and
  orange hawkweed are too noisy. Callery pear runs 3 days early, and a fit on its labels misses badly on Nature's Notebook
  (15.9 days against a 6.0-day calendar).

## Morrow's honeysuckle as a live forecast (2026-12-21)

Before publishing it, `range_fit.forecast_skill` was run on the 126 site-years at more forecast
dates (Daymet throughout; threshold refitted without the year forecast; rest of the season from
2001–2024):

| Forecast made | Forecasts | Days ahead (median) | RMSE | 10–90 % range holds the date: ±3 d | ±4 d | ±5 d |
|---|---|---|---|---|---|---|
| 15 Feb | 126 | 83 | 7.0 d | 85 % | 88 % | 90 % |
| 1 Mar | 126 | 68 | 6.8 d | 84 % | 87 % | 92 % |
| 15 Mar | 126 | 54 | 6.4 d | 86 % | 87 % | 90 % |
| 1 Apr | 126 | 38 | 6.4 d | 79 % | 82 % | 90 % |
| 15 Apr | 120 | 24 | 5.5 d | 75 % | 80 % | 89 % |
| 1 May | 84 | 12 | 4.7 d | 75 % | 87 % | 94 % |
| 10 May | 59 | 7 | 4.2 d | 75 % | 85 % | 90 % |

- **Model error raised from ±3 to ±4 days.** ±3 gave 80 % coverage over the three standard dates
  together, but only 71 % for forecasts within two weeks of flowering; ±4 gives 82 % there and at
  least 80 % at every date. It was chosen on these same site-years.
- **The gain over the calendar comes in unusual springs.** Over the 348 forecasts of 15 March to
  15 April with a local calendar to compare, the forecast missed by 6.2 days and the calendar by
  6.9. Where flowering was more than 5 days off the site's usual date (159 forecasts) it was 7.5
  against 9.7; elsewhere the calendar was better (3.0 against 4.7).
- **Area.** The page covers points between 38.9° and 45.6°N and east of 95°W. The westernmost test
  site is Minneapolis (93.3°W), so the Plains counties in the garlic mustard map are left grey.
- **Rehearsal on spring 2026.** The live script was run as of 3 February, 15 April and 4 May 2026 for
  291 Midwest counties, with real Open-Meteo weather (the actual next 15 days standing in for the
  forecast). Medians moved 16 days earlier from February to April as the warm spring arrived, then
  by about a day to May. The few tagged 2026 photos agree: first flowers near Ann Arbor on 25 April
  (forecast 25 April, range 20–30 April) and near Madison on 7 May (3 May, 28 April – 8 May).
- **Hybrids.** Morrow's crosses with Tatarian honeysuckle, and photos of the hybrid are easily
  taken for either parent. The two parents' thresholds are close (440 and 432 °F-days).

## Typical dates for species too imprecise to forecast (2026-12-21)

The acceptance rule above asks a threshold to beat each site's own usual date. That suits a
forecast, but it needs years of observations at the place, which most counties lack. For a
reference table the fair rival is something that also carries over to unobserved places, so
`examples/broad_dates.py` compares each held-back species with a straight line of flowering date
on latitude, both tested leave-one-region-out. A species gets *typical dates* if it has at least
20 site-years over 5 seasons, misses by at most 15 days, and is no more than half a day worse
than the latitude line. Figures as re-fitted on 2026-12-22 with early strays dropped (revised rule,
below); multiflora rose and St. John's wort improved most. Multiflora rose has been in the catalogue
since 2026-12-23, so `broad_dates.py` no longer lists it.

| Species | Site-years (seasons) | Threshold, unseen regions (d) | Latitude line, unseen regions (d) | Site's own usual date (d) | Observed onsets inside the range |
|---|---|---|---|---|---|
| Norway maple | 20 (9) | 2.7 | 10.0 | 5.8 | 90% |
| Moneywort (exception, see below; from labelled photos) | 53 (7) | 5.1 | 7.8 | 8.5 | 83% |
| Multiflora rose | 76 (8) | 5.2 | 6.4 | 7.0 | 87% |
| Chinaberry (Texas and the Southeast; from labelled photos) | 32 (9) | 5.4 | 10.7 | 10.0 | 72% |
| Yellow rocket | 49 (8) | 5.7 | 7.7 | 5.0 | 86% |
| Common St. John's wort | 45 (8) | 7.3 | 8.2 | 9.8 | 84% |
| Viper's bugloss (from labelled photos) | 134 (9) | 7.7 | 8.1 | 7.2 | 89% |
| Flowering rush (from labelled photos) | 58 (9) | 8.5 | 12.4 | 7.5 | 86% |
| Musk thistle (exception, see below) | 112 (9) | 8.8 | 8.9 | 9.7 | 85% |
| Oxeye daisy | 59 (8) | 9.9 | 13.7 | 8.7 | 85% |
| Japanese honeysuckle | 23 (8) | 10.3 | 20.3 | 10.5 | 87% |
| Lesser celandine | 196 (9) | 11.7 | 11.6 | 12.4 | 86% |
| Common tansy (caution, see below) | 25 (7) | 11.9 | 23.4 | 9.7 | 92% |
| Wild carrot | 147 (9) | 12.7 | 13.7 | 11.8 | 85% |
| Alligatorweed (the South and Texas; from labelled photos) | 49 (9) | 13.0 | 14.4 | 16.5 | 80% |
| Spotted knapweed | 33 (8) | 13.0 | 14.7 | 16.8 | 79% |
| Hoary alyssum (from labelled photos) | 122 (9) | 13.2 | 14.5 | 13.8 | 83% |
| Purple loosestrife | 105 (9) | 13.3 | 13.4 | 10.5 | 87% |
| Butter-and-eggs | 51 (9) | 14.5 | 17.9 | 19.0 | 84% |

- **The ranges carry the model's full error.** Each past year's date is spread by the leave-one-
  region-out error before taking the 10th and 90th percentiles. The last column is the share of
  observed onsets inside their site's range, on the same data the thresholds were fitted to.
- **They are not in the catalogue and not on the forecast page.** They say when a plant usually
  starts flowering, not how this year differs.
- **Not included:** coltsfoot (a latitude line does better) and bull thistle (misses by 17 days).
  Species whose photo labels gave skewed onsets, such as common teasel, are not
  considered. Musk thistle is the one exception, added by hand on 2026-12-23: it meets the numbers above and is
  under strict rules in 20 states, but its labels failed the onset check in both 2017–2025 and 2026.
- **Weak spots:** purple loosestrife and lesser celandine only match the latitude line. On Nature's
  Notebook plants, thresholds for multiflora rose, lesser celandine and Japanese honeysuckle did
  worse than the calendar (batch tables above).
- Japanese honeysuckle, common tansy and Norway maple rest on 20-25 site-years. For common tansy, 112 site-years from
  labelled photos (2026-12-23) show no advantage over a latitude line, so its dates now carry a caution.
- Viper's bugloss passes the catalogue rule but only ties with the calendar, so by choice it gets typical dates instead of a forecast entry.
- **Moneywort and chinaberry** were added on 2026-12-24. Both fit past years well enough for a forecast, but spring 2026 did not confirm either (sections below). Moneywort is a second exception made by hand: its photo labels failed
  the check of first-flowering dates because of one photo the model never used. Chinaberry's dates cover counties from Texas (east of 99° W) to the Carolinas, 29.4-35.8° N, although only six of its 32 site-years are outside Texas, and
  its ranges are somewhat too narrow: they held 72 % of past dates, where about 80 % is intended.
- **Alligatorweed** was added on 2026-12-26, marked low confidence. It meets the rule overall, but with a region left out of the fit it misses by 18 days in the southern Atlantic states and 17 in Texas and Oklahoma, against 10 on the Gulf coast.
  Its dates cover 925 counties east of 98° W, 28.5-36.9° N, with ranges of about five and a half weeks. Nine more counties in that area, six in northern Oklahoma and three in southern Texas, have no date because their weather has not been downloaded.
- The West has its own list, [at the end of the western section](#typical-dates-for-the-west-2026-12-24).

## The West, first attempt (2026-12-21)

`examples/west_data.py` and `examples/west_fit.py`: 24 plants under strict rules in at least four of
the eleven western states, with 200 or more flowering-tagged iNaturalist observations west of 104°W
(26,543 in all, 2017–2025, southwestern Canada included). A 50 km circle there can span thousands
of feet, so sites are built from the sightings themselves: within 50 km of a dense spot and within
200 m of its elevation. That gives 90 sites holding 73 % of the sightings.

| Species | Site-years (seasons) | Regions | LOYO (d) | LORO (d) | Leave-one-site-out (d) | Site's own usual date (d) | Latitude + elevation line, unseen regions (d) | Eastern threshold (d) | Result |
|---|---|---|---|---|---|---|---|---|---|
| Field bindweed | 75 (9) | 6 | 17.1 | 16.1 | 16.2 | 19.3 | 18.2 | 21.7 | too imprecise |
| Poison hemlock | 70 (8) | 5 | 20.2 | 19.9 | 20.1 | 25.9 | 32.6 | 23.5 | too imprecise |
| Spotted knapweed | 38 (7) | 3 | 13.7 | 14.3 | 14.0 | 13.7 | 28.9 | — | rejected |
| Oxeye daisy | 34 (9) | 2 | 12.4 | 15.2 | 12.4 | 12.7 | >50 | — | rejected |
| Scotch broom | 48 (9) | 1 | 15.8 | — | 16.1 | 19.7 | — | — | too imprecise |
| Canada thistle | 21 (7) | 3 | 9.0 | 9.0 | 9.2 | 13.1 | 14.4 | 12.2 | rejected |
| Common St. John's wort | 18 (6) | 3 | 10.4 | 12.4 | 10.0 | 19.1 | 37.8 | — | rejected |
| Yellow star-thistle | 24 (9) | 1 | 19.8 | — | 20.3 | 20.9 | — | — | rejected |
| Common tansy | 17 (7) | 2 | 13.5 | 16.1 | 12.8 | 9.4 | >50 | — | rejected |

Too few site-years to fit (10 sightings in a season): dalmatian toadflax (13), puncturevine (6), purple loosestrife (8), yellow flag iris (10), musk thistle (5), perennial pepperweed (7), butter-and-eggs (3), houndstongue (3), hoary alyssum (5), saltcedar (3), diffuse knapweed (4), rush skeletonweed (4), black henbane (5), sulphur cinquefoil (4), scotch thistle (2).

A dash means the test does not apply (one region only, or no eastern threshold); >50 means the line
fails outright when a region is left out.

- **No western species is accurate enough to forecast.** The best, Canada thistle, misses by 9 days
  on 21 site-years, short of the 30 required, and 20 of the 21 are in the Northwest.
- **Eastern thresholds do not carry over.** They miss by 12 to 23 days here, worse than thresholds
  fitted in the West for all three species that have both.
- **Weather does carry information.** For most species a western threshold beats the line on latitude
  and elevation in regions it has not seen, and often the site's own usual date.
- **Sightings per season are the limit.** Most site-years have 10–19 tagged sightings, so the first-
  flowering date rests on a single photo. With at least 15 a season, poison hemlock's error falls
  from 20 to 12 days. About ten times as many western photos have no flowering tag.
- **A rule was added after a first run.** Isolated winter records (dried heads tagged "flowers" in
  January) were being read as first flowering, giving errors of 30–40 days. Early sightings cut off
  from the season by more than three weeks are now dropped. A gentler version of the rule, and
  minimums of 15, 20 and 30 sightings, changed individual errors by several days but brought no
  species with 30 site-years below 10 days.
- **Not done:** no check against Nature's Notebook, and no western county dates. A county's centre
  point can sit far above the places where people and weeds are, so a western map needs its own
  weather points.

### With labelled photos (2026-12-21)

`examples/label_flowers/west_label.py` ran the image model over all 67,393 openly licensed western
photos of six species (2.76 GB streamed, none kept). Each classifier was tested on climate regions it
had not seen (yellow star-thistle in California by separate areas), with the eastern precision rule.
The acceptance rules were fixed before the labels were made.

| Species | Precision / recall | Site-years, tags → labels | Label dates against tag dates: site-years, mean difference, RMSE (from sample size alone) | LOYO / LORO (d) | Site's own usual date (d) | Latitude + elevation line (d) | Result |
|---|---|---|---|---|---|---|---|
| Spotted knapweed | 1.00 / 0.97 | 38 → 91 | 34, -0.3, 4.0 (3.7) agree | 13.1 / 13.1 | 13.7 | 15.2 | too imprecise |
| Scotch broom | 0.99 / 0.88 | 48 → 160 | 46, -0.0, 9.0 (10.0) agree | 20.1 / 20.4 | 20.0 | 29.3 | rejected |
| Canada thistle | 0.99 / 0.81 | 21 → 121 | 20, -4.0, 8.3 (5.1) disagree | 11.0 / 11.7 | 13.7 | 17.4 | too imprecise |
| Common St. John's wort | 0.99 / 0.90 | 18 → 150 | 18, -0.7, 8.6 (7.3) agree | 8.6 / 8.6 | 10.6 | 12.6 | accepted |
| Dalmatian toadflax | 0.99 / 0.92 | 13 → 117 | 14, -5.9, 17.3 (10.1) disagree | 13.1 / 13.2 | 15.6 | 14.5 | too imprecise |
| Yellow star-thistle | 0.99 / 0.93 | 24 → 85 | 23, -3.4, 10.5 (18.2) disagree | 26.9 / 30.4 | 30.5 | 31.5 | rejected |

- **St. John's wort is the first western species to pass:** 1,675 °F-days, base 35 °F, counted from
  1 March; 43 sites, 2018–2025. Leaving out a region or a site leaves the error at 8.6 days, it varies little
  with elevation, and it falls to 6.9 days where a season has 20 or more photos.
- **As a forecast** made between 15 March and 1 June it misses by 9.1 days (686 forecasts, threshold
  refitted without the year forecast), 8.0 days within two weeks of flowering. A ±8-day model error
  makes the 10–90 % ranges hold 80–83 % of dates at every forecast date.
- **Its gain is uneven.** Against the usual date it is large in California (9.0 days against 12.8) and
  the inland Northwest (10.1 against 16.9) and small on the Northwest coast (7.9 against 8.2). The
  Rockies have only 12 site-years, where predictions run 6–7 days late and the usual date does better.
- **More photos did not rescue the others.** Canada thistle and Dalmatian toadflax improve on the
  usual date but still miss by 11–13 days. Scotch broom does no better than the usual date and yellow
  star-thistle misses by almost four weeks, so plain warmth is probably the wrong model for them.
- **The agreement rule is harsh on yellow star-thistle:** its 3.4-day early shift is no more than
  would come from tags having fewer photos a season. It fails on accuracy anyway.
- Nothing here has been checked against Nature's Notebook.

### A draft St. John's wort forecast, and a check on 2026 (2026-12-21)

`examples/build_west_points.py` picks 117 places in California, the Northwest and southern British
Columbia (10–6,290 ft) from the plant's own flowering sightings, and the forecast maps those instead
of counties. It is marked unpublished in `forecast_species.py`; `season_forecast.py live --drafts`
builds it locally.

Spring 2026 was not used in the fit, so replaying it is a true test. People tagged 242 western
sightings as in flower that year. **They are too few to decide, and the result is mixed:**

| Tagged sightings per place | Separate places | Forecast of 10 June, RMSE | Forecast of 15 April, RMSE | Usual date, RMSE |
|---|---|---|---|---|
| 5 or more | 9 | 13.2 d | 11.8 d | 11.4 d |
| 10 or more | 7 | 13.7 d | 13.1 d | 12.9 d |
| 15 or more | 4 | 3.8 d | 4.9 d | 7.1 d |

One place, Humboldt County, California (10 sightings), is 33 days out and dominates the first two
rows. With few sightings the first one is also often later than the true start. The forecast should
not be published until the untagged 2026 photos (about 3,200) have been labelled and this repeated.

**Repeated with labelled photos.** All 3,278 openly licensed 2026 photos were labelled by a classifier
trained on 2017–2025 only (precision 0.99, recall 0.92 on 2026's own tags), giving 2,174 usable
flowering sightings. The pass mark was set before scoring: over at least 15 separate places with 10 or
more sightings, the 15 April forecast must miss by less than the usual date (the model's median over
past springs) and its 10–90 % range must hold at least 70 % of dates.

| Region | Places | 15 April forecast, RMSE | In range | 10 June forecast, RMSE | In range | Usual date, RMSE |
|---|---|---|---|---|---|---|
| All | 37 | **9.7 d** | **73 %** | 10.8 d | 65 % | **11.8 d** |
| Northwest coast | 21 | 7.4 d | 86 % | 8.1 d | 81 % | 10.2 d |
| California | 13 | 12.8 d | 54 % | 13.5 d | 38 % | 14.8 d |
| Inland Northwest | 3 | 8.2 d | 67 % | 13.5 d | 67 % | 5.4 d |

- **It passes, but only the Northwest coast is convincing.** Resampling places, the gain over the usual
  date there is 2.8 days (90 % interval 1.6 to 3.8); in California it is 2.0 (−2.7 to 6.2).
- **California's ranges were too narrow in 2026**, though they held 82 % of dates in 2018–2025. A model
  error of about ±12–14 days would have been needed. The inland Northwest has too few places to judge.
- **This reverses the earlier regional picture**, where the gain was largest in California. One warm
  spring cannot settle which is typical.
- **Published:** the 55 Northwest coast places only. The rest stays a local draft, to be tested again on
  spring 2027.
- The replay used the actual next 15 days as its weather forecast, so a real one would do slightly worse.


## Six eastern species on spring 2026, and four more in the live forecast (2026-12-21)

Before adding species to the live forecast, six were tested on spring 2026, which no fit had used:
those with an accepted threshold and strict rules in at least nine states, leaving out Canada thistle
(far worse than the calendar on Nature's Notebook, 25 days against 11). All 24,142 openly licensed 2026
photos in the eastern box were labelled by per-species classifiers trained on 2017–2025 tags only
(1.41 GB streamed with the training photos, none kept; precision on 2026's own tags 0.92 for autumn
olive, 0.97–0.99 for the rest). Weather is Open-Meteo put on Daymet's scale, as in the live forecast,
with the actual next 15 days standing in for the weather forecast.

The pass mark was set first: at least 10 cities with 10 or more flowering photos; the forecast made
about four weeks before the usual flowering date must miss by less than the usual date (the model's
median over 2001–2024); and its 10–90 % range must hold at least 70 % of dates.

| Species | Cities | Forecast made | RMSE (d) | Three weeks later (d) | Usual date (d) | In range, old model error | In range, new model error | Result |
|---|---|---|---|---|---|---|---|---|
| Tatarian honeysuckle | 21 | 15 Apr | 3.5 | 3.7 | 9.9 | ±3 d: 90% | ±4 d: 95% | **live** |
| Amur honeysuckle | 34 | 1 Apr | 6.4 | 6.3 | 16.9 | ±5 d: 85% | ±6 d: 88% | **live** |
| Autumn olive | 28 | 1 Apr | 5.7 | 5.7 | 15.3 | ±5 d: 75% | ±6 d: 86% | **live** |
| Yellow flag iris | 39 | 15 Apr | 4.9 | 4.7 | 6.9 | ±3 d: 69% | ±5 d: 87% | **live** |
| Field bindweed | 42 | 1 May | 10.7 | 10.8 | 11.2 | ±6 d: 62% | — | fails (range) |
| Poison hemlock | 18 | 15 Apr | 10.7 | 9.9 | 11.1 | ±5 d: 39% | — | fails (range) |

- **Four are added:** Tatarian and Amur honeysuckle, autumn olive and yellow flag iris. Iris missed the
  range test at ±3 days (69 %) and was widened. All four model errors were raised so the ranges hold about
  80 % both here and close to flowering in 2017–2025; they were chosen partly on these data.
- **2026 flattered forecasts.** It was a warm, early spring, so the usual date did badly (up to 17 days).
  In 2017–2025 the same forecasts missed by 5.5–6.3 days against 7.4–7.7.
- **Field bindweed and poison hemlock stay out:** they barely beat the usual date and their ranges held
  62 % and 39 %.
- **Wider areas, on one spring's evidence.** Autumn olive held up at 10 cities outside its fitted
  latitudes (8.6 days against 13.6), so its map runs to 44.8°N. Amur honeysuckle was within 2 days at
  Lansing and Windsor, so its map runs to 42.8°N; Madison had too few photos to test.
- **Weak spots:** iris runs about 7 days early in the Southeast. Amur honeysuckle does no better than the
  calendar on Nature's Notebook (18 days against 17).

## Weather points on lakes and steep slopes (2026-12-21)

The live forecast divides this season's Open-Meteo degree-days by each place's Open-Meteo/Daymet ratio
(March–June 2025). Computing the ratios for every place before the season exposed bad points, which past
outlooks (Daymet only) could not show:

- **Three county centres on lakes:** Leelanau and Charlevoix (Lake Michigan) and Grand Isle (Lake
  Champlain), with ratios of 0.22 to 0.80 because Open-Meteo returned lake temperatures. They now use a point
  on land in the same county (ratios 0.95–1.07).
- **Three steep, high places in the St. John's wort forecast** (3,430–4,820 ft, ratios 0.60–0.72). One,
  above Vancouver, was in the 2026 test and was forecast 20 days early by 10 June. All three are dropped,
  leaving 52. Without it the Northwest coast scores 7.6 days on 15 April against 10.4 for the usual date at
  20 places, and 7.0 days on 10 June.
- The other ratios lie between 0.83 and 1.16. They are kept in `examples/data/harmonize_ratios_2025_mar-jun.csv`,
  and a test fails if a published place has none or one outside 0.75–1.3.

## Honeysuckle leaf-out and spring wildflowers (2026-12-21)

How much of each wildflower's bloom falls after Amur honeysuckle has leaves but before the maples do?
The [study page](https://nielsjorgensen.github.io/phenocast/honeysuckle-wildflowers.html) has the results;
this is how the pieces tested. Early leafing of invasive shrubs, and its decline northward, was shown by
Maynard-Bean et al. (2020, *Biological Invasions*). The comparison with wildflower bloom is new here.

- **Leaf-out models**, first unfolded leaf, error on unseen regions: maples 9.0 days (latitude rule 11.0),
  spicebush 6.1 (7.3), Amur honeysuckle 13.5 (11.7). **The honeysuckle model fails**, so the study uses the
  observed head start as a line on latitude instead. The maples' model is used for city leaf-out.
- **Two head starts, both reported.** Marked plants give 46, 29 and 13 days at 36, 39 and 42°N; city photos
  of honeysuckle in leaf, which run later, give 22, 14 and 5. At 42°N the photo interval includes zero.
  Bloodroot's share lost is 34 % (19–48) by photos and 62 % (43–76) by marked plants.
- **Photos of both plants** were comparable in only 12 springs at 4 cities (median 30 days, interval −7 to
  31), too few to choose between the two.
- **A rule added after seeing the data:** dates more than 3 robust standard deviations from a species' usual
  date for its latitude are dropped, for every species. It removed 5 of 304 honeysuckle leaf dates, three of
  them from June. Before it, honeysuckle was first in 33 of 34 comparisons; after it, 32 of 32.
- **Warm springs: inconclusive.** Honeysuckle's response can't be told from the maples' whether warmth is
  measured over February–April or March–April, and for half of the flowers the answer changes with the window.
- Elevation does not explain the long southern head start: keeping only trees within 100 m of the
  honeysuckle's elevation leaves it unchanged (48, 31 and 15 days).

## Stages for action, and two western species, that did not pass (2026-12-22)

Pass marks, set before scoring and the same as for earlier species: an error on unseen years and
regions below both the site's usual date and a latitude line, at least 30 site-years over 5 or more
seasons, and 10–90 % ranges that can be set to hold about 80 %; in the West also an error of 10 days or
less. Nothing below passed, so nothing was added to the forecast. `examples/stage_checks.py` reruns these.

- **Garlic mustard seed set.** Nature's Notebook, 2009–2025 (iNaturalist fruit tags are too rare: 9
  photos around Madison in nine years). First pods: 38 site-years, misses by 18.6 days on unseen years
  against 23.2 for the usual date, but only 18.7 against 20.3 for a latitude line on unseen regions.
  Ripe fruit: 35 site-years, 22.0 days against 20.4 for the usual date, so it fails. On the same plants
  ripe fruit follows first flower by a median 56 days with an SD of 24, too loose to add to the
  flowering forecast. The flowering forecast already gives the date that matters for control: cut or
  pull before the earliest plants flower, and bag plants pulled after that.
- **Shrub fruit.** Ripe-fruit records are too few for Morrow's (21 plant-years), Tatarian (8) and autumn
  olive (2). Amur honeysuckle has 35, ripening in late September, when warmth explains little.
- **Leaf-out as a control window.** The honeysuckle model failed in the wildflower study (no better than
  a latitude line); common buckthorn has 2 site-years of photos.
- **Scotch broom and yellow star-thistle with chill and rain.** Within a site, onsets swing by an SD of
  17 days (broom, 146 site-years) and 27 days (star-thistle, 70). Spring warmth, winter chill and rain
  explain 9 % and 15 % of that, fitted on the same data, so no model built on them could approach the
  10-day mark. The signs are sensible (broom earlier after warm February–Aprils, star-thistle later
  after wet springs), but most of the swing is in the photos, not the weather. Nature's Notebook has 24
  and 5 well-dated flowering records, too few to help.
- **Cheatgrass**, for fire season: drying as its seed ripens is the stage that matters. Nature's
  Notebook has 48 well-dated ripe-fruit records at 13 sites; iNaturalist has about 30 photos a year
  around Boise, Salt Lake City and Reno, almost none tagged with a stage. Its colour stages (green,
  purple, straw) are plain in photos, so labelling photos is the likely way forward.

## When cheatgrass dries out, from photos (2026-12-22)

Dry cheatgrass is wildfire fuel, and nobody tags its stages on iNaturalist. So 299 openly licensed photos
(a random sample spread across March–August) were labelled by eye as green, purple (seed filling), straw
(dry) or can't tell. **The labels were assigned by Claude, not by a person,** from numbered contact sheets
that showed no dates; they are in `examples/data/cheatgrass_hand_labels.csv`. A classifier on the image
model's embeddings then labelled all 7,073 western photos from 2017–2025 (`label_flowers/cheatgrass_label.py`).

- **The classifier holds up on regions it never saw:** 88 % of stages right overall; straw 90 % precise
  with 92 % recall. Labelled stages follow the season: green peaks in April–May, purple in June, straw by
  July–August. Straw and purple photos in March are last year's stalks and winter-reddened seedlings, so
  dates are fitted only from each season's green peak on.
- **Drying date:** the day straw becomes the majority in a place and year, fitted as a logistic curve
  (`cheatgrass_dates.py`). 50 place-years at 25 places over 7 seasons; median 15 June, about 30 May in
  California and the Southwest. Photo sampling alone moves a date by about 10 days.
- **No forecast:** degree-days miss by 23.1 days on unseen years against 22.0 for each place's usual date.
  Within a place, dates swing by an SD of about 15 days, of which about 12 is photo noise; neither spring
  warmth nor rain explains the rest (all intervals span zero).
- **Typical dates agree with field records, on thin evidence:** near Boise, the photo date is 0.3 days
  from Nature's Notebook seed-drop records on average, and 6.9 days from ripe-fruit records at three
  places; single plants scatter by 16–18 days either way.
- **Published as typical dates** (`cheatgrass_page.py`), only for the 13 places with two or more years;
  the 12 one-year places are left out.

## When garlic mustard sets pods, from photos (2026-12-22): does not pass

Pulling garlic mustard is best done before its seed pods ripen. Nature's Notebook pod records had already
failed (above), so the same photo method as for cheatgrass was tried with far more photos.

- **Pass marks, set before scoring:** the same as for flowering. Out-of-sample error below both each
  place's usual date and a latitude line, with at least 30 place-years over at least 5 seasons.
- **Photos and labels:** 18,415 openly licensed eastern photos from 15 May to 31 August, 2017–2025. 495
  were labelled by eye as in flower without pods, green pods, brown pods, rosette only (first-year
  plants) or can't tell. **The labels were assigned by Claude, not by a person,** from numbered contact
  sheets that showed no dates. 300 were a random sample; 200 more came from 15 June on, because the first
  sample held few pods. They are in `examples/data/garlic_hand_labels.csv`.
- **Classifier, scored on regions it never saw** (`label_flowers/garlic_label.py`): 88 % right overall;
  flowers precision 0.96 and recall 0.86, rosettes 0.94 and 0.95, green pods 0.67 and 0.70, brown pods
  only 0.48 and 0.73 (15 examples).
- **Pod date:** the day plants with pods outnumber plants in flower without pods, in each place and year
  (`garlic_dates.py`). 136 place-years at 40 places over 9 seasons; median 31 May. Photo sampling alone
  moves a date by about 8 days.
- **No forecast:** degree-days from 1 March (base 32 °F) miss by 12.6 days on unseen years and 13.3 on
  unseen regions. Each place's usual date misses by 12.1 and a latitude line by 11.4. Within a place,
  dates vary by about 10 days from year to year, and most of that is photo noise.
- **Typical dates agree with field records at most sites:** at 13 of 16 Nature's Notebook sites within
  100 km, the photo date is within 28 days of the first-pod date, and 8 of them within two weeks. The
  other 3 report first pods in July–August, likely because watching started late.
- **Brown pods are not usable:** 44 place-years, error 21.8 days against 21.7 for the usual date, and
  regional medians out of order (brown pods earlier in the Upper Midwest than green ones elsewhere).
  Last year's dead stalks and too few training examples are the likely reasons.
- **What this says about the approach:** for cheatgrass and garlic mustard, photo noise (8–12 days per
  place and year) is as large as the real year-to-year swing. A forecast from photo-labelled later stages
  needs either many more photos per place and year, or an event whose timing swings much more than this.

## Tree of heaven and wild parsnip flowering, from labels assigned by eye (2026-12-22): neither passes

Both had too few or too uneven flowering tags for `scale_label.py`, whose classifiers trained on people's
tags were not precise enough. The photos were already embedded, so nothing new was downloaded except the
samples viewed. **The labels were assigned by Claude, not by a person,** from numbered contact sheets
that showed no dates (`examples/data/tree_of_heaven_hand_labels.csv`, `wild_parsnip_hand_labels.csv`).
`label_flowers/hand_label.py` trains on them with `scale_label.py`'s rules, fixed beforehand. One rule
change, stated before scoring: when flowering photos are added on purpose, precision is estimated at the
random sample's flowering rate, which is stricter.

- **Tree of heaven: classifier not precise enough.** Only 13 of 400 random photos (about 4 %) show
  flowers; most show leaves. 142 photos people tagged as flowering and 100 June photos were added, and
  only 68 % of the tagged ones showed flowers. AUC rose from 0.894 (tags) to 0.977, but at a 4 %
  flowering rate the best precision with recall of at least 0.6 is about 0.62, far below 0.95.
- **Wild parsnip: classifier passes, forecast does not.** 400 random photos, 57 % in flower. Precision
  0.951 and recall 0.63 out of region (the 0.95 fallback bar); first-flowering dates agree with tag-only
  dates (13 site-years, +0.9 d, RMSE 6.9 against a 6.4 d subsampling baseline). That gives 78 site-years
  at 26 sites over 7 seasons, against 15 from tags. Degree-days miss by 18.5 days on unseen years against
  19.9 for each site's usual date. Most of that comes from one February photo misread as flowering, which
  set a 17 February onset at Montreal in 2019. As a check after the fact, dropping early strays as the
  western fit does (`west_fit.without_strays`) gives 10.5 days against 11.1 and a latitude line's 12.0:
  better than both, but still above the 10-day limit used for spotted knapweed. Not added to the
  catalogue either way.
- **The eastern labelled fits do not drop strays** the way the western fit does. Any species with few
  photos per site-year is exposed to one misread photo. Fixed the same day (next section).

## Dropping early strays in the eastern fits (2026-12-22)

*This first rule was replaced the same day; see "Revised the same day" below.*

The western fit already ignored an early sighting cut off from the season by a long gap; the eastern
fits did not, and one misread February photo sank wild parsnip (above). `observed_onsets` now takes
`max_gap_days`: within the first 20 % of a season's photos, anything before a gap of more than that many
days is left out, and the season still needs 10 photos after that. `species_fit.py`, `range_fit.py` and
`calibrate_plants.py` use 21 days, as the West does. The change was agreed before re-scoring.

Few onsets move: none for garlic mustard (122 range-wide and 38 Upper Midwest site-years), autumn olive,
Morrow's or Tatarian honeysuckle, poison hemlock, border privet, sulphur cinquefoil or pale swallow-wort.
Catalogue species whose onsets moved, re-fitted:

| Species | Site-years | Unseen years, before → after (d) | Usual date after (d) | Best fit after |
|---|---|---|---|---|
| Yellow flag iris (labels) | 181 | 6.65 → **4.17** | 6.11 | 1 Mar, 38 °F, 851 °F-days (was 842) |
| Dame's rocket | 109 | 6.48 → **4.80** | 6.61 | 1 Mar, 32 °F, 1,124 (was 1,109) |
| Crown vetch | 78 | 7.29 → **5.56** | 8.98 | 1 Apr, 41 °F, 985 (was 38 °F, 1,144) |
| Field bindweed | 58 | 6.75 → **6.12** | 8.66 | 1 Apr, 32 °F, 1,423 (was 38 °F, 1,045) |
| Amur honeysuckle | 41 | 4.90 → 4.78 | 7.76 | 1 Jan, 38 °F, 906 (was 35 °F, 1,155) |
| Canada thistle | 39 | 6.57 → **8.57** | 10.82 | 1 Apr, 32 °F, 1,808 (was 38 °F, 1,370) |
| Horsenettle | 54 | 7.59 → 8.74 | 8.05 | **now worse than the usual date** |
| Wild parsnip (labels) | 77 | 18.5 → 10.5 | 11.08 | still too imprecise (> 10 d) |

**Catalogue updated the same day** with the user's go-ahead: all six re-fitted entries take the new
values, and horsenettle comes out. The two live species keep the model errors chosen on spring 2026
(Amur honeysuckle ±6 d, yellow flag iris ±5 d). Amur honeysuckle's base changed, so its spring 2026
result was re-checked with the 2026 weather in full (not the forecasts made four weeks ahead): at the same
36 cities the new threshold misses by 6.2 d (bias +0.6 d) against 6.4 d (+2.5 d) for the earlier one, with
81 % of dates within ±6 d for both. Its weather ratios (Open-Meteo to Daymet) were recomputed for the new
base; they moved by at most 0.02. Yellow flag iris moves by about a day and was not re-tested.

### Revised the same day: strays must also be early against other years

Re-fitting the twelve species with typical dates showed the first rule also cuts real flowering. In
plants that flower for months with few photos per site-year, a 21-day gap early in the season is common
by chance: butter-and-eggs lost June onsets at 13 site-years and went from 14.7 to 21.1 days; Canada
thistle's two cuts (Ann Arbor 30 June, Cincinnati 27 May) were plausible starts, and it went from 6.6 to
8.6. Capping the cut at two photos changed almost nothing. The rule kept is: at most two photos are left
out, and only when the first is also more than 21 days ahead of that site's earliest onset in at least
two other seasons. A February photo of multiflora rose at Richmond qualifies; a June photo of
butter-and-eggs in New York does not.

Pass marks, set before scoring: (1) the known strays still go (multiflora rose ≤ 5.0 d, dame's rocket
≤ 5.2, yellow flag iris ≤ 4.5, wild parsnip from labels ≤ 11); (2) summer plants no worse than with no
rule, within 0.3 d (butter-and-eggs, Canada thistle, wild carrot, horsenettle).

| Species | No rule (d) | First rule (d) | Revised rule (d) | Pass mark | Result |
|---|---|---|---|---|---|
| Multiflora rose | 12.2 | 4.6 | 5.3 | ≤ 5.0 | **fail** |
| Dame's rocket | 6.5 | 4.8 | 5.4 | ≤ 5.2 | **fail** |
| Yellow flag iris (labels) | 6.7 | 4.2 | 4.7 | ≤ 4.5 | **fail** |
| Wild parsnip (labels) | 18.5 | 10.5 | 10.8 | ≤ 11 | pass |
| Butter-and-eggs | 14.7 | 21.1 | 14.7 | ≤ 15.0 | pass |
| Canada thistle | 6.6 | 8.6 | 6.6 | ≤ 6.9 | pass |
| Wild carrot | 12.9 | 11.3 | 12.5 | ≤ 13.2 | pass |
| Horsenettle | 7.6 | 8.7 | 7.6 | ≤ 7.9 | pass |

Leave-one-year-out errors. Three of the four stray marks fail, by 0.2–0.3 days: the revised rule lets
through some early records the first rule caught. It was adopted anyway, with the user's go-ahead,
because no species re-fitted is more than 0.1 d worse than with no rule (Japanese honeysuckle, 9.3 d
against 9.2; an earlier version of this page said none was worse), while the first rule
discards real dates.

**Catalogue revised:** Amur honeysuckle and Canada thistle return to their original fits (1,155 °F-days
at 35 °F; 1,370 at 38 °F). Dame's rocket 1,112 °F-days at 32 °F (5.4 d vs 7.4); crown vetch 979 at
41 °F (5.7 vs 9.0); field bindweed unchanged from the first rule (1,423 at 32 °F); yellow flag iris
1,041 at 35 °F (4.7 vs 6.3); horsenettle back in, at 1,822 °F-days at 38 °F (7.6 vs 8.5; same error as
its original 2,102 at 35 °F, as the base is weakly determined). Yellow flag iris was re-checked on spring
2026 with the year's weather in full, pass mark set first (beat the usual date's 6.9 d, at least 70 %
within ±5 d): 40 cities, 3.9 d with 82 % within ±5 d, against 4.6 d and 75 % for the first rule's
threshold. Its weather ratios were recomputed for base 35 °F (moved by at most 0.02); Amur
honeysuckle's are back to their original values. **Multiflora rose (5.3 d vs 7.0) and common St.
John's wort (6.9 vs 9.8) now pass the acceptance rule** but are not added to the catalogue without a
decision; they keep typical dates (tested on spring 2026 in the next section).

## Multiflora rose and St. John's wort on spring 2026 (2026-12-23)

Both pass the acceptance rule since the stray-rule revision, so both were tested on spring 2026 before
any decision (`examples/spring_2026_test.py`). The method and pass marks are those of the six-species
test above, set in the script before scoring, with one difference: onsets come from people's tags only,
as no 2026 photos of these species have been labelled by a classifier. The original test script was not
kept; the rebuilt one was checked on yellow flag iris at its earlier threshold and gives 4.9 d against
6.8 with 88 % in range (published: 4.9, 6.9 and 87 %).

| Species | Cities | Forecast made | RMSE (d) | Three weeks later (d) | Usual date (d) | In range | Cities' own mean date (d) | Result |
|---|---|---|---|---|---|---|---|---|
| Multiflora rose | 9 | 15 Apr | 3.5 | 3.5 | 12.2 | ±4 d: 89% | 8.0 (forecast 3.7, 8 cities) | promising, **too few cities** (needs 10) |
| Common St. John's wort | 10 | 15 May | 7.6 | 6.9 | 7.0 | ±7 d: 60% | 5.8 (forecast 7.5, 8 cities) | **fails** (usual date, range) |

- **Multiflora rose** beats the usual date clearly, in a warm, early spring that flatters forecasts. Nature's
  Notebook does not confirm it: over 41 site-years the model misses by 21 d against 10 for the usual
  date. Looked at afterwards, two records from one site in western Massachusetts cause most of the gap:
  open flowers on 6 March 2020 and 8 April 2019, where nearby photo sites start between 11 May and 3 June.
  Without that site the model misses by about 8 d against 6. That is a diagnostic, not a new score.
- **St. John's wort** (the eastern fit) runs 10-14 days late at Burlington, Ottawa, Barrie and
  Peterborough. It is under strict rules in five states, below the nine the live forecast asks for. The
  northwestern model on the forecast page is a separate fit and is not affected.
- **Decision, the same day:** multiflora rose joins the catalogue (867 °F-days, base 41 °F from 1 March),
  since it passes the acceptance rule, with both caveats in its entry. It is not in the live forecast.
  The eastern St. John's wort fit stays out and keeps typical dates.

## Next species from the registry (2026-12-23)

The rules are the existing ones, unchanged. Nothing here enters the catalogue, the live forecast or the
typical dates.

**From people's tags, dense network.** Four species under strict rules in 12-15 states that had not been
tried, and four that had only been tried on the smaller network:

| Species | Site-years (seasons) | LOYO / LORO vs calendar (d) | Result |
|---|---|---|---|
| Common reed | 15 (6) | — | too few site-years |
| Flowering rush | 6 (6) | — | too few site-years |
| Kudzu | 2 (2) | — | too few site-years |
| Plumeless thistle | 1 (1) | — | too few site-years |
| Common tansy | 25 (7) | — | no gain from the dense network |
| Spotted knapweed | 38 (8) | 13.0 / 13.4 vs 16.7 | beats the calendar, too imprecise (>10 d) |
| Japanese honeysuckle | 27 (8) | 8.8 / 10.8 vs 10.0 | too few site-years; fails across regions |
| Purple loosestrife | 135 (9) | 12.1 / 13.3 vs 10.9 | worse than the calendar |

The last three keep their typical dates: on the larger network they still qualify, with errors within
half a day of those listed above.

**Already labelled photos, with early strays dropped.** These were scored on 2026-12-20, before the stray
rule. This is a second look at species that failed once.

| Species | Site-years | LOYO / LORO vs calendar (d) | Onset check | Result |
|---|---|---|---|---|
| Musk thistle | 112 | 8.3 / 8.8 vs 9.7 | fail (6, +7.2, 13.2 against 2.5) | still held back |
| Common teasel | 95 | 8.0 / 8.2 vs 7.9 | fail | no better than the calendar |
| Callery pear | 178 | 7.2 / 7.3 vs 10.3 | fail | still held back |
| Orange hawkweed | 144 | 5.1 / 5.4 vs 5.4 | fail | still held back |
| Wild chervil | 51 | 5.8 / 6.3 vs 4.6 | fail | worse than the calendar |
| Morrow's honeysuckle | 126 | 4.8 / 4.8 vs 7.0 | pass | threshold unchanged |
| Tatarian honeysuckle | 77 | 3.8 / 4.0 vs 7.4 | pooled pass | threshold unchanged |

- **Musk thistle fails on very little evidence.** The classifier catches 78 % of tagged flowers in May
  against 82-87 % in June and July, so it is not blind to early ones. The two large misses, 18 and 25
  days, are both at Fayetteville, where one early tagged photo sets the date; in 2025 that photo was not
  available to the classifier at all. The rule was not changed after seeing this. A year
  outside the fit is the fair test.
- **Common teasel's 81-day miss** is a tagged photo from mid-April in Toronto, months before any other.

### Labelled photos for four of them (2026-12-23)

11,428 openly licensed photos were streamed through the image model (0.5 GB, none kept): musk thistle's
from 2026, and 2017-2025 for flowering rush, plumeless thistle and kudzu. Pass marks were set before any
photo was fetched. None of the four qualifies.

**Musk thistle had to pass two tests on 2026, a year its fit has not used. It passed one.**

| Test | Mark | Result | |
|---|---|---|---|
| Onset check, 2026 only: classifier vs tags | mean error within 3 d | -10.8 d | **fail** |
| | RMSE at most 1.5x the baseline (9.6 d) | 15.5 d | **fail** |
| Forecast on 1 May | at least 10 cities | 26 | pass |
| | RMSE below the usual date's 12.7 d | 8.6 d (8.5 d on 22 May) | pass |
| | at least 70 % in the 10-90 % range (±7 d) | 77 % | pass |

- No city had 10 tagged flowers in 2026, so the onset check used the five with 5 to 9, as set beforehand.
  The classifier runs early here (17 days at Cincinnati, 29 at Knoxville) where it ran 7 days late in
  2017-2025. With so few tags the check is noisy, but it was the mark, so musk thistle stays out of the catalogue
  and the live forecast. It gets typical dates only, as an exception that carries this caveat.
- On 2026's own 481 tags the classifier's precision is 0.99 and recall 0.82. Fayetteville again misses
  most, by 24 days.
- **Kudzu:** the classifier is good (precision 0.99, recall 0.89), but few photos show flowers: 16 site-years
  at 6 cities, short of the 20 needed even for typical dates.
- **Flowering rush and plumeless thistle** could not be labelled. Nearly every tagged photo shows flowers,
  leaving 25 non-flowering examples each where the rule needs 40. (Flowering rush was then labelled by eye; see below.)

### Flowering rush, from labels assigned by eye (2026-12-23): no forecast, typical dates qualify

400 random photos of flowering rush (strict rules in 15 states) were labelled by eye by Claude, an AI model,
from numbered sheets without dates or places (`examples/data/flowering_rush_hand_labels.csv`): 345 with an
open flower, 36 without (seed heads, buds or leaves only), 19 that could not be judged and were left out. They agree with
people's tags on 47 of 48 photos. 36 is short of the 40 non-flowering examples the rule needs, so photos tagged by
people were added before anything was scored (214 in flower, 14 not), marked as a separate batch so that they do
not inflate the precision estimate.

| Step | Mark | Result | |
|---|---|---|---|
| Classifier, other regions | precision at least 0.985, recall at least 0.6 | 0.991 / 0.94 | pass |
| Onset check, classifier vs tags | mean error within 3 d; RMSE at most 1.5x the baseline (11.5 d) | -1.2 d; 6.4 d (5 site-years) | pass |
| Data | at least 30 site-years over 5 seasons | 58 over 9 (14 sites) | pass |
| Forecast | LOYO below the calendar's 7.54 d | 7.58 d | **fail** |
| Typical dates | unseen regions at most 15 d, and at most 0.5 d worse than a latitude line's 12.4 d | 8.5 d | pass |

- **Not a forecast.** The threshold (1,671 °F-days, base 32 °F from 1 April) only ties with each site's usual date.
- **It does carry over to new places** much better than latitude does, which is what typical dates are for: 86 % of
  observed dates fall in their site's range. The sites run from 41.7° to 46.4° N, and 34 of the 58 site-years are in
  Ontario and Quebec.
- Its typical dates were added to the table above the same day.

### Ten more species from the registry (2026-12-23)

The next most regulated species with visible flowers, plus plumeless thistle again and spotted knapweed from
labelled photos. 34,881 openly licensed photos were streamed through the image model (1.35 GB, none kept). The
rules for classifiers, fits and typical dates are unchanged; one check is new (below). The four that pass joined the
catalogue the same day (decision below); none is in the live forecast.

| Species | Labels for training | Classifier: precision / recall | First-flowering check | Site-years (sites) | LOYO / LORO vs calendar (d) | Result |
|---|---|---|---|---|---|---|
| Leafy spurge | by eye | 0.990 / 0.91 | by eye: pass, second attempt | 43 (11) | 6.8 / 6.7 vs 11.0 | **passes** |
| Plumeless thistle | by eye | 0.990 / 0.95 | by eye: pass, after a wider draw | 59 (13) | 9.5 / 9.7 vs 9.7 | **passes, barely** |
| Cypress spurge | tags | 0.985 / 0.75 | by eye: pass | 40 (13) | 5.6 / 5.9 vs 6.1 | **passes** |
| Perennial sow-thistle | tags | 0.986 / 0.84 | against tags: pass | 113 (23) | 8.1 / 9.3 vs 8.7 | **passes** |
| Spotted knapweed | tags | 0.994 / 0.97 | against tags: fail (13.0 d, limit 11.3) | 246 (54) | 10.1 / 10.1 vs 11.0 | fails the check; over 10 d |
| Cutleaf teasel | tags | 0.953 / 0.86 | pooled: fail | 50 (14) | 8.7 / 10.8 vs 8.3 | worse than the calendar |
| Black swallow-wort | tags | 0.953 / 0.68 | against tags: pass | 13 | — | too few site-years |
| European frog-bit | tags | 1.000 / 0.80 | none possible | 12 | — | too few site-years |
| Hound's-tongue | tags | 0.956 / 0.80 | none possible | 9 | — | too few site-years |
| Himalayan balsam | by eye | not testable | — | — | — | every non-flowering example is in Canada, so it cannot be tested on an unseen region |

Precision for labels assigned by eye is at the random sample's flowering rate. Labels "by eye" were assigned by
Claude, an AI model, from numbered sheets without dates or places: 400 random photos per species, plus photos
tagged by people as a separate batch (`examples/data/*_hand_labels.csv`).

**The pooled check depends on its company.** A species with fewer than 5 site-years dense enough in people's tags
is judged on all species in the same run together. With seven species that pooled check passed (RMSE 7.9 d, baseline
6.6 d); adding spotted knapweed made it fail (11.2 d, limit 10.7 d) without anything changing for the others. Neither
grouping was used to accept a species. Those that otherwise passed got a direct check instead.

**A direct check, by eye** (`examples/label_flowers/eye_check.py`). Eight site-years are drawn at random, every processed
photo in them is labelled by eye from shuffled sheets without date, place or classifier score, and first-flowering dates are
compared. Marks set before any of these photos were viewed: at least 6 site-years where both give a date, mean error
within 3 days, RMSE at most 5 days.

| Species | Photos judged | Precision / recall | Site-years | Mean error | RMSE | |
|---|---|---|---|---|---|---|
| Leafy spurge, classifier from tags | 203 | 1.000 / 0.74 | 7 | +7.0 d | 12.1 d | **fail** |
| Leafy spurge, classifier from labels by eye | 203 (the same) | 0.989 / 0.94 | 8 | +0.5 d | 1.1 d | pass |
| Cypress spurge | 182 | 1.000 / 0.72 | 6 | -0.8 d | 2.2 d | pass |
| Plumeless thistle, first draw | 179 | 0.986 / 0.97 | 5 | 0.0 d | 0.0 d | too few site-years |
| Plumeless thistle, with 4 more | 241 | 0.980 / 0.97 | 8 | 0.0 d | 0.0 d | pass |

- **Leafy spurge got a second attempt.** Its first classifier missed early flowers, although the fit on its late dates looked
  better (5.2 d against 8.7 d): a good fit does not show that the dates are right. Its tags are unreliable: six
  of the 36 tagged photos in the random sample were tagged budding, fruiting or without flowers although they show open
  flowers. A new classifier was trained on labels by eye, leaving out every photo of the check, and scored on the same check.
- **Plumeless thistle's draw was widened** by four site-years after the first eight left only five to compare, one short of
  the mark. The five already agreed exactly, and the marks did not change.
- **What the check cannot show.** The same reader labelled the training photos and the check photos for leafy spurge and plumeless
  thistle, so a consistent mistake (counting yellow bracts as open flowers, say) would not appear.
- iNaturalist files most North American leafy spurge under *Euphorbia virgata* (2,909 photos listed, against 275 under
  *E. esula*, the name in the registry and USDA lists). The fit uses *E. virgata*.
- **Thresholds:** leafy spurge 808 °F-days, base 35 °F from 1 January (40.7-45.0° N); plumeless thistle 1,781, base 35 °F from
  1 April (38.0-46.9° N); cypress spurge 310, base 35 °F from 1 April (40.4-45.4° N); perennial sow-thistle 2,449, base
  32 °F from 1 April (41.5-46.8° N).
- Against a date-by-latitude line in unseen regions: leafy spurge 6.7 d vs 16.2, cypress spurge 5.9 vs 6.7, plumeless thistle 9.7 vs
  10.3, perennial sow-thistle 9.3 vs 8.5 (worse).

**Two of them on spring 2026, a year no fit has used.** The live forecast needs strict rules in at least 9 states, which leafy
spurge (17) and plumeless thistle (12) have, and a pass here (`examples/spring_2026_test.py`; marks as for the
earlier species, forecast dates set before any 2026 photo was processed). 1,792 photos from 2026 were labelled with the same classifiers.

| Mark | Leafy spurge, forecast on 15 April | Plumeless thistle, forecast on 21 May |
|---|---|---|
| At least 10 cities | 8: **fail** | 12: pass |
| RMSE below the usual date's | 6.9 d vs 10.0 d: pass | 8.6 d vs 10.3 d: pass |
| At least 70 % in the 10-90 % range | 75 %: pass | 58 %: **fail** |

- Neither qualifies for the live forecast. Leafy spurge misses only on the number of cities, which another season may supply.
- Plumeless thistle is forecast 4.6 days late on average, and its ±7 d model error is too narrow for 2026.
- Cypress spurge (strict rules in 6 states) and perennial sow-thistle (7) were not tested.

**Decision, the same day:** all four join the catalogue, since they pass the acceptance rule. Two entries open with a caveat:
plumeless thistle barely beats each site's usual date, and perennial sow-thistle does slightly worse than a date-by-latitude line in
regions it has not seen. Leafy spurge is listed as `leafy_spurge_virgata`, because `leafy_spurge` is the earlier attempt under *E. esula*,
which had too few photos to fit.

### Eleven more species, screened first (2026-12-23)

The next most regulated species with visible flowers and at least 40 flowering and 40 other tags in the East, plus giant hogweed (strict
rules in 18 states, 28 other tags) and hoary alyssum in reserve. Classifiers were screened on tagged photos before any full photo set was
fetched (`examples/label_flowers/screen.py`). 40,104 openly licensed photos went through the image model (1.55 GB, none kept). The rules for
fits and typical dates are unchanged. Nothing here has entered the catalogue or the live
forecast; viper's bugloss and hoary alyssum were given typical dates afterwards (decision below).

| Species (strict states) | Classifier: precision / recall | First-flowering check against tags | Site-years (sites) | LOYO / LORO vs calendar (d) | Latitude line (d) | Result |
|---|---|---|---|---|---|---|
| Viper's bugloss (5) | 0.989 / 0.99, labels by eye | pass: +0.8 d, 3.1 vs 15.8 | 134 (27) | 7.1 / 7.7 vs 7.2 | 8.1 | passes, but only ties with the calendar (7.13 vs 7.17) |
| Hoary alyssum (4) | 0.994 / 0.94 | pass: +0.3 d, 6.6 vs 7.2 | 122 (27) | 12.3 / 13.2 vs 13.8 | 14.5 | over 10 d; meets the typical-dates rule |
| Burning bush (8) | 0.951 / 0.73 | pass: -0.6 d, 5.2 vs 3.7 | 34 (11) | 3.7 / 4.0 vs 3.6 | 7.1 | no better than the calendar; held back from typical dates by the check below |
| Common tansy (6) | 0.950 / 0.91 | pass: -1.5 d, 9.6 vs 7.3 | 112 (22) | 10.2 / 10.7 vs 8.5 | 10.1 | worse than the calendar; just misses the typical-dates rule |
| Sericea lespedeza (5) | 0.987 / 0.69 | **fail**: +8.2 d, 16.0 | 34 (12) | 19.5 / 20.9 vs 34.0 | 27.4 | out |
| Common barberry (6) | 0.988 / 0.60 | none possible | 7 (3) | — | — | too few site-years |
| Garden loosestrife (5) | — | — | at most 8 | — | — | too few photos, not labelled |
| Giant hogweed (18) | — | — | at most 16 (3) | — | — | too few photos, not labelled |
| Common buckthorn (10) | 0.93 at best | — | — | — | — | fails the screen |
| Narrowleaf bittercress (5) | 0.70 at best | — | — | — | — | fails the screen |
| Wine raspberry (5) | 0.54 at best | — | — | — | — | fails the screen |

- **The screen was tightened after its first run.** Training photos are about half flowering by design, and the first version computed precision
  on that mix. The second uses the share of flowering among all tagged photos in the East. That dropped common buckthorn (10 % flowering) and let
  common tansy (78 %) and burning bush (54 %) through.
- **Burning bush was checked for the same problem.** 57 % of its tagged photos near the cities are flowering, but the classifier calls only 20 % of all
  photos flowering, so its precision on untagged photos could be lower than on tagged ones. 100 untagged photos it called flowering, from the fitted site-years,
  were labelled by eye by Claude, an AI model, and held to the classifier rule's own minimum of 95 % (this extra check was added after the fit was seen). Of the 96 that could be judged, 88 were in flower (92 %), 5 showed only
  leaves and 3 only buds: **fail**. The other classifiers' precision is also measured on tagged photos; for them the first-flowering check is the safeguard.
- **Common tansy already has typical dates** (25 site-years from people's tags: 11.9 d in unseen regions, against 23.4 d for a latitude line). On
  these 112 labelled site-years those dates miss by 11.6 d, about as stated, and run 3.1 days late. But a latitude line fitted to the
  larger set misses by only 10.1 d, so the advantage over latitude does not hold up.
- **Viper's bugloss** was labelled by Claude, an AI model, from 400 random photos (363 in flower, 34 not, 3 unclear); all 47 that people had tagged agreed.
- None was tested on spring 2026: only viper's bugloss passes, and the live forecast needs strict rules in at least 9 states.
- **Thresholds:** viper's bugloss 1,541 °F-days (38.0-46.8° N) and hoary alyssum 1,458 (41.7-46.9° N), both base 32 °F from 1 April.

**Decision (2026-12-23):** viper's bugloss and hoary alyssum get typical dates (added to the table above). Common tansy keeps its
dates, with a caution and low confidence. Burning bush is left out.

## Dates beyond the tested latitudes (2026-12-23)

County dates stop at the northernmost and southernmost sites a species was fitted at. Those edges are limits of the photo
data, not of the plants: 23 % of the eastern US counties where these species are on record had no date. `examples/extrapolate.py` asks
how wrong a date gets past the edge. It hides the outer sites on one side, refits the threshold on the rest and predicts the hidden sites,
for every possible edge. Errors by distance past it, each species weighing the same:

| Degrees of latitude past the edge | Weather models, south / north (d) | Latitude line (d) | Typical dates, south / north (d) | Latitude line (d) |
|---|---|---|---|---|
| 0-1 | 6.3 / 5.8 | 8.2 / 7.8 | 10.4 / 9.9 | 12.7 / 11.7 |
| 2-3 | 7.0 / 5.7 | 14.8 / 9.9 | 10.8 / 10.3 | 22.2 / 18.6 |
| 4-6 | 6.8 / 5.8 | 20.3 / 13.6 | 13.0 / 11.8 | 33.8 / 51.2 |

- **Used for estimates, always marked as such:** 3,298 species-county dates in US counties outside the tested latitudes with three or more records
  (or listed as established), at most 6° past the edge, with ranges that carry the model's full error. 5,494 more have records but no
  estimate, 3,910 of them because there are only one or two records. They appear only in the local species explorer, not in the catalogue, the public forecast or the registry.
  Those counts are for the 35 species of that day. Re-run on 2026-12-26 for all 46 eastern species: 3,776 estimates, and 7,563 counties with records but none.
- **Rules:** set before scoring, estimates needed an expected error of 15 days or less and a better score than the latitude line. Applying both
  species by species was decided after seeing the pooled scores. It only removes estimates: cypress spurge, lesser celandine and spotted knapweed get none to the south.
- **Limits:** start date and base were chosen with the hidden sites included, which flatters the test a little. Every site lies between 35° and
  47° N, so this test says nothing about the Deep South; see the next section. Common tansy and Japanese honeysuckle have too few hidden sites and use
  the pooled error.

### Suitable counties without enough records (2026-12-26)

The estimates above need the plant to be on record in the county. Under rules written first ([docs/EXTENSION_PROTOCOL.md](docs/EXTENSION_PROTOCOL.md)), counties that the USGS INHABIT
v4.0 habitat model finds suitable now get them too, if that model also finds suitable at least 80 % of the counties past the edge where the plant is known.

- **Result:** 10,441 estimated species-county dates, up from 3,783. The 6,658 new ones, in 24 species, rest on habitat alone: the plant could live there, but has two records or fewer, often none.
- **Not extended:** 14 species have no INHABIT model. Eight had one that failed the check or could not be checked: field bindweed (76 % of known counties suitable), chinaberry (78 %), musk thistle (74 %), common
  tansy (66 %) and ground ivy (38 %) failed, and Tatarian honeysuckle, meadow hawkweed and lesser celandine have fewer than ten known counties to check. Garlic mustard passed (85 %), but no county qualified.
- **Ranges now widen with distance** past the edge, for the older estimates too: by 2 days on average and 15 at most. None was lost.
- **What this does not show:** the test hid sites where the plant is common enough to be photographed. Dates for places where it is rare or absent cannot be tested, and a habitat model says where a plant could live, not
  where it does. South of 35° N only Amur honeysuckle gains dates, because the other extended species fail
  or lack the check against southern photos (next section).
- They are shown only in the local species explorer, fading with distance.

### A climate envelope for the species the habitat model cannot serve (2026-12-26): not used

For the 22 species left out above, a simple envelope from January lows, July highs and warmth (rules 6-9 in the same document, set first) was checked by hiding one state at a time. **None passed, so no dates were
added.** Four could not be checked properly: meadow hawkweed and lesser celandine have no known counties past the edge, Tatarian honeysuckle and
water forget-me-not fewer than ten. The best found 79 % (common tansy) and 75 % (musk thistle) of the known counties, where 80 % was needed; most found far fewer.
Past the edge the plants are often on record in climates their other records do not cover, so temperature alone, with this method, does not say where they stop.

### The Plains, 97° to 104° W (2026-12-26): no species passes, so no dates

No species was fitted west of 97° W. Under rules 10-13 of the same document, set before the weather was downloaded, `examples/plains.py` compares unchanged models with people's flowering tags around 25 Plains cities (39 site-years, 9 species).
Marks: errors within 15 days (root mean square) and 7 days on average.

| Species | Site-years | Mean error (d) | RMSE (d) | Holds? |
|---|---|---|---|---|
| Field bindweed | 13 | +15.6 | 18.8 | no |
| Poison hemlock | 10 | +45.5 | 50.2 | no |
| Japanese honeysuckle (typical dates) | 6 | −19.8 | 20.2 | no |
| Other weather models, pooled (3 species) | 4 | +7.2 | 12.9 | no: too few, and the mean error is just over |
| Other typical dates, pooled (3 species) | 6 | +23.3 | 60.8 | no |

- **So no date was added,** and the 10,441 estimates further east are unchanged. The local explorer now lists 3,199 more species-county pairs with records but no date, and says why.
- **This is mostly a test of the southern Plains.** 36 of the 39 site-years are in Oklahoma and Texas, where plants flowered earlier than the weather models said. The three further north missed by −1 and +5 days (field bindweed) and −18 (butter-and-eggs),
  which is far too little to judge by.
- **One outlier decides the last group.** The pooled typical dates include a wild carrot onset on 8 January 2024 in Fort Worth, 145 days off. Without it the other five site-years (three species) average −1 day with an RMSE of 15.0, just inside the marks.
  That was only seen after scoring, so the verdict stands, and five site-years would be thin support for every other species with typical dates.
- **What would settle it** is classified photos: people rarely tag flowers there, and only tags were used.
- **There are not enough of them in the north (counted 2026-12-28, without downloading any photo).** Taking every openly licensed photo of 2017-2025, in flower or not, the 16 cities from Wichita to Minot could give at most 12 site-years for field bindweed, 6 for Canada thistle, 5 for
  dame's rocket, 4 for horsenettle and 3 or fewer for any other species. A species needs five after photos without flowers are taken out, and 38 of the 43 possible site-years are at Rapid City and Wichita. Bindweed has already failed. So the photos were not
  downloaded, and the northern Plains stay without dates. Oklahoma and Texas have more photos, but more photos would not repair the errors already seen there.

## South of 35° N: most dates do not hold (2026-12-23)

No species has a fitting site south of Chattanooga. `examples/south_check.py` compares unchanged thresholds with people's flowering tags within
50 km of 34 southern cities, using the same first-flowering rule as the fits. Marks set before scoring: five or more southern site-years, an error (RMSE) of
15 days or less and a mean error within 7 days; species with fewer than five are judged pooled, by the same marks.

| Species | Southern site-years (cities) | Mean error (d) | RMSE (d) | Keeps southern estimates |
|---|---|---|---|---|
| Horsenettle | 11 (4) | +5.7 | 9.1 | yes, 420 counties |
| Amur honeysuckle | 7 (3) | +5.3 | 9.9 | yes, 32 counties |
| Field bindweed | 6 (1) | +13.5 | 15.6 | no |
| Lesser celandine (typical dates) | 6 (2) | -10.2 | 15.1 | no |
| Japanese honeysuckle (typical dates) | 13 (7) | -5.6 | 29.7 | no |
| Multiflora rose; musk thistle, wild carrot (typical dates) | 1; 2, 2 | | | no: too few, alone or pooled |

The other 27 species have no southern site-year at all, so they get no dates there. Weather models run late in the South (positive errors), so even the two
that pass tend to give dates about five days late. The first run let a pooled group pass on a single site-year, against the marks; this was corrected before any
estimate was committed. Southern sites and species follow in the next section.

## Species chosen for the South (2026-12-23)

Earlier species were chosen by how many states strictly regulate them, which passes over the South: Georgia, Louisiana and Arkansas only regulate weed
seed. `examples/south_fit.py` starts from plants on record in many southern counties. It adds the southern cities to the dense network as two new
regions and uses people's flowering tags only, with the usual first-flowering and acceptance rules.

| Species | Site-years (south of 35° N) | Latitudes | Model | Years left out (d) | Regions left out (d) | Site's usual date (d) | Outcome |
|---|---|---|---|---|---|---|---|
| Chinese privet | 106 (62) | 29.8-38.9 | 2032 °F-days, base 32 °F, from 1 Feb | 4.9 | 4.7 | 7.5 | accepted |
| Star-of-Bethlehem | 127 (3) | 32.8-43.7 | 1045 °F-days, base 32 °F, from 1 Feb | 6.6 | 6.7 | 7.8 | accepted |
| Sweet autumn clematis | 25 (2) | 32.8-42.4 | 5168 °F-days, base 32 °F, from 1 Apr | 12.2 | 11.5 | 11.8 | typical dates only; rejected once refitted on classified photos, see below |
| Princess tree, Chinese tallow, spreading hedge parsley, nandina, chinaberry | 13, 10, 3, 2, 0 | | | | | | too few tags |

- **One record left out by hand.** Chinese privet first failed (8.5 d against 7.5 d), almost entirely through one 71-day miss. All nine first photos lying more than 21 days
  ahead of the next, in three species, were then listed and the four with open licences checked; viewing them was prompted by the failure. One was wrong: a record dated 2 March
  that joins a leafy winter branch with a flowering photo from another season. The other three stayed in.
- **Spring 2026, unseen by the fits, star-of-Bethlehem:** 11 cities; the forecast made on 26 March missed by 5.1 days against 9.3 for the usual date, and 91 % of dates fell in the
  range. All marks pass. Where a city has two or more earlier seasons (8 cities), its own mean date did slightly better (5.1 against 5.8 days).
- **Spring 2026, Chinese privet: does not pass.** Only two cities had ten tagged photos, so the test was repeated on classified photos (right on all of the 2026 tags it called
  flowering), with the marks unchanged. In 23 cities the forecast made on 29 March missed by 6.1 days against 12.3 for the usual date, which passes. But only 65 % of dates fell in the
  10-90 % range, against the 70 % required: the model is more accurate than the calendar, and its stated range (±4 days) is too narrow. A wider range has to be tested on spring 2027.
- **Limits:** both chosen bases sit at the bottom of the scan (32 °F). Star-of-Bethlehem has only three site-years south of 35° N, where it ran about nine days early.

### Species people rarely tag, labelled by eye (2026-12-23)

Seven southern species had fewer than 40 tagged photos of one kind (not flowering for six of them, flowering for cogongrass), too few to train a classifier. For each, 200 photos were drawn at random and shown on sheets without
date, place or score (`label_flowers/hand_sample.py`). The labels were assigned by Claude, not by a botanist.

| Species | Site-years with 10 photos of any kind | Labelled by eye | Outcome |
|---|---|---|---|
| Everlasting pea | 157 | 400 (13 not flowering) | enough examples with people's tags; classifier trained |
| Common morning glory | 114 | 200 (14 not flowering) | enough examples with people's tags; classifier trained |
| Shrub lespedeza | 34 | 100 (71 % in flower) | about 16 usable site-years expected; set aside |
| Rattlebush | 23 | 100 (87 % in flower) | about 14 usable site-years expected; set aside |
| Corn gromwell, cogongrass, Japanese wisteria | 17, 16, 14 | cogongrass only, 200 | cannot reach the 20 site-years needed for typical dates |

- **Set aside for lack of photos, not for poor results.** The first column is a ceiling: no labelling can give more site-years than that. The expected numbers assume a classifier that
  finds 80 % of flowering photos. For the two species set aside, labelling stopped after 100 photos, once this was clear.
- **Everlasting pea** needed a second draw of 200, because the first gave too few photos without flowers for the rule. The draw was random and the rule was not changed.
- **Morning glory flowers last a day.** Flowers that had already closed were counted as flowering.
- **Cogongrass has no single start of flowering in these photos.** Open flowers cannot be told from seed heads at this size, so white heads were recorded instead
  (`examples/data/cogongrass_head_labels.csv`). In peninsular Florida they show in every month from January to May (9 of 11 photos in January, 11 of 13 in March), along the Gulf mainly
  from March (6 of 9) and April (38 of 55). A first-flowering date would mean little for the first group, and there are too few photos for the second.

**Two northern species, labelled the same way (2026-12-23).** Water forget-me-not and brown knapweed also had too few tagged photos without flowers. Again the labels are Claude's.

| Species | Site-years with 10 photos of any kind | Labelled by eye | Photos without flowers, with people's tags |
|---|---|---|---|
| Water forget-me-not | 180 | 200 (182 in flower, 15 not, 3 unclear) | 52 |
| Brown knapweed | 78 | 500 (469 in flower, 23 not, 8 unclear) | 42 |

- **Agreement:** where people had tagged the same photo, the labels match for all 18 forget-me-not photos and all 74 knapweed photos. All of them show
  open flowers, so this does not test the labels for plants without flowers. Three knapweed photos that people tagged as not in flower were too unclear to call by eye, and were left out.
- **Brown knapweed took three draws** (200, 200 and 100) to reach the 40 photos without flowers that the rule asks for. Every photo in each draw was labelled and kept, and the rule was not changed.
- **Knapweed heads just showing colour** were left out as unclear.
- **Results** for both are in the section on ten northern species below.

### Southern species on classified photos (2026-12-24): three more confirmed, none of them southern in practice

This finishes the plan in [docs/SOUTH_PROTOCOL.md](docs/SOUTH_PROTOCOL.md), whose rules were published before these results. In all, 35 species were tried. Sixteen had too few tags and a classifier good enough
to replace them; about 133,000 openly licensed photos were classified for these. The 2026 photos were kept apart and used only for the last test.

| Species | Site-years (south of 35° N) | Years left out (d) | Regions left out (d) | Site's usual date (d) | Dates agree with people's? | Spring 2026: cities, forecast v usual date, share in range | Outcome |
|---|---|---|---|---|---|---|---|
| Bouncing bet | 294 (0) | 7.2 | 7.5 | 7.7 | yes | 57, 7.7 v 8.7 d, 89 % | **confirmed** |
| Moth mullein | 192 (1) | 5.4 | 5.3 | 7.9 | yes | 44, 5.7 v 8.4 d, 91 % | **confirmed** |
| Everlasting pea | 145 (0) | 6.7 | 6.7 | 7.6 | yes, by eye | 36, 7.2 v 8.4 d, 78 % | **confirmed** |
| Spreading hedge parsley | 51 (25) | 7.9 | 8.0 | 10.4 | yes | 17, 15.4 v 18.3 d, 59 % | fails 2026: range |
| Japanese spiraea | 38 (2) | 8.2 | 8.3 | 11.2 | yes, by eye | 18, 10.4 v 11.5 d, 56 % | fails 2026: range |
| Princess tree | 46 (3) | 6.5 | 6.4 | 8.7 | no (5.6 d apart, 4.8 allowed) | not tested | held back |
| Orange daylily | 180 (4) | 5.3 | 5.5 | 6.2 | no (4.4 d apart, 3.8 allowed) | not tested | held back |
| Callery pear | 147 (20) | 10.0 | 10.0 | 11.9 | no (5 d early on average) | not tested | held back, as before |
| Butterfly bush | 45 (4) | 11.0 | 11.0 | 12.7 | no (16 d apart) | not tested | held back, even as typical dates |
| Sweet autumn clematis | 166 (35) | 15.9 | 15.8 | 14.5 | no (4 d late on average) | not tested | rejected |
| Jimsonweed | 44 (0) | 16.1 | 16.7 | 14.2 | yes | not tested | rejected |
| Common morning glory | 106 (14) | 23.7 | 23.6 | 26.6 | yes | not tested | rejected |
| Kudzu | 24 (9) | 19.9 | 19.7 | 19.7 | too few to compare | not tested | rejected |
| Sericea lespedeza | 45 (8) | 22.1 | 25.0 | 33.5 | no (4 d late on average) | not tested | rejected |
| Chinaberry, chocolate vine | 17 (15), 3 (0) | | | | | not tested | too few photos |

From people's tags alone, with no 2026 test: mimosa tree (32 site-years, 7.3 days with regions left out), ground ivy (160, 10.8 d) and chicory (152, 13.3 d) meet the typical-dates rule only. Common periwinkle
(88, 15.1 d) is rejected. The rest had too few tags and either a classifier that did not pass or too few photos of any kind: Chinese tallow, nandina, paper mulberry, showy rattlebox, common mullein, Italian arum,
wintercreeper, Japanese privet, corn gromwell, cogongrass, rattlebush, shrub lespedeza and Japanese wisteria.

- **This does not yet fill the South.** The three species confirmed here and star-of-Bethlehem have four site-years south of 35° N between them, so their dates should not be used there. The two tested species with real southern
  data, Chinese privet and spreading hedge parsley, both beat the usual date in 2026 but gave ranges that were too narrow.
- **Hedge parsley missed by twice as much in 2026** (15.4 d) as in years left out of the fit (7.9 d). The model is not adjusted or tested again on 2026.
- **Bouncing bet's gain is small.** In the 48 cities with two or more earlier seasons, the city's own mean date did better (6.1 against 6.9 days). The model is useful where no such record exists.
- **Date checks.** Everlasting pea and Japanese spiraea had fewer than five site-years to compare, so all photos of eight random site-years each were labelled by eye, by Claude. All but one of the
  16 first dates were the same, and that one differed by a day. Photos too unclear to call, and one of another plant, were left out of that comparison.
- **Early strays.** All 23 isolated first photos of the five species in the 2026 test were openly licensed and were viewed. Four were left out because the photo cannot be from its date or shows no flower: 10001546 and 174008394
  (bouncing bet), 267470200 (Japanese spiraea) and 112099489 (moth mullein). This changed no fit by more than 0.01 days.
- **Wrong plants among early photos.** Eleven of the 23 look like another plant, by Claude's reading: wild pink, moss phlox, dame's rocket, thrift, corn salad. Six of the eleven are research grade on iNaturalist. The published rule does not
  cover this, so they stay in. Without them the fits improve slightly (bouncing bet 6.6 against 7.2 days, hedge parsley 7.2 against 7.9, everlasting pea unchanged) and no verdict changes.
- **Luck.** Seven southern species have now been tested on 2026 and four passed. One season is a single draw; 2027 will be the next.

### Ten northern species on classified photos (2026-12-24): three confirmed on spring 2026, one of them only just

The rules ([docs/SOUTH_PROTOCOL.md](docs/SOUTH_PROTOCOL.md), last section) were published before any classifier was trained or model fitted for these species, and the 2026 photos were listed only after the fits were final.
The species were chosen because at least three states strictly regulate them. About 54,000 openly licensed photos were classified for the fits, and about 8,000 more for spring 2026.

| Species | Site-years | Years left out (d) | Regions left out (d) | Site's usual date (d) | Dates agree with people's? | Spring 2026: cities, forecast v usual date, share in range | Outcome |
|---|---|---|---|---|---|---|---|
| Black locust | 100 | 4.3 | 4.5 | 6.0 | yes | 21, 4.7 v 14.4 d, 76 % | **confirmed** |
| False indigo-bush | 53 | 3.8 | 3.8 | 6.2 | yes, by eye | 16, 6.8 v 11.7 d, 75 % | **confirmed** |
| Meadow hawkweed | 110 | 6.2 | 6.3 | 7.3 | yes, by eye | 33, 6.1 v 6.3 d, 85 % | **confirmed**, barely better than the usual date |
| Goutweed | 43 | 4.5 | 4.9 | 5.7 | yes, by eye | 15, 8.4 v 9.2 d, 60 % | fails 2026: range |
| Chinese wisteria | 38 | 6.4 | 6.2 | 8.2 | yes | 8, 7.2 v 12.5 d, 38 % | fails 2026: too few cities, and range |
| Moneywort | 53 | 5.1 | 5.1 | 8.5 | no, by eye (one stray photo; see below) | 11, 12.9 v 13.8 d, 82 % | not confirmed (see below) |
| Water forget-me-not | 160 | 10.6 | 10.7 | 12.1 | yes, by eye | not tested | typical dates only |
| Brown knapweed | 76 | 14.6 | 15.3 | 13.9 | no | not tested | rejected |
| Floating primrose-willow | 25 | 16.7 | 16.6 | 18.0 | too few to compare | not tested | rejected |
| European privet | 8 | | | | too few to compare | not tested | too few photos |

Four more were set aside before fitting: puncturevine (53 openly licensed photos near the sites), horseweed, reed canary grass and Chinese tallow.

**Classifiers**, scored in regions they were not trained on:

| Species | Precision / recall |
|---|---|
| Black locust | 0.989 / 0.66 |
| Moneywort | 0.985 / 0.88 |
| Goutweed | 0.986 / 0.63 |
| Meadow hawkweed | 0.986 / 0.85 |
| False indigo-bush | 0.952 / 0.86 |
| Floating primrose-willow | 0.988 / 0.76 |
| Chinese wisteria | 0.986 / 0.95 |
| European privet | 0.958 / 0.69 |
| Water forget-me-not (labels by eye) | 0.999 / 0.94 |
| Brown knapweed (labels by eye) | 0.999 / 0.99 |

**First-flowering dates read by eye.** For five species with fewer than five site-years to compare, eight site-years each were drawn at random and all 1,416 photos labelled from sheets without date, place or score.
The labels were assigned by Claude, not by a botanist (`examples/data/eye_check/`). Marks: six or more site-years, mean error within 3 days, RMSE within 5 days.

| Species | Site-years with both dates | Mean error (d) | RMSE (d) | Result |
|---|---|---|---|---|
| Goutweed | 7 | +0.4 | 0.8 | pass |
| Meadow hawkweed | 8 | +0.5 | 2.7 | pass |
| False indigo-bush | 6 | −0.5 | 1.2 | pass |
| Water forget-me-not | 8 | −0.9 | 2.9 | pass |
| Moneywort | 6 | −6.0 | 15.5 | **fail** |

- **Spring 2026 ran early for three of the five.** Usual dates came out 10 to 12 days late on average for black locust, false indigo-bush and Chinese wisteria. The forecasts made four weeks ahead followed the season for the first two
  (average miss under 2 days either way) and were 6 days late for wisteria.
- **Meadow hawkweed's gain is small.** It beats the usual date by 0.2 days, which passes the mark but is close to a tie. Against each city's own mean date, in the 24 cities with two or more earlier seasons, it does better (4.0 against 4.8 days).
- **Black locust and false indigo-bush** also beat the city's own mean date clearly: 3.0 against 9.9 days in 14 cities, and 4.6 against 9.2 in 12.
- **Goutweed and Chinese wisteria** beat the usual date, but their stated ranges (±3 and ±4 days of model error) are too narrow. Goutweed only ties with the city's own mean date (5.7 days each, 9 cities). Neither is adjusted or
  tested again on 2026; a wider range has to wait for spring 2027.
- **2026 labels.** On the 2026 photos that people had tagged, the classifiers' flowering calls were right 99 to 100 % of the time, except false indigo-bush at 94 %, just under the 95 % it was held to.
- **Moneywort fails on a single photo**, a golden-leaved plant without flowers dated 2 May 2021 in Ottawa, five weeks before the first real flowers. The model never used that date: the automatic stray rule had already dropped
  it. The check looks at one season at a time, and that rule compares seasons, so it could not act there. Without the photo the check gives +0.3 d and 0.6 d, a clear pass. This was only understood after the score was seen, so the
  verdict stands as the rule was written, and moneywort was not tested on 2026 with the others.
- **Moneywort was then tested on 2026 after all, once, as an exception** decided before its 2026 photos were fetched, because the photo that failed it was one the model never used. All 1,596 openly licensed photos were classified (precision 1.00, recall 0.90 on
  2026's own tags). It meets the marks, 12.9 days against 13.8 at 11 cities with 82 % in range, but only because of one city: Minneapolis, where a photo the classifier calls flowering on 1 May, more than six weeks before the next, puts both 41 to 44 days
  out. At the other ten cities the forecast misses by 3.9 days and the usual date by 3.8. So 2026 gives no evidence that the forecast is better than the usual date, and moneywort is not called confirmed.
- **Early strays.** Six isolated first photos, all openly licensed, were viewed before looking at any model error. Four show no flowers and were left out: 42898726 (goutweed, Pittsburgh), 76728283 and 204449577 (moneywort,
  Ottawa and Chicago) and 146903538 (false indigo-bush, New York). No fit changed, because the automatic rule had already dropped all four.
- **Two strays stay in, because the rule does not cover them.** 154742915 (meadow hawkweed, Asheville, 10 April 2023) is in flower but looks like another plant. 262665768 (Chinese wisteria, Raleigh, 19 February 2025) has open
  flowers, which looks early but is not proof of a wrong date. They set one onset each: 30 days and 3 days earlier than without them.
- **Brown knapweed's date check says little.** People tagged nearly all the photos that count, so the allowance is zero and any difference fails. It is counted as a fail, and the species is rejected on its fit in any case.
- **Water forget-me-not** misses the 10-day limit for a forecast by less than a day.
- **None of these reach the Deep South.** No species here has a site-year south of 35° N.
- **What was added.** Black locust, false indigo-bush, meadow hawkweed, star-of-Bethlehem, bouncing bet, moth mullein and everlasting pea are in the catalogue, each with its limits. None is in the live forecast, which needs strict
  rules in at least 9 states; these have one to three. Water forget-me-not and ground ivy get typical dates only (`examples/broad_dates.py`).
- **Where the rules are.** These models cover the East. The states that strictly regulate meadow hawkweed, bouncing bet, moth mullein and everlasting pea are all in the West, as are two of the three for false indigo-bush.
- **Two are native to part of the East:** black locust to the Appalachians and Ozarks, false indigo-bush to much of the eastern and central states.

### Two trees for Texas and the Gulf (2026-12-24): chinaberry fits well but cannot be tested yet, Chinese tallow does not pass

The rules ([docs/WEST_TEXAS_PROTOCOL.md](docs/WEST_TEXAS_PROTOCOL.md)) were written before the photos were listed. The southern network gained the larger cities of Texas and Oklahoma, as one new region. About 15,400 openly
licensed photos were classified, 2026 included. The 2026 photos were listed and processed too early, before the fits were final; nobody looked at them or ran a classifier on them until chinaberry's fit was final.

| Species | Site-years | Years left out (d) | Regions left out (d) | Site's usual date (d) | Latitude line (d) | First-flowering dates against dates read by eye | Outcome |
|---|---|---|---|---|---|---|---|
| Chinaberry | 32 | 5.6 | 5.4 | 10.0 | 10.7 | 7 site-years, +1.3 d on average, RMSE 2.8 d: pass | accepted on past years; 2026 test not possible |
| Chinese tallow | 22 | 8.2 | 8.9 | 8.9 | 13.5 | 2 site-years, −7.0 d, RMSE 9.9 d: **fail** | rejected |

Chinaberry's model: 1306.5 °F-days above 41 °F from 1 January. Its classifier scored 0.987 precision and 0.84 recall in regions it was not trained on, and tallow's 1.00 and 0.61, on random photos labelled by eye. Eight site-years of each
species were drawn at random and all 2,071 photos labelled by eye by Claude, from sheets without date, place or score (`examples/data/eye_check/`).

- **Chinaberry on spring 2026.** Only four cities (Dallas, Houston, San Antonio and Austin) had ten or more flowering photos, and the rule asks for ten cities, so the test cannot confirm the species. For the record, the forecast made four weeks
  ahead missed by 5.1 days and the usual date by 14.5, and all four dates fell in the 10-90 % range. Flowering came about two weeks early that spring. The next chance is spring 2027.
- **Mostly a Texas model.** 26 of the 32 site-years are in Texas, the other six in Georgia and the Carolinas. No isolated early photos were found.
- **Chinese tallow's dates rest on wrong tags.** The fit keeps people's tags where they exist, and for this tree they are often wrong: of 693 photos tagged "flowering", the classifier agrees with 184. In five of the eight site-years read by eye there
  were fewer than ten photos with open flowers. Without the tags only six site-years are left, too few to fit. The fit's figures in the table should not be used.

### Ten species for the West (2026-12-24): two fit past years, neither is confirmed on spring 2026

The rules ([docs/WEST_TEXAS_PROTOCOL.md](docs/WEST_TEXAS_PROTOCOL.md)) were written before the photos were listed. 47,759 openly licensed photos from 2017-2025 were classified. The sites are groups of flowering photos within 50 km and 200 m of
elevation. Errors are in days; "geography" is a line on latitude and elevation, scored on regions left out.

| Species | Site-years | Years left out | Regions left out | Site's usual date | Geography | Forecast | Typical dates |
|---|---|---|---|---|---|---|---|
| Orange hawkweed | 48 | 5.9 | 5.6 | 10.4 | 12.5 | fits past years, **not confirmed on 2026** | qualify |
| Houndstongue | 45 | 6.4 | 6.7 | 7.4 | 8.4 | fits past years, **not confirmed on 2026** | qualify |
| Sulphur cinquefoil | 21 | 6.4 | 6.9 | 7.3 | 14.4 | too few site-years (30 needed) | qualify |
| Musk thistle | 85 | 9.6 | 9.7 | 7.9 | 11.1 | no: the usual date is better | qualify |
| Purple loosestrife | 57 | 13.2 | 12.9 | 15.4 | 14.1 | no: error over 10 days | qualify |
| Perennial pepperweed | 42 | 10.2 | 10.2 | 12.2 | 14.7 | no: error over 10 days | no: classified photos disagree with people's tags |
| Tansy ragwort | 87 | 11.0 | 17.6 | 11.2 | 146.8 | no: error over 10 days, and worse in new regions | no |
| Butter-and-eggs | 59 | 23.1 | 24.3 | 24.9 | 34.3 | no: error over 10 days | no |
| Puncturevine | 36 | 30.6 | 30.2 | 38.6 | 31.1 | no: error over 10 days | no |
| Scotch thistle | – | – | – | – | – | not fitted: its classifier was not precise enough | no |

"Qualify" means the marks for typical dates are met. None of these species has been added to the catalogue; the five that qualify were given typical dates the same day (below).

**Spring 2026, one test each.** The forecast was made four weeks before each place's own usual date.

| Species | Places (15 needed) | Forecast | Usual date | Inside the 10-90 % range (70 % needed) | Outcome |
|---|---|---|---|---|---|
| Houndstongue | 12 | 11.7 | 13.7 | 58 % | not confirmed |
| Orange hawkweed | 13 | 8.9 | 9.0 | 69 % | not confirmed |

- **Both miss two marks,** the number of places and the range. No region had the ten places it needs to pass on its own. The next chance is spring 2027.
- **Houndstongue ran late.** It flowered early in 2026, and the five dates outside the range were all earlier than forecast, by 9 to 26 days. Weather for the whole spring barely helped (11.2 days), so most of the miss comes from the model, not from forecasting early.
  Its count starts on 1 April; whether warmth before then explains the misses has not been tested.
- **Orange hawkweed** did about as well as the usual date. Its misses go both ways, and are largest on the Northwest coast (11.7 days at five places, against 5.2 at six places in the inland Northwest).
- **Dates checked by eye.** Four species had fewer than five site-years to compare with people's tags, so eight site-years of each were drawn at random and all 828 photos labelled by eye by Claude, from sheets without date, place or score
  (`examples/data/eye_check/`). All four pass:

  | Species | Site-years compared | Mean difference | RMSE | Photo precision | Photo recall |
  |---|---|---|---|---|---|
  | Houndstongue | 7 | +1.1 | 3.0 | 1.00 | 0.85 |
  | Orange hawkweed | 8 | 0.0 | 0.0 | 1.00 | 1.00 |
  | Musk thistle | 8 | +0.6 | 1.8 | 1.00 | 0.93 |
  | Sulphur cinquefoil | 8 | −0.2 | 0.7 | 1.00 | 0.96 |

  Nearly every orange hawkweed photo shows open flowers, so its check says little about telling flowers from leaves. Purple loosestrife's dates agree with people's tags directly (7 site-years, +0.7 days on average). Perennial pepperweed's do not
  (6 site-years, −17.3 days).
- **Classifiers.** Houndstongue and musk thistle only reached the lower precision mark (95 %). Purple loosestrife, butter-and-eggs and orange hawkweed were trained partly on photos labelled by eye by Claude; for orange hawkweed that includes 100
  chosen because a first model found them least flower-like, used for training only.
- **Early strays.** The automatic rule left no isolated first photo in the dates of the five species that qualify for something.

### Typical dates for the West (2026-12-24)

The five species that qualify have typical first-flowering dates for western counties (`examples/west_dates.py`). They say when a plant usually starts flowering, not how this year differs.

| Species | Threshold | Error carried by the range (d) | Observed onsets inside the range | US counties | Elevation of the dated spots (ft) | Median date, earliest to latest county |
|---|---|---|---|---|---|---|
| Orange hawkweed | 1,238.5 °F-days, base 32 °F from 1 April | 5.6 | 77 % | 8 | 150-4,810 | 1 Jun - 27 Jun |
| Houndstongue | 819.2, base 32 °F from 1 April | 6.7 | 89 % | 26 | 1,930-8,960 | 13 May - 11 Jun |
| Sulphur cinquefoil | 1,406.3, base 32 °F from 1 April | 6.9 | 95 % | 8 | 1,140-5,780 | 3 Jun - 18 Jun |
| Musk thistle | 1,760.2, base 32 °F from 1 April | 9.7 | 87 % | 46 | 3,000-9,050 | 31 May - 25 Jul |
| Purple loosestrife | 3,380.5, base 32 °F from 1 January | 12.9 | 84 % | 25 | 0-2,930 | 21 Jun - 23 Jul |

- **A date is for a spot, not for the whole county.** A western county's centre can lie thousands of feet above where a plant grows, so the weather is taken where the species has been seen flowering most: at least eight sightings within
  20 km and 150 m of elevation. Higher ground in the same county flowers later, lower ground earlier.
- **Few counties, by design.** Counties without such a spot get no date, and neither do spots outside what was tested: regions with fewer than five fitted site-years (for purple loosestrife the Great Basin and the Rockies), or more than
  half a degree of latitude or 150 m of elevation beyond the fitted sites. These limits were set before any date was computed.
- **Houndstongue and orange hawkweed can miss by more than their range says.** On spring 2026 they missed by 11.7 and 8.9 days, more than the 6.7 and 5.6 their dates carry. Houndstongue flowered about ten days earlier than usual that year.
- **Purple loosestrife is the least precise,** and sulphur cinquefoil rests on the least data: 21 site-years at six places in two regions.
- **Kept apart from the East.** Musk thistle, purple loosestrife and sulphur cinquefoil have separate eastern thresholds, which differ from these and should not be used in the West. British Columbia and Alberta supplied some of the
  fitted sites but get no dates.

### Ten more species for the West (2026-12-26): yellow flag iris is confirmed on spring 2026

The rules ([docs/WEST_PROTOCOL_2.md](docs/WEST_PROTOCOL_2.md)) were written before the photos were listed. 31,063 openly licensed photos from 2017-2025 were classified. Columns are as in the table for the first ten species above.

| Species | Site-years | Years left out | Regions left out | Site's usual date | Geography | Forecast | Typical dates |
|---|---|---|---|---|---|---|---|
| Yellow flag iris | 86 | 8.7 | 8.6 | 10.4 | 9.1 | fits past years, **confirmed on 2026** | qualify |
| Hoary alyssum | 72 | 14.4 | 14.6 | 14.4 | 33.9 | no: error over 10 days, and no better than the usual date | qualify, narrowly |
| Diffuse knapweed | 22 | 7.5 | 7.8 | 7.9 | 11.6 | too few site-years (30 needed) | qualify |
| Common tansy | 88 | 8.3 | 8.2 | 9.0 | 9.2 | no: classified photos disagree with people's tags | no, for the same reason |
| Whitetop | 18 | 7.4 | 8.3 | 7.7 | 120.1 | too few site-years | too few site-years (20 needed) |
| Rush skeletonweed | 15 | 20.8 | 24.9 | 27.3 | 620.0 | too few site-years, and error over 10 days | no |
| Dyer's woad | 11 | – | – | – | – | too little data to fit | no |
| Black henbane | 8 | – | – | – | – | too little data to fit | no |
| Russian knapweed | 1 | – | – | – | – | too little data to fit | no |
| Japanese knotweed | – | – | – | – | – | not fitted: its classifier was not precise enough | no |

"Qualify" means the marks for typical dates are met. None of these species has been added to the catalogue; the three that qualify were given typical dates the same day (below).

**Spring 2026, one test.** The forecast was made four weeks before each place's own usual date.

| Yellow flag iris | Places | Forecast | Usual date | Inside the 10-90 % range |
|---|---|---|---|---|
| Whole West (marks: 15 places, better than the usual date, 70 % inside) | 22 | 9.5 | 16.9 | 91 % |
| Northwest coast | 9 | 7.8 | 12.4 | 89 % |
| Inland Northwest | 5 | 13.8 | 21.0 | 80 % |
| California | 4 | 5.5 | 17.1 | 100 % |
| Rockies | 2 | 12.0 | 18.1 | 100 % |
| Southwest | 2 | 6.4 | 20.9 | 100 % |

- **Confirmed for the West as a whole.** It is the second western species to pass on 2026, after St. John's wort, which passed at 37 places and was published for the Northwest coast only.
- **No region passes on its own.** The rules only propose a region for use if it has ten places itself. The Northwest coast has nine. The forecast beat the usual date in all five, but by the rules none can go into the live forecast yet.
- **2026 was an unusual year.** Iris flowered about 15 days earlier than usual, which is hard on the usual date and favours any model that follows the weather. The forecast still ran 3.6 days late on average. Its range is wide (about 10 days
  of error), which is why so many dates fall inside it.
- **The eastern iris threshold** misses by 10.1 days on the western site-years, against 8.7 for the western one. The two should not be mixed.
- **Common tansy** misses on one mark. Over the 17 site-years that people tagged densely enough, dates from classified photos are 3.6 days earlier on average, and the limit is 3.
- **Hoary alyssum's dates are rough.** Its error with regions left out, 14.6 days, is just under the 15-day limit. It was found in two regions only, so the line on latitude and elevation, fitted on one and scored on the other, is a weak rival.
- **Dates checked by eye.** Hoary alyssum and diffuse knapweed had four and two site-years to compare with people's tags, so eight site-years of each were drawn at random and all 383 photos labelled by eye by Claude, from sheets without date,
  place or score (`examples/data/eye_check/`). Both pass:

  | Species | Site-years compared | Mean difference | RMSE | Photo precision | Photo recall |
  |---|---|---|---|---|---|
  | Hoary alyssum | 8 | 0.0 | 0.0 | 0.99 | 0.99 |
  | Diffuse knapweed | 8 | −1.1 | 2.4 | 0.93 | 0.93 |

  Nearly every hoary alyssum photo shows open flowers, so its check says little about telling flowers from leaves. 42 of the 228 diffuse knapweed photos could not be judged by eye and were left out.
- **Classifiers.** Common tansy, diffuse knapweed and rush skeletonweed only reached the lower precision mark (95 %). Dyer's woad, Russian knapweed, whitetop and hoary alyssum were trained partly on photos labelled by eye by Claude; for hoary
  alyssum that includes 100 chosen because a first model found them least flower-like, used for training only.
- **Early strays.** The automatic rule left no isolated first photo in the dates of the three species that qualify for something.
- **Tally for the West.** Of 26 species tried on classified photos, four fitted past years. Two of those, St. John's wort and yellow flag iris, passed the test on spring 2026.

### Typical dates for three more western species (2026-12-26)

Made like those of 24 December (`examples/west_dates.py`), with the same limits: a date is for the spot in each county where the species has been seen flowering most, and only in regions with at least five fitted site-years.

| Species | Threshold | Error carried by the range (d) | Observed onsets inside the range | US counties | Elevation of the dated spots (ft) | Median date, earliest to latest county |
|---|---|---|---|---|---|---|
| Yellow flag iris | 1,457.5 °F-days, base 32 °F from 1 February | 8.6 | 87 % | 42 | 0-4,970 | 28 Mar - 7 Jun |
| Diffuse knapweed | 2,893.8, base 32 °F from 1 March | 7.8 | 86 % | 9 | 910-7,540 | 3 Jul - 4 Aug |
| Hoary alyssum | 1,361.8, base 32 °F from 1 April | 14.6 | 85 % | 21 | 1,890-8,450 | 1 Jun - 3 Jul |

- **Yellow flag iris** missed by 9.5 days on spring 2026, close to the 8.6 its dates carry. The Rockies get no dates: only four fitted site-years are there.
- **Diffuse knapweed** rests on 22 site-years, and its counties are in Colorado, Washington and Oregon only.
- **Hoary alyssum's ranges are wide,** about five and a half weeks, and it is marked low confidence.
- **Kept apart from the East.** Yellow flag iris and hoary alyssum have separate eastern thresholds, which should not be used in the West.

### Seven species for the West and two for the South (2026-12-26): none fits past years well enough for a forecast

The rules ([docs/WEST_SOUTH_PROTOCOL_3.md](docs/WEST_SOUTH_PROTOCOL_3.md)) were written before the photos were listed. 47,140 openly licensed photos from 2017-2025 were classified. Errors are in days.

| Species | Site-years | Years left out | Regions left out | Site's usual date | Geography | Forecast | Typical dates |
|---|---|---|---|---|---|---|---|
| Alligatorweed (South and Texas) | 49 | 13.0 | 13.0 | 16.5 | 14.4 | no: error over 10 days | **qualify** |
| Common water hyacinth (South and Texas) | 48 | 19.8 | 19.5 | 18.9 | 20.7 | no: worse than the usual date | no: over 15 days |
| Shining geranium (West) | 31 | 7.1 | one region only (sites left out: 7.4) | 7.8 | – | no: classified photos disagree with people's tags, narrowly | no: one region |
| Maltese star-thistle (West) | 49 | 13.7 | 13.9 | 16.1 | 19.4 | no: error over 10 days | no: classified photos disagree with people's tags |
| French broom (West) | 55 | 21.1 | 81.4 | 18.3 | 121.6 | no: worse than the usual date | no |
| Italian plumeless thistle (West) | 105 | 17.1 | 18.9 | 14.8 | 18.2 | no: worse than the usual date | no |
| Yellow archangel (West) | 21 | – | – | – | – | too few sites to fit (4; 5 needed) | no |
| Sticky snakeroot (West) | – | – | – | – | – | not fitted: its classifier was not precise enough | no |
| Sahara mustard (West) | – | – | – | – | – | not fitted: its classifier was not precise enough | no |

"Geography" is a line on latitude in the South, and on latitude and elevation in the West. None of the nine was accepted, so none was tested on spring 2026, and no 2026 photo of them was listed. Nothing has been added to the catalogue. Alligatorweed's typical dates were added to the private registry
as drafts later the same day ([typical dates](#typical-dates-for-species-too-imprecise-to-forecast-2026-12-21)).

- **Alligatorweed** beats both the usual date and the latitude line, but by a small margin. 45 of its 49 site-years lie south of 35° N, where little else has held up. Regions left out are missed unevenly: 10 days along the Gulf, 18 in the southern Atlantic
  states and 17 in Texas, the last two from eight and six site-years.
- **Its dates were checked by eye.** Only three site-years had enough of people's tags to compare, so eight were drawn at random and all 293 photos labelled by eye by Claude, from sheets without date, place or score
  (`examples/data/eye_check/alligatorweed.csv`). Seven of the eight first dates match exactly and one is a week late: mean difference 0.9 days, RMSE 2.5, photo precision 0.96, recall 0.80. That passes.
- **One early stray, kept.** A flower near Dallas on 28 April 2019 came 39 days before the next one. The photo shows an open flower head.
- **Shining geranium came closest to a forecast.** Its error met the marks, but over 21 site-years dates from classified photos are 3.3 days later than from tags, and the limit is 3. It would only have applied to the Northwest coast.
- **French broom and Italian thistle** may simply not have a first date that weather sets. French broom was tagged in flower in every month, and dates from tags and from classified photos differ by 19 and 23 days (RMSE).
- **Agreement with tags,** in days:

  | Species | Site-years compared | Mean difference (limit 3) | RMSE | Allowed RMSE | Agrees |
  |---|---|---|---|---|---|
  | Yellow archangel | 7 | 0.4 | 5.1 | 5.2 | yes |
  | Shining geranium | 21 | 3.3 | 6.6 | 7.4 | no |
  | French broom | 27 | −4.5 | 19.0 | 25.4 | no |
  | Maltese star-thistle | 6 | −7.8 | 10.6 | 4.3 | no |
  | Italian plumeless thistle | 16 | −9.1 | 23.2 | 30.5 | no |

- **Classifiers.** Only French broom and water hyacinth reached 98.5 % precision; the other usable ones reached 95 %. All were trained on people's tags alone.
- **Tally for the West.** Of 33 species tried on classified photos, four fitted past years, and two of those passed on spring 2026.

### Seven more eastern and three western species (2026-12-26): none confirmed

The rules ([docs/EAST_WEST_PROTOCOL_4.md](docs/EAST_WEST_PROTOCOL_4.md)) were written before the photos were listed. 54,252 openly licensed photos from 2017-2025 were read. Errors are in days.

| Species | Site-years | Years left out | Regions left out | Site's usual date | Geography | Outcome |
|---|---|---|---|---|---|---|
| Garden valerian (East) | 36 | 4.7 | 4.5 | 7.1 | 7.1 | fits past years, then **fails spring 2026** on its range |
| Incised fumewort (East) | 24 | 6.4 | 7.0 | 10.2 | 16.8 | no: classified photos disagree with people's tags; too few site-years for a forecast |
| Hairy willowherb (East) | 37 | 13.2 | 16.1 | 14.4 | 30.4 | no: error over 10 days, and over 15 with regions left out |
| Himalayan blackberry (West) | 99 | 13.5 | 14.7 | 13.3 | 42.2 | no: worse than the usual date; classified photos disagree with people's tags |
| Silverleaf nightshade (West) | 91 | 34.5 | 36.0 | 28.5 | 41.4 | no: worse than the usual date |
| Russian olive (West) | 9 | | | | | too few site-years |
| Giant knotweed, Japanese angelica tree, velvetleaf, Amur maple (East) | | | | | | not fitted: classifiers not precise enough |

- **Garden valerian on spring 2026** (its single test, listed only once the fit was final): 10 cities, the least allowed. The forecast made on 22 May missed by 5.0 days and the usual date by 7.3, but only 60 % of dates fell in the 10-90 % range, and
  70 % was needed. Its stated error of ±4 days is too narrow, as it was for goutweed and Chinese wisteria. It is not adjusted or tested again on 2026. Over the seven cities with two or more earlier seasons it beat their own mean date, 3.6 days against 6.5.
- **One record left out:** 217181765 (Montreal, 20 May 2024) shows a white-flowered member of the carrot family, not valerian. It was viewed before any 2026 photo was listed, and leaving it out changed no figure of the fit.
- **Labels by eye.** Giant knotweed and hairy willowherb have too few people's tags of one kind, so 200 random photos of each were labelled by Claude, not by a botanist, and 100 more willowherb photos picked by a first model were used for training only
  (`examples/data/*_hand_labels.csv`). Willowherb's classifier then made no wrong call on the held-out random photos (recall 0.98). Giant knotweed's stayed too imprecise.
- **Other classifiers** (precision / recall, in regions they were not trained on): incised fumewort 0.986 / 0.86, garden valerian 0.986 / 0.70, silverleaf nightshade 0.985 / 0.83, Russian olive 0.990 / 0.69, Himalayan blackberry 0.958 / 0.88.
- **Agreement with tags,** in days:

  | Species | Site-years compared | Mean difference (limit 3) | RMSE | Allowed RMSE | Agrees |
  |---|---|---|---|---|---|
  | Garden valerian | 8 | 0.0 | 2.1 | 8.7 | yes |
  | Incised fumewort | 13 | −2.8 | 8.6 | 7.0 | no |
  | Himalayan blackberry | 28 | −6.5 | 16.4 | 21.9 | no |
  | Silverleaf nightshade | 17 | 0.9 | 15.7 | 20.1 | yes |

- **Nothing has been added** to the catalogue, the live forecast or the registry. Garden valerian meets the marks for typical dates, as goutweed and Chinese wisteria do; they were given to all three later the same day (see "Are the forecast ranges too narrow?").
- **Tally for the West.** Of 36 species tried on classified photos, four fitted past years, and two of those passed on spring 2026.

## Dates by pixel instead of by county: a pilot (2026-12-26), narrowly not passed

Rules were written first: [docs/PIXEL_PILOT_PROTOCOL.md](docs/PIXEL_PILOT_PROTOCOL.md). `examples/pixel_pilot.py` works out dates for each 4 km gridMET pixel in the southern Appalachians (34.8-37.3° N, 81.5-84.5° W),
2001-2024, for 47 species, and compares them with the county's single date from the same weather.

- **Photo test: not passed.** If pixel dates are right, r should be 1; if they add nothing, 0. The mark was 0.5 to 1.5 with the 95 % interval above 0. Result: **r = 1.54 (0.81 to 2.41)** from 849 photos of eight species,
  160 of them where pixel and county differ by 5 days or more. The interval excludes 0, so pixels do carry information about flowering, but the size of the effect missed the mark by 0.04.
- **It leans on one species.** Black locust gives 298 of the photos and 89 of the 160; its r is 2.46. Without it r is 1.22, which under the rules changes nothing. Five species have fewer than 12 photos where the two
  dates differ, and their own ratios mean little (from -4.56 to 2.79).
- **How sharp the test was** (checked afterwards, by simulation that treats photos as independent): if pixels were exactly right, r would land inside 0.5-1.5 about 90 % of the time, and at 1.54 or more about 5 %.
- **Spread inside counties:** the early and late tenths of a county's pixels are 6 days apart in the median species, and up to 25 in its most varied county. That exceeds the model's own error (6.5 days in the
  median species) in 38 % of county and species pairs.
- **gridMET against Daymet:** county dates differ by 2.4 days (root mean square, 25 species with dates here), usually earlier with gridMET, so changing weather source matters less than place.

Under the rules, pixels are not built further on this evidence. The map stays a local page (`output/explorer/pixels.html`).

### The repeat in the New England hills (2026-12-26): passed

Same method and marks, with the rules for the repeat set before its weather was downloaded (42.5-45.0° N, 70.5-73.5° W).

- **r = 0.99 (95 % 0.47 to 1.64)**, inside 0.5 to 1.5 with the interval above 0: **passed**. It rests on 961 photos of eight species, 69 of them where pixel and county differ by 5 days or more. Without black locust r is 0.98.
- That interval is wide, and few photos carry the contrast. The first area's result stays "not passed". Both areas together, which decides nothing: r = 1.26 (0.78 to 1.80) from 1,810 photos.
- Pixels in a county span 8.5 days in the median species, more than the model's own error in 57 % of county and species pairs.

Under the rules, pixel dates are worth building for hilly areas, and are shown as unconfirmed in the southern Appalachians.

### Dates within a county (2026-12-28), local explorer only

Under rules added to the same document, the explorer's county card now says when a plant usually starts on the warmest and the coolest tenth of a county's ground, if those differ by more than the model's own error (`examples/county_spread.py`).

- **Where.** Four adjoining areas from the southern Appalachians to New England, with the Catskills and Adirondacks. The difference is larger than the model's error for 5,667 pairs of species and county in 252 counties, by 9 to 10 days in the median pair.
- **How sure it is.** Pixel dates passed the photo test in New England and narrowly missed it in the southern Appalachians. No test was run in the two areas added on 2026-12-28, and the cards there say so.
- Dates from this weather at county centres differ from the existing county dates (Daymet) by about two days in the two new areas, as in the first two.

### Two live counties are dated on high ground (2026-12-28)

The rule for moving a county's weather point was written before the two new areas had dates (same document), and `examples/weather_points.py` applies it: a point moves if it is more than 7 days from the county's median pixel. Of 324 counties checked, 322 keep their point, and
298 are within 3 days.

| County | Days late (middle species) | Garlic mustard's usual date before | After | On the county's median pixel |
|---|---|---|---|---|
| Swain, North Carolina | 25.6 | 23 April | 10 April | 11 April |
| Essex, New York | 8.5 | 24 May | 18 May | 17 May |

"Days late" and the median pixel come from the 4 km gridMET weather, and the dates before and after from Daymet, which the live forecast uses. On Daymet the old points were 6 to 24 days later than the new ones.

- **The mountain counties that looked late beside their neighbours are simply high:** Highland (Virginia), Tucker (West Virginia), Garrett (Maryland) and Hamilton (New York) are within 3.3 days of their own median pixel. Hardy County, West Virginia, is at 7.0 days, on the limit, and keeps its point.
- **One change after a first look.** The first run judged a county cut by the line between two areas on its larger piece, which put Essex at 6.5 days. The rule says the county's pixels, so the areas are now joined and all 15 cut counties are judged whole. That is what brought Essex over the limit.
- **Not checked:** counties outside the four areas, and those whose centre lies just outside them, such as Berkshire (Massachusetts) and Grayson (Virginia).
- **Both points were moved the same day,** before the season's count started. At the new points Daymet, which played no part in choosing them, puts every live species within 3 days of the county's median pixel (nine pairs of county and species), and the Open-Meteo to Daymet ratios are
  0.96 to 1.09. Neither county is a scoring place for 2027.
- **The other species' typical dates were worked out again too** (`examples/moved_county_dates.py`): 54 dates, each first reproduced exactly at the old point. The median day moves 5 to 14 days earlier in Essex County and 13.5 to 29 days earlier in Swain County.

### Every pixel of the lower 48 states (2026-12-28), local explorer only

Rules were written first ([docs/PIXEL_PILOT_PROTOCOL.md](docs/PIXEL_PILOT_PROTOCOL.md), "The whole country"); `examples/national_pixels.py` applies them to all 59 models on 472,092 pixels, 2001-2024.

- **Same dates as before.** In the four hilly areas, worked out earlier from separate downloads, not one pixel differs in any species.
- **What the map shows.** The explorer's map can now be zoomed, from counties down to 4 km pixels. Pixels are drawn for the 50 eastern models, only in counties that already have a date, and keep the county's status (tested or estimated). They add detail, not reach: the Plains stay
  blank, and the West stays by county until each pixel's elevation is known.
- **What this does not show.** Pixel dates are confirmed by photos in New England only. They narrowly missed the mark in the southern Appalachians, and nowhere else has been checked.
- **One more county's weather point moved.** Of 1,586 US counties in the eastern live forecasts, 1,521 could be checked; most of the rest are smaller than 20 pixels. All but one are within 7 days of their own median pixel, and 1,482 within 3. Manitowoc County, Wisconsin, was dated on the
  shore of Lake Michigan, 10 days later than its median pixel. Under the same rule its point is now 18 km inland, at 44.15 N, 87.8083 W. It is not a scoring place for 2027.
- **That move matters less than the 10 days suggest.** The 10 days come from gridMET. On Daymet, which sets the published dates, the five live species there move only 1 to 3 days earlier, and still fall 4 to 6 days after the gridMET median pixel (Daymet is usually about 1 day later). The
  county's 40 typical dates, each first reproduced exactly at the old point, move 0 to 3.5 days earlier.
- **The check can miss a narrow ridge.** It compares a point's 4 km pixel with its county, while the published dates use Daymet's 1 km cell. Comparing Daymet at the point with the gridMET median pixel, two counties stand out that the rule passes: Grayson, Virginia (13 days later) and
  Grafton, New Hampshire (8 days). This comparison was made after the results were seen, so neither point has been moved.

## Are the forecast ranges too narrow? (2026-12-26): not on past years, so none changes

Several species tested on spring 2026 had under 70 % of dates inside their 10-90 % range. Rules for wider ranges were written before anything was scored ([docs/RANGE_PROTOCOL.md](docs/RANGE_PROTOCOL.md)), and
`examples/range_check.py` applies them to 37 species: 27 eastern forecast species, western St. John's wort and nine waiting for 2027. Every past date is forecast 28 and 7 days before the place's usual date, with the threshold refitted without that year.

| Dates inside the 10-90 % range, average over species | 28 days ahead | 7 days ahead | Needed |
|---|---|---|---|
| Present ranges | 82.2 % | 81.2 % | |
| New ranges, on years not used to choose them | 83.5 % | 82.0 % | 77-88 %, and nearer 80 % than the present ranges at 7 days |

- **Not adopted.** The new ranges are inside 77-88 % but not nearer 80 % than the present ones, so by the rule no range changes, in the catalogue or in the live forecast.
- **The suspected cause was wrong.** The rules were written because the model error had been chosen on forecasts made far ahead, which might leave ranges too narrow close to flowering. On average they are not.
- **Some species are below 80 % on past years**, at 28 and 7 days: sulphur cinquefoil 65 and 58 %, plumeless thistle 69 and 66 %, garlic mustard 74 and 75 %, poison hemlock 76 and 76 %, and among those waiting goutweed 65 and 77 % and Chinese
  wisteria 71 and 71 %. The rule was all species or none, so that single species are not picked after seeing their scores. Read these ranges as nearer 7 in 10 than 8 in 10.
- **Springs differ.** Of 107 past species-springs with 10 or more places, 8 % had under 70 % of dates in range; in 2023 it was 31 % (5 of 16).

What else set 2026 apart was looked at afterwards, so it is a lead and not a result. Over 15 species and 219 dates, 68 % were in range (average over species). Cities new to the model held 53 % (30 dates, all but one from fewer than 20 photos), and cities it was
fitted on 71 % (189). On past years, dates from fewer than 20 photos held 79 % and the others 86 %. Leaving a date's region out of the fit made little difference (82 %). Thin samples at new cities are probably part of it; the rest is not explained.
The 2026 test forecast every city on one date; made 28 days before each city's own usual date instead, the present ranges hold 74 % and the wider ones 79 % (216 of the dates, already seen, decides nothing).

**Typical dates for garden valerian, goutweed and Chinese wisteria.** All three meet the unchanged marks and now have typical dates. Under the same rules a typical range must hold at least 80 % of past dates with each region left out of the fit, so valerian
carries ±5.5 days (4.5 in unseen regions) and wisteria ±7.5 (6.2); goutweed's 4.9 already holds. None is a forecast.

**Spring 2027.** The same document fixes how ten species will be tested on spring 2027, before anything flowers. Besides the present marks, a range must score better than the place's typical range, counting both its width and its misses.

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
2. ~~Garlic mustard fruiting~~ — tried 2026-12-22 from Nature's Notebook and from labelled photos;
   neither passes (see the two sections above).
3. More data for parsnip, thistle, knapweed: whole-state iNaturalist queries binned to a
   grid, and Nature's Notebook nationwide with a latitude term.
4. Insects: soil temperature for Japanese beetle; "first reported" thresholds.

## Scoring the 2027 forecasts: rules fixed, script rehearsed on spring 2026 (2026-12-28)

How the seven live species' published forecasts will be scored is fixed in [docs/SCORE_2027_PROTOCOL.md](docs/SCORE_2027_PROTOCOL.md), before any of them has counted a degree-day for 2027. The 567 places
(`examples/data/score_places_2027.csv`) and the six photo classifiers (`classifiers_2027.npz`) are fixed too. The classifiers give all 21,690 photos of 2026 they were compared on the same label as in the test of 2026-12-21.

`examples/score_season.py rehearse` ran the scoring on spring 2026, to find faults in the script. **It is not a new test:** 2026 had been seen, the model errors were partly chosen on it, and the weather 15 days ahead was known exactly.

| Species | Places | Miss 28 days ahead (d) | 7 days ahead (d) | Usual date (d) | In range, 28 days ahead |
|---|---|---|---|---|---|
| Garlic mustard | 35 | 4.6 | 4.2 | 7.7 | 89 % |
| Autumn olive | 38 | 6.7 | 6.7 | 15.0 | 79 % |
| Amur honeysuckle | 35 | 6.6 | 6.5 | 16.3 | 89 % |
| Tatarian honeysuckle | 21 | 3.0 | 3.7 | 10.0 | 95 % |
| Yellow flag iris | 40 | 3.8 | 3.9 | 7.1 | 88 % |

- **Close to the earlier test** of these species, which made all forecasts on one fixed date: autumn olive 6.6 against 14.9 days, Amur honeysuckle 6.2 against 16.6, Tatarian honeysuckle 3.5 against 9.9.
- **Listing, sorting and dating new photos** were tried on Tatarian honeysuckle's 2026 photos: 20 of 21 places got the same date as before and one moved by a day; a 22nd place now has enough photos, because tagged photos without an open licence count too.
- **Not rehearsed:** Morrow's honeysuckle (its 2026 photos were never classified) and St. John's wort (no 2026 weather stored for its places). Their classifiers and rules are fixed, but their scoring has not run on a real season.
- **2027 will be harder.** Forecasts were rebuilt for the cities themselves, whereas the published ones are for county centres and use real weather forecasts. The first part should cost little: at these 169 places the
  usual date at the county's centre is 0 to 2 days later than the city's on average (by species), and more than 5 days later only around Albany and Harrisburg.
