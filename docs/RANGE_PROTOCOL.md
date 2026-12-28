# Rules for the width of forecast ranges, and for the spring 2027 test

Written 2026-12-26, before any new range was computed. A forecast's 10-90 % range should hold the first-flowering date about 80 % of the time.

## What was wrong, and what was already known

- A range has two parts: weather still to come (past years finish the season) and the model's own error, which `species_fit.py` picked so that forecasts made on **15 March, 1 April and 15 April** held about 80 % of dates.
  For plants that flower in June those dates are two to three months ahead. The weather part is then so wide that a small model error is enough. Four weeks before flowering most of the weather is known, and the range is too narrow.
- This was noticed after spring 2026, when garden valerian (60 %), goutweed (60 %), Chinese wisteria (38 %) and Chinese privet (65 %) fell short of the 70 % asked for. The 2026 shares of all tested species were known when these rules were written.
  So 2026 cannot confirm the new ranges, and no 2026 date is used to set them.
- Thresholds, bases and start dates do not change. Only the model error does.

## New model error

1. **Forecasts are made at two moments that suit each place:** 28 and 7 days before its usual date (the median of the model's dates in other years). Weather is known up to 15 days later, as in the 2026 test and in live use. The threshold is refitted without the year being forecast.
2. **The model error** is the smallest of 1, 1.5, 2 ... 20 days with which the ranges hold at least 80 % of past dates at both moments.
3. **Check on unseen years:** the error is chosen again without each season in turn, and scored on that season.
4. **Adopted for all species or none:** averaged over species, each counting the same, the ranges on unseen years must hold 77-88 % of dates at both moments, and be nearer 80 % than the present ranges seven days ahead. Otherwise nothing changes.
5. **No range is made narrower:** a species keeps its present error if that is larger.
6. **Species:** every eastern forecast species in the catalogue, western St. John's wort, and the species waiting for spring 2027 (below).
7. The 2026 shares are worked out again with the new errors and shown as already seen. They decide nothing.

## Typical dates for garden valerian, goutweed and Chinese wisteria

8. Their ranges are all the years' weather at the place plus an error: the error in regions left out, or, if larger, the smallest (in half days) with which the ranges hold at least 80 % of past dates when each region is left out of the fit in turn.
9. They get typical dates only if they meet the marks in `broad_dates.py`, which are unchanged. The registry entries stay drafts and say how the 2026 forecast test went.

## Spring 2027

10. **Species, each tested once:** garden valerian, goutweed, Chinese wisteria, Chinese privet, Japanese spiraea and spreading hedge parsley (2026 ranges too narrow, or another mark missed), chinaberry and leafy spurge (too few cities in 2026), and in the West houndstongue and orange hawkweed.
    Models are frozen as they stand on this page's date, with the errors found by the rules above. No date from 2026 or 2027 is added to a fit before the test.
11. **Marks, all needed:** 10 or more cities (15 or more places in the West); the forecast made four weeks ahead misses by less than the usual date (root mean square); at least 70 % of dates inside the 10-90 % range.
12. **One new mark, so that a wide range cannot pass by being wide:** the forecast's mean interval score must be better (lower) than that of the typical range at the same places, which uses past years' weather and the same model error but none of the year's own weather.
    The score is the width of the 10-90 % range in days, plus 10 days for every day a date falls outside it.
13. **Agreement of first dates** with people's tags, or by eye, is judged on 2027's photos with the marks used so far. 2027 photos are listed from 1 August 2027 (from 1 July for species that flower before June).
14. A failed or impossible test is reported, and the model is not adjusted and tested again on 2027.

## Added after scoring (2026-12-26)

- **Rule 4 was not met, so no forecast range changes.** On unseen years the new ranges held 83.5 % at 28 days and 82.0 % at 7 days, inside 77-88 %, but the present ones hold 81.2 % at 7 days and are nearer 80 %.
- The cause suspected above, model error chosen on forecasts made far ahead, does not show on past years.
- Rule 8 gives garden valerian ±5.5 days, Chinese wisteria ±7.5 and goutweed its 4.9.
- The 2027 test uses the models and forecast ranges as they were on this date.
- Added 2026-12-28: the ten models are written out in `examples/data/test_models_2027.csv`, so that the test does not depend on files that later work may replace.
