# Rules for scoring the 2027 forecasts

Written 2026-12-28, before any place in the forecast has counted a degree-day for 2027. These rules cover the **published** forecasts of the seven live species. The ten species waiting
for a test of their own are covered by [RANGE_PROTOCOL.md](RANGE_PROTOCOL.md), rules 10-14.

## What is scored

1. **The dates as published.** They come from the `forecast-archive` branch, which the daily workflow writes and nothing rewrites. The forecast for a day is the latest one recorded on or before it. Nothing is recomputed, not even
   if a fault is found later: faults are described beside the scores. If a model's settings change during the season (`runs.csv` shows it), the page says so.
2. **The rival is the usual date:** the median in the forecast in force on **31 December 2026**, when no species has begun to count, so that it rests on past years' weather alone. Its 10-90 % range is the usual range.
3. **Two forecasts per place:** those published 28 and 7 days before the place's usual date. The 28-day one decides; the 7-day one is reported.

## Where

4. **East (six species):** the county each of the 111 cities of the fitting network lies in, wherever that species' map has that county. The pairs are fixed in `examples/data/score_places_2027.csv`.
   Photos are those within 50 km of the city, as in the fits. A forecast is made for the county's centre, so differences between the centre and the city count against it, as they would for a reader.
5. **St. John's wort:** its 52 published places. Each photo goes to the nearest place within 50 km and 200 m of elevation, the limits used in its fit. Photos located to worse than 2 km are left out.

## What was seen

6. **Photos are listed once:** on or after 1 September 2027 for the six eastern species, and 16 October 2027 for St. John's wort, whose season closes later. They are 2027 observations, research grade or needing identification.
7. **In flower** means: for garlic mustard, tagged so by people, as in its fit. For the others, people's tags where there are any and otherwise a classifier trained on tags from 2017-2025 only, at the cutoff chosen on those years, as in the test on spring 2026.
   If a classifier is right on fewer than 90 % of the photos it calls flowering among 2027's own tags, that species is scored on people's tags alone.
8. **First flowering** is the day by which 5 % of the season's flowering photos had been taken, up to the species' usual closing date (15 July; 31 August for yellow flag iris, 15 October for St. John's wort), with 10 or more photos. Early strays are
   dropped by the rule used in the fits, comparing with the same place's other seasons. A place is left out if the date falls in the first week of January.

## Scores

9. **Per species:** the root-mean-square miss of the forecast and of the usual date; the mean miss with its sign; the share of dates inside the 10-90 % range; and the mean interval score of the forecast's range and of the usual range (the width in days plus 10 days for every day outside).
10. **Verdicts, for species with 10 or more places** (fewer: "too few places to say"):
    - *Did it help?* Yes if the 28-day forecast misses by less than the usual date.
    - *Did the range hold?* Yes if it held 70 % or more of the dates. It is meant to hold 80 %.
11. **All species together:** the averages over species with 10 or more places, each species counting the same.
12. **Uncertainty** is shown as a 95 % interval for the difference in miss, resampling places. It decides nothing, and it is too narrow: one spring's weather is shared by every place.

## What happens with the result

13. **Every live species is on the page,** whatever its result, with a table of every place.
14. A species that fails either verdict says so on its own forecast page. One spring does not settle whether a species stays: that is decided on 2027 together with the earlier years.
15. No threshold, start date or model error is refitted until the scores are published.
16. The script is rehearsed on spring 2026, which has already been seen. A rehearsal may correct faults in the script, never the rules above. Any later change to them is listed below with its date and reason.
