# Dates for suitable counties beyond the tested area: rules

Written on 2026-12-26, before any of these dates was computed. One thing was already known: a count made to size the work, with the cut-offs of rule 1, found about 8,000
species-county pairs that could qualify. The share of recorded counties that the suitability model finds suitable (rule 2) had not been looked at.

Until now a county outside a species' tested latitudes got an estimated date only if the plant is on record there (three or more records, or listed as established). This adds
counties where the plant could live but has few or no records. It covers the East (east of 97° W, up to 47° N) and is for the local species explorer only, not the public forecast
or the registry.

1. **Suitable** means that the USGS INHABIT v4.0 habitat model (fifth-percentile threshold) finds at least 10 % of the county suitable, and the release does not flag 5 % or
   more of the county as outside the model's range. Species without an INHABIT model get nothing new.
2. **The habitat model must agree with the records.** Among counties outside the tested latitudes, up to 6° away, where the plant is on record as above, at least 80 % must be
   suitable by rule 1, with at least 10 such counties. Otherwise the species gets nothing new. This is a check that the model does not miss places the plant is known from; it is not
   independent, since INHABIT was fitted partly on the same kind of records, and it cannot show that the model is not too generous.
3. **The dates follow the existing rules** (`examples/extrapolate.py`): at most 6° past the edge, an expected error of 15 days or less, better than a latitude line, and south of
   35° N only for species that passed the check against southern photos.
4. **Ranges widen with distance.** The error in a date's range is the largest of the model's error with regions left out, its own error past that edge, and the pooled error of its
   group (weather models or typical dates) at that distance. If that is over 15 days there is no date. This also applies to the estimates for recorded counties.
5. **They look different.** Estimates fade with distance past the edge, and a county without enough records says so. Nothing beyond the tested area is drawn like a tested county.

Suitable means the plant could live there, not that it does.

## Second step: a climate envelope for species the habitat model cannot serve

Written on 2026-12-26, after the first step's results and before any envelope was fitted. It was known that 14 species have no INHABIT model, that five failed rule 2 and three could not be checked, and how many
recorded counties each has past the edge. So this is a second try for the species that failed; it uses different information and has to pass its own, stricter check.

6. **Envelope.** From the 2001-2024 county weather already used for dates: mean daily low in January, mean daily high in July, and degree days above 50 °F from January to August. A county is suitable if each of
   the three lies between the 2.5th and 97.5th percentile of the counties where the plant is on record (three or more records, or listed as established), east of 97° W up to 47° N. It knows nothing of rain,
   soil or land use.
7. **Near known places.** The county must also be within 150 km of a county where the plant is on record (between interior points).
8. **Check on hidden states.** Each state's counties are left out in turn, from both the percentiles and the distances, and judged by the rest. Of the recorded counties past the tested edge (up to 6°, at
   least 10 of them), at least 80 % must come out suitable. Among well-surveyed counties past the edge without a single record of the plant (at least as many records of the other modelled species as the median
   county there, and at least 10 such counties), the suitable share must be at least 20 points lower. An envelope that lets nearly everything in says nothing, and gives nothing new.
9. **Everything else is unchanged:** rules 3 to 5, the check against southern photos, and the label "no or few records here". The card names the envelope as the reason. The first step's species are left as they are.

## Third step: the Plains, 97° to 104° W

Written on 2026-12-26, before the weather there was downloaded or any date compared. The westernmost sites in the eastern fits are Fargo, Lincoln and Sioux Falls, near 97° W. Until now nothing was estimated further west.

10. **Test on photos there.** For every eastern model, people's flowering tags from 2017-2025 are gathered around 25 cities between 97° and 104° W, and the first-flowering dates compared with the unchanged threshold, as was done for the South
    (`examples/south_check.py`): 50 km, ten or more tags a year. None of these places was used in a fit.
11. **Marks, as for the South.** A species gets Plains dates if it has five or more site-years there and misses by at most 15 days (root mean square) with a mean error within 7 days. With fewer than five, all such species are pooled within their group (weather
    models, or typical dates) and judged by the same marks. A species that has its own five and fails gets nothing, whatever its group does.
12. **Where.** Counties between the species' tested latitudes only, so that dates are never stretched in two directions at once, and south of 35° N only for species that also passed the southern check. The plant must be on record (three or more records, or
    established). INHABIT-suitable counties count too if the species was extended in the first step and at least 80 % of its recorded Plains counties, ten or more, come out suitable.
13. **Ranges** carry the larger of the model's error with regions left out and its error in this test. They fade like the other estimates, by degrees of longitude west of 97° W.
