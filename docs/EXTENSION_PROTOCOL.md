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
