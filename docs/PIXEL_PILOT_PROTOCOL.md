# Dates by pixel instead of by county: a pilot

Written on 2026-12-26, before any pixel date was computed and before any photo was compared with one. Only the number of photos in the area, by species, had been counted.

**Question.** Within one county, do dates worked out for each 4 km pixel say more about when a plant flowers than the county's single date?

**Area and weather.** The southern Appalachians, 34.8-37.3° N and 81.5-84.5° W, around Asheville, Johnson City and Knoxville. Weather is gridMET (daily lowest and highest temperature, 1/24 degree,
public domain), January-August 2001-2024. A county's date is the date of the pixel nearest its Census interior point, so the two differ only in place, not in weather data. The models stay as they are: they were
fitted on Daymet weather, and how far gridMET moves the county dates is reported.

**Photos.** Species with a model fitted on classified photos, or whose classifier passed the date check, and at least 100 photos in the area: black locust, false indigo-bush, meadow hawkweed, water
forget-me-not, bouncing bet, moth mullein, everlasting pea and yellow flag iris. Each photo is marked in flower or not, by people's tags or the classifier; 2017-2024 only. For each photo's own year, the
model gives a date for its pixel and one for its county. Photos count if taken between 45 days before and 20 days after the county's date, when "has it started yet?" is an open question.

**Test.** One logistic regression over all species, with a level for each species: in flower or not, on (a) days since the county's date and (b) how many days later the pixel's date is than the county's.
If pixel dates are right, a pixel dated 10 days later should look like a day 10 days earlier, so the ratio r = -b/a should be 1. If pixels add nothing, r is 0. Because the day of the photo is in the
model, it does not matter that people visit high places later in the year. Uncertainty: 1,000 resamples of 0.1-degree blocks of photos.

**Marks.**
- Pixels are worth building further if r is between 0.5 and 1.5 and its 95 % interval lies above 0, with at least 300 photos in the window, 30 of them where pixel and county differ by 5 days or more.
- With fewer photos the test is inconclusive. Otherwise pixels do not earn their cost for dates, whatever the map looks like.
- r is also reported by species, and without the most numerous species, but neither changes the outcome.

Also reported: how much dates vary inside counties, against each model's own error, and how many counties vary by more than that error.

## One repeat, in the New England hills

Written on 2026-12-26, after the first area narrowly missed its mark (r = 1.54, 95 % 0.81 to 2.41) and before any New England weather was downloaded. Only the number of photos there, by species, had been counted
(about 1,390 before the window is applied).

- **Area:** 42.5-45.0° N, 70.5-73.5° W (Vermont, New Hampshire, western Maine, northern Massachusetts). Same weather source, years, eight species, models, photo window, regression, resampling and marks as above.
- **It stands alone.** The outcome is New England's own r against the same marks. The first result stays "not passed" whatever happens here.
- Both areas together are also reported, with a level for each species in each area, but that number decides nothing.
- **What follows:** a pass means pixel dates are worth building for hilly areas, shown as unconfirmed in the southern Appalachians. Anything else means county dates stay. There is no third area on these photos.
