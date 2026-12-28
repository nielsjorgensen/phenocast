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

## What is built from it

Written on 2026-12-28, before the weather of the two new areas was downloaded.

- **Use.** The local species explorer keeps one date per county, and says how far dates vary inside it: how many days earlier or later than the county's date the plant flowers in the county's early and late tenths of pixels
  (the typical date of each pixel, 2001-2024, against the pixel nearest the county's centre). The models, county dates and ranges do not change.
- **When it is said.** Only for counties with at least 20 pixels inside the area, all of them with a date, and only if the two tenths are further apart than the model's own error. Otherwise nothing is said, because the difference is smaller than the model can tell.
- **How sure it is.** New England: checked against photos and passed. Southern Appalachians: checked and narrowly not passed, so marked unconfirmed. Anywhere else: marked not checked.
- **Two new areas** join the first two into one stretch of hills: the central Appalachians, 37.3-41.0° N and 77.0-82.5° W, and the northern Appalachians with the Catskills and Adirondacks, 41.0-45.0° N and 73.5-79.0° W.
  Same weather source and years. No photo test is run there, as decided above, so nothing found there can be called confirmed.
- **Local only.** Nothing of this goes to the public site or the registry without a separate decision.

### Moving a county's weather point

Written on 2026-12-28, after Swain County, North Carolina, was found to be dated on a mountain, and before any date in the two new areas was computed.

- **When.** In all four areas, for each eastern live species, the typical date at the county's present point is compared with the median over the county's pixels. If the middle difference across the species is more than 7 days, about the live models' own error, the point does
  not stand for the county and is moved. At least 20 pixels are needed, all with dates.
- **Where to.** To the centre of the pixel inside the county whose dates are closest to the county's medians (smallest root-mean-square difference across the species); between pixels within half a day of the best, the one nearest the present point.
- **No other reason counts.** A county that is late because all of it is high keeps its point, however late it looks beside its neighbours.
- *Added after the first run:* a county cut by the line between two areas is judged on all its pixels, not on its larger piece as the script first did. This brought Essex County, New York, over the limit (6.5 days before, 8.5 after).
- The weather for a moved point must pass the same check as every other: its Open-Meteo to Daymet ratio between 0.75 and 1.3. The public site changes only with a separate decision.

## The whole country

Written on 2026-12-28, before any national date was computed.

- **What is computed.** Every model's typical date (the middle date over 2001-2024, reached in at least 20 of the 24 years) on every 4 km pixel of the lower 48 states, with the thresholds unchanged and the same gridMET weather, this time from its national yearly files.
- **Check first.** In the four hilly areas the national dates must be the same as those already computed. If more than 1 % of pixels in any species differ, or any differs by more than a day, the cause is found before anything is drawn.
- **Where pixels are drawn, in the East.** Only in counties that already have a date in the explorer, and with that county's status: tested, or estimated past the tested latitudes. Pixels add detail; they do not extend a model to new places. So the Plains stay blank.
- **In the West, counties only for now.** Western dates hold for a range of elevations, so drawing them by pixel needs each pixel's elevation, which has not been fetched.
- **How sure it is.** As before: passed against photos in New England, narrowly not passed in the southern Appalachians, not checked anywhere else, and every county card says which.
- **Weather points.** The rule for moving a county's point is applied, unchanged, to every eastern county of the live forecast. The result is a list; no point moves without a separate decision.
- **Local only,** as everything on this page.
