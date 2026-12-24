# Rules for ten western and two Texas species, written before their results

Written 2026-12-24, before any of their photos were listed or classified for this work and before any model was fitted on classified photos. The general rules are those of
[SOUTH_PROTOCOL.md](SOUTH_PROTOCOL.md); this page says what is chosen, what was already known, and what differs.

## Species

Counts of iNaturalist photos, 2017-2025, were made for all 93 plants (genus listings aside) under strict rules in at least three of the eleven western states, or in Texas. Chosen from them:

- **West:** tansy ragwort, musk thistle, houndstongue, puncturevine, perennial pepperweed, butter-and-eggs, scotch thistle, purple loosestrife, sulphur cinquefoil and orange hawkweed. Each has
  3,800 or more photos in the western box and strict rules in at least five western states, and either had too few tagged photos to fit there or was not tried. (Poison hemlock and oxeye daisy, also common, were fitted on tags and missed by too much.)
- **Texas:** chinaberry and Chinese tallow, the two trees on the Texas list with the most photos.

All twelve are reported, with their outcome.

## What was already known

- Eight of the ten western species (not tansy ragwort or orange hawkweed) were tried on people's tags alone on 2026-12-21. All had too few site-years to fit.
- Of six other western species tried on classified photos, one passed (St. John's wort). Few passes should be expected here.
- Chinaberry had 17 site-years from classified photos on the southern network, too few to fit. Chinese tallow had 10 from tags, and its classifier, trained on people's tags, failed screening (79 % precision).
- Musk thistle, butter-and-eggs, purple loosestrife and orange hawkweed have been fitted in the East. Those thresholds are scored in the West for comparison only.

## West

1. **Photos.** Every openly licensed photo in the western box (31-51.5 N, west of 104 W) for 2017-2025, classified as in `label_flowers/west_label.py`: climate regions held out in turn, the lowest cutoff
   giving 98.5 % precision, or else 95 %, with 60 % recall or more. A species whose classifier does not reach that on people's tags is dropped, or relabelled by eye if it has too few tags to train on.
2. **Sites** are built by `west_fit.py`, unchanged (50 km, 200 m of elevation, 10 or more flowering photos a season, its rule for early strays), from these ten species' sightings alone, so that earlier western results do not move.
3. **Acceptance** as before: 30 or more site-years, 5 or more seasons, years left out better than the site's own usual date, regions left out within 1.5 days of years left out, error under 10 days. A species found in one region is tested by leaving out sites.
4. **Typical dates:** 20 or more site-years, 5 seasons, regions left out within 15 days and no worse than a line on latitude and elevation by more than half a day.
5. **Dates from classified photos** must agree with dates from people's tags (within 3 days on average, and 1.5 times the scatter expected from sample size). With fewer than five site-years to compare, they are checked by eye.
6. **Spring 2026,** once, for accepted species. The forecast is made four weeks before each place's own usual date, because flowering in the West spans months. Marks: 15 or more places, a smaller error than the usual date, and 70 % or more
   of dates inside the 10-90 % range. Results are also given by region, and a region is only proposed for use if it passes the same marks on its own with 10 or more places.

## Texas

1. **Sites.** The southern network, plus every city in Texas and Oklahoma of about 100,000 people or more that lies at least 70 km from it and from the others added. The new places form one new region, "Texas and Oklahoma".
2. **Chinaberry** keeps its classifier rules. **Chinese tallow**'s classifier is trained on photos labelled by eye by an AI model (Claude), under the same precision and recall marks, and this is disclosed.
3. **Everything else** (early strays, acceptance, typical dates, agreement, the single 2026 test with 10 or more cities) is as in SOUTH_PROTOCOL.md.

2026 photos are listed only for species whose fits are final. With twelve more species some may pass by luck, so only those that also pass 2026 are called confirmed.

## Notes added while running it (24 December 2026)

- **A slip.** The listing script also listed and processed the 2026 photos of chinaberry and tallow before their fits were final. Nobody has looked at those photos or run a classifier on them, and that stays so until the fits are final.
- **Tallow's labels.** A classifier trained on people's tags failed the precision mark, and so did one trained on tags and labels by eye together. In a blind look at 40 photos where tags and classifier disagreed, 19 of the 22 tagged "flowering" that the
  classifier rejected showed no flowers. So, as rule 2 says, tags were left out of the training. 400 random photos and 100 picked by a model's score were labelled by eye; the 100 only train the classifier, and precision and recall come from the random photos.
  This was settled before that classifier was scored.
- **Three western species by eye.** Purple loosestrife, butter-and-eggs and orange hawkweed have too few "not in flower" tags to train on. 200 random photos of each were labelled by eye and added to the tags. Orange hawkweed still has only 20 photos
  without flowers, so more will be looked for among those a first model finds least flower-like, for training only. Settled before any western classifier was trained.
- All labels by eye here were made by Claude from sheets that show no date, place, tag or score.
- **Western fits final.** Houndstongue and orange hawkweed meet the marks for a forecast, and their dates passed the check by eye (7 and 8 site-years). The rule for early strays left no isolated first photo in either. This was written before any of
  their 2026 photos were listed. No other western species goes to the 2026 test.
