# Rules for the southern species, written before their results

Written 2026-12-23, before any model was fitted for the 27 species of the second and third groups in `examples/south_fit.py`, and before any
chinaberry or princess tree photo set was classified. The first nine species were already fitted on people's tags, and Chinese privet and
star-of-Bethlehem already tested on spring 2026 (see VALIDATION.md); for them only rules 3 to 7 are new.

1. **Choice of species.** Non-native plants in the registry, recorded in many southern counties, with a flowering season inside one calendar year. All species tried
   are reported, with their outcome.
2. **Data.** People's flowering tags first. A species with fewer than 30 site-years from tags is redone on classified photos if its classifier reaches the
   usual precision (98.5 %, or at least 95 %, with 60 % recall, scored in regions it was not trained on). The classified result then stands, whether or not it looks better.
3. **Early strays.** Beyond the automatic rule, every first photo of a site-year more than 21 days ahead of the second is listed for every accepted
   species. Those with open licences are viewed without looking at the model's error. A record is left out only if its photos show it cannot
   have been flowering on its date. Every exclusion is listed by record number.
4. **Fit and acceptance.** As in `species_fit.py`: 30 or more site-years, 5 or more seasons, years left out better than each site's usual date, regions left out
   within 1.5 days of years left out, error of 10 days or less. Typical dates as in `south_fit.py`.
5. **Classified photos** must also reproduce people's first-flowering dates (`scale_check.py`), or dates read by eye where there are fewer than five site-years to compare
   (`eye_check.py`). Labels assigned by Claude are disclosed as such.
6. **Spring 2026.** Accepted species are tested once on 2026, which no fit has used. Marks: 10 or more cities, the forecast made four weeks ahead better than the usual
   date, 70 % or more of dates inside the 10-90 % range. A failed or impossible test is reported; the model is not adjusted and tested again on 2026.
7. **Many species, some luck.** With this many species some will pass by chance, so passing the fit alone is called "accepted on past years", and only species that also pass 2026 are
   called confirmed.

## The same rules for ten northern species (added 2026-12-24)

Written while their photos were being downloaded, before any classifier was trained or model fitted on them: black locust, moneywort, goutweed, meadow hawkweed, false
indigo-bush, floating primrose-willow, Chinese wisteria, European privet, water forget-me-not and brown knapweed. They were chosen because at least three states strictly regulate them and people
have photographed them often enough. Rules 2 to 7 apply unchanged, with these details:

- All ten use classified photos from the start, on the 111 sites of the dense network, fitted by `species_fit.py`, with the 10-day limit of rule 4 added.
- Water forget-me-not and brown knapweed have too few photos tagged as not in flower, so their classifiers are trained on labels assigned by eye, by Claude, with the same precision and recall marks.
- Puncturevine, from the same group, is set aside before fitting: only 53 openly licensed photos lie near the sites. Horseweed, reed canary grass and Chinese tallow were set aside earlier, when photos were screened.
- 2026 photos are listed only for species that pass rules 4 and 5, after their fits are final.
