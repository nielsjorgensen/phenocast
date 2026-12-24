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
