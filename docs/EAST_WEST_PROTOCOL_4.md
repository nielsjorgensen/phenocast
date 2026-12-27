# Rules for seven eastern and three western species, written before their results

Written 2026-12-26, before any of their photos were listed or classified for this work and before any model was fitted for them. The eastern seven follow the northern part of
[SOUTH_PROTOCOL.md](SOUTH_PROTOCOL.md) (as batch 7), the western three [WEST_PROTOCOL_2.md](WEST_PROTOCOL_2.md). This page says what is chosen and what was already known.

## Species

They come from the same count of 118 untried plants as the last round ([WEST_SOUTH_PROTOCOL_3.md](WEST_SOUTH_PROTOCOL_3.md)): two or more states strictly regulate them, and their flowers show in photos.

| Species | Fitted in | States with strict rules | Photos in the box (tagged in flower) | Usual flowering months | First flowers looked for up to |
|---|---|---|---|---|---|
| Giant knotweed | East | 13 | 1,363 (35) | July-October | 15 October |
| Japanese angelica tree | East | 5 | 4,670 (69) | August-September | 15 October |
| Hairy willowherb (codlins and cream) | East | 4 | 1,927 (163) | July-September | 15 October |
| Garden valerian | East | 2 | 6,742 (671) | June-August | 31 August |
| Incised fumewort | East | 2 | 1,893 (736) | March-April | 31 May |
| Velvetleaf | East | 2 | 10,235 (309) | July-September | 31 October |
| Amur maple | East | 2 | 5,038 (93) | May-June | 30 June |
| Russian olive | West | 4 | 7,273 (146) | May-June | 15 October |
| Himalayan blackberry | West | 2 | 18,206 (1,427) | May-August | 15 October |
| Silverleaf nightshade | West | 2 | 9,644 (797) | April-September | 15 October |

The eastern ones were picked by number of states, then by photos and clear flowers. The western ones have clear flowers and grow in several climate regions. No southern species is in this round: those left are mostly water plants or evergreens that flower
all year in Florida, or have a few hundred photos. Left out although more states regulate them: water chestnut, mile-a-minute weed and Japanese hop, whose flowers photos rarely show, and yellow floating heart and others with too few photos.

Silverleaf nightshade is native to the southern part of its western range, and is regulated further north.

## What was already known

- No model has been fitted for any of the ten, and no first-flowering date has been looked at.
- Of 33 western species tried on classified photos, four fitted past years and two passed spring 2026. In the East about half of the species with 30 site-years fitted.
- Giant knotweed and Amur maple may have too few photos, or too few flowers in them, to be fitted at all. Giant knotweed crosses with Japanese knotweed, and people confuse the two and their hybrid.
- Hybrids of Himalayan blackberry with other brambles are common, and many photos show fruit.

## Details

1. **Labels by eye.** A species with fewer than 40 tags of "in flower" or of "not in flower" is labelled by eye by Claude: 200 random photos, added to the tags, with precision taken at the random photos' flowering rate. If the rarer class is still under 40, 100 photos
   picked by a first model's score are added, for training only.
2. **Sites.** The East uses the dense network. Western sites are built from these three species' sightings alone.
3. **Marks** are unchanged. Classifier: 98.5 % precision, or else 95 %, with 60 % recall. Forecast: 30 site-years over 5 seasons, better than the usual date, regions left out within 1.5 days, error under 10 days. Typical dates: 20 site-years over 5 seasons, regions left out
   within 15 days and no worse than geography by more than half a day. Agreement with people's tags, or a check by eye of eight site-years where fewer than five can be compared.
4. **One test on spring 2026** for each species accepted for a forecast: 10 or more cities in the East, 15 or more places in the West, 70 % of dates in the 10-90 % range, and a smaller error than the usual date. 2026 photos are listed only for species whose fits are final.

## Fits final (2026-12-26, before any 2026 photo was listed)

- **Garden valerian** is the only one of the ten that meets the marks for a forecast, and its dates agree with people's tags (8 site-years). One isolated first photo, record 217181765 (Montreal, 20 May 2024), shows a different plant, a white-flowered
  member of the carrot family; it is left out and the model fitted again.
- **Typical dates:** none of the others qualifies. Incised fumewort's errors are within the marks, but its first dates disagree with people's tags (8.6 days, against at most 7.0), so it gets none.
- The other eight fail on photos, data or error; see VALIDATION.md.

Added after the test: garden valerian failed on spring 2026 (60 % of dates in the range, 70 % needed), so it is not accepted for a forecast. The line on typical dates above first read "no typical dates for any species", which overlooked that garden valerian meets those marks.
