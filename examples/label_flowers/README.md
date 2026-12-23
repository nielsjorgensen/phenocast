# Labelling "in flower?" on untagged iNaturalist photos (pilot)

Most iNaturalist photos never get a "Flowering" annotation, so the first-flowering dates in
`species_fit.py` rest on a small tagged subset. For some species and places there are only a few tagged
photos a year, which is too few to estimate a first-flowering date. This pilot trains a small classifier on photos that people *did*
tag and uses it to label the rest. It ran on the bush honeysuckles (*Lonicera maackii*, *L. morrowii*,
*L. tatarica*, *L. × bella*) within 50 km of Madison, Milwaukee and Chicago, 2017–2025.

Results are in [VALIDATION.md](../../VALIDATION.md#labelling-untagged-photos-pilot-2026-12-20).

## How it works

1. `fetch_lists.py train train.csv` lists tagged observations (term 12) from April to July, about 60 per class,
   species and year, **outside** a box around the three sites. `fetch_lists.py target target.csv` lists every
   observation from 1 January to 15 July within 50 km of each site. Only metadata is fetched; it is rate-limited to about one request a second.
2. `embed.py train.csv photos train_emb.npz` (and the same for `target.csv`) downloads the first photo of each
   observation at iNaturalist's "small" size (240 px or less). It embeds the photos with OpenCLIP ViT-B/32 (LAION-2B weights,
   safetensors, about 600 MB on first use). Photos stay in the work folder and are not redistributed.
3. `classify.py` fits a logistic regression on the embeddings and picks the cutoff. The cutoff is the lowest one that keeps
   precision at or above 0.985 when the model is cross-validated by two-degree latitude band, so each band
   is scored by a model trained elsewhere. False "flowering" calls, which are mostly flower buds and fresh spring leaves,
   would drag first-flowering dates early, so precision comes first. The script scores the model on the tagged photos inside the box,
   which it never saw. It then labels the untagged ones; where a person tagged a photo, their tag is used.
4. `onsets.py` (run with phenocast's own environment) computes first-flowering dates the same way as
   `species_fit.py`: the 5th percentile, at least 10 flowering photos a season, and the window ending 15 July. It compares
   dates from people's tags, the model alone and both together, then checks the fitted Amur honeysuckle
   threshold. Where the WIFDN calendar is cached locally, it also compares against that calendar.

Files go to `examples/output/label_flowers/` (git-ignored), or to `$LABEL_DIR`.

```bash
python -m venv .venv-label && .venv-label/bin/pip install -r examples/label_flowers/requirements.txt
```

```bash
cd examples/label_flowers && ../../.venv-label/bin/python fetch_lists.py train train.csv && ../../.venv-label/bin/python fetch_lists.py target target.csv
```

```bash
cd examples/label_flowers && ../../.venv-label/bin/python embed.py train.csv photos train_emb.npz && ../../.venv-label/bin/python embed.py target.csv photos target_emb.npz && ../../.venv-label/bin/python classify.py
```

```bash
.venv/bin/python examples/label_flowers/onsets.py
```

## At scale: the dense site network

Each step is resumable and writes to `examples/output/label_flowers/scale/` (or `$LABEL_DIR`).

1. `scale_lists.py [key ...]` lists observations within 50 km of each of the 111 dense sites, plus tagged training
   observations across the East. It uses iNaturalist API v2 with only the needed fields, which is about 12 times faster than v1,
   at about one request a second.
2. `scale_embed.py` streams photos from iNaturalist's open-data store through the image model and keeps only the
   embeddings, never the photos. It runs alongside step 1 and picks up each list as it lands. Downloads are rate-limited
   under 5 GB an hour. Each photo has a 45-second deadline, so a stalled server cannot hang the stream.
3. `scale_label.py [key ...]` fits one classifier per species, cross-fitted by region, and picks the cutoff by the
   rule in the script. It writes `labelled/<key>.csv` and `classifier_summary.csv`.
4. `scale_check.py` compares first-flowering dates from the classifier alone with dates from tags alone, against a
   subsampling baseline, and writes `onset_agreement.csv`.
5. `python examples/species_fit.py --labels <key ...>` refits from the labelled photos. Then
   `RUN_DATE=<date> python examples/export_species_bundles.py <gazetteer> <key ...> --labels` writes the registry bundles.

To save downloads, screen new species first: `scale_lists.py --train-only <key ...>`, `scale_embed.py`, then `screen.py <key ...>`. It scores each
classifier on tagged photos at the species' real share of flowering photos, so only those that pass need their full photo set.

`eye_check.py` checks first-flowering dates directly for species too thinly tagged for step 4: it draws site-years at random and makes
numbered photo sheets to label by eye, then compares the dates with the classifier's.

`label_2026.py` labels a species' 2026 photos with a classifier trained on its 2017–2025 tags and checks the resulting
dates; `examples/spring_2026_test.py` then tests the forecast.

Run steps 1, 4 and 5 with phenocast's environment and steps 2–3 with the labelling one; step 3 also needs phenocast
installed in the labelling environment (`pip install -e .`).

Be gentle with iNaturalist. During the 2026-12-20 run, `static.inaturalist.org`, which serves photos that are not openly licensed, began
holding each request for 20–30 seconds, and later the API stopped answering this machine altogether. The
open-data store (AWS Open Data) was unaffected. Results are in
[VALIDATION.md](../../VALIDATION.md#labelling-at-scale-2026-12-20).
